"""ident.py -- external identity check with the data-set authors' own perceiver (10.11.2026).

Every frame of an archive is read back with xyz2mol_tm's Hueckel route (jensengroup/xyz2mol_tm db2734b0,
get_tmc_mol, run in its published environment: Python 3.9, RDKit 2024.3.5) and compared with what the SAME tool
reads from the crystal structure: column huckel_smiles_CSD_xyz of the published csd_smiles.csv (Rasmussen et al.
2025).  Neither our eye nor our code takes part; the reference is public.

Two levels per frame (stereo ignored on both sides, the published column carries none):
  conn  : same graph -- elements, all bonds incl. metal-donor bonds, H counts -- bond orders and charges ignored
  exact : same canonical SMILES (bond orders and formal charges as the tool assigns them)
The total charge given to the tool is the net formal charge of the input SMILES (Batch_v2).

    ident.py ARCHIVE_DIR IDS_FILE OUT_JSONL [--workers N] [--frame-timeout S] [--max-frames K]
One JSON line per system: rid, n_frames, n_checked, n_conn, n_exact, n_tool_fail, ref_ok, capped.
"""
import argparse
import json
import os
import signal
import sys
import tempfile
from multiprocessing import Pool

from rdkit import Chem, RDLogger

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "xyz2mol_tm"))
from xyz2mol_tm.huckel_to_smiles.xyz2mol_tmc import get_tmc_mol  # noqa: E402

RDLogger.DisableLog("rdApp.*")
CSD = os.path.expanduser("~/agent_workspace/KONKURRENZ_RXEMBED/csd_smiles_ccdc_.csv")
BATCH = os.path.expanduser("~/agent_workspace/SMILES2XYZ/Batch_v2.txt")
REF, CHG = {}, {}
FRAME_TO, MAXF = 30, 0


class IdentFrameTimeout(Exception):
    pass


def ident_on_alarm(*_):
    raise IdentFrameTimeout


def ident_smiles(mol):
    """The tool's own output string: its __main__ writes MolToSmiles(MolFromSmiles(MolToSmiles(tmc_mol)))."""
    return Chem.MolToSmiles(Chem.MolFromSmiles(Chem.MolToSmiles(mol)))


def ident_keys(smiles):
    """(conn, exact) of a SMILES string as the tool writes it; both sides (frame and published reference) go
    through this same function.  exact = the string itself; conn = graph with all atoms incl. H, bonds single,
    charges and aromaticity dropped.  None when the string does not parse."""
    try:
        m = Chem.MolFromSmiles(smiles)
        if m is None:
            m = Chem.MolFromSmiles(smiles, sanitize=False)
            m.UpdatePropertyCache(strict=False)
        exact = smiles
        h = Chem.AddHs(m, addCoords=False)
        # 11.11.: rebuilt from elements and bonds only -- charges, radicals (our charge-separated [I] vs the
        # reference's [I-]), stereo tags and bond types must not reach the canonical ranking
        g = Chem.RWMol()
        for a in h.GetAtoms():
            na = Chem.Atom(a.GetAtomicNum())
            na.SetNoImplicit(True)
            g.AddAtom(na)
        for b in h.GetBonds():
            g.AddBond(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), Chem.BondType.SINGLE)
        conn = Chem.MolToSmiles(g, canonical=True)
        return conn, exact
    except Exception:  # noqa: BLE001
        return None


def ident_ref_keys(rid):
    s = REF.get(rid)
    return ident_keys(s) if s else None


def ident_frames(path):
    lines = open(path).read().splitlines()
    i = 0
    while i < len(lines):
        if not lines[i].strip():
            i += 1
            continue
        n = int(lines[i])
        yield lines[i + 2:i + 2 + n]
        i += 2 + n


def ident_one(args):
    rid, path = args
    rec = {"rid": rid, "n_frames": 0, "n_checked": 0, "n_conn": 0, "n_exact": 0, "n_tool_fail": 0, "capped": False,
           "per_frame": ""}  # 11.11.: one char per checked frame: E exact, C graph only, n no, f tool failure
    rk = ident_ref_keys(rid)
    rec["ref_ok"] = rk is not None
    if rk is None or rid not in CHG:
        return rec
    signal.signal(signal.SIGALRM, ident_on_alarm)
    with tempfile.TemporaryDirectory() as td:
        xyz = os.path.join(td, "f.xyz")
        for k, atoms in enumerate(ident_frames(path)):
            rec["n_frames"] += 1
            if MAXF and k >= MAXF:
                rec["capped"] = True
                continue
            with open(xyz, "w") as fh:
                fh.write(f"{len(atoms)}\n\n" + "\n".join(atoms) + "\n")
            rec["n_checked"] += 1
            try:
                signal.alarm(FRAME_TO)
                mol = get_tmc_mol(xyz, CHG[rid])
                signal.alarm(0)
                fk = ident_keys(ident_smiles(mol)) if mol is not None else None
            except BaseException:  # noqa: BLE001 -- timeouts and tool errors are counted, not raised
                signal.alarm(0)
                fk = None
            if fk is None:
                rec["n_tool_fail"] += 1
                rec["per_frame"] += "f"
                continue
            rec["n_conn"] += fk[0] == rk[0]
            rec["per_frame"] += "E" if fk[1] == rk[1] else ("C" if fk[0] == rk[0] else "n")
            rec["n_exact"] += fk[1] == rk[1]
    return rec


def ident_init(ref, chg, to, maxf):
    global REF, CHG, FRAME_TO, MAXF
    REF, CHG, FRAME_TO, MAXF = ref, chg, to, maxf


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("archive")
    ap.add_argument("ids")
    ap.add_argument("out")
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--frame-timeout", type=int, default=30)
    ap.add_argument("--max-frames", type=int, default=0)
    a = ap.parse_args()
    want = {ln.split(";")[0].split("|")[0].strip() for ln in open(a.ids) if ln.strip()}
    ref = {}
    with open(CSD) as fh:
        next(fh)
        for ln in fh:
            p = ln.rstrip("\n").split(",")
            if p[0] in want and len(p) >= 4:
                ref[p[0]] = p[3]
    chg = {}
    for ln in open(BATCH):
        rid, _, smi = ln.rstrip("\n").partition(";")
        if rid in want:
            m = Chem.MolFromSmiles(smi, sanitize=False)
            if m is not None:
                chg[rid] = sum(at.GetFormalCharge() for at in m.GetAtoms())
    done = set()
    if os.path.exists(a.out):
        done = {json.loads(ln)["rid"] for ln in open(a.out) if ln.strip()}
    todo = [(r, os.path.join(a.archive, r + ".xyz")) for r in sorted(want - done)
            if os.path.exists(os.path.join(a.archive, r + ".xyz"))]
    print(f"{len(want)} ids, {len(todo)} to check, ref {len(ref)}, charge {len(chg)}", flush=True)
    with Pool(a.workers, initializer=ident_init, initargs=(ref, chg, a.frame_timeout, a.max_frames)) as pl, \
            open(a.out, "a") as fh:
        for rec in pl.imap_unordered(ident_one, todo, chunksize=1):
            fh.write(json.dumps(rec) + "\n")
            fh.flush()
    return 0


if __name__ == "__main__":
    sys.exit(main())
