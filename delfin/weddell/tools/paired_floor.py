#!/usr/bin/env python3
"""paired_floor.py -- THE PAIRED CRYSTAL FLOOR.

The eye's full battery (full_verdict.run_full, exactly as eye.py calls it) on each corpus
system's OWN reference crystal.  The earlier floor (results/reality_floor.json, 12.08.) was
509 FOREIGN molecules, 10 of them in our corpus; 4365 of the 6000-pool systems have their
own crystal on disk.  Pure measurement: no change to eye.py or any detector; delfin and
weddell are imported as installed packages, exactly as eye.py does.

Data locations come from delfin.weddell._config: the crystal folder (``WEDDELL_CRYSTAL_DIR`` /
``EYE_CCDC_DIR``, or the older alias ``PAIRED_FLOOR_DIR``, or ``--crystals DIR``) holds one
``<id>.xyz`` per system; the SMILES pool (``WEDDELL_SMILES_POOL`` / ``EYE_SMILES_POOL``)
supplies the SMILES of pool ids that carry none.

Per crystal it records what the eye would say about the crystal itself -- and, separately,
whether the two SMILES-mapping guards let the SMILES-referenced detectors run at all:
  identity_mappable   the build-order identity map (smiles_geometry_check.py:62-69)
  fidelity_mappable   the >=0.90 bond-fidelity map (full_verdict._map_and_verify)
A crystal with n_hard > 0 under a detector that CAN run is the floor of that detector.
A detector that cannot run on crystals has no floor here, only a blind-spot count.

Usage:
  python3 -m delfin.weddell.tools.paired_floor --pool pool.txt --out paired_floor.jsonl
                                [--crystals DIR] [--workers 24] [--limit N]
"""
import os, sys, json, time, hashlib, argparse, subprocess
for _t in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_t] = "1"
import warnings
warnings.filterwarnings("ignore")
import numpy as np  # noqa: E402
from delfin.weddell import _config  # noqa: E402
_W = _config.package_dir()                                                # .../weddell
DETECTORS = os.environ.get("WEDDELL_DETECTORS") or os.path.join(_W, "detectors")
CCDC = os.environ.get("PAIRED_FLOOR_DIR") or _config.crystal_dir()        # <id>.xyz reference crystals
BATCH = _config.smiles_pool()                                             # <id>|<SMILES> pool file
HH_TYPES = ("intclash_pair", "core_hhclash", "xh_hh_clash")


def _read_frame0(path):
    L = open(path).read().splitlines()
    n = int(L[0].split()[0])
    s, P = [], []
    for ln in L[2:2 + n]:
        t = ln.split()
        if len(t) >= 4:
            s.append("H" if t[0] in ("D", "T") else t[0])
            P.append([float(x) for x in t[1:4]])
    return s, np.asarray(P, float)


def _code_sha():
    """Same file set as the loop's eye version since 17.09.: eye.py, manifold_gate.py and
    detectors/ -- NOT delfin/weddell/tools (a report tool is not the instrument)."""
    h = hashlib.sha256()
    for f in ("eye.py", "manifold_gate.py"):
        try:
            h.update(open(os.path.join(_W, f), "rb").read())
        except Exception:
            pass
    for root in (os.path.join(_W, "detectors"),):
        for dp, _dn, fn in sorted(os.walk(root)):
            for f in sorted(fn):
                if f.endswith(".py"):
                    try:
                        h.update(open(os.path.join(dp, f), "rb").read())
                    except Exception:
                        pass
    return h.hexdigest()[:16]


def _load_pool(path):
    smi = {}
    if BATCH and os.path.exists(BATCH):
        for l in open(BATCH):
            for sep in ("|", ";"):
                if sep in l:
                    r, s = l.rstrip("\n").split(sep, 1)
                    smi.setdefault(r.strip(), s.strip())
                    break
    out = []
    for l in open(path):
        l = l.strip()
        if not l or l.startswith("#"):
            continue
        if "|" in l:
            r, s = l.split("|", 1)
            out.append((r.strip(), s.strip() or smi.get(r.strip())))
        else:
            out.append((l.split()[0], smi.get(l.split()[0])))
    return out


_FV = _BH = _Chem = None


def _init():
    global _FV, _BH, _Chem
    from delfin.weddell.detectors import full_verdict as FV
    from delfin.weddell.detectors import find_bridging_hapticity as BH
    from rdkit import Chem
    _FV, _BH, _Chem = FV, BH, Chem


def _identity_mappable(syms, smi):
    if not smi:
        return None
    m = _Chem.MolFromSmiles(smi)
    if m is None:
        return None
    heavy = [i for i in range(len(syms)) if syms[i] != "H"]
    if m.GetNumAtoms() != len(heavy):
        return False
    return all(syms[heavy[a.GetIdx()]] == a.GetSymbol() for a in m.GetAtoms())


def _fidelity_mappable(syms, P, smi):
    if not smi:
        return None
    mol = _FV._mk_mol(smi)
    if mol is None:
        return None
    atoms = [(syms[i], float(P[i][0]), float(P[i][1]), float(P[i][2])) for i in range(len(syms))]
    hf = _BH._HAPTO_FACTOR
    heavy_idxs, adj = _BH.build_xyz_graph(atoms, factor_metal=hf, factor_org=hf)
    heavy_syms = [atoms[i][0] for i in heavy_idxs]
    return _FV._map_and_verify(mol, heavy_syms, adj) is not None


GRAPH_MAP = False      # --graph-map: re-order the crystal into SMILES (build) order by VF2
DUMP_DIR = None        # --dump DIR: every finding of every crystal with n_hard > 0, for forensics


def _pf_perceive(atoms):
    """(heavy indices, elements, edge set over heavy-local indices) of a crystal: covalent-radius
    bonds between non-metal heavy atoms + metal-donor bonds by find_isomer_coverage's own donor
    rule -- the same perception _graph_spec_from_smiles applies to built frames."""
    from delfin.weddell.detectors import find_isomer_coverage as IC
    heavy = [i for i, a in enumerate(atoms) if a[0] != "H"]
    pos = {i: k for k, i in enumerate(heavy)}
    edges = set()
    nm = [i for i in heavy if atoms[i][0] not in IC.METALS]
    for u in range(len(nm)):
        i = nm[u]
        for v in range(u + 1, len(nm)):
            j = nm[v]
            cut = IC._COV_R.get(atoms[i][0], 0.85) + IC._COV_R.get(atoms[j][0], 0.85) + IC._COV_BOND_TOL
            if IC._dist(atoms[i], atoms[j]) < cut:
                edges.add((pos[i], pos[j]))
    for mi in [i for i in heavy if atoms[i][0] in IC.METALS]:
        for d in IC._find_donors(atoms, mi, cn_cap=None):
            if d in pos:
                edges.add((pos[mi], pos[d]))
    return heavy, [atoms[i][0] for i in heavy], edges


def _graph_map_order(syms, P, smi):
    """Crystal atoms re-ordered into SMILES (build) order by element-labelled graph isomorphism
    (VF2 via networkx), so every SMILES-referenced detector runs on the crystal with a TRUE
    mapping.  17.09.2026: the element-sequence identity was never a mapping on
    crystals (0 of 4365 metal crystals, 40 coincidences among the organics) -> those detectors had
    NO floor here, only a blind-spot count; `smiles_hyb-angle`, the largest defect mass of the
    builds, had a crystal rate of 0.00 % by non-measurement.  Returns (order, how, reason)."""
    if not smi:
        return None, None, "no_smiles"
    mol = _Chem.MolFromSmiles(smi, sanitize=False)
    if mol is None:
        return None, None, "smiles_parse_failed"
    if any(a.GetAtomicNum() <= 1 for a in mol.GetAtoms()):
        return None, None, "explicit_h_in_smiles"
    n_smi = mol.GetNumAtoms()
    smi_sym = [a.GetSymbol() for a in mol.GetAtoms()]
    smi_edges = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()]
    atoms = [(syms[i], float(P[i][0]), float(P[i][1]), float(P[i][2])) for i in range(len(syms))]
    heavy, hsym, edges = _pf_perceive(atoms)
    hyd = [i for i in range(len(syms)) if syms[i] == "H"]
    if len(heavy) != n_smi:
        return None, None, f"heavy_count_smi{n_smi}_xyz{len(heavy)}"
    if sorted(hsym) != sorted(smi_sym):
        return None, None, "element_multiset"
    und = set(tuple(sorted(e)) for e in edges)
    if hsym == smi_sym and len(und) == len(smi_edges) and all(tuple(sorted(e)) in und for e in smi_edges):
        return heavy + hyd, "identity", None
    import networkx as nx
    from networkx.algorithms.isomorphism import GraphMatcher
    g_smi = nx.Graph()
    for s in range(n_smi):
        g_smi.add_node(s, e=smi_sym[s])
    g_smi.add_edges_from(smi_edges)
    g_xyz = nx.Graph()
    for k in range(n_smi):
        g_xyz.add_node(k, e=hsym[k])
    g_xyz.add_edges_from(edges)
    if g_smi.number_of_edges() != g_xyz.number_of_edges():
        return None, None, f"edges_smi{g_smi.number_of_edges()}_xyz{g_xyz.number_of_edges()}"
    gm = GraphMatcher(g_smi, g_xyz, node_match=lambda a, b: a["e"] == b["e"])
    if not gm.is_isomorphic():
        return None, None, "not_isomorphic"
    return [heavy[gm.mapping[s]] for s in range(n_smi)] + hyd, "isomorphism", None


def _work(item):
    rc, smi = item
    t0 = time.time()
    try:
        syms, P = _read_frame0(os.path.join(CCDC, rc + ".xyz"))
        gmap = greason = None
        if GRAPH_MAP:
            try:
                order, gmap, greason = _graph_map_order(syms, P, smi)
            except Exception as e:
                order, gmap, greason = None, None, f"exc_{type(e).__name__}"
            if order is not None:
                syms = [syms[i] for i in order]
                P = P[order]
        r = _FV.run_full(syms, P, smi)
        if DUMP_DIR and int(r.get("n_hard", 0)) > 0:
            with open(os.path.join(DUMP_DIR, rc + ".json"), "w") as fh:
                json.dump({"rc": rc, "graph_map": gmap, "n_hard": r.get("n_hard"),
                           "findings": r.get("findings", [])}, fh, indent=0, default=str)
        hard, soft, hh = {}, {}, []
        for x in r.get("findings", []):
            t = str(x.get("type", "?"))
            (hard if x.get("hard") else soft)[t] = (hard if x.get("hard") else soft).get(t, 0) + 1
            if t in HH_TYPES:
                hh.append({"type": t, "hard": bool(x.get("hard")), "where": x.get("where", ""),
                           "detail": x.get("detail", ""), "sev": x.get("severity", 0)})
        try:
            idm = _identity_mappable(syms, smi)
        except Exception:
            idm = None
        try:
            fdm = _fidelity_mappable(syms, P, smi)
        except Exception:
            fdm = None
        return {"rc": rc, "n_atoms": len(syms), "n_heavy": sum(1 for s in syms if s != "H"),
                "has_smiles": bool(smi), "identity_mappable": idm, "fidelity_mappable": fdm,
                "graph_map": gmap, "graph_map_reason": greason,
                "n_hard": int(r.get("n_hard", 0)), "n_findings": int(r.get("n_findings", 0)),
                "realism_score": r.get("realism_score"),
                "hard_types": hard, "soft_types": soft,
                "per_detector": {k: int(v) for k, v in (r.get("per_detector") or {}).items() if v},
                "hh": hh, "t": round(time.time() - t0, 2)}
    except Exception as e:
        return {"rc": rc, "error": f"{type(e).__name__}: {e}"[:200], "t": round(time.time() - t0, 2)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pool", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=24)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--graph-map", action="store_true",
                    help="re-order each crystal into SMILES order by VF2 so SMILES-referenced detectors run")
    ap.add_argument("--dump", default=None, help="directory: dump every finding of crystals with n_hard>0")
    ap.add_argument("--crystals", default=None,
                    help="folder of reference crystal <id>.xyz files (default: WEDDELL_CRYSTAL_DIR)")
    a = ap.parse_args()
    global GRAPH_MAP, DUMP_DIR, CCDC
    if a.crystals:
        CCDC = a.crystals
    if not CCDC or not os.path.isdir(CCDC):
        sys.exit("paired_floor: no reference crystal folder (pass --crystals DIR or set WEDDELL_CRYSTAL_DIR)")
    GRAPH_MAP = bool(a.graph_map)
    if a.dump:
        os.makedirs(a.dump, exist_ok=True)
        DUMP_DIR = a.dump
    items = [(rc, smi) for rc, smi in _load_pool(a.pool) if os.path.exists(os.path.join(CCDC, rc + ".xyz"))]
    n_pool = sum(1 for _ in _load_pool(a.pool))
    if a.limit:
        items = items[:a.limit]
    try:   # provenance: the commit of the repository that holds the weddell package
        head = subprocess.run(["git", "-C", _config.package_dir(), "rev-parse", "--short", "HEAD"],
                              capture_output=True, text=True, timeout=20).stdout.strip() or "?"
    except Exception:
        head = "?"
    meta = {"started": time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime()), "pool": a.pool,
            "n_pool": n_pool, "n_with_crystal": len(items), "workers": a.workers,
            "eye_code_sha16": _code_sha(), "repo_head": head,
            "graph_map": GRAPH_MAP, "crystal_dir": CCDC,
            "eye_env": {k: os.environ.get(k) for k in os.environ if k.startswith("DELFIN_EYE_") or k.startswith("EYE_")}}
    print(f"[paired_floor] {len(items)} of {n_pool} pool systems have a reference crystal; "
          f"eye code {meta['eye_code_sha16']}; workers {a.workers}", flush=True)
    import multiprocessing as mp
    t0 = time.time()
    n = n_err = n_hard = 0
    with open(a.out, "w") as fh, mp.get_context("fork").Pool(a.workers, initializer=_init) as pool:
        for rec in pool.imap_unordered(_work, items, chunksize=2):
            fh.write(json.dumps(rec, separators=(",", ":")) + "\n")
            n += 1
            if "error" in rec:
                n_err += 1
            elif rec["n_hard"] > 0:
                n_hard += 1
            if n % 200 == 0 or n == len(items):
                fh.flush()
                print(f"[paired_floor] {n}/{len(items)}  n_hard>0: {n_hard}  errors: {n_err}  "
                      f"{time.time() - t0:.0f} s", flush=True)
    meta.update({"finished": time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime()),
                 "n_done": n, "n_errors": n_err, "n_hard_gt0": n_hard,
                 "elapsed_s": round(time.time() - t0, 1)})
    with open(a.out.rsplit(".", 1)[0] + ".meta.json", "w") as fh:
        json.dump(meta, fh, indent=1)
    print(f"[paired_floor] done: {n} crystals, n_hard>0 on {n_hard}, errors {n_err}, "
          f"{time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
