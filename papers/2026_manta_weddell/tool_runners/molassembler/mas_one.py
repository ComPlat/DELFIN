"""mas_one.py RID SMILES OUT_XYZ -- one system through Molassembler 3.0.1 as documented: parse the SMILES
(io.experimental.from_smiles_multiple, the component with a metal / the largest), enumerate every stereoisomer by
assigning each unassigned atom and bond stereopermutator in turn (Molecule.assign_stereopermutator; the molecule
is re-read after each assignment because ranking can change), cap 1000 isomers (rxembed's limit), and embed
N_PER_ISOMER conformers of each with dg.generate_ensemble (seed 42 + isomer index).  Coordinates are Bohr -> Angstrom.
Writes all frames to one multi-frame XYZ ("RID frameK isoI-confJ tool=molassembler"); prints one JSON status line."""
import copy
import json
import os
import sys
import time

import scine_molassembler as masm

sys.setrecursionlimit(20000)  # 11.11.: the enumeration recurses once per stereopermutator; 34 stage1 systems hit 1000

N_PER_ISOMER = 10
MAX_ISOMERS = 1000
BOHR = 0.529177210903
METALS = {"Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd",
          "Ag", "Cd", "La", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg"}


def el(m, i):
    return str(m.graph.element_type(i)).split(".")[-1]


def unassigned(m):
    """First unassigned stereopermutator with more than one assignment: ('atom'|'bond', key, n) or None."""
    for p in m.stereopermutators.atom_stereopermutators():
        if p.assigned is None and p.num_assignments > 1:
            return ("atom", p.placement, p.num_assignments)
    for p in m.stereopermutators.bond_stereopermutators():
        if p.assigned is None and p.num_assignments > 1:
            return ("bond", p.placement, p.num_assignments)
    return None


MAX_LEAVES = 50000  # raw assignment leaves visited before giving up (duplicates included)


def enumerate_isomers(m, out, cap, seen=None, leaves=None):
    """Every distinct stereoisomer, depth-first.  12.11.2026: assigning stereopermutators one after another reaches
    the same isomer more than once (meso cases: FC(Cl)C(F)Cl gave 4 instead of 3), so each leaf is canonicalised on a
    copy and kept only if no earlier isomer compares equal; the cap counts distinct isomers."""
    if seen is None:
        seen, leaves = [], [0]
    if len(out) >= cap:
        return
    u = unassigned(m)
    if u is None:
        leaves[0] += 1
        if leaves[0] > MAX_LEAVES:
            raise RuntimeError(f"more than {MAX_LEAVES} assignment leaves")
        key = copy.copy(m)
        key.canonicalize()
        if not any(key == s for s in seen):
            seen.append(key)
            out.append(m)
        return
    for k in range(u[2]):
        c = copy.copy(m)
        c.assign_stereopermutator(u[1], k)
        enumerate_isomers(c, out, cap, seen, leaves)
        if len(out) >= cap:
            return


def main():
    rid, smi, out = sys.argv[1], sys.argv[2], sys.argv[3]
    t0 = time.time()
    rec = {"rid": rid, "status": "fail"}
    try:
        mols = masm.io.experimental.from_smiles_multiple(smi)
        withm = [m for m in mols if any(el(m, i) in METALS for i in range(m.graph.V))]
        m = max(withm or mols, key=lambda x: x.graph.V)
        isomers = []
        enumerate_isomers(m, isomers, MAX_ISOMERS + 1)
        if len(isomers) > MAX_ISOMERS:
            raise RuntimeError(f"more than {MAX_ISOMERS} stereoisomers")

        frames, n_err = [], 0
        cfg = masm.dg.Configuration()
        for i, iso in enumerate(isomers):
            els = [el(iso, a) for a in range(iso.graph.V)]
            for j, pos in enumerate(masm.dg.generate_ensemble(iso, N_PER_ISOMER, 42 + i, cfg)):
                if isinstance(pos, masm.dg.Error):
                    n_err += 1
                    continue
                frames.append((f"iso{i}-conf{j}", [f"{e} {x*BOHR:.6f} {y*BOHR:.6f} {z*BOHR:.6f}"
                                                   for e, (x, y, z) in zip(els, pos)]))
        if frames:
            with open(out + ".part", "w") as fh:
                for k, (label, atoms) in enumerate(frames):
                    fh.write(f"{len(atoms)}\n{rid} frame{k} {label} tool=molassembler\n" + "\n".join(atoms) + "\n")
            os.replace(out + ".part", out)
            rec.update(status="ok", n_frames=len(frames), n_isomers=len(isomers), n_dg_errors=n_err)
        else:
            rec.update(status="empty", n_isomers=len(isomers), n_dg_errors=n_err)
    except Exception as e:  # noqa: BLE001
        rec.update(status="fail", error=f"{type(e).__name__}: {str(e)[:300]}")
    rec["time_s"] = round(time.time() - t0, 2)
    print(json.dumps(rec), flush=True)


if __name__ == "__main__":
    main()
