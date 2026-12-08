#!/usr/bin/env python
"""FALSIFIKATOR fuer die Topologiewache der H-Platzierung (06.09.2026, Register #357/#358).

Nimmt die OFF-Frames (Eingaben der Reparatur) eines Archivs, laesst `repair_xyz` mit
Statistik darueber laufen und zaehlt je System: bewegt / abgebrochen (Schweratom, Stereo,
TOPOLOGIE).  Erwartung auf den fuenf hplace6k-Verlierern: aborted_topology > 0 -- die Wache
faengt genau die Frames, die vorher `topo_correct_frame` gekippt haben.  Kontrolle: auf
Systemen ohne Verlust soll sie selten feuern.

Gebrauch:  DELFIN_SRC=<baum mit der Wache> python harness/hplace_topowache_probe.py <archiv> RC [RC ...]
"""

# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)

import os, sys
from pathlib import Path
sys.path.insert(0, os.environ.get("DELFIN_SRC", _paper_path("DELFIN_slowfix")))
os.environ["DELFIN_FFFREE_H_PLACEMENT"] = "1"
from delfin.manta._h_placement import repair_xyz  # noqa: E402

RES = Path(__file__).resolve().parent.parent / "results"


def frames(path: Path):
    lines = path.read_text().splitlines()
    i = 0
    while i < len(lines):
        try:
            n = int(lines[i].strip())
        except ValueError:
            i += 1; continue
        yield "\n".join(lines[i:i + n + 2]) + "\n"
        i += n + 2


def main():
    arch, rcs = sys.argv[1], sys.argv[2:]
    print(f"{'rc':8s} {'frames':>6s} {'moved':>6s} {'ab_topo':>8s} {'ab_stereo':>9s} {'ab_heavy':>8s}")
    for rc in rcs:
        p = RES / f"archive_{arch}" / f"{rc}.xyz"
        if not p.exists():
            print(f"{rc:8s} fehlt"); continue
        tot = dict(n=0, moved=0, topo=0, stereo=0, heavy=0)
        for fr in frames(p):
            st = {}
            out = repair_xyz(fr, stats=st)
            tot["n"] += 1
            tot["moved"] += 1 if st.get("moved", 0) > 0 and out != fr else 0
            tot["topo"] += st.get("aborted_topology", 0)
            tot["stereo"] += st.get("aborted_stereo", 0)
            tot["heavy"] += st.get("aborted_heavy_moved", 0)
        print(f"{rc:8s} {tot['n']:6d} {tot['moved']:6d} {tot['topo']:8d} {tot['stereo']:9d} {tot['heavy']:8d}")


if __name__ == "__main__":
    main()


def lp_census(arch, rcs):
    """Wie viele H sitzen VOR und NACH der Reparatur in einem freien Lone-Pair-Kegel (Augenregel)?"""
    from delfin.manta._h_placement import _hp_read, _hp_free_lone_pairs, _hp_in_lone_pair_cone, _hp_hydrogens
    print(f"\n{'rc':8s} {'frames':>6s} {'lp_vorher':>9s} {'lp_nachher':>10s}")
    for rc in rcs:
        p = RES / f"archive_{arch}" / f"{rc}.xyz"
        if not p.exists():
            continue
        n = b = a = 0
        for fr in frames(p):
            n += 1
            out = repair_xyz(fr)
            for txt, acc in ((fr, "b"), (out, "a")):
                syms, P, _ = _hp_read(txt)
                lps = _hp_free_lone_pairs(syms, P)
                k = sum(1 for h in _hp_hydrogens(syms) if _hp_in_lone_pair_cone(P, h, lps))
                if acc == "b": b += k
                else: a += k
        print(f"{rc:8s} {n:6d} {b:9d} {a:10d}")


if __name__ == "__main__" and len(sys.argv) > 2:
    lp_census(sys.argv[1], sys.argv[2:])
