"""WAREN TMC000003 UND TMC226271 IM BASISARM UEBERHAUPT PERFEKT?

Die Nutzerdoktrin: "never worse" heisst "nie ZERSTOERT" -- was perfekt ist, darf
nicht kaputtgehen.  Ein Lauf, der einen ohnehin kaputten Haufen um ein Frame
vergroessert, zerstoert nichts Perfektes.

Diese Datei fragt deshalb NICHT "ist etwas schlechter geworden" (das steht fest),
sondern:  war im BASISARM ueberhaupt etwas Heiles da, das verloren gehen konnte?

Entscheidend sind drei Zahlen je Arm:
    n_frames · n_broken_frames · n_hard_frames
Ein System mit broken_frac 0,85 hat 85 Prozent kaputte Frames -- es ist kein
perfektes System, es ist ein fast ganz kaputtes.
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

import json

R = _paper_path("MANTA2/results", workspace=True)
B = {r["refcode"]: r for r in json.load(open(R + "/rows_mirrleg6k_off.json"))
     if r.get("refcode")}
C = {r["refcode"]: r for r in json.load(open(R + "/rows_mirrleg6k_on.json"))
     if r.get("refcode")}

FELDER = ["n_frames", "n_broken_frames", "broken_frac", "n_hard_frames",
          "topo_correct_frame", "best_valid_rmsd", "manifold_gate",
          "ccdc_isomer_realized", "ccdc_pucker_realized", "n_isomers_theory",
          "n_isomers_missing"]

for rc in ("TMC000003", "TMC226271"):
    b, c = B.get(rc), C.get(rc)
    print("=" * 70)
    print(rc)
    print("=" * 70)
    if not b or not c:
        print("  fehlt in einem Arm")
        continue
    for f in FELDER:
        vb, vc = b.get(f), c.get(f)
        if vb is None and vc is None:
            continue
        print("  %-22s %14s -> %-14s" % (f, vb, vc))
    nb, nc = b.get("n_broken_frames"), c.get("n_broken_frames")
    fb, fc = b.get("n_frames"), c.get("n_frames")
    hb, hc = b.get("n_hard_frames"), c.get("n_hard_frames")
    if None not in (nb, nc, fb, fc):
        print("\n  HEILE Frames (n_frames - n_broken):  %d -> %d   (%+d)"
              % (fb - nb, fc - nc, (fc - nc) - (fb - nb)))
    if None not in (hb, hc, fb, fc):
        print("  NICHT-HARTE Frames:                  %d -> %d   (%+d)"
              % (fb - hb, fc - hc, (fc - hc) - (fb - hb)))
    print()
