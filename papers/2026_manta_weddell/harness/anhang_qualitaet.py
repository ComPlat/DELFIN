"""IST DAS ANGEHAENGTE SCHROTT?  Die Trennfrage zwischen zwei Deutungen.

Aus dem Teilmengentest steht fest: bei 4 der 6 mirrleg6k-Sperrsysteme ist
base ⊆ cand -- es ging nichts verloren.  Das allein entlastet den Lauf NICHT:
`bbre6k` war auch streng additiv und hat trotzdem KAPUTTE Frames angehaengt
(broken_frac 0,000 -> 0,167).  "Nichts verloren" und "nichts verschlechtert"
sind zwei verschiedene Aussagen.

    broken_frac steigt   -> der Anhang ist Schrott, der Sperrterm hat RECHT
    broken_frac gleich   -> der Anhang ist sauber, der Term bestraft blosses
                            Hinzufuegen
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
import sys

R = _paper_path("MANTA2/results", workspace=True)
LABEL = sys.argv[1]
RCS = sys.argv[2:]

B = {r["refcode"]: r for r in json.load(open("%s/rows_%s_off.json" % (R, LABEL)))
     if r.get("refcode")}
C = {r["refcode"]: r for r in json.load(open("%s/rows_%s_on.json" % (R, LABEL)))
     if r.get("refcode")}

FELDER = ["n_frames", "broken_frac", "n_hard_frames", "best_valid_rmsd",
          "manifold_gate", "n_isomers_theory", "n_isomers_missing"]
print("%-8s %-20s %12s %12s" % ("rc", "Feld", "off", "on"))
for rc in RCS:
    b, c = B.get(rc), C.get(rc)
    if not b or not c:
        print("%-8s FEHLT in einem Arm (off=%s on=%s)" % (rc, bool(b), bool(c)))
        continue
    for f in FELDER:
        vb, vc = b.get(f), c.get(f)
        if vb is None and vc is None:
            continue
        marke = ""
        if isinstance(vb, (int, float)) and isinstance(vc, (int, float)):
            if f in ("broken_frac", "n_hard_frames") and vc > vb:
                marke = "   <- SCHLECHTER"
            elif f in ("broken_frac", "n_hard_frames") and vc < vb:
                marke = "   <- besser"
        print("%-8s %-20s %12s %12s%s" % (rc, f, vb, vc, marke))
    print()
