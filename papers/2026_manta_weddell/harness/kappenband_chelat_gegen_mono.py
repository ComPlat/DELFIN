#!/usr/bin/env python3
"""kappenband_chelat_gegen_mono.py -- die 02.08.-Kappenlaeufe, getrennt nach Armtyp.

`seatingAB_on` hebt ALLE Kappen auf 24 und uebernimmt deshalb sowohl die
Chelat-Klasse (chel>8, das Band von chelbb6k) als auch die Monodentat-Klasse
(mono>12, das Band von monocap19).  Ein gemeinsames Verdikt ueber beide waere
wieder eine Aggregatzahl.  Hier werden sie getrennt.

NUR LESEN.

    /opt/delfin311/bin/python harness/kappenband_chelat_gegen_mono.py A_LABEL B_LABEL
"""
from __future__ import annotations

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
import os
import sys

_HIER = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HIER)
_R = _paper_path("MANTA2/results", workspace=True)

from bauervergleich_paarweise import _bauer, _zeilen                # noqa: E402
from kappe_reichweite_je_schalter import _kappenbedarf              # noqa: E402


def main() -> int:
    A, B = sys.argv[1], sys.argv[2]
    za, zb = _zeilen(A), _zeilen(B)
    ba, bb = _bauer(A), _bauer(B)
    d = json.load(open(os.path.join(_R, "kappe_reichweite_roh_n6000.json")))
    bedarf = {}
    for rc, v in d["offen"].items():
        if v.get("klasse") == "ok":
            bedarf[rc] = _kappenbedarf(v["arme"], v["pfad"])

    wech = [rc for rc in ba
            if ba[rc]["ff_lab"] == 0 and bb.get(rc, {}).get("ff_lab", 0) > 0
            and rc in za and rc in zb]
    print(f"A = {A} (Legacy) -> B = {B} (FF-frei uebernimmt)")
    print(f"Wechsler mit Augen-Zeile in beiden Armen: {len(wech)}   "
          f"davon mit Kappenbedarf bekannt: {sum(1 for r in wech if r in bedarf)}")

    klassen = {
        "CHELAT-Klasse (chel > 8)  <- chelbb6k":
            [r for r in wech if r in bedarf and bedarf[r][1] > 8],
        "MONO-Klasse (mono > 12)   <- monocap19":
            [r for r in wech if r in bedarf and bedarf[r][1] <= 8 and bedarf[r][0] > 12],
        "unter beiden Kappen / hapto":
            [r for r in wech if r in bedarf and bedarf[r][1] <= 8 and bedarf[r][0] <= 12],
        "ohne Kappenbedarf (nicht in pool_6000)":
            [r for r in wech if r not in bedarf],
    }
    for name, menge in klassen.items():
        if len(menge) < 5:
            print(f"\n  {name}: n={len(menge)}  (zu klein)")
            continue
        fa = sum(za[r].get("n_frames") or 0 for r in menge)
        fb = sum(zb[r].get("n_frames") or 0 for r in menge)
        print(f"\n  {name}:  n={len(menge)} Systeme")
        print(f"    Frames        Legacy {fa:>7}   FF-frei {fb:>7}"
              f"   ({fa/len(menge):.1f} vs {fb/len(menge):.1f} je System)")
        for k in ("n_broken_frames", "n_hard_frames"):
            va = sum(za[r].get(k) or 0 for r in menge)
            vb = sum(zb[r].get(k) or 0 for r in menge)
            print(f"    {k:<20} Legacy {va:>6}/{fa:<6} = {100.0*va/max(1,fa):6.2f} %"
                  f"   FF-frei {vb:>6}/{fb:<6} = {100.0*vb/max(1,fb):6.2f} %")
        for k in ("topo_correct_frame", "ccdc_backbone_realized",
                  "ccdc_isomer_realized", "arrangement_complete"):
            n = sum(1 for r in menge
                    if za[r].get(k) is not None and zb[r].get(k) is not None)
            if not n:
                continue
            va = sum(1 for r in menge if za[r].get(k) and zb[r].get(k) is not None)
            vb = sum(1 for r in menge if zb[r].get(k) and za[r].get(k) is not None)
            print(f"    {k:<20} Legacy {va:>4}/{n:<4}   FF-frei {vb:>4}/{n:<4}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
