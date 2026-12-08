#!/usr/bin/env python3
"""union_delta_je_armtyp.py -- der Groessengradient GETRENNT nach Chelat- und Monoarm.

Die zwei eingereihten Kappenzeilen heben VERSCHIEDENE Kappen:
    chelbb6k   CHELATE_HEAVY_CAP  8 -> 12   (nur denticity>=2)
    monocap19  MONO_HEAVY_CAP    12 -> 19   (nur denticity==1)
Ein gemeinsames "max nheavy/denticity"-Band mischt beide und kann deshalb kein
Verdikt je Zeile tragen.  Hier wird je System bestimmt, WELCHER Armtyp die
groesste Anforderung stellt, und der Gradient getrennt gefahren.

Datenlage wie in `union_delta_wer_baut_besser.py`: OFF-Arm = FF-frei allein,
ON minus OFF = die Legacy-Frames am SELBEN System.

NUR LESEN.

    /opt/delfin311/bin/python harness/union_delta_je_armtyp.py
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
    zon, zoff = _zeilen("unioniso10k_on"), _zeilen("unioniso10k_off")
    bon = _bauer("unioniso10k_on")
    d = json.load(open(os.path.join(_R, "kappe_reichweite_roh_n6000.json")))
    bedarf = {}
    for rc, v in d["offen"].items():
        if v.get("klasse") == "ok":
            rm, rch, rh = _kappenbedarf(v["arme"], v["pfad"])
            bedarf[rc] = (rm, rch, rh)

    gem = [rc for rc, v in bon.items() if 0 < v["ff_lab"] < v["n"]
           and rc in zon and rc in zoff and rc in bedarf]
    print(f"Nenner: {len(gem)} Systeme mit Frames beider Bauer, Augen-Zeile in beiden "
          f"Armen UND Kappenbedarf (also aus pool_6000)")

    def _bandzeile(name, menge):
        f_ff = sum(zoff[rc].get("n_frames") or 0 for rc in menge)
        f_lg = sum(zon[rc].get("n_frames") or 0 for rc in menge) - f_ff
        if f_ff <= 0 or f_lg <= 0:
            print(f"    {name:<22} n={len(menge):<5}  (kein auswertbarer Anteil)")
            return
        teile = [f"    {name:<22} n={len(menge):<5}"]
        for k in ("n_broken_frames", "n_hard_frames"):
            a = sum(zoff[rc].get(k) or 0 for rc in menge)
            b = sum(zon[rc].get(k) or 0 for rc in menge) - a
            teile.append(f"{k.split('_')[1]:>6} FF {100.0*a/f_ff:5.2f} %"
                         f" ({a}/{f_ff})  LG {100.0*b/f_lg:5.2f} % ({b}/{f_lg})")
        bb_n = bb_a = bb_b = 0
        for rc in menge:
            x = zoff[rc].get("ccdc_backbone_realized")
            y = zon[rc].get("ccdc_backbone_realized")
            if x is None or y is None:
                continue
            bb_n += 1
            bb_a += bool(x)
            bb_b += bool(y)
        bb = f"  backbone {bb_a}/{bb_n} -> {bb_b}/{bb_n}" if bb_n else ""
        print("  ".join(teile) + bb)

    for typ, idx, baender in (("CHELAT", 1, [(0, 3), (3, 4), (4, 5), (5, 6),
                                             (6, 7), (7, 8)]),
                              ("MONODENTAT", 0, [(0, 3), (3, 5), (5, 7), (7, 9),
                                                 (9, 12)])):
        menge = [rc for rc in gem
                 if bedarf[rc][idx] == max(bedarf[rc]) and bedarf[rc][idx] > 0]
        print(f"\n=== {typ}-gebunden: der groesste Arm ist ein {typ}-Arm "
              f"({len(menge)} Systeme) ===")
        for lo, hi in baender:
            m = [rc for rc in menge if lo < bedarf[rc][idx] <= hi]
            if len(m) >= 20:
                _bandzeile(f"Bedarf ({lo}, {hi}]", m)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
