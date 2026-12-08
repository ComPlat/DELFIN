#!/usr/bin/env python
"""MESSUNG 1: trifft in Gruppe B ueberhaupt EIN Frame das Metall-CN des Kristalls?

WOZU (23.08.2026).  Von 36 330 Systemen sind 8958 kaputt (`topo_correct_frame == false`).
Sie zerfallen in zwei Gruppen:
    A = 6177  jedes Frame kaputt                     -> Qualitaetsproblem (h_realism x2,53)
    B = 2781  sauberes Frame da, trifft trotzdem nicht -> Koordinationsproblem
In B ist `decoord_frac` 22,6 % gegen 7,8 % bei den gesunden.  Und `decoord_frac` ist
NICHT kristallverankert (`eye.py:174`): es zaehlt Frames, deren Metall-CN unter dem
modalen CN des EIGENEN Manifolds liegt.

DIE KETTE, DIE HIER GEPRUEFT WIRD:
  schwankendes Metall-CN im Manifold -> die Frames mit dem richtigen CN sind die kaputten,
  die sauberen tragen das falsche -> kein Frame besteht Realismus UND CN-Tor gleichzeitig
  -> best_valid = None, obwohl saubere Frames dastehen.

WARUM DAS OHNE REALISMUS GEHT -- und damit ohne Bau und ohne teure Detektoren:
`_cns_ok` ist seit der Verschaerfung EXAKT (die alte |dCN| <= 1 Toleranz war genau die
Breite des Defekts, den das Tor fangen soll -- ein dekoordiniertes Frame).  Trifft KEIN
Frame das Kristall-CN exakt, kann das System das Tor niemals bestehen, ganz gleich wie
sauber seine Frames sind.  Das ist die staerkere und billigere Frage.

WIDERLEGUNG: treffen die meisten B-Systeme das Kristall-CN sehr wohl, ist die Kette falsch
und die Ursache liegt woanders (Graphschluessel oder der MolBar-Deckel von 12 Aufrufen).
Das wird hier ausdruecklich mitgezaehlt, damit die Messung nicht nur bestaetigen kann.

    python cn_treffer_gruppe_b.py <rows.json> <archiv-verzeichnis> [--max N]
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
from collections import Counter

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_M2 = os.path.dirname(_HERE)
sys.path.insert(0, os.path.join(_M2, "weddell", "detectors"))
sys.path.insert(0, os.path.join(_M2, "weddell"))

import atropisomer_sign as _FR                                  # noqa: E402  (Frameleser)
import eye as EYE                                               # noqa: E402

CCDC = _paper_path("quality_framework/CCDC_all/clean_v2", workspace=True)


def _cns(syms, P):
    """Das CN-Multiset des Auges -- DIESELBE Funktion, die das Tor benutzt."""
    try:
        return EYE._metal_cns(list(syms), np.asarray(P, float))
    except Exception:
        return None


def main() -> int:
    args = sys.argv[1:]
    if len(args) < 2:
        print(__doc__)
        return 1
    rows_path, arch = args[0], args[1]
    nmax = 100000
    if "--max" in args:
        nmax = int(args[args.index("--max") + 1])

    raw = json.load(open(rows_path))
    rows = raw if isinstance(raw, list) else raw.get("rows", [])
    # Gruppe B: kein topologiegleiches Frame, ABER mindestens ein nicht-kaputtes
    B = [r for r in rows
         if r.get("topo_correct_frame") is False
         and isinstance(r.get("n_frames"), int) and r["n_frames"] > 0
         and isinstance(r.get("n_broken_frames"), int)
         and r["n_broken_frames"] < r["n_frames"]]
    OK = [r for r in rows if r.get("topo_correct_frame") is True]
    print(f"{rows_path}: {len(rows)} Zeilen | Gruppe B {len(B)} | gesund {len(OK)}")

    c = Counter()
    beispiele = []
    for k, r in enumerate(B[:nmax]):
        rc = r.get("refcode")
        cp = os.path.join(CCDC, f"{rc}.xyz")
        ap = os.path.join(arch, f"{rc}.xyz")
        if not os.path.exists(cp) or not os.path.exists(ap):
            c["ohne_kristall_oder_archiv"] += 1
            continue
        try:
            cf = _FR._read_frames(cp)
            af = _FR._read_frames(ap)
        except Exception:
            c["nicht_lesbar"] += 1
            continue
        if not cf or not af:
            c["leer"] += 1
            continue
        ccn = _cns(cf[0][0], cf[0][1])
        if ccn is None:
            c["kristall_cn_unbestimmt"] += 1
            continue
        if not ccn:
            c["kein_metall"] += 1
            continue
        fcns = []
        for s, P in af:
            v = _cns(s, P)
            if v is not None:
                fcns.append(v)
        if not fcns:
            c["frame_cn_unbestimmt"] += 1
            continue
        c["geprueft"] += 1
        if ccn in fcns:
            c["KRISTALL_CN_GETROFFEN"] += 1
        else:
            c["KRISTALL_CN_NIE_GETROFFEN"] += 1
            if len(beispiele) < 8:
                beispiele.append((rc, ccn, Counter(fcns).most_common(3)))
        # Streut das CN INNERHALB des Manifolds?
        if len(set(fcns)) > 1:
            c["cn_schwankt_im_manifold"] += 1
        else:
            c["cn_konstant_im_manifold"] += 1
        # ===== IST ES DEKOORDINATION ODER ETWAS ANDERES? ==============================
        # Systematisch NIEDRIGER heisst: dem Bau fehlen Donoren (Dekoordination).
        # Systematisch HOEHER heisst das Gegenteil -- dann zaehlt das Donormodell im Bau
        # etwas mit, was im Kristall nicht zaehlt, und die Ursache liegt im INSTRUMENT.
        # Gemischt heisst: keine einzelne Erklaerung, und das muss man sehen duerfen.
        try:
            haeufigst = Counter(fcns).most_common(1)[0][0]
            d = sum(haeufigst) - sum(ccn)
            c["summe_delta_" + ("negativ" if d < 0 else "positiv" if d > 0 else "null")] += 1
            c["delta_%+d" % max(-9, min(9, d))] += 1
            if len(haeufigst) != len(ccn):
                c["andere_ANZAHL_metalle"] += 1
            if sum(haeufigst) == 0:
                c["bau_metall_voellig_unkoordiniert"] += 1
        except Exception:
            pass

    print("\n=== ERGEBNIS ===")
    for key in ("geprueft", "KRISTALL_CN_GETROFFEN", "KRISTALL_CN_NIE_GETROFFEN",
                "cn_schwankt_im_manifold", "cn_konstant_im_manifold",
                "ohne_kristall_oder_archiv", "nicht_lesbar", "leer",
                "kristall_cn_unbestimmt", "kein_metall", "frame_cn_unbestimmt",
                "summe_delta_negativ", "summe_delta_null", "summe_delta_positiv",
                "andere_ANZAHL_metalle", "bau_metall_voellig_unkoordiniert"):
        if key in c:
            print(f"  {key:<34} {c[key]}")
    print("  --- Verteilung (Summe Bau-CN minus Summe Kristall-CN) ---")
    for key in sorted((k for k in c if k.startswith("delta_")),
                      key=lambda k: int(k.split("_")[1])):
        print(f"  {key:<34} {c[key]}")
    if c.get("geprueft"):
        q = c.get("KRISTALL_CN_NIE_GETROFFEN", 0) / c["geprueft"] * 100.0
        print(f"\n  ANTEIL OHNE JEDEN CN-TREFFER: {q:.1f} %")
        print("  -> hoch  = die Kette traegt: der Bau baut das Kristall-CN NIE")
        print("  -> tief  = die Kette ist falsch, die Ursache liegt im Graphschluessel")
    print()
    for rc, ccn, top in beispiele:
        print(f"  {rc:<10} Kristall {ccn}   haeufigste Bau-CN {top}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
