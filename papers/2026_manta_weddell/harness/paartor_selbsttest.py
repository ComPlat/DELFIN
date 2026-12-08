#!/usr/bin/env python
"""SELBSTTEST fuer das paarweise Nie-Schlechter-Tor der ANGEHAENGTEN Frames.

ANLASS (01.09.2026).  `bbre6k` (BACKBONE_REEMBED) ist streng additiv -- kein Frame
verschwindet -- und erhoeht `broken_frac` trotzdem auf 295 von 1220 messbaren
Systemen (24,2 %).  Der Kaputtanteil im ZUWACHS ist 37,7 % gegen 17,3 % im
Bestand.  Dominanter Befund: `intclash_pair` auf 186 Systemen.

Das bestehende Tor `_interlig_clash_ok` war dabei AN.  Es vergleicht ein GLOBALES
MINIMUM gegen `max(2,0 ; base_min·0,95)`; der Schiedsrichter prueft JE PAAR gegen
`0,65·(vdW_i + vdW_j)`.  Fuer C-C sind das 2,21 A -- ein Kontakt bei 2,10 A
besteht hier und faellt dort.  Ein SKALARER Test auf einen PAARWEISEN Defekt.

WAS DIESER TEST SICHERSTELLT, und Probe 2 ist die wichtigste:

    1. NEUES zu enges Paar          -> verworfen        (das Tor greift)
    2. VORBESTEHEND enges Paar      -> DURCHGELASSEN    (nie-schlechter, kein Filter)
    3. alles ueber der Schranke     -> durchgelassen    (kein Fehlalarm)
    4. gebundenes Paar, kurz        -> durchgelassen    (Bindung ist kein Kontakt)
    5. Formen ungleich              -> durchgelassen    (kein Urteil ohne Vergleich)

⚠️ Probe 2 trennt "nie schlechter" von "keine engen Kontakte".  Ohne sie waere das
   Tor ein pauschaler Filter, der auch Frames verwirft, deren Enge schon im
   Basis-Frame steht -- Schaden, den diese Achse nicht zu verantworten hat.
⚠️ Probe 5 haelt die Regel "eine Null aus einem unmoeglichen Vergleich ist keine
   Messung" -- lieber ein Frame zu viel als ein stilles Verwerfen.

Gebrauch:  python harness/paartor_selbsttest.py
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

import os
import sys

sys.path.insert(0, _paper_path("DELFIN_dev"))

import numpy as np                                          # noqa: E402
from delfin.manta.converter_backend import (                # noqa: E402
    _neues_paar_zu_eng, _pairwise_gate_enabled,
    _IL_CLASH_FACTOR, _il_vdw,
)

# C-C: 0,65 * (1,70 + 1,70) = 2,21 A
SCHRANKE_CC = _IL_CLASH_FACTOR * (_il_vdw("C") + _il_vdw("C"))


def _rahmen(d_neu, d_basis):
    """Zwei C-Atome im Abstand d, weit genug auseinander um NICHT gebunden zu sein
    waere < 1,30*ideal_bond -- deshalb pruefen wir mit einem DRITTEN Atom, das die
    Bindung traegt, und lassen das Paar 0-2 ungebunden."""
    syms = ["C", "C", "C"]
    P = np.array([[0.0, 0.0, 0.0], [1.54, 0.0, 0.0], [d_neu, 0.0, 0.0]])
    B = np.array([[0.0, 0.0, 0.0], [1.54, 0.0, 0.0], [d_basis, 0.0, 0.0]])
    return syms, P, B


def main() -> int:
    proben = []

    # 1. NEU zu eng (2,10 < 2,21), Basis darueber (3,00) -> verwerfen
    s, P, B = _rahmen(2.10, 3.00)
    proben.append(("neues zu enges Paar wird verworfen",
                   _neues_paar_zu_eng(s, P, B) is True))

    # 2. GEGENPROBE: beide zu eng -> NICHT verwerfen (Enge war schon da)
    s, P, B = _rahmen(2.10, 2.05)
    proben.append(("vorbestehende Enge wird DURCHGELASSEN (nie-schlechter)",
                   _neues_paar_zu_eng(s, P, B) is False))

    # 3. beide weit -> nichts zu tun
    s, P, B = _rahmen(3.00, 3.10)
    proben.append(("weite Kontakte loesen keinen Fehlalarm aus",
                   _neues_paar_zu_eng(s, P, B) is False))

    # 4. GEBUNDENES Paar (1,54 A C-C) darf nie als Kontakt zaehlen
    syms = ["C", "C"]
    P = np.array([[0.0, 0.0, 0.0], [1.54, 0.0, 0.0]])
    B = np.array([[0.0, 0.0, 0.0], [3.00, 0.0, 0.0]])
    proben.append(("eine BINDUNG ist kein Kontakt",
                   _neues_paar_zu_eng(syms, P, B) is False))

    # 5. Formen ungleich -> KEIN Urteil
    syms = ["C", "C", "C"]
    P = np.array([[0.0, 0.0, 0.0], [1.54, 0.0, 0.0], [2.10, 0.0, 0.0]])
    B = np.array([[0.0, 0.0, 0.0], [1.54, 0.0, 0.0]])
    proben.append(("ungleiche Formen -> kein Urteil, durchlassen",
                   _neues_paar_zu_eng(syms, P, B) is False))

    # 6. Der Schalter ist AUS, solange niemand ihn setzt
    os.environ.pop("DELFIN_FFFREE_INTERLIG_PAIR_GATE", None)
    proben.append(("Vorgabe AUS -> byte-identisch",
                   _pairwise_gate_enabled() is False))
    os.environ["DELFIN_FFFREE_INTERLIG_PAIR_GATE"] = "1"
    proben.append(("Schalter AN wird gelesen",
                   _pairwise_gate_enabled() is True))
    os.environ.pop("DELFIN_FFFREE_INTERLIG_PAIR_GATE", None)

    print("=" * 78)
    print("PAARWEISES NIE-SCHLECHTER-TOR -- SELBSTTEST")
    print("   C-C-Schranke 0,65*(1,70+1,70) = %.2f A" % SCHRANKE_CC)
    print("=" * 78)
    schlecht = 0
    for name, ok in proben:
        print("  %-4s %s" % ("OK" if ok else "FEHL", name))
        if not ok:
            schlecht += 1
    print("")
    if schlecht:
        print("  ⛔ %d von %d Proben GEFALLEN" % (schlecht, len(proben)))
        return 1
    print("  ALLE %d PROBEN BESTANDEN" % len(proben))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
