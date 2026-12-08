#!/usr/bin/env python
"""SELBSTTEST der Auftrennung von MD_UNIFIED je Detektor (27.08.2026, Aufgabe #62).

WAS AUFGETRENNT WURDE.  `delfin/manta/_elements.md_factor` nahm bisher nur den
Altwert und liess EINEN Sammelschalter (`DELFIN_FFFREE_MD_UNIFIED`) alle SECHS
Leser gleichzeitig auf 1,30 ziehen:

    1,40  metric_md_direction
    1,45  metric_md_angle_realism . metric_h_axis . metric_donor_collapse
    1,65  metric_coord_shape . metric_coord_geom

Der Sprung von 1,65 auf 1,30 ist eine deutliche Verschaerfung, der von 1,40 auf
1,30 eine kleine -- ein Sammelverdikt waere ihre SUMME und sagte ueber keinen
etwas.  Jetzt traegt jede Aufrufstelle ihren Namen und damit ihren eigenen
Schalter `DELFIN_EYE_MD_FACTOR_<NAME>`.

VIER PRUEFUNGEN, und die erste ist die wichtigste:
  T1  Vorgabe -> jeder Detektor behaelt seinen Altwert (byte-identisch)
  T2  je Detektor einzeln scharf -> es bewegt sich GENAU EINER
  T3  Sammelschalter AN, einer per "0" herausgenommen -> Ablation ohne zweiten
      Baum, der Herausgenommene bleibt beim Altwert
  T4  Aufruf OHNE `name` -> buchstaeblich die alte Funktion, in beiden Zustaenden

⚠️ WARUM DIE UMGEBUNG JE FALL GELEERT WIRD.  Die sechs Aufrufstellen sind im
   Betrieb MODULKONSTANTEN und werden genau einmal beim Import gelesen; hier
   wird `md_factor` direkt gerufen, also greift jede Aenderung sofort.  Bliebe
   ein Schalter aus einem frueheren Fall stehen, waere der naechste Fall
   verunreinigt und der Test meldete gruen, ohne etwas zu pruefen.

Gebrauch:  python harness/md_factor_selbsttest.py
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

sys.path.insert(0, _paper_path("MANTA2/weddell", workspace=True))
sys.path.insert(0, _paper_path("MANTA2/weddell/detectors", workspace=True))

try:
    from delfin.manta import _elements as E
except Exception as exc:                                   # pragma: no cover
    print("Import scheitert: %s" % exc)
    sys.exit(2)

ALT = {"coord_shape": 1.65, "md_direction": 1.40, "md_angle_realism": 1.45,
       "h_axis": 1.45, "coord_geom": 1.65, "donor_collapse": 1.45}
SAMMEL = "DELFIN_FFFREE_MD_UNIFIED"


def _leeren():
    for k in [k for k in os.environ if k.startswith(("DELFIN_EYE_MD_FACTOR_",
                                                     SAMMEL))]:
        del os.environ[k]


def main() -> int:
    print("Woher kommt _elements:", E.__file__)
    print("Vereinheitlichter Wert:", E.MD_FACTOR_UNIFIED)
    print()
    ok = True

    # ---- T1  Vorgabe ----
    _leeren()
    schlecht = [(n, E.md_factor(a, n)) for n, a in ALT.items()
                if E.md_factor(a, n) != a]
    print("T1 Vorgabe byte-identisch: %s%s"
          % ("OK" if not schlecht else "FEHLGESCHLAGEN",
             "" if not schlecht else "  %s" % schlecht))
    ok = ok and not schlecht

    # ---- T2  je Detektor einzeln ----
    fehler = []
    for ziel in ALT:
        _leeren()
        os.environ["DELFIN_EYE_MD_FACTOR_" + ziel.upper()] = "1"
        bewegt = sorted(n for n, a in ALT.items() if E.md_factor(a, n) != a)
        if bewegt != [ziel]:
            fehler.append((ziel, bewegt))
    print("T2 Einzelschaerfe (genau einer bewegt sich): %s%s"
          % ("OK" if not fehler else "FEHLGESCHLAGEN",
             "" if not fehler else "  %s" % fehler))
    ok = ok and not fehler

    # ---- T3  Sammelschalter AN, einer herausgenommen ----
    _leeren()
    os.environ[SAMMEL] = "1"
    os.environ["DELFIN_EYE_MD_FACTOR_H_AXIS"] = "0"
    r = {n: E.md_factor(a, n) for n, a in ALT.items()}
    t3 = (r["h_axis"] == ALT["h_axis"]
          and all(v == E.MD_FACTOR_UNIFIED for n, v in r.items() if n != "h_axis"))
    print("T3 Herausnehmen aus dem Sammellauf: %s" % ("OK" if t3 else "FEHLGESCHLAGEN"))
    if not t3:
        print("   %s" % r)
    ok = ok and t3

    # ---- T4  Aufruf ohne name ----
    _leeren()
    t4 = E.md_factor(1.45) == 1.45
    os.environ[SAMMEL] = "1"
    t4 = t4 and E.md_factor(1.45) == E.MD_FACTOR_UNIFIED
    print("T4 Aufruf ohne name unveraendert: %s" % ("OK" if t4 else "FEHLGESCHLAGEN"))
    ok = ok and t4

    _leeren()
    print()
    print("SELBSTTEST %s" % ("4/4 BESTANDEN" if ok else "FEHLGESCHLAGEN"))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
