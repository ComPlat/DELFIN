#!/usr/bin/env python
"""SELBSTTEST: verweigert `--compare`, wenn Augen-Chunks gestorben sind? (#84)

DIE LUECKE, die dieser Test schliesst.  `_arm_row_skew` vergleicht die beiden
Arme GEGENEINANDER.  Sterben in BEIDEN Armen dieselben drei Chunks, ist die
Schieflage exakt NULL -- das Tor sagte "ok", und das Verdikt rechnete auf einer
still gekuerzten Population.  `build_lost` ist ein HARTER Verbotsterm; er feuerte
dann auf Systemen, die gebaut haben und nur nie gewertet wurden.

⚠️ SYMMETRISCHER VERLUST IST UNSICHTBARER ALS ASYMMETRISCHER, NICHT HARMLOSER.
   Genau darum reicht die Schieflage als einziges Kriterium nicht, und genau
   darum ist Fall 3 unten der eigentliche Test.

VIER LAGEN
  1  beide Arme sauber (0 verlorene Chunks)        -> ok
  2  EIN Arm verliert Chunks                       -> VERWEIGERT
  3  BEIDE Arme verlieren GLEICH VIELE Chunks      -> VERWEIGERT  <- der Kern
     (Schieflage null, Zeilenzahlen identisch -- das alte Tor sagte ok)
  4  Stempel ohne den Schluessel (Lauf vor 27.08.) -> ok, NICHT rueckwirkend
     verdaechtigt.  Unwissen ist kein Nachweis.

⚠️ ES WIRD DIE ECHTE FUNKTION AUS loop.py GERUFEN, nicht eine nachgebaute.  Ein
   nachgebautes Tor testet sich selbst.  Dafuer werden echte Stempel- und
   rows-Dateien unter EINEM Wegwerf-Praefix angelegt und danach entfernt --
   bestehende Ergebnisse werden NIE angefasst.

Gebrauch:  python harness/chunkverlust_tor_selbsttest.py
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
import os
import sys
from pathlib import Path

H = _paper_path("MANTA2/harness", workspace=True)
RES = Path(_paper_path("MANTA2/results", workspace=True))
sys.path.insert(0, H)

os.environ.setdefault("LOOP_SELFTEST", "1")

try:
    import importlib.util
    _spec = importlib.util.spec_from_file_location("_loopmod", os.path.join(H, "loop.py"))
    _loop = importlib.util.module_from_spec(_spec)
    _spec.loader.exec_module(_loop)
except SystemExit:
    print("loop.py beendet sich beim Import -- Test nicht moeglich")
    raise
except Exception as exc:                                   # pragma: no cover
    print("Import von loop.py scheitert: %s" % exc)
    sys.exit(2)

PRE = "ZZselbsttest_chunkverlust"
ARME = (PRE + "_off", PRE + "_on")


def _lege_an(label, n_zeilen, chunks_failed):
    """Ein Arm: rows-Datei mit n Zeilen, Stempel mit (oder ohne) die Verlustzahl."""
    # ⚠️ `manifold_gate` MUSS gesetzt sein.  Das Tor zaehlt als "gattbar" genau die
    #    Zeilen mit `manifold_gate is not None` (loop.py:3153).  Ohne das Feld sind
    #    500 Zeilen fuer das Tor NULL Zeilen -- es meldete dann `empty_arm` und der
    #    Test haette seine eigene Attrappe geprueft statt des Tores.  Erste Fassung
    #    dieses Skripts ist genau daran gescheitert.
    zeilen = [{"refcode": "SYS%04d" % i, "n_frames": 3, "n_isomers_built": 1,
               "manifold_gate": 1.0}
              for i in range(n_zeilen)]
    (RES / ("rows_%s.json" % label)).write_text(json.dumps(zeilen))
    stempel = {"eye_version": "selbsttest"}
    if chunks_failed is not None:
        stempel["eye_chunks"] = 8
        stempel["eye_chunks_failed"] = chunks_failed
        stempel["eye_systems_lost"] = chunks_failed * 100
    (RES / ("eyever_%s.json" % label)).write_text(json.dumps(stempel))


def _raeum_auf():
    for label in ARME:
        for muster in ("rows_%s.json", "eyever_%s.json", "axis_%s.json",
                       "build_%s.json"):
            p = RES / (muster % label)
            if p.exists():
                try:
                    p.unlink()
                except Exception:
                    pass


def _fall(name, a_failed, b_failed, n_a=500, n_b=500, erwartet_ok=True):
    _lege_an(ARME[0], n_a, a_failed)
    _lege_an(ARME[1], n_b, b_failed)
    d = _loop._arm_row_skew(ARME[0], ARME[1])
    got = bool(d.get("ok"))
    gut = (got == erwartet_ok)
    print("  %-52s ok=%-5s erwartet=%-5s  %s"
          % (name, got, erwartet_ok, "OK" if gut else "FEHLGESCHLAGEN"))
    if not gut:
        print("     %s" % {k: d.get(k) for k in
                           ("n_gated_base", "n_gated_cand", "skew", "skewed",
                            "chunk_loss", "chunks_failed_base",
                            "chunks_failed_cand", "empty_arm",
                            "scope_comparable")})
    return gut


def main() -> int:
    print("Tor: _arm_row_skew aus %s" % os.path.join(H, "loop.py"))
    print()
    alles = True
    try:
        alles &= _fall("1  beide Arme sauber", 0, 0, erwartet_ok=True)
        alles &= _fall("2  EIN Arm verliert Chunks", 3, 0, erwartet_ok=False)
        # ---- DER KERN: gleiche Zeilenzahl, gleiche Verluste, Schieflage NULL ----
        alles &= _fall("3  BEIDE Arme verlieren gleich viel (Schieflage 0)",
                       3, 3, n_a=500, n_b=500, erwartet_ok=False)
        alles &= _fall("4  Stempel ohne Schluessel (Lauf vor 27.08.)",
                       None, None, erwartet_ok=True)
    finally:
        _raeum_auf()

    print()
    print("SELBSTTEST %s" % ("4/4 BESTANDEN" if alles else "FEHLGESCHLAGEN"))
    print()
    print("⚠️ Fall 3 ist der Grund fuer diesen Test: die Zeilenzahlen sind")
    print("   IDENTISCH (500 gegen 500), die Schieflage ist exakt null, und das")
    print("   alte Tor haette 'ok' gesagt -- auf einer Population, der in beiden")
    print("   Armen dieselben 300 Systeme fehlen.")
    return 0 if alles else 1


if __name__ == "__main__":
    raise SystemExit(main())
