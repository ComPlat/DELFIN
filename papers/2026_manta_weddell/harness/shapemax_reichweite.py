#!/usr/bin/env python
"""Wie viele gebaute Systeme liegen zwischen einer STRENGEREN und der heutigen
Polyederschranke DELFIN_FFFREE_SHAPE_MAX?

AUFGABE #88.  `converter_backend.py:1532` laesst jeden Bau durch, dessen
Koordinations-CShM unter 20,0 liegt:

    _shmax = float(os.environ.get("DELFIN_FFFREE_SHAPE_MAX", "20.0"))
    if cn >= 7:
        _shmax = min(_shmax, float(os.environ.get(
            "DELFIN_FFFREE_SHAPE_MAX_HIGHCN", "5.0")))

Der Kommentar bei :1530 sagt, die Schwelle sitze "deep in the valley
(p75 0.14 <-> p90 10.7)".  Ein VOELLIG falscher Polyeder misst laut #88 aber
17,12 und kommt damit durch.

⚠️ UND ES IST EIN TOR, KEIN ERZEUGER.  Strenger stellen heisst: MEHR FF-freie
   Bauten werden verworfen und fallen auf Legacy zurueck.  Das ist ein
   Scope-Schalter in der NEGATIVEN Richtung -- er kauft Qualitaet mit
   Abdeckung.  Genau die Abwaegung, an der heute der Kollapsboden gescheitert
   ist (cap_LOST 31 : gained 1), nur mit umgekehrtem Vorzeichen.
   ⇒ Die Zahl hier sagt, wie viele Systeme betroffen WAEREN.  Ob der Tausch
     lohnt, sagt nur der A/B.

Gemessen wird auf den ZEILEN eines fertigen Augenlaufs, nicht durch einen
neuen Bau: `poly_cshm_vs_ccdc` ist der Abstand des gebauten Polyeders zum
Kristallpolyeder.

⚠️ VORBEHALT, und er ist wichtig: `poly_cshm_vs_ccdc` ist NICHT dieselbe Groesse,
   die das Tor liest.  Das Tor misst CShM gegen den IDEALEN Referenzpolyeder
   (`_shape_cshm` im Bauer), diese Zeile den Abstand zum KRISTALL.  Die Zahl
   ist damit ein PROXY, keine Deckungsgleichheit -- sie zeigt die
   Groessenordnung der betroffenen Menge, nicht die exakte.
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

DATEIEN = sys.argv[1:] or [
    _paper_path("MANTA2/results/rows_RVC_collapse075_off.json", workspace=True),
]
SCHWELLEN = [3.0, 5.0, 10.0, 15.0, 20.0]


def _zeilen_aus(pfad):
    with open(pfad) as fh:
        d = json.load(fh)
    if isinstance(d, dict):
        for k in ("rows", "systems", "data"):
            if isinstance(d.get(k), list):
                return d[k]
        return []
    return d if isinstance(d, list) else []


def main() -> int:
    for pfad in DATEIEN:
        try:
            zeilen = _zeilen_aus(pfad)
        except Exception as exc:
            print("  %s -- unlesbar: %s" % (pfad, exc))
            continue
        werte = []
        fehlt = 0
        for z in zeilen:
            v = z.get("poly_cshm_vs_ccdc")
            if v is None:
                fehlt += 1
                continue
            try:
                werte.append(float(v))
            except Exception:
                fehlt += 1
        n = len(zeilen)
        print("=" * 70)
        print("%s   %d Systeme" % (pfad.split("/")[-1], n))
        print("=" * 70)
        print("  mit poly_cshm_vs_ccdc   %5d   ohne %5d" % (len(werte), fehlt))
        if not werte:
            print("  KEINE Werte -- kein Urteil.")
            continue
        werte.sort()
        def _p(q):
            return werte[min(len(werte) - 1, int(q * len(werte)))]
        print("  p50 %6.2f · p75 %6.2f · p90 %6.2f · p99 %6.2f · max %6.2f"
              % (_p(0.50), _p(0.75), _p(0.90), _p(0.99), werte[-1]))
        print()
        print("  Betroffen bei einer STRENGEREN Schranke (heute 20,0):")
        n_20 = sum(1 for v in werte if v >= 20.0)
        for s in SCHWELLEN:
            k = sum(1 for v in werte if s <= v < 20.0)
            print("     Schranke %5.1f  ->  %4d Systeme wuerden NEU verworfen  "
                  "(%5.2f %% der lesbaren)"
                  % (s, k, 100.0 * k / len(werte)))
        print("     (bei 20,0 werden heute schon %d verworfen)" % n_20)
        print()
        print("  ⇒ Ueber 100 von 6000 waere die Achse tragfaehig -- aber sie ist")
        print("    ein TOR: was neu verworfen wird, faellt auf LEGACY zurueck.")
        print("    Qualitaet gegen Abdeckung, und nur der A/B entscheidet das.")
        print()
        print("  ⚠️ poly_cshm_vs_ccdc misst den Abstand zum KRISTALL, das Tor")
        print("     misst gegen den IDEALEN Referenzpolyeder.  PROXY, nicht")
        print("     deckungsgleich -- Groessenordnung, nicht exakte Menge.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
