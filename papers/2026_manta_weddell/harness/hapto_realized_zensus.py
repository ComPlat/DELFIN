#!/usr/bin/env python
"""BESTRAFT `ccdc_hapto_modes_realized` JEDEN ADDITIVEN MECHANISMUS?

ANLASS (28.08.2026).  `unionhapto31` -- die Reparatur von `UNION`s eigenem
Vertrag -- wurde von genau EINEM Term blockiert: `ccdc_hapto_mode_lost = 1`
auf `TMC144306`.  Dort aber wurde JEDE absolute Zahl besser:

    n_hapto_rings         14 -> 19
    n_hapto_modes_theory  28 -> 46
    n_hapto_modes_built   11 -> 31      (fast verdreifacht)
    hapto_deficit         17 -> 15      (BESSER)
    ccdc_hapto_modes_realized  true -> FALSE

DER VERDACHT, und er steht im Detektor selbst
(`find_hapto_bridging_completeness.py`):

    rings = _discover_rings(frames, HI)          # aus den GEBAUTEN Frames
    ...
    ccdc_bools = [e["ccdc_mode_built"] for e in per_ring if ... is not None]
    out["ccdc_hapto_modes_realized"] = all(ccdc_bools) if ccdc_bools else None

Ein **UND ueber eine Menge, die mit dem Manifold WAECHST**.  Wer Frames
hinzufuegt, kann neue Ringe einbringen; jeder neue Ring haengt einen weiteren
UND-Term an.  Dann kann ein additiver Mechanismus diesen Term NIE verbessern
und IMMER brechen -- strukturell derselbe Defekt wie `BV_MANIFOLD_MIN` (#38,
Einzelanker-Ableser), nur mit `all()` statt `min()`.  Und `ccdc_hapto_mode_lost`
ist ein HARTER Sperrterm im Landungstor (`loop.py:3023`).

⚠️ EIN VERDACHT IST KEINE MESSUNG.  Der Term kann auch schlicht recht haben:
ein neuer Ring, dessen Kristall-η nicht getroffen wird, IST eine echte Luecke im
Manifold.  Diese Messung entscheidet das nicht -- sie sagt nur, WIE OFT der
Umschlag mit Ringwachstum zusammenfaellt, und ob es in der Gegenrichtung
genauso ist.

DIE GEGENPROBE, ohne die die Zahl nichts wert waere: waechst die Ringmenge bei
den GEWINNERN (false -> true) genauso oft?  Wenn ja, ist Ringwachstum kein
Erklaerer, sondern nur haeufig.  Nur wenn Verlierer deutlich haeufiger auf
Ringwachstum sitzen als Gewinner, traegt der Mechanismus.

Gebrauch:  python harness/hapto_realized_zensus.py ARM_A ARM_B
           (A = Grundlinie, B = Kandidat; beides rows_<LABEL>.json)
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

import argparse
import os
import sys

sys.path.insert(0, _paper_path("MANTA2/harness", workspace=True))

from broken_regressed_austausch import _zeilen_nach_refcode   # noqa: E402

ERG = _paper_path("MANTA2/results", workspace=True)


def _pz(a, b):
    return "%5.1f %%" % (100.0 * a / b) if b else "  n/a"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("arm_a", help="Grundlinie, Label ohne rows_/.json")
    ap.add_argument("arm_b", help="Kandidat")
    ap.add_argument("--liste", action="store_true",
                    help="die Verlierer einzeln mit ihren Zahlen")
    args = ap.parse_args()

    A = _zeilen_nach_refcode(args.arm_a)
    B = _zeilen_nach_refcode(args.arm_b)
    both = sorted(set(A) & set(B))
    if not both:
        print("KEIN Schnitt der beiden Arme -- nichts zu messen.", file=sys.stderr)
        return 2

    def g(d, k):
        v = d.get(k)
        return v if isinstance(v, (int, float)) else None

    verlierer, gewinner, stabil_true, gar_nicht = [], [], 0, 0
    for rc in both:
        a, b = A[rc], B[rc]
        ra, rb = a.get("ccdc_hapto_modes_realized"), b.get("ccdc_hapto_modes_realized")
        if ra is None and rb is None:
            gar_nicht += 1
            continue
        satz = (rc,
                g(a, "n_hapto_rings"), g(b, "n_hapto_rings"),
                g(a, "n_hapto_modes_theory"), g(b, "n_hapto_modes_theory"),
                g(a, "n_hapto_modes_built"), g(b, "n_hapto_modes_built"),
                g(a, "hapto_deficit"), g(b, "hapto_deficit"))
        if ra is True and rb is not True:
            verlierer.append(satz)
        elif ra is not True and rb is True:
            gewinner.append(satz)
        elif ra is True and rb is True:
            stabil_true += 1

    def _ringwuchs(menge):
        return sum(1 for s in menge
                   if s[1] is not None and s[2] is not None and s[2] > s[1])

    def _defizit_besser(menge):
        return sum(1 for s in menge
                   if s[7] is not None and s[8] is not None and s[8] < s[7])

    def _gebaut_mehr(menge):
        return sum(1 for s in menge
                   if s[5] is not None and s[6] is not None and s[6] > s[5])

    L = []
    L.append("=" * 78)
    L.append("BESTRAFT `ccdc_hapto_modes_realized` DAS HINZUFUEGEN VON FRAMES?")
    L.append("   %s  ->  %s" % (args.arm_a, args.arm_b))
    L.append("=" * 78)
    L.append("")
    L.append("  Systeme im Schnitt              %6d" % len(both))
    L.append("  ohne Hapto-Urteil (beide None)  %6d" % gar_nicht)
    L.append("  stabil true                     %6d" % stabil_true)
    L.append("  VERLIERER (true -> nicht true)  %6d" % len(verlierer))
    L.append("  GEWINNER  (nicht true -> true)  %6d" % len(gewinner))
    L.append("")
    L.append("=" * 78)
    L.append("DIE GEGENUEBERSTELLUNG -- eine Zahl ohne Gegenrichtung ist keine")
    L.append("=" * 78)
    L.append("  %-34s %12s %12s" % ("", "VERLIERER", "GEWINNER"))
    L.append("  %-34s %6d %s %6d %s"
             % ("Ringmenge WAECHST", _ringwuchs(verlierer),
                _pz(_ringwuchs(verlierer), len(verlierer)),
                _ringwuchs(gewinner), _pz(_ringwuchs(gewinner), len(gewinner))))
    L.append("  %-34s %6d %s %6d %s"
             % ("mehr Moden GEBAUT", _gebaut_mehr(verlierer),
                _pz(_gebaut_mehr(verlierer), len(verlierer)),
                _gebaut_mehr(gewinner), _pz(_gebaut_mehr(gewinner), len(gewinner))))
    L.append("  %-34s %6d %s %6d %s"
             % ("Defizit BESSER", _defizit_besser(verlierer),
                _pz(_defizit_besser(verlierer), len(verlierer)),
                _defizit_besser(gewinner), _pz(_defizit_besser(gewinner), len(gewinner))))
    L.append("")
    L.append("=" * 78)
    L.append("URTEIL")
    L.append("=" * 78)
    if verlierer:
        rv = _ringwuchs(verlierer) / len(verlierer)
        dv = _defizit_besser(verlierer) / len(verlierer)
        rg = (_ringwuchs(gewinner) / len(gewinner)) if gewinner else None
        L.append("  Verlierer auf Ringwachstum   %s" % _pz(_ringwuchs(verlierer), len(verlierer)))
        if rg is not None:
            L.append("  Gewinner  auf Ringwachstum   %s   <- die GEGENPROBE" % _pz(_ringwuchs(gewinner), len(gewinner)))
        L.append("")
        if rv >= 0.6 and (rg is None or rv > rg + 0.2):
            L.append("  🔴 DER TERM SITZT AUF DEM WACHSTUM.  Die Mehrheit der Verlierer")
            L.append("     hat MEHR Ringe als vorher, und die Gewinner deutlich seltener.")
            L.append("     Ein UND ueber eine wachsende Menge kann von einem additiven")
            L.append("     Mechanismus nicht gewonnen werden -- nur verloren.")
        elif rg is not None and abs(rv - rg) <= 0.2:
            L.append("  ⛔ RINGWACHSTUM ERKLAERT NICHTS.  Verlierer und Gewinner sitzen")
            L.append("     gleich oft darauf; es ist haeufig, aber kein Erklaerer.")
            L.append("     Der Verdacht ist damit NICHT bestaetigt.")
        else:
            L.append("  ⚠️ KEIN KLARES BILD -- die Zahlen tragen das Urteil nicht.")
        if dv >= 0.5:
            L.append("")
            L.append("  ⚠️ UND: bei %s der Verlierer wird das DEFIZIT BESSER."
                     % _pz(_defizit_besser(verlierer), len(verlierer)))
            L.append("     Ein Term, der faellt, waehrend sein eigenes Defizit sinkt,")
            L.append("     misst nicht die Vollstaendigkeit des Manifolds.")
    else:
        L.append("  Keine Verlierer in diesem Paar -- der Term feuert hier nicht.")

    if args.liste and verlierer:
        L.append("")
        L.append("  ── DIE VERLIERER EINZELN ──")
        L.append("  %-10s %11s %11s %11s %11s"
                 % ("SYSTEM", "Ringe", "Theorie", "gebaut", "Defizit"))
        for s in verlierer[:40]:
            L.append("  %-10s %5s->%-5s %5s->%-5s %5s->%-5s %5s->%-5s"
                     % (s[0], s[1], s[2], s[3], s[4], s[5], s[6], s[7], s[8]))
        if len(verlierer) > 40:
            L.append("  ... und %d weitere (nicht gekuerzt gezaehlt, nur gedruckt)"
                     % (len(verlierer) - 40))

    L.append("")
    L.append("  ⚠️ Diese Messung sagt NICHT, welche Seite recht hat.  Ein neuer Ring,")
    L.append("     dessen Kristall-η nicht getroffen wird, IST eine echte Luecke.")
    L.append("     Sie sagt nur, ob der Umschlag am Wachstum haengt -- und die")
    L.append("     Gegenprobe verhindert, dass Haeufigkeit als Ursache gelesen wird.")

    text = "\n".join(L)
    print(text)
    ziel = os.path.join(ERG, "hapto_realized_zensus_%s_%s.txt"
                        % (args.arm_a, args.arm_b))
    try:
        with open(ziel, "w") as fh:
            fh.write(text + "\n")
        print("\n[geschrieben] %s" % ziel)
    except Exception as exc:
        print("\n[WARNUNG] %s" % exc, file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
