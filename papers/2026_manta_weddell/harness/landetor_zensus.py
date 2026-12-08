#!/usr/bin/env python
"""WARUM LANDET NICHTS? — der Zensus ueber ALLE Landetore.

ANLASS (Nutzer 27.08.2026): *„kannst du bitte alles machen dass wir wieder
landen, das kann doch nicht sein."*  Und die Zahl dahinter: die Champion-Liste
steht seit dem 08.08. bei 20 Flags -- **neunzehn Tage ohne Landung**, davor
etwa alle drei Tage eine.

Bevor irgendetwas repariert wird, muss die RANGLISTE stehen.  Sonst repariert
man den Grund, der am lautesten im Gedaechtnis steht, statt den haeufigsten.

WO DAS TOR WIRKLICH STEHT.  Nicht in `blocked_by` auf oberster Ebene -- den
Schluessel gibt es dort nicht (erste Fassung dieses Zensus fand deshalb
"0 blockiert" bei 650 Dateien, was wie ein Freibrief aussah).  Er steht in
    verdict[landing_gate][historic_floor][per_ref][i][blocked_by]
und die dazugehoerigen Zahlen in `[values]`.

⚠️ ZWEI ZAHLEN, NICHT EINE.  Ein Term, der auf 3 von 3 Systemen feuert, ist
   etwas anderes als einer, der auf 29 von 31 feuert.  Darum wird JEDER
   Sperrgrund mit seinem `n_intersection` ausgewiesen -- die Zahl der Systeme,
   ueber die der Boden ueberhaupt urteilen konnte.  Ein Boden mit winziger
   Schnittmenge ist kein strenger Boden, er ist ein blinder.

Gebrauch:  python harness/landetor_zensus.py [results-Verzeichnis]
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

import collections
import glob
import json
import os
import sys

RES = (sys.argv[1] if len(sys.argv) > 1
       else _paper_path("MANTA2/results", workspace=True))
AUS = os.path.join(RES, "landetor_zensus.txt")


def main() -> int:
    n_dat = n_tor = n_boden = 0
    sperr = collections.Counter()          # wie oft sperrt ein Term
    summe = collections.Counter()          # Summe seiner Werte
    schnitt = []                           # n_intersection je Boden
    probe = collections.Counter()          # Stichprobentor
    sperr_bsp = {}
    nur_ein_term = collections.Counter()   # Verdikte, die an GENAU EINEM haengen

    for f in sorted(glob.glob(os.path.join(RES, "verdict_*.json"))):
        try:
            d = json.load(open(f))
        except Exception:
            continue
        n_dat += 1
        lg = d.get("landing_gate")
        if not isinstance(lg, dict):
            continue
        n_tor += 1
        lab = os.path.basename(f)[len("verdict_"):-len(".json")]
        s = lg.get("sample") or {}
        for k in ("compared_ok", "affected_ok"):
            if k in s:
                probe[(k, bool(s[k]))] += 1
        hf = lg.get("historic_floor") or {}
        for pr in (hf.get("per_ref") or []):
            if not pr.get("measured"):
                continue
            n_boden += 1
            ni = pr.get("n_intersection")
            if isinstance(ni, int):
                schnitt.append(ni)
            bl = pr.get("blocked_by") or []
            vals = pr.get("values") or {}
            for t in bl:
                sperr[t] += 1
                v = vals.get(t)
                if isinstance(v, (int, float)):
                    summe[t] += v
                sperr_bsp.setdefault(t, "%s (n=%s, wert=%s)" % (lab, ni, v))
            if len(bl) == 1:
                nur_ein_term[bl[0]] += 1

    L = []
    L.append("=" * 74)
    L.append("LANDETOR-ZENSUS  ueber %d Verdikte, %d mit Tor, %d mit Boden"
             % (n_dat, n_tor, n_boden))
    L.append("=" * 74)
    L.append("")
    L.append("  --- WAS SPERRT, haeufigste zuerst ---")
    L.append("  %-22s %7s %8s %10s" % ("TERM", "sperrt", "Quote", "Summe"))
    for t, c in sperr.most_common():
        L.append("  %-22s %7d %7.1f %% %10d   z.B. %s"
                 % (t, c, 100.0 * c / n_boden if n_boden else 0,
                    summe[t], sperr_bsp.get(t, "")))
    L.append("")
    L.append("  --- WO EIN EINZIGER TERM DIE LANDUNG HAELT ---")
    L.append("  (hier wuerde EINE Reparatur ein Verdikt freigeben)")
    for t, c in nur_ein_term.most_common():
        L.append("     %-22s %4d Verdikte haengen NUR daran" % (t, c))
    if not nur_ein_term:
        L.append("     keines -- jedes gesperrte Verdikt haengt an mehreren Termen")
    L.append("")
    if schnitt:
        schnitt.sort()
        n = len(schnitt)
        L.append("  --- WIE VIEL SIEHT DER BODEN UEBERHAUPT? (n_intersection) ---")
        L.append("     min %d · p25 %d · MEDIAN %d · p75 %d · max %d  (ueber %d Boeden)"
                 % (schnitt[0], schnitt[n // 4], schnitt[n // 2],
                    schnitt[3 * n // 4], schnitt[-1], n))
        unter = [x for x in schnitt if x < 100]
        L.append("     unter 100 Systemen: %d von %d = %.1f %%"
                 % (len(unter), n, 100.0 * len(unter) / n))
        L.append("     ⚠️ Ein Boden mit winziger Schnittmenge ist kein STRENGER")
        L.append("        Boden, er ist ein BLINDER -- er urteilt ueber wenige")
        L.append("        Systeme und sperrt trotzdem hart.")
    L.append("")
    L.append("  --- DIE STICHPROBENSCHRANKEN (5000 verglichen / 100 betroffen) ---")
    for (k, v), c in sorted(probe.items()):
        L.append("     %-14s %-5s %4d" % (k, v, c))

    text = "\n".join(L)
    print(text)
    try:
        with open(AUS, "w") as fh:
            fh.write(text + "\n")
        print("\n[geschrieben] %s" % AUS)
    except Exception as exc:
        print("\n[WARNUNG] %s" % exc)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
