#!/usr/bin/env python
"""Wie viele Systeme scheitern an DENTICITY_GT_3 -- dem Tor, das TMC001133 aussperrt?

BEFUND 27.08.: TMC001133 ist HEXADENTAT (O,N,N,N,N,O).  `decompose.py:897`

    if len(fdonors) > 3:
        if not (os.environ.get("DELFIN_FFFREE_KAPPA4","0") == "1"
                and 4 <= len(fdonors) <= cn):
            return _bail("DENTICITY_GT_3")     # >tridentat -> LEGACY (Vorgabe)

⇒ Das ANKERSYSTEM des Nutzers wird vom FF-freien Bauer nie gesehen.  Und der
Schalter dafuer steht drei Zeilen darueber: `DELFIN_FFFREE_KAPPA4`, Vorgabe 0.

Der Docstring bei :898-904 sagt selbst, dass die Maschinerie schon traegt:
"the chelate-config enumerator (polya_isomer_count, dent>=3 branch) and the
seating (_orient_chelate_to_vertices / _embed_metallacycle) already generalise
to any denticity, and the self-gate (_build_is_clean) vetoes geometrically
infeasible vertex subsets."

Diese Messung liefert die Zahl, die ueber Einreihen entscheidet.

WIE GEMESSEN
------------
`decompose` meldet den Grund nur ueber `_bail` -> `_ff_trace_write`, und das
haengt an DELFIN_FFFREE_ISO_TRACE.  Der Trace wird hier auf eine DATEI gelenkt
(nicht stderr -- der ging historisch verloren, s. converter_backend:1609) und
anschliessend ausgezaehlt.

⚠️ STICHPROBE, kein Volllauf.  Die Maschine traegt gerade zwei Revalidierungen
   und fuenf A/B-Bauten bei Last ~450/384.  Ein zweiter voller decompose-Lauf
   ueber 6000 wuerde die laufenden Verdikte verzerren (Ueberlast trifft die Arme
   ungleich, Befund 25.08.).  Deshalb eine ZUFALLSSTICHPROBE mit FESTEM Keim,
   Groesse als Argument, und das Ergebnis wird MIT Fehlerband hochgerechnet.
   Eine ehrliche Stichprobe schlaegt einen abgebrochenen Volllauf.

Aufruf:  python harness/denticity_gt3_reichweite.py [N]     (Vorgabe 600)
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
import math
import os
import random
import sys
import tempfile

sys.path.insert(0, _paper_path("DELFIN_dev"))

POOL = _paper_path("MANTA2/results/pool_6000.txt", workspace=True)
KEIM = 20260827


def main() -> int:
    n_stich = int(sys.argv[1]) if len(sys.argv) > 1 else 600

    spur = tempfile.NamedTemporaryFile(prefix="dent_spur_", suffix=".log",
                                       delete=False)
    spur.close()
    os.environ["DELFIN_FFFREE_ISO_TRACE"] = spur.name

    try:
        from delfin.manta import decompose as DEC
    except Exception as exc:
        print("Import scheitert: %s" % exc)
        return 2

    zeilen = []
    with open(POOL) as fh:
        for z in fh:
            z = z.strip()
            if not z or z.startswith("#"):
                continue
            t = z.split("|", 1)
            if len(t) == 2:
                zeilen.append((t[0].strip(), t[1].strip()))
    n_pool = len(zeilen)

    rnd = random.Random(KEIM)
    stich = rnd.sample(zeilen, min(n_stich, n_pool))

    n_ok = 0
    n_none = 0
    for i, (_rc, smi) in enumerate(stich):
        try:
            d = DEC.decompose(smi)
        except Exception:
            d = None
        if d is None:
            n_none += 1
        else:
            n_ok += 1
        if (i + 1) % 100 == 0:
            print("  ... %d / %d" % (i + 1, len(stich)), file=sys.stderr)

    gruende = collections.Counter()
    try:
        with open(spur.name) as fh:
            for z in fh:
                if "DECOMPOSE_" not in z:
                    continue
                teil = z.split("DECOMPOSE_", 1)[1].strip().split()[0]
                gruende[teil] += 1
    except Exception as exc:
        print("Spur unlesbar: %s" % exc)

    n = len(stich)
    print("=" * 70)
    print("DENTICITY_GT_3 -- Stichprobe %d von %d (Keim %d)" % (n, n_pool, KEIM))
    print("=" * 70)
    print("  decompose liefert d       %5d   %5.2f %%" % (n_ok, 100.0 * n_ok / n))
    print("  decompose liefert None    %5d   %5.2f %%" % (n_none, 100.0 * n_none / n))
    print()
    print("  Gruende (aus der Spur, Mehrfachnennung je System moeglich):")
    for g, k in gruende.most_common(12):
        p = 100.0 * k / n
        # Wald-Fehlerband, 95 %
        se = math.sqrt(max(p / 100.0 * (1 - p / 100.0), 0) / n) * 100.0
        hoch = p / 100.0 * n_pool
        band = 1.96 * se / 100.0 * n_pool
        print("     %-28s %5d  %5.2f %%   -> hochgerechnet %5.0f +/- %.0f von %d"
              % (g, k, p, hoch, band, n_pool))
    print()
    dg = gruende.get("DENTICITY_GT_3", 0)
    p = 100.0 * dg / n
    hoch = p / 100.0 * n_pool
    se = math.sqrt(max(p / 100.0 * (1 - p / 100.0), 0) / n) * 100.0
    band = 1.96 * se / 100.0 * n_pool
    print("=" * 70)
    print("  DENTICITY_GT_3 hochgerechnet: %.0f +/- %.0f von %d"
          % (hoch, band, n_pool))
    if hoch - band >= 100:
        print("  ⇒ Auch die UNTERE Bandgrenze liegt ueber 100 -- die Achse traegt.")
        print("    `DELFIN_FFFREE_KAPPA4=1` gehoert eingereiht.")
    elif hoch >= 100:
        print("  ⚠ Der Schaetzer liegt ueber 100, die untere Bandgrenze NICHT.")
        print("    Vor dem Einreihen die Stichprobe vergroessern.")
    else:
        print("  ⇒ Unter 100 -- NICHT einreihen.")
    print()
    print("  Spur: %s" % spur.name)
    print("⚠️ Hochrechnung aus einer Stichprobe, nicht aus einem Volllauf.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
