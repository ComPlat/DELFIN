#!/usr/bin/env python
"""AUFGABE #78: wie viele Systeme haben Ringe GROESSER als das Augenfenster?

`find_conformer_coverage.py:154` setzt `_RING_MAX = 7` (env
DELFIN_EYE_RING_SIZE_MAX).  Ringe darueber fallen aus der Ringliste -- das Auge
MISST sie nicht.  Der Bauer kann seit dem 26.08. unter `PUCKER_SPACE` jede
Ringgroesse ab 4 falten.  Faltet er einen 9-, 16- oder 21-Ring, sieht das Auge
NICHTS, und ein A/B verbucht den Mechanismus als wirkungslos -- eine
NULLMESSUNG, die wie ein Verdikt aussieht.

Der Anlass ist konkret: die xtb-optimierte TMC001133-Zielgeometrie des Nutzers hat
einen NEUNRING mit Q = 0,817 A -- der am staerksten gefaltete Ring der ganzen
Struktur, und fuer das Auge unsichtbar.

⚠️ WARUM NICHT AUS DEN ZEILEN.  `n_rings_over_window` wird bei :976 in den
   Datensatz geschrieben, steht aber in `rows_RVC_collapse075_off.json` nicht --
   der Lauf startete heute frueh, und DER PROZESSSTART FRIERT DEN CODE EIN.  Die
   Zeilen tragen das Feld erst ab dem naechsten Lauf.

GEMESSEN MIT DEN FUNKTIONEN DES AUGES SELBST (`_bonds`, `_smallest_rings`),
nicht mit RDKit -- sonst misst man eine andere Ringperzeption als die, um die es
geht.  Der Frameleser wird aus `pucker_allpaths_reichweite` IMPORTIERT, nicht
nachgebaut.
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
import os
import sys

sys.path.insert(0, _paper_path("MANTA2/weddell/detectors", workspace=True))
sys.path.insert(0, _paper_path("MANTA2/weddell", workspace=True))
sys.path.insert(0, _paper_path("MANTA2/harness", workspace=True))

try:
    from find_conformer_coverage import _bonds, _smallest_rings, RING_SIZES
except Exception as exc:
    print("Import des Augendetektors scheitert: %s" % exc)
    sys.exit(2)

try:
    from pucker_allpaths_reichweite import _erstes_frame
except Exception as exc:
    print("Import des Frameleser scheitert: %s" % exc)
    sys.exit(2)

ARCHIV = (sys.argv[1] if len(sys.argv) > 1
          else _paper_path("MANTA2/results/archive_gk10kb_off", workspace=True))
PROBE_MAX = 24
AUS = ("~/agent_workspace/MANTA2/results/"
       "ringfenster_reichweite.txt")


def main() -> int:
    if not os.path.isdir(ARCHIV):
        print("Archiv fehlt: %s" % ARCHIV)
        return 2
    dateien = sorted(f for f in os.listdir(ARCHIV) if f.endswith(".xyz"))
    n_arch = len(dateien)
    fenster_max = max(RING_SIZES)

    n_lesbar = n_mit_ring = n_ueber = 0
    groessen = collections.Counter()
    beispiele = []

    for f in dateien:
        syms, P = _erstes_frame(os.path.join(ARCHIV, f))
        if syms is None or P is None:
            continue
        n_lesbar += 1
        # Das Auge erwartet (sym, x, y, z) je Atom.
        atome = [(s, float(p[0]), float(p[1]), float(p[2]))
                 for s, p in zip(syms, P)]
        try:
            nb = _bonds(atome)
            alle = _smallest_rings(nb, max_size=PROBE_MAX)
        except Exception:
            continue
        if alle:
            n_mit_ring += 1
        ueber = [r for r in alle if len(r) > fenster_max]
        if ueber:
            n_ueber += 1
            for r in ueber:
                groessen[len(r)] += 1
            if len(beispiele) < 10:
                beispiele.append("%s(%s)" % (
                    f[:-4], ",".join(str(len(r)) for r in ueber[:3])))

    def _pz(a, b):
        return "%5.2f %%" % (100.0 * a / b) if b else "  n/a"

    L = []
    L.append("=" * 72)
    L.append("RINGFENSTER DES AUGES -- Archiv %s" % ARCHIV.split("/")[-1])
    L.append("=" * 72)
    L.append("  Fenster heute: Ringgroessen %s (max %d)"
             % (list(RING_SIZES), fenster_max))
    L.append("")
    L.append("  Archivdateien              %5d" % n_arch)
    L.append("  lesbar                     %5d   %s" % (n_lesbar, _pz(n_lesbar, n_arch)))
    L.append("  mit irgendeinem Ring       %5d   %s" % (n_mit_ring, _pz(n_mit_ring, n_lesbar)))
    L.append("")
    L.append("  ---- DIE ZAHL ----")
    L.append("  MIT RING UEBER DEM FENSTER %5d   %s der lesbaren"
             % (n_ueber, _pz(n_ueber, n_lesbar)))
    L.append("")
    if groessen:
        L.append("  Groessen der unsichtbaren Ringe:")
        for k in sorted(groessen):
            L.append("     %2d-Ring  %5d mal" % (k, groessen[k]))
    L.append("")
    if beispiele:
        L.append("  Beispiele: %s" % " ".join(beispiele))
    L.append("")
    L.append("=" * 72)
    L.append("URTEIL")
    L.append("=" * 72)
    hoch = int(round(n_ueber / n_lesbar * 6000)) if n_lesbar else 0
    L.append("  Hochgerechnet auf 6000: ~%d Systeme" % hoch)
    if hoch >= 100:
        L.append("  ✅ Ueber der Schranke -- die Achse traegt und gehoert eingereiht.")
    else:
        L.append("  🔴 Unter der Schranke -- NICHT einreihen.")
    L.append("")
    L.append("  ⚠️ ES IST EIN AUGENSCHALTER, KEIN BAUSCHALTER.  Er macht nichts")
    L.append("     besser, er macht SICHTBAR.  Der A/B laeuft deshalb als")
    L.append("     `--revalidate SRC --label DST` zweimal ueber DASSELBE Archiv,")
    L.append("     danach `--compare` -- NIEMALS als `--ab`.")
    L.append("  ⚠️ Und er ist VORBEDINGUNG fuer jede Faltungsachse auf grossen")
    L.append("     Ringen: ohne ihn messen `mcfold6k` und `symmfold6k` dort NULL,")
    L.append("     und eine Nullmessung liest sich wie ein Verdikt.")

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
