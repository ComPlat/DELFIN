#!/usr/bin/env python
"""IST FAST JEDER DREIZAEHNER EHER MER ALS FAC? — die KRISTALLGEGENPROBE.

ANLASS (Nutzer 27.08.2026, woertlich): *„auch kein mer dabei, ist fast jeder
tridentate Ligand ja eher mer als fac."*

Am Vormittag habe ich die BAUSEITE gezaehlt: 194 Systeme nur-mer gegen 59
nur-fac, also 3,3 : 1 fuer die These.  ⚠️ Aber das ist der BAU -- er kann die
Verteilung selbst erzeugt haben.  Die These handelt von der CHEMIE, und darueber
entscheidet der Kristall.  Diese Gegenprobe war seither offen.

DIE DEFINITION, GEOMETRISCH UND OHNE ETIKETT
    Ein Dreizaehner besetzt drei Ecken eines Polyeders.  Gemessen werden die drei
    Winkel D-M-D innerhalb DESSELBEN Liganden:
        MERIDIONAL  ein Winkel > `MER_MIN` (Vorgabe 150 Grad) -- zwei Donoren
                    stehen trans zueinander, alle drei liegen mit dem Metall in
                    einer Ebene
        FACIAL      alle drei Winkel < `FAC_MAX` (Vorgabe 120 Grad) -- die drei
                    Donoren spannen eine Flaeche auf
        DAZWISCHEN  weder noch; wird SEPARAT ausgewiesen und NICHT einer der
                    beiden Klassen zugeschlagen
⚠️ Die Zwischenklasse ist der ehrliche Teil.  TMC001133 misst 147,2 und 149,2 Grad
   -- meridional, aber unter 150.  Wer die Schwelle tief legt, macht die These
   wahr; wer sie hoch legt, macht sie falsch.  Darum wird die Verteilung der
   groessten Winkel MITGEDRUCKT, damit die Schwelle nachpruefbar ist statt
   geglaubt.

GEMESSEN AN KRISTALLEN, mit den Detektorfunktionen des AUGES (`_find_metal`,
`_find_donors`, `_nonmetal_graph`, `_chelate_groups`) -- ein nachgebauter
Donorschnitt wuerde eine andere Menge liefern und sie gleich nennen.

Gebrauch:  python harness/mer_fac_kristallgegenprobe.py [--sample N]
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
import collections
import math
import os
import sys

sys.path.insert(0, _paper_path("MANTA2/weddell/detectors", workspace=True))
sys.path.insert(0, _paper_path("MANTA2/weddell", workspace=True))
sys.path.insert(0, _paper_path("MANTA2/harness", workspace=True))

os.environ.setdefault("DELFIN_EYE_COVALENT_BONDS", "1")

import numpy as np  # noqa: E402

try:
    from find_isomer_coverage import (_find_metal, _find_donors,
                                      _nonmetal_graph, _chelate_groups)
except Exception as exc:                                   # pragma: no cover
    print("Import des Augendetektors scheitert: %s" % exc)
    sys.exit(2)

try:
    from spiegel_isometrie import _frames
except Exception as exc:                                   # pragma: no cover
    print("Import des Frameleser scheitert: %s" % exc)
    sys.exit(2)

KRISTALL = _paper_path("MANTA2/ccdc/csd_fetched", workspace=True)
POOL = _paper_path("MANTA2/results/pool_6000.txt", workspace=True)
AUS = ("~/agent_workspace/MANTA2/results/"
       "mer_fac_kristallgegenprobe.txt")
MER_MIN = 150.0
FAC_MAX = 120.0


def _winkel(P, m, a, b):
    u = P[a] - P[m]
    v = P[b] - P[m]
    nu = float(np.linalg.norm(u))
    nv = float(np.linalg.norm(v))
    if nu < 1e-6 or nv < 1e-6:
        return None
    c = max(-1.0, min(1.0, float(np.dot(u, v)) / (nu * nv)))
    return math.degrees(math.acos(c))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", type=int, default=600)
    args = ap.parse_args()

    refs = []
    with open(POOL) as fh:
        for z in fh:
            z = z.strip()
            if z:
                refs.append(z.split("|")[0].strip())
    schritt = max(1, len(refs) // args.sample)
    probe = refs[::schritt][:args.sample]

    n_dat = n_metall = n_drei = 0
    klasse = collections.Counter()
    groesste = []
    beispiel = {}

    for rc in probe:
        pfad = os.path.join(KRISTALL, rc + ".xyz")
        if not os.path.isfile(pfad):
            continue
        n_dat += 1
        try:
            fr = _frames(pfad)
        except Exception:
            continue
        if not fr:
            continue
        atome = fr[0][1]
        mi = _find_metal(atome)
        if mi is None:
            continue
        n_metall += 1
        try:
            donors = _find_donors(atome, mi)
            nb = _nonmetal_graph(atome)
            gruppen = _chelate_groups(donors, nb)
        except Exception:
            continue
        P = np.array([[a[1], a[2], a[3]] for a in atome], float)
        for g in gruppen:
            if len(g) != 3:
                continue
            n_drei += 1
            w = [_winkel(P, mi, g[i], g[j])
                 for i, j in ((0, 1), (0, 2), (1, 2))]
            if any(x is None for x in w):
                continue
            gr = max(w)
            groesste.append(gr)
            if gr > MER_MIN:
                k = "mer"
            elif gr < FAC_MAX:
                k = "fac"
            else:
                k = "dazwischen"
            klasse[k] += 1
            beispiel.setdefault(k, "%s (%.1f Grad)" % (rc, gr))

    def _pz(a, b):
        return "%5.1f %%" % (100.0 * a / b) if b else "  n/a"

    L = []
    L.append("=" * 74)
    L.append("MER GEGEN FAC IM KRISTALL -- Stichprobe %d von %d Refcodes"
             % (len(probe), len(refs)))
    L.append("=" * 74)
    L.append("  Kristalldatei vorhanden      %5d" % n_dat)
    L.append("  Metall gefunden              %5d" % n_metall)
    L.append("  DREIZAEHNER-Gruppen          %5d   <- der Nenner" % n_drei)
    L.append("")
    ent = klasse["mer"] + klasse["fac"]
    L.append("  Schwellen: mer > %.0f Grad · fac < %.0f Grad" % (MER_MIN, FAC_MAX))
    for k in ("mer", "fac", "dazwischen"):
        L.append("     %-11s %5d   %s aller Gruppen   z.B. %s"
                 % (k, klasse[k], _pz(klasse[k], n_drei), beispiel.get(k, "--")))
    L.append("")
    if ent:
        L.append("  ---- NUR DIE ENTSCHIEDENEN (%d) ----" % ent)
        L.append("     mer %s gegen fac %s   Verhaeltnis %.1f : 1"
                 % (_pz(klasse["mer"], ent), _pz(klasse["fac"], ent),
                    klasse["mer"] / max(1, klasse["fac"])))
    L.append("")
    if groesste:
        groesste.sort()
        n = len(groesste)
        L.append("  ---- VERTEILUNG DES GROESSTEN D-M-D-WINKELS ----")
        L.append("     (damit die Schwelle nachpruefbar ist, nicht geglaubt)")
        L.append("     p10 %.0f · p25 %.0f · MEDIAN %.0f · p75 %.0f · p90 %.0f Grad"
                 % (groesste[n // 10], groesste[n // 4], groesste[n // 2],
                    groesste[3 * n // 4], groesste[9 * n // 10]))
        for lo, hi in ((90, 110), (110, 130), (130, 150), (150, 165), (165, 181)):
            c = sum(1 for x in groesste if lo <= x < hi)
            L.append("     %3d-%3d Grad  %5d  %s" % (lo, hi, c, _pz(c, n)))
    L.append("")
    L.append("=" * 74)
    L.append("URTEIL ZUR NUTZERTHESE")
    L.append("=" * 74)
    if ent:
        q = 100.0 * klasse["mer"] / ent
        if q >= 75:
            L.append("  ✅ DIE THESE HAELT: %.1f %% der entschiedenen Dreizaehner" % q)
            L.append("     stehen im KRISTALL meridional.")
        elif q >= 55:
            L.append("  ⚠️ TENDENZ JA, aber schwaecher als 'fast jeder': %.1f %%" % q)
        else:
            L.append("  🔴 DIE THESE HAELT NICHT: nur %.1f %% meridional." % q)
    L.append("")
    L.append("  ⚠️ WAS DAS NICHT SAGT: ob der BAU sie trifft.  Der Vergleich")
    L.append("     Bau gegen Kristall ist eine andere Messung -- diese hier legt")
    L.append("     nur fest, was die Chemie vorgibt.")
    L.append("  ⚠️ Und die Zwischenklasse gehoert mitgelesen: TMC001133 liegt mit")
    L.append("     147 und 149 Grad DARIN, ist aber chemisch meridional.  Wer die")
    L.append("     Schwelle senkt, macht die These staerker -- deshalb steht die")
    L.append("     Winkelverteilung oben.")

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
