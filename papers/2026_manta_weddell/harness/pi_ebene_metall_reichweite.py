#!/usr/bin/env python
"""METALL AUS DER PI-EBENE: die Reichweite auf UNSEREM Pool, mit dem Auge gemessen.

ANLASS (Nutzer 27.08.2026): *"was ist mit Metall in pi-Ebene, dem Problem, dass
pi-Systeme immer so abkippen -- das muss auch noch geloest werden."*

DIE CHEMIE.  Ein sp2-Donor (Pyridin-N, Imin-N, Carboxylat-O, Phenolat-O) gibt
sein freies Elektronenpaar IN SEINER EBENE nach aussen ab.  Das Metall MUSS
darum in dieser Ebene liegen.  Kippt der Ligand, steht das Metall darueber --
ein Baufehler, den keine Bindungslaengentabelle sieht.

⚠️ NICHT ZU VERWECHSELN MIT DEM GEGENFALL.  Bei eta-Koordination (eta5-Cp,
   eta6-Aren) sitzt das Metall auf der SENKRECHTEN durch den Ringschwerpunkt --
   dort waere "Metall in der Ebene" der Fehler.  Das Auge hat dafuer einen
   eigenen, entgegengesetzten Detektor (`find_pi_coordination_geometry`, feuert
   `metal_in_pi_plane` unterhalb 0,90 A).  Ein Mechanismus, der beide Faelle
   gleich behandelt, zerstoert den einen, waehrend er den anderen repariert.
   `sp2_donor_metal_oop` schaut nur auf sigma-Donoren (N/O mit >=2 Nachbarn im
   Aromatenfenster), trifft also die richtige Haelfte.

WARUM DIESES SKRIPT.  Zwei Zahlen liegen im Baum, beide auf ANDEREN Mengen:
  * `_pi_plane_full.py:6`   89 von 930 = 9,6 % (Metall > 0,2 A aus der Ebene)
  * `find_ligand_quality:352`  gelieferter Frame 60,3 % gegen best-of 24,2 %
    -- die Aggregation verdeckt 2541 Systeme, 36,1 Prozentpunkte
Fuer eine Einreihung braucht es die Zahl auf DEM Pool, auf dem gebaut wird.

GEMESSEN MIT DEM AUGE SELBST (`find_ligand_quality.sp2_donor_metal_oop`), nicht
nachgebaut.  Der Frameleser kommt aus `spiegel_isometrie`.

BEIDE AGGREGATIONEN WERDEN GETRENNT AUSGEWIESEN -- Frame 0 (das, was geliefert
wird) und best-of (das, was das Auge heute meldet).  Genau ihre Differenz ist
die Reichweite des Augenschalters DELFIN_EYE_SP2_DONOR_V2.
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

sys.path.insert(0, _paper_path("MANTA2/weddell/detectors", workspace=True))
sys.path.insert(0, _paper_path("MANTA2/weddell", workspace=True))
sys.path.insert(0, _paper_path("MANTA2/harness", workspace=True))

try:
    from find_ligand_quality import sp2_donor_metal_oop
except Exception as exc:                                   # pragma: no cover
    print("Import des Augendetektors scheitert: %s" % exc)
    sys.exit(2)

try:
    from spiegel_isometrie import _frames
except Exception as exc:                                   # pragma: no cover
    print("Import des Frameleser scheitert: %s" % exc)
    sys.exit(2)

ARCHIV = (sys.argv[1] if len(sys.argv) > 1 else
          _paper_path("MANTA2/results/archive_mclen6k_on", workspace=True))
AUS = ("~/agent_workspace/MANTA2/results/"
       "pi_ebene_metall_reichweite.txt")
CUT_HART = 0.40      # die Schwelle des Auges (`sp2_donor_planarity`)
CUT_WEICH = 0.20     # die Schwelle, mit der _pi_plane_full seine 89 zaehlte


def main() -> int:
    if not os.path.isdir(ARCHIV):
        print("Archiv fehlt: %s" % ARCHIV)
        return 2
    dateien = sorted(f for f in os.listdir(ARCHIV) if f.endswith(".xyz"))
    n_arch = len(dateien)

    n_les = n_sp2 = 0
    f0_20 = f0_40 = best_20 = best_40 = 0
    summe_f0 = summe_best = 0.0

    for f in dateien:
        try:
            fr = _frames(os.path.join(ARCHIV, f))
        except Exception:
            continue
        if not fr:
            continue
        n_les += 1
        # Frame 0 = der GELIEFERTE Frame.
        ov0 = sp2_donor_metal_oop(fr[0][1])
        if not ov0:
            continue                                  # kein sp2-Donor -> nicht im Nenner
        n_sp2 += 1
        w0 = max(o[1] for o in ov0)
        summe_f0 += w0
        if w0 > CUT_WEICH:
            f0_20 += 1
        if w0 > CUT_HART:
            f0_40 += 1
        # best-of ueber ALLE Frames -- das ist, was das Auge heute meldet.
        wb = w0
        for _, at in fr[1:]:
            ov = sp2_donor_metal_oop(at)
            if ov:
                wb = min(wb, max(o[1] for o in ov))
        summe_best += wb
        if wb > CUT_WEICH:
            best_20 += 1
        if wb > CUT_HART:
            best_40 += 1

    def _pz(a, b):
        return "%5.2f %%" % (100.0 * a / b) if b else "  n/a"

    L = []
    L.append("=" * 74)
    L.append("METALL AUS DER SP2-DONOR-EBENE -- %s" % ARCHIV.split("/")[-1])
    L.append("=" * 74)
    L.append("  Archivdateien                %5d" % n_arch)
    L.append("  lesbar                       %5d" % n_les)
    L.append("  MIT sp2-Donor (der Nenner)   %5d   %s der lesbaren"
             % (n_sp2, _pz(n_sp2, n_les)))
    L.append("")
    if n_sp2:
        L.append("  ---- GELIEFERTER FRAME (Frame 0) ----")
        L.append("     Metall-oop Mittel          %6.3f A" % (summe_f0 / n_sp2))
        L.append("     > %.2f A                    %5d   %s"
                 % (CUT_WEICH, f0_20, _pz(f0_20, n_sp2)))
        L.append("     > %.2f A                    %5d   %s"
                 % (CUT_HART, f0_40, _pz(f0_40, n_sp2)))
        L.append("")
        L.append("  ---- BEST-OF ueber alle Frames (was das Auge HEUTE meldet) ----")
        L.append("     Metall-oop Mittel          %6.3f A" % (summe_best / n_sp2))
        L.append("     > %.2f A                    %5d   %s"
                 % (CUT_WEICH, best_20, _pz(best_20, n_sp2)))
        L.append("     > %.2f A                    %5d   %s"
                 % (CUT_HART, best_40, _pz(best_40, n_sp2)))
        L.append("")
        L.append("  ---- DIE AGGREGATIONSLUECKE ----")
        L.append("     %d - %d = %d Systeme sind ueber %.2f A und werden vom"
                 % (f0_40, best_40, f0_40 - best_40, CUT_HART))
        L.append("     best-of NICHT gemeldet   (%.1f Prozentpunkte)"
                 % (100.0 * (f0_40 - best_40) / n_sp2))
        L.append("")
        L.append("=" * 74)
        L.append("REICHWEITE, hochgerechnet auf 6000")
        L.append("=" * 74)
        h_bau = int(round(f0_20 / n_les * 6000)) if n_les else 0
        h_auge = int(round((f0_40 - best_40) / n_les * 6000)) if n_les else 0
        L.append("  BAUSCHALTER  DELFIN_FFFREE_PI_COPLANAR_FINAL  ~%d Systeme"
                 % h_bau)
        L.append("     (Metall > %.2f A aus der Ebene im gelieferten Frame)"
                 % CUT_WEICH)
        L.append("     gebaut, verdrahtet, Vorgabe AUS.  Auf 250 Champion-")
        L.append("     Systemen gemessen: Frame-0 > 0,20 A  90 -> 77.")
        L.append("  AUGENSCHALTER DELFIN_EYE_SP2_DONOR_V2         ~%d Systeme"
                 % h_auge)
        L.append("     (heute unsichtbar, weil best-of aggregiert wird)")
        L.append("")
        for name, h in (("PI_COPLANAR_FINAL", h_bau), ("SP2_DONOR_V2", h_auge)):
            L.append("  %-18s %s" % (name, "✅ ueber der Schranke 100"
                                     if h >= 100 else "🔴 unter der Schranke"))
        L.append("")
        L.append("  ⚠️ DER AUGENSCHALTER IST KEIN A/B.  Er aendert, was DERSELBE")
        L.append("     Bau bewertet -> `--revalidate SRC --label DST` zweimal")
        L.append("     ueber DASSELBE Archiv, danach `--compare`.  Niemals --ab.")
        L.append("  ⚠️ `_pi_plane_full` Stufe B NICHT einreihen: gemessen 154")
        L.append("     Treffer, best-of UNVERAENDERT -- `_movable_arm` verweigert,")
        L.append("     sobald ein zweiter Metallkontakt im beweglichen Teil liegt,")
        L.append("     und das ist beim Chelat der Normalfall.  Es hat ausserdem")
        L.append("     NULL Aufrufstellen.  Der Erstbau ist nur ausgeschaltet.")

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
