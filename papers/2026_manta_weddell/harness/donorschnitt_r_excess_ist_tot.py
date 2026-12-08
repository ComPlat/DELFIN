#!/usr/bin/env python
"""Wie oft greift die "metallbewusste" Erweiterung des Donorschnitts wirklich?

AUFGABE #98.  `find_isomer_coverage._find_donors:419` rechnet

    _r_excess = max(0.0, PLY.COV.get(metall, 1.6) - 1.6)
    cut       = DONOR_CUT[donor] + _r_excess

Der Kommentar bei :413 sagt, 1,6 A sei "a typical first-row TM".  Genau das ist
zu pruefen: ist 1,6 der TYPISCHE Radius -- oder der GROESSTE?  Wenn Letzteres,
ist `_r_excess` fuer fast den ganzen Korpus konstant NULL, und der Zweig heisst
metallbewusst, ohne es zu sein (Regel 19.08.: ein Detektorname ist keine Messung).

⚠️ Die drei Tabellen sind hier WOERTLICH eingelegt statt importiert -- ein Import
von find_isomer_coverage zieht die halbe Codebasis nach und scheitert ausserhalb
des Augenlaufs.  Quellen, damit die Zahlen nachpruefbar bleiben:
    DONOR_CUT   weddell/detectors/find_isomer_coverage.py:143-152
    _COV_R      weddell/detectors/find_isomer_coverage.py:164-168
    PLY.COV     weddell/detectors/_polyhedra.py:113-121
    METALS      weddell/detectors/find_isomer_coverage.py:139-142
Aendert sich dort etwas, ist diese Messung ungueltig.
"""
import sys

# --- find_isomer_coverage.py:143-152 -----------------------------------------
DONOR_CUT = {"N": 2.40, "O": 2.30, "P": 2.70, "S": 2.70, "C": 2.55,
             "Cl": 2.80, "Br": 2.95, "I": 3.10, "F": 2.20, "Se": 2.90,
             "As": 2.90, "B": 2.55, "Si": 2.60, "Ge": 2.70, "Sb": 3.00,
             "Te": 3.05}

# --- find_isomer_coverage.py:164-168 -----------------------------------------
_COV_R = {
    "H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57,
    "Si": 1.11, "P": 1.07, "S": 1.05, "Cl": 1.02, "As": 1.19, "Se": 1.20,
    "Br": 1.20, "Ge": 1.20, "Sn": 1.39, "Sb": 1.39, "Te": 1.38, "I": 1.39,
    "Bi": 1.48, "Al": 1.21, "Ga": 1.22, "In": 1.42, "Tl": 1.45, "Pb": 1.46,
}
_DONOR_FALLBACK_TOL = 0.40

# --- _polyhedra.py:113-121 ---------------------------------------------------
COV = {
    "H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "P": 1.07, "S": 1.05,
    "Cl": 1.02, "Br": 1.20, "I": 1.39, "Se": 1.20, "As": 1.19,
    "Sc": 1.70, "Ti": 1.60, "V": 1.53, "Cr": 1.39, "Mn": 1.50, "Fe": 1.42,
    "Co": 1.38, "Ni": 1.24, "Cu": 1.32, "Zn": 1.22, "Y": 1.90, "Zr": 1.75,
    "Nb": 1.64, "Mo": 1.54, "Ru": 1.46, "Rh": 1.42, "Pd": 1.39, "Ag": 1.45,
    "Cd": 1.44, "Hf": 1.75, "Ta": 1.70, "W": 1.62, "Re": 1.51, "Os": 1.44,
    "Ir": 1.41, "Pt": 1.36, "Au": 1.36, "Hg": 1.32, "La": 2.07,
}

# --- find_isomer_coverage.py:139-142 -----------------------------------------
METALS = set("Li Na K Rb Cs Mg Ca Sr Ba Al Ga In Tl Sn Pb Bi "
             "Sc Ti V Cr Mn Fe Co Ni Cu Zn "
             "Y Zr Nb Mo Tc Ru Rh Pd Ag Cd "
             "Hf Ta W Re Os Ir Pt Au Hg "
             "La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu".split())

REF = 1.6


def main() -> int:
    metalle = sorted(METALS)
    n = len(metalle)
    print("=" * 72)
    print("Greift die metallbewusste Erweiterung?  Nenner: %d Metalle in METALS"
          % n)
    print("=" * 72)

    ohne, mit, fehlt = [], [], []
    for m in metalle:
        r = COV.get(m)
        if r is None:
            fehlt.append(m)
            r = REF
        exc = max(0.0, r - REF)
        (mit if exc > 1e-9 else ohne).append((m, r, exc))

    print("  r_excess == 0 (Erweiterung WIRKUNGSLOS)  %3d von %3d = %5.1f %%"
          % (len(ohne), n, 100.0 * len(ohne) / n))
    print("  r_excess >  0 (Erweiterung greift)       %3d von %3d = %5.1f %%"
          % (len(mit), n, 100.0 * len(mit) / n))
    print()
    if mit:
        print("  Nur diese Metalle bekommen ueberhaupt etwas dazu:")
        for m, r, e in sorted(mit, key=lambda t: -t[2]):
            print("     %-3s COV %.2f  ->  +%.2f A" % (m, r, e))
    print()
    if fehlt:
        print("  🔴 OHNE Cordero-Radius, fallen still auf 1,6 -> r_excess 0:")
        print("     %s" % " ".join(fehlt))
        lan = [x for x in fehlt if x in
               "Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu".split()]
        if lan:
            print("     ⚠️ davon %d LANTHANOIDE -- genau die Klasse, fuer die"
                  % len(lan))
            print("        die Erweiterung laut Kommentar :415 gebaut wurde.")
            print("        Nur La steht in COV; Ce bis Lu bekommen NICHTS.")
    print()

    # --- Der konkrete Fall aus der Zielgeometrie ---------------------------
    print("=" * 72)
    print("DER FALL TMC001133 -- Cd, an der Zielgeometrie des Nutzers gemessen")
    print("=" * 72)
    r_cd = COV["Cd"]
    exc_cd = max(0.0, r_cd - REF)
    faelle = [("O", 2.161), ("O", 2.163), ("N", 2.163), ("N", 2.164),
              ("N", 2.453), ("N", 2.453)]
    alt_ok = neu_ok = 0
    print("  Cd Cordero %.2f  ->  r_excess %.2f  (Cd ist KLEINER als 1,6)"
          % (r_cd, exc_cd))
    print()
    print("  %-6s %-9s %-9s %-10s %-8s %s"
          % ("Donor", "d[A]", "Schnitt", "Kandidat", "heute?", "danach?"))
    print("  " + "-" * 58)
    for sym, d in faelle:
        alt = DONOR_CUT[sym] + exc_cd
        kand = max(alt, r_cd + _COV_R[sym] + _DONOR_FALLBACK_TOL)
        a, b = d < alt, d < kand
        alt_ok += bool(a)
        neu_ok += bool(b)
        print("  %-6s %-9.3f %-9.2f %-10.2f %-8s %s"
              % (sym, d, alt, kand, "JA" if a else "NEIN",
                 "JA" if b else "NEIN"))
    print("  " + "-" * 58)
    print("  CN heute %d   CN Kandidat %d   (der Bau hat modal 6)"
          % (alt_ok, neu_ok))
    print()

    # --- Monotonie -------------------------------------------------------
    print("=" * 72)
    print("NEVER-WORSE-PRUEFUNG: schrumpft der Schnitt irgendwo?")
    print("=" * 72)
    schrumpft, gewachsen, gleich = [], [], 0
    for m in metalle:
        rm = COV.get(m)
        if rm is None:
            continue
        e = max(0.0, rm - REF)
        for dsym in sorted(DONOR_CUT):
            rd = _COV_R.get(dsym)
            if rd is None:
                continue
            alt = DONOR_CUT[dsym] + e
            kand = max(alt, rm + rd + _DONOR_FALLBACK_TOL)
            if kand < alt - 1e-9:
                schrumpft.append((m, dsym, alt, kand))
            elif kand > alt + 1e-9:
                gewachsen.append((m, dsym, kand - alt))
            else:
                gleich += 1
    ges = len(gewachsen) + len(schrumpft) + gleich
    print("  Paare (Metall x Donor) geprueft: %d" % ges)
    print("  unveraendert %d · gewachsen %d · GESCHRUMPFT %d"
          % (gleich, len(gewachsen), len(schrumpft)))
    if schrumpft:
        print("  🔴 der Kandidat ist NICHT never-worse:")
        for m, d, a, k in schrumpft[:10]:
            print("     %s-%s  %.2f -> %.2f" % (m, d, a, k))
    else:
        print("  ✅ NIRGENDS.  max(alt, neu) >= alt per Konstruktion: der")
        print("     Schnitt kann nur wachsen, verliert also nie einen Donor,")
        print("     dreht also nie ein gematchtes Kristallisomer auf 'missing'.")
    if gewachsen:
        gewachsen.sort(key=lambda t: -t[2])
        print()
        print("  Groesste Zuwaechse (dort sitzt die Wirkung):")
        for m, d, dz in gewachsen[:14]:
            print("     %-3s-%-3s  +%.2f A" % (m, d, dz))
    print()
    print("⚠️ WAS DIESE MESSUNG NICHT SAGT: ob der groessere Schnitt auch")
    print("   FALSCHE Donoren einsammelt.  Monotonie schuetzt das Isomerurteil,")
    print("   nicht die Chemie.  Das muss am Korpus gemessen werden, bevor")
    print("   irgendetwas landet.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
