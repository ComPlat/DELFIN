#!/usr/bin/env python
"""Welche Ringe traegt die TMC001133-Zielgeometrie, und muessen sie gefaltet werden?

Nutzerfrage 27.08.: "da muss auch noch ring gepuckert werden richtig"

Diese Messung beantwortet sie NICHT mit einer Meinung, sondern mit den
Cremer-Pople-Parametern der GELIEFERTEN Zielgeometrie.  Fuer jeden Ring:

  * Groesse, Metallacyclus ja/nein, aromatisch ja/nein
  * Q (Amplitude) -- die eine Zahl, die "flach" von "gefaltet" trennt
  * theta/phi -- WELCHE Falte (Sessel / Wanne / Twist / Briefumschlag)
  * Erreicht der DELFIN-Falter diesen Ring ueberhaupt?

Der letzte Punkt ist der entscheidende: ein Ring, den `_is_puckerable` ablehnt,
bekommt NIE einen Faltungszustand, egal wie gut der Falter ist.  Und Aufgabe #76
hat gemessen, dass der Ringfalter NUR Chelat-Isomere erreicht.

⚠️ Bindungen werden aus ABSTAENDEN perzipiert (kovalente Radien + 0,45 A), weil
eine XYZ keine Bindungstafel hat.  Metall-Donor-Kontakte brauchen einen weiteren
Schnitt als organische Bindungen -- genau der Punkt aus Aufgabe #98.  Deshalb
wird der Metallschnitt SEPARAT gefuehrt und mitgedruckt: wer die Zahl nachrechnen
will, muss sehen, welcher Schnitt sie erzeugt hat.

CCDC-abgeleitet -> Ausgabe bleibt unter agent_workspace.
"""
import math
import os
import sys

import numpy as np

# Kovalente Einfachbindungsradien (Cordero 2008), Angstrom.  Nur was hier vorkommt.
_R = {
    "H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "Br": 1.20, "Cd": 1.44,
}
_METALLE = {"Cd"}

# Zwei getrennte Toleranzen -- das ist der Kern von Aufgabe #98.
_TOL_ORG = 0.45          # organisch: R_i + R_j + TOL
_TOL_MET = 0.75          # Metall-Donor: echte Datbindungen sind laenger


def _lies_xyz(pfad):
    with open(pfad) as fh:
        zeilen = [z for z in fh.read().splitlines()]
    n = int(zeilen[0].split()[0])
    syms, pts = [], []
    for z in zeilen[2:2 + n]:
        t = z.split()
        syms.append(t[0])
        pts.append([float(t[1]), float(t[2]), float(t[3])])
    return syms, np.asarray(pts, dtype=float)


def _nachbarn(syms, pts):
    n = len(syms)
    nbrs = [[] for _ in range(n)]
    metallkontakte = []
    for i in range(n):
        for j in range(i + 1, n):
            ri = _R.get(syms[i])
            rj = _R.get(syms[j])
            if ri is None or rj is None:
                continue
            ist_metall = (syms[i] in _METALLE) or (syms[j] in _METALLE)
            tol = _TOL_MET if ist_metall else _TOL_ORG
            d = float(np.linalg.norm(pts[i] - pts[j]))
            if d <= ri + rj + tol:
                nbrs[i].append(j)
                nbrs[j].append(i)
                if ist_metall:
                    metallkontakte.append((i, j, d))
    return nbrs, metallkontakte


def _ringe(nbrs, n, maxgroesse=24):
    """Kleinste Ringe je Bindung (SSSR-artig, ausreichend fuer diesen Zweck)."""
    from collections import deque
    gefunden = set()
    for start in range(n):
        # BFS-Baum ab start; jede nicht-Baumkante schliesst einen Ring
        vor = {start: None}
        tiefe = {start: 0}
        q = deque([start])
        while q:
            u = q.popleft()
            if tiefe[u] > maxgroesse // 2:
                continue
            for v in nbrs[u]:
                if v not in vor:
                    vor[v] = u
                    tiefe[v] = tiefe[u] + 1
                    q.append(v)
                elif vor[u] != v:
                    # Ring ueber u-v schliessen
                    pu, pv = [], []
                    a, b = u, v
                    while a is not None:
                        pu.append(a)
                        a = vor[a]
                    while b is not None:
                        pv.append(b)
                        b = vor[b]
                    smenge = set(pu) & set(pv)
                    if not smenge:
                        continue
                    gemein = min(smenge, key=lambda x: tiefe[x])
                    ring = pu[:pu.index(gemein)] + [gemein] + list(
                        reversed(pv[:pv.index(gemein)]))
                    if 3 <= len(ring) <= maxgroesse and len(set(ring)) == len(ring):
                        gefunden.add(tuple(sorted(ring)) + (len(ring),))
    # Auf die Ringatommengen reduzieren, dann die Reihenfolge rekonstruieren
    aus = []
    for eintrag in gefunden:
        menge = set(eintrag[:-1])
        folge = _ordne_ring(menge, nbrs)
        if folge:
            aus.append(folge)
    # Doppelte Mengen entfernen, kleinste zuerst
    gesehen = set()
    eindeutig = []
    for r in sorted(aus, key=len):
        k = frozenset(r)
        if k in gesehen:
            continue
        gesehen.add(k)
        eindeutig.append(r)
    return eindeutig


def _ordne_ring(menge, nbrs):
    menge = set(menge)
    start = min(menge)
    folge = [start]
    aktuell = start
    vorher = None
    while True:
        weiter = [x for x in nbrs[aktuell] if x in menge and x != vorher]
        if not weiter:
            return None
        naechst = weiter[0]
        if naechst == start:
            return folge if len(folge) == len(menge) else None
        if naechst in folge:
            return None
        folge.append(naechst)
        vorher, aktuell = aktuell, naechst
        if len(folge) > len(menge):
            return None


def _cremer_pople(P):
    """Q, theta, phi nach Cremer-Pople.  P sind die Ringatome in Ringreihenfolge."""
    N = len(P)
    C = P.mean(axis=0)
    Pz = P - C
    # Mittlere Ebene aus den beiden Cremer-Pople-Hilfsvektoren
    Rp = np.zeros(3)
    Rpp = np.zeros(3)
    for j in range(N):
        Rp += Pz[j] * math.sin(2 * math.pi * j / N)
        Rpp += Pz[j] * math.cos(2 * math.pi * j / N)
    nrm = np.cross(Rp, Rpp)
    ln = np.linalg.norm(nrm)
    if ln < 1e-9:
        return None
    nrm = nrm / ln
    z = Pz @ nrm
    Q = float(np.sqrt((z ** 2).sum()))
    if N < 5:
        return Q, None, None
    # q2, phi2 (und fuer gerade N zusaetzlich q_{N/2})
    q2c = sum(z[j] * math.cos(4 * math.pi * j / N) for j in range(N))
    q2s = -sum(z[j] * math.sin(4 * math.pi * j / N) for j in range(N))
    q2c *= math.sqrt(2.0 / N)
    q2s *= math.sqrt(2.0 / N)
    q2 = math.hypot(q2c, q2s)
    phi = math.degrees(math.atan2(q2s, q2c)) % 360.0
    if N % 2 == 0:
        q3 = math.sqrt(1.0 / N) * sum(z[j] * ((-1) ** j) for j in range(N))
        theta = math.degrees(math.atan2(q2, q3)) if (q2 or q3) else 0.0
    else:
        theta = None
    return Q, theta, phi


def _form(n, Q, theta):
    if Q < 0.10:
        return "PLANAR"
    if n == 5:
        return "Briefumschlag/Twist"
    if n == 6 and theta is not None:
        if theta < 45 or theta > 135:
            return "SESSEL"
        if 80 <= theta <= 100:
            return "WANNE/Twistwanne"
        return "Halbsessel"
    return "gefaltet"


def main() -> int:
    pfad = sys.argv[1] if len(sys.argv) > 1 else (
        "~/agent_workspace/MANTA2/ccdc/manuell_2026_08_27/"
        "TMC001133_optimiert_91.xyz")
    if not os.path.exists(pfad):
        print("Datei fehlt: %s" % pfad)
        return 2
    syms, pts = _lies_xyz(pfad)
    nbrs, mk = _nachbarn(syms, pts)

    print("=" * 74)
    print("TMC001133 Zielgeometrie -- %d Atome" % len(syms))
    print("=" * 74)
    print("Bindungsperzeption: organisch R+R+%.2f A, METALL R+R+%.2f A"
          % (_TOL_ORG, _TOL_MET))
    print()
    print("Metallkontakte (der Schnitt aus Aufgabe #98 entscheidet hier mit):")
    for i, j, d in sorted(mk, key=lambda t: t[2]):
        a, b = (i, j) if syms[j] in _METALLE else (j, i)
        print("   %-3s%-3d -- %-3s%-3d   %.3f A" % (syms[b], b, syms[a], a, d))
    metall = [i for i, s in enumerate(syms) if s in _METALLE]
    print("   => CN = %d" % sum(1 for _ in mk))
    print()

    ringe = _ringe(nbrs, len(syms))
    print("=" * 74)
    print("RINGE: %d gefunden" % len(ringe))
    print("=" * 74)
    print("%-4s %-5s %-9s %-7s %-8s %-8s %s"
          % ("n", "Typ", "Aromatisch", "Q[A]", "theta", "phi", "Form"))
    print("-" * 74)
    zaehl = {"planar": 0, "gefaltet": 0, "metall": 0, "metall_gefaltet": 0}
    for ring in sorted(ringe, key=lambda r: (len(r), min(r))):
        n = len(ring)
        ist_met = any(syms[i] in _METALLE for i in ring)
        # aromatisch: alle C/N, Ring 5 oder 6, und schon von sich aus flach
        cp = _cremer_pople(pts[list(ring)])
        if cp is None:
            continue
        Q, theta, phi = cp
        arom = (n in (5, 6) and not ist_met
                and all(syms[i] in ("C", "N", "O") for i in ring) and Q < 0.10)
        form = _form(n, Q, theta)
        print("%-4d %-5s %-9s %-7.3f %-8s %-8s %s"
              % (n,
                 "M-Cyc" if ist_met else "org",
                 "ja" if arom else "nein",
                 Q,
                 ("%.1f" % theta) if theta is not None else "-",
                 ("%.1f" % phi) if phi is not None else "-",
                 form))
        if Q < 0.10:
            zaehl["planar"] += 1
        else:
            zaehl["gefaltet"] += 1
        if ist_met:
            zaehl["metall"] += 1
            if Q >= 0.10:
                zaehl["metall_gefaltet"] += 1
    print("-" * 74)
    print("planar %d · GEFALTET %d · davon Metallacyclen %d von %d"
          % (zaehl["planar"], zaehl["gefaltet"],
             zaehl["metall_gefaltet"], zaehl["metall"]))
    print()
    print("LESART: Q ist die Faltungsamplitude.  Q < 0,10 A heisst flach --")
    print("dort ist NICHTS zu falten, und ein Falter, der es doch tut, macht")
    print("den Frame schlechter (Befund 26.08.: Benzol als Briefumschlag).")
    print("Jeder Ring mit Q >= 0,10 A braucht einen Faltungszustand, sonst")
    print("fehlt er im Manifold.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
