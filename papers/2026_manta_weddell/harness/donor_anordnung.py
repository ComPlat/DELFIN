#!/usr/bin/env python
"""Welche DONOR-ANORDNUNGEN enthaelt der Manifold wirklich -- cis oder trans?

WOZU (25.08.2026, User an TMC090323/TMC090321).  Beobachtung am fertigen Bau: "hier fehlt
das O-O trans und die H an den beiden N, also N-H/N-H auch trans -- die findet man
nur mit NH cis zueinander."

Etiketten wie `O-trans` oder `all-cis` stehen zwar an den Frames, aber ein Etikett
ist keine Messung -- genau daran lag der Atropisomer-Enumerator bis zum 23.08. lahm.
Dieses Werkzeug misst die Anordnung GEOMETRISCH: fuer jedes Donorpaar den Winkel
Donor-Metall-Donor.  Bei ~180 Grad stehen sie TRANS, bei ~90 Grad CIS.

WAS ES BEANTWORTET:
  1. Welche Paar-Anordnungen kommen im Manifold VOR, und in wievielen Frames?
  2. Fehlt eine, die chemisch moeglich waere?
  3. Bei H-tragenden Donoren (N-H): stehen die WASSERSTOFFE cis oder trans?
     Das ist eine ANDERE Frage als die der Donoratome -- zwei trans-staendige
     N koennen ihre H beide zur selben Seite tragen.

⚠ NENNER ZUERST.  Ohne die Zahl der Frames, in denen ein Paar ueberhaupt bewertbar
ist, sagt "0 mal trans" nichts -- es koennte auch heissen, dass der Detektor das
Paar nie gefunden hat.

Kein Bau, kein Schreiben.

    python donor_anordnung.py <datei.xyz> [--metall Mn] [--max N]
"""
from __future__ import annotations

import math
import os
import sys
from collections import Counter, defaultdict

_M2 = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(_M2, "weddell", "detectors"))

import numpy as np                                          # noqa: E402

# Kovalenzradien (Cordero) -- dieselben Zahlen wie im Bauer und im Auge.
_DA_COV = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "S": 1.05, "P": 1.07,
           "Br": 1.20, "Cl": 1.02, "F": 0.57}
_DA_TRANS = 150.0        # >= : trans
_DA_CIS = 115.0          # <  : cis (dazwischen: verzerrt, eigene Klasse)


def _da_frames(pfad, nmax=100000):
    aus = []
    with open(pfad) as fh:
        z = fh.read().splitlines()
    i = 0
    while i < len(z) and len(aus) < nmax:
        k = z[i].strip()
        if not k:
            i += 1
            continue
        try:
            n = int(k)
        except ValueError:
            i += 1
            continue
        lbl = z[i + 1].strip() if i + 1 < len(z) else ""
        at = []
        for j in range(i + 2, min(i + 2 + n, len(z))):
            t = z[j].split()
            if len(t) >= 4:
                try:
                    at.append((t[0], float(t[1]), float(t[2]), float(t[3])))
                except ValueError:
                    pass
        if len(at) == n:
            aus.append((lbl, at))
        i += 2 + n
    return aus


def _da_winkel(P, a, m, b):
    v1, v2 = P[a] - P[m], P[b] - P[m]
    n1, n2 = np.linalg.norm(v1), np.linalg.norm(v2)
    if n1 < 1e-9 or n2 < 1e-9:
        return None
    c = float(np.dot(v1, v2) / (n1 * n2))
    return math.degrees(math.acos(max(-1.0, min(1.0, c))))


def _da_klasse(w):
    if w is None:
        return "?"
    if w >= _DA_TRANS:
        return "trans"
    if w < _DA_CIS:
        return "cis"
    return "verzerrt"


def main() -> int:
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if not args:
        print(__doc__)
        return 1
    pfad = args[0]
    metall = sys.argv[sys.argv.index("--metall") + 1] if "--metall" in sys.argv else ""
    nmax = int(sys.argv[sys.argv.index("--max") + 1]) if "--max" in sys.argv else 100000

    frames = _da_frames(pfad, nmax)
    if not frames:
        print("ABBRUCH: keine Frames gelesen")
        return 1
    syms = [a[0] for a in frames[0][1]]
    if not metall:
        # das schwerste Nicht-Halogen als Metall raten, aber ANSAGEN
        kand = [s for s in set(syms) if s not in _DA_COV and s != "H"]
        metall = kand[0] if kand else ""
        print(f"  (Metall nicht angegeben -- erkannt: {metall or 'KEINES'})")
    mi = [i for i, s in enumerate(syms) if s == metall]
    if len(mi) != 1:
        print(f"ABBRUCH: {len(mi)} Metallatome gefunden, erwartet genau eines")
        return 1
    m = mi[0]

    # Donoren aus Frame 0: Nichtmetall-Nachbarn des Metalls (1,35 x Radiensumme)
    P0 = np.array([(a[1], a[2], a[3]) for a in frames[0][1]], float)
    # ⚠ ERSTER ENTWURF NAHM `d < 1.35*(r+1.40)` UND ZOG DAMIT DAS RUECKGRAT MIT HEREIN.
    # An TMC090323: sechs echte Donoren bei 2,05-2,10 A, dann eine LUECKE auf 2,88 A, wo
    # die CH2-Kohlenstoffe des Makrocyclus sitzen.  Die feste Schranke liess vier davon
    # als "Donoren" durchgehen -- und eine Anordnungstafel ueber Ruecksgrat-Kohlenstoffe
    # sagt ueber Chemie nichts.  Statt die Zahl nachzujustieren (das waere wieder eine
    # geratene Schwelle) sucht der Schnitt jetzt die GROESSTE RELATIVE LUECKE in der
    # sortierten Abstandsfolge.  Bei einer echten Koordinationssphaere ist sie gross und
    # eindeutig; ist sie es nicht, wird das ANGESAGT statt stillschweigend geschnitten.
    _kand = sorted(((float(np.linalg.norm(P0[i] - P0[m])), i) for i, s in enumerate(syms)
                    if i != m and s != "H" and s in _DA_COV), key=lambda t: t[0])[:16]
    don, _luecke = [], 0.0
    if len(_kand) >= 2:
        _bi = 0
        for _k in range(1, len(_kand)):
            _rel = _kand[_k][0] / max(_kand[_k - 1][0], 1e-9)
            if _rel > _luecke and _kand[_k - 1][0] < 3.0:
                _luecke, _bi = _rel, _k
        don = [i for _d, i in _kand[:_bi]]
        _schnitt = (_kand[_bi - 1][0] + _kand[_bi][0]) / 2.0 if _bi < len(_kand) else 0.0
        print(f"  Abstandsschnitt bei {_schnitt:.2f} A (groesste relative Luecke"
              f" {_luecke:.2f}x: {_kand[_bi-1][0]:.2f} -> {_kand[_bi][0]:.2f} A)")
        if _luecke < 1.15:
            print("  ⚠ LUECKE UNDEUTLICH (< 1,15x) -- die Donorliste ist unsicher,")
            print("    jedes Urteil darunter steht unter Vorbehalt.")
    print(f"\n=== {os.path.basename(pfad)} ===  {len(frames)} Frames, Metall {metall}"
          f" (Index {m}), {len(don)} Donoren: "
          f"{', '.join(f'{syms[i]}{i}' for i in don)}")
    if len(don) < 2:
        print("ABBRUCH: weniger als zwei Donoren erkannt")
        return 1

    # Wasserstoffe an Donoren (fuer die N-H-Frage)
    hdon = {}
    for i in don:
        hs = [j for j, s in enumerate(syms) if s == "H"
              and float(np.linalg.norm(P0[j] - P0[i])) < 1.35 * (_DA_COV["H"] + _DA_COV.get(syms[i], 0.7))]
        if hs:
            hdon[i] = hs
    print(f"  Donoren MIT Wasserstoff: "
          f"{', '.join(f'{syms[i]}{i}(+{len(h)}H)' for i, h in hdon.items()) or 'keine'}")

    # ---- Paarweise Anordnung ueber alle Frames --------------------------------
    paare = defaultdict(Counter)
    for _lbl, at in frames:
        P = np.array([(a[1], a[2], a[3]) for a in at], float)
        for x in range(len(don)):
            for y in range(x + 1, len(don)):
                a, b = don[x], don[y]
                paare[(syms[a] + str(a), syms[b] + str(b))][_da_klasse(_da_winkel(P, a, m, b))] += 1

    print(f"\n=== DONORPAARE: in wievielen der {len(frames)} Frames cis / trans? ===")
    print(f"  {'Paar':<16} {'cis':>7} {'verzerrt':>9} {'trans':>7}   Urteil")
    fehlt = []
    for k in sorted(paare):
        c = paare[k]
        name = f"{k[0]}-{k[1]}"
        u = ""
        if c["trans"] == 0 and c["cis"] > 0:
            u = "⛔ NIE trans"
            fehlt.append((name, "trans"))
        elif c["cis"] == 0 and c["trans"] > 0:
            u = "⛔ NIE cis"
            fehlt.append((name, "cis"))
        print(f"  {name:<16} {c['cis']:>7} {c['verzerrt']:>9} {c['trans']:>7}   {u}")

    # ---- Die WASSERSTOFFE an den Donoren --------------------------------------
    if len(hdon) >= 2:
        hi = sorted(hdon)
        print(f"\n=== WASSERSTOFFE an {', '.join(syms[i]+str(i) for i in hi)} ===")
        print("  Gemessen wird der Winkel H-Donor ... Donor-H ueber die Metallachse:")
        print("  stehen die H auf DERSELBEN Seite (syn) oder auf verschiedenen (anti)?")
        z = Counter()
        for _lbl, at in frames:
            P = np.array([(a[1], a[2], a[3]) for a in at], float)
            a, b = hi[0], hi[1]
            ha, hb = hdon[a][0], hdon[b][0]
            # Richtung Donor->H, projiziert auf die Ebene senkrecht zur Metallachse
            va, vb = P[ha] - P[a], P[hb] - P[b]
            na = P[a] - P[m]; nb = P[b] - P[m]
            for v, nn in ((va, na), (vb, nb)):
                if np.linalg.norm(nn) > 1e-9:
                    v -= nn * (np.dot(v, nn) / np.dot(nn, nn))
            if np.linalg.norm(va) < 1e-9 or np.linalg.norm(vb) < 1e-9:
                z["?"] += 1
                continue
            c = float(np.dot(va, vb) / (np.linalg.norm(va) * np.linalg.norm(vb)))
            z["syn (gleiche Seite)" if c > 0 else "anti (verschiedene Seiten)"] += 1
        for k, v in z.most_common():
            print(f"    {k:<30} {v:>5} Frames  ({v * 100.0 / len(frames):.1f} %)")
        if len(z) == 1:
            print("    ⛔ NUR EINE Stellung im ganzen Manifold -- die andere fehlt.")

    # ---- IST DIE FEHLENDE ANORDNUNG UEBERHAUPT MOEGLICH? ----------------------
    # Entscheidend, und ohne diese Zeile waere die Tafel oben irrefuehrend: zwei
    # Donoren, die ueber eine KURZE Kette verbunden sind, bilden mit dem Metall einen
    # Chelatring und koennen dann gar nicht trans stehen.  Ethylendiamin (N-C-C-N,
    # Pfadlaenge 3) spannt einen Fuenfring und rund 85 Grad -- 180 Grad sind
    # geometrisch ausgeschlossen, nicht bloss unerreicht.
    # Gemessen wird der kuerzeste Bindungspfad OHNE das Metall.
    nb = defaultdict(set)
    for i in range(len(syms)):
        if i == m or syms[i] == "H":
            continue
        for j in range(i + 1, len(syms)):
            if j == m or syms[j] == "H":
                continue
            ri, rj = _DA_COV.get(syms[i]), _DA_COV.get(syms[j])
            if ri is None or rj is None:
                continue
            if float(np.linalg.norm(P0[i] - P0[j])) < 1.30 * (ri + rj):
                nb[i].add(j); nb[j].add(i)

    def _pfad(a, b, tiefe=7):
        rand, gesehen = {a}, {a}
        for d in range(1, tiefe + 1):
            neu = set()
            for x in rand:
                neu |= nb[x] - gesehen
            if b in neu:
                return d
            gesehen |= neu
            rand = neu
            if not rand:
                break
        return None

    if fehlt:
        print(f"\n=== FEHLENDE ANORDNUNGEN -- und ob sie MOEGLICH waeren ===")
        for name, was in fehlt:
            a_s, b_s = name.split("-")
            a = int("".join(ch for ch in a_s if ch.isdigit()))
            b = int("".join(ch for ch in b_s if ch.isdigit()))
            p = _pfad(a, b)
            if p is not None and p <= 4:
                ring = p + 2                      # + Metall + Schluss
                print(f"  ✅ {name}: {was} fehlt ZU RECHT -- Bindungspfad {p}, also ein"
                      f" {ring}-gliedriger Chelatring.  Trans ist geometrisch ausgeschlossen.")
            elif p is not None:
                print(f"  ⛔ {name}: {was} fehlt, Bindungspfad {p} -- die Kette ist lang"
                      f" genug, die Anordnung sollte BAUBAR sein.  ECHTE LUECKE.")
            else:
                print(f"  ⚠ {name}: {was} fehlt, kein Pfad unter 7 Bindungen gefunden --"
                      f" getrennte Liganden, also sollte trans moeglich sein.  PRUEFEN.")
        print("\n  ⚠ Ein makrocyclischer Ligand kann eine Anordnung CHEMISCH ausschliessen --")
        print("    dann ist das Fehlen richtig und kein Mangel.  Zu pruefen ist, ob der")
        print("    Ring die Spannweite ueberhaupt zulaesst.  Diese Frage beantwortet das")
        print("    Werkzeug NICHT; es sagt nur, was im Manifold steht.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
