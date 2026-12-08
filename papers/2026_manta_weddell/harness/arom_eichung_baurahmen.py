#!/usr/bin/env python
"""Die Aromatizitaets-Schwelle auf BAU-Frames eichen statt auf Kristallen.

WOZU (25.08.2026).  `verdict_aromrad6k.json` hat die Frage entschieden, die in der
Vorregistrierung als DIE Unsicherheit des Laufs benannt war:

    pyramidal_sp2         15911 (20,02 %) -> 15360 (19,45 %)   Masse 3028 -> 2837
    smiles_ccdc_regressed                     35 Systeme       <- der Preis

Das elementnormierte Kriterium ist im MITTEL besser und im EINZELFALL zu scharf.
`_arom_criterion.py:80-84` sagt selbst, warum: 0.939 heisst fuer reine Carbocyclen
**1.427 A** -- schaerfer als die alten 1.460 -- und Bau-Bindungen sind laenger als
Kristallbindungen.  Die Schwelle wurde auf 910 KRISTALLEN optimiert und dann auf
BAU-Frames angewandt.  Das ist der Fehler, nicht die Idee.

DIE ZIRKELFALLE, UND WIE SIE HIER VERMIEDEN WIRD.  Man kann die Wahrheit "dieser
Ring ist aromatisch" nicht aus der Bindungslaenge nehmen -- das ist genau die
Groesse, die geeicht werden soll.  Deshalb:

    WAHRHEIT   = PLANARITAET DES RINGES IM KRISTALL.  Eine Groesse, die mit der
                 Bindungslaenge nichts zu tun hat.  Ein aromatischer Ring ist im
                 Kristall flach; ein Cyclohexan ist es nicht.
    GEMESSEN   = mittleres d/(r_i+r_j) DESSELBEN Ringes im BAU-Frame.

Damit misst die Eichung, was sie soll: bei welcher Schwelle trennt das Verhaeltnis
auf BAU-Geometrie am besten -- mit einer Wahrheit, die der Bau nicht beeinflusst.

RINGZUORDNUNG Kristall <-> Bau ueber (Ringgroesse, sortierte Elemente).  Ist der
Fingerabdruck im Molekuel MEHRDEUTIG, wird der Ring VERWORFEN statt geraten; die
Zahl der verworfenen steht im Bericht.  Ein geratener Ring waere schlimmer als ein
fehlender: er verschoebe die Schwelle in eine unbekannte Richtung.

    python arom_eichung_baurahmen.py --archiv <dir> [--kristall <dir>] [--max N]

Kein Bau, kein Schreiben.
"""
from __future__ import annotations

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
from collections import Counter, defaultdict

_M2 = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(_M2, "weddell", "detectors"))

import numpy as np                                          # noqa: E402
import find_conformer_coverage as CPK                       # noqa: E402

_KRISTALL_VORGABE = _paper_path("quality_framework/CCDC_all/clean_v2", workspace=True)

# Cordero, dieselben vier Elemente, die die drei Aufrufer als ringfaehig zulassen.
# Ziffernweise identisch mit `_bond_decollapse._COV`, der Tabelle, auf der die
# 0.939 gemessen wurde -- sonst waere die neue Zahl nicht mit der alten vergleichbar.
_AE_COV = {"C": 0.76, "N": 0.71, "O": 0.66, "S": 1.05}

# Flachheitsschwelle der WAHRHEIT.  RMS-Abstand der Ringatome von ihrer
# Ausgleichsebene, in Angstroem.  Benzol im Kristall liegt bei ~0.01-0.02;
# ein Cyclohexan-Sessel bei ~0.23.  0.08 liegt weit in der Luecke dazwischen und
# ist damit unempfindlich gegen die genaue Wahl -- die Empfindlichkeitsprobe
# unten fuehrt 0.05 und 0.12 als Gegenprobe mit.
_AE_FLACH = 0.08


def _ae_frames(pfad):
    """Eigener stumpfer XYZ-Leser (Etikett + Atome).  Siehe pucker_schluessel_vergleich:
    ein fremder Leser, der Etiketten verschluckt, sieht wie ein Befund aus."""
    aus = []
    with open(pfad) as fh:
        z = fh.read().splitlines()
    i = 0
    while i < len(z):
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


def _ae_ringe(atome):
    """Ringe eines Frames mit dem RINGSUCHER DES AUGES -- kein Nachbau.
    Liefert je Ring (fingerabdruck, mittleres Verhaeltnis, RMS-Flachheit)."""
    P = np.array([(a[1], a[2], a[3]) for a in atome], float)
    nb = CPK._bonds_metal_aware(atome)
    aus = []
    for r in CPK._smallest_rings(nb, max_size=6):
        if len(r) not in (5, 6):
            continue
        order = CPK._order_ring(r, nb)
        if order is None:
            continue
        el = [atome[i][0] for i in order]
        if any(e not in _AE_COV for e in el):
            continue                      # nur C/N/O/S -- wie die drei Aufrufer
        # mittleres d/(r_i+r_j) ueber die RINGBINDUNGEN
        v = []
        for a in range(len(order)):
            i, j = order[a], order[(a + 1) % len(order)]
            d = float(np.linalg.norm(P[i] - P[j]))
            s = _AE_COV[atome[i][0]] + _AE_COV[atome[j][0]]
            v.append(d / s)
        # Flachheit: RMS-Abstand von der Ausgleichsebene (SVD)
        Q = P[list(order)]
        Q = Q - Q.mean(axis=0)
        try:
            _u, _s, vt = np.linalg.svd(Q)
            rms = float(np.sqrt((np.dot(Q, vt[2]) ** 2).mean()))
        except Exception:
            continue
        fp = (len(order), "".join(sorted(el)))
        aus.append((fp, sum(v) / len(v), rms))
    return aus


def main() -> int:
    archiv = sys.argv[sys.argv.index("--archiv") + 1] if "--archiv" in sys.argv else ""
    kristall = sys.argv[sys.argv.index("--kristall") + 1] if "--kristall" in sys.argv \
        else _KRISTALL_VORGABE
    nmax = int(sys.argv[sys.argv.index("--max") + 1]) if "--max" in sys.argv else 800
    if not archiv:
        print(__doc__)
        return 1

    dateien = sorted(f[:-4] for f in os.listdir(archiv) if f.endswith(".xyz"))[:nmax]
    arom_bau, nicht_bau = [], []          # Verhaeltnisse auf BAU-Frames
    arom_kri, nicht_kri = [], []          # dieselben Ringe im KRISTALL (Gegenprobe)
    klassen = []                          # (Flachheiten der Klasse, Bau-Verh., Kristall-Verh., n)
    z = Counter()

    for rc in dateien:
        kp = os.path.join(kristall, f"{rc}.xyz")
        bp = os.path.join(archiv, f"{rc}.xyz")
        if not os.path.exists(kp) or not os.path.exists(bp):
            continue
        try:
            kf = _ae_frames(kp)
            bf = _ae_frames(bp)
        except Exception:
            z["unlesbar"] += 1
            continue
        if not kf or not bf:
            continue
        z["systeme"] += 1
        kringe = _ae_ringe(kf[0][1])
        z["ringe_kristall"] += len(kringe)

        # ⚠ ERSTER ENTWURF SCHEITERTE AN DER ZUORDNUNG, und der Fehlschlag war
        # lehrreich: der Fingerabdruck (Groesse, sortierte Elemente) ist zu grob --
        # zwei Phenylringe heissen beide "CCCCCC".  110 von 118 Ringen galten als
        # mehrdeutig, die Nicht-Aromaten-Klasse blieb LEER, es gab nichts zu eichen.
        #
        # DIE EINZELZUORDNUNG WIRD ABER GAR NICHT GEBRAUCHT.  Geeicht wird eine
        # SCHWELLE auf einer Verteilung, nicht Ring fuer Ring.  Es genuegt, dass die
        # KLASSE ein eindeutiges Etikett traegt: sind alle "CCCCCC"-Ringe des
        # Kristalls flach, ist jeder gebaute "CCCCCC"-Ring dieses Systems ein
        # Aromat -- egal welcher welcher ist.  Nur Klassen, in denen flache UND
        # gefaltete Ringe vorkommen, werden verworfen (dort waere das Etikett
        # geraten).  Das rettet die Phenylringe und bleibt trotzdem streng.
        kri_je_fp = defaultdict(list)
        for fp, v_kri, rms in kringe:
            kri_je_fp[fp].append((rms, v_kri))
        bau_je_fp = defaultdict(list)
        for _lbl, at in bf:
            for fp, v, _r in _ae_ringe(at):
                bau_je_fp[fp].append(v)

        for fp, kri in kri_je_fp.items():
            if fp not in bau_je_fp:
                z["klasse_ohne_baupendant"] += 1
                continue
            vs = sorted(bau_je_fp[fp])
            v_bau = vs[len(vs) // 2]      # Median ueber alle Frames und Ringe der Klasse
            v_kri = sorted(r[1] for r in kri)[len(kri) // 2]
            rmse = [r[0] for r in kri]
            klassen.append((tuple(rmse), v_bau, v_kri, len(kri)))
            flach = [r < _AE_FLACH for r in rmse]
            if all(flach):
                arom_bau.append(v_bau); arom_kri.append(v_kri)
                z["wahr_aromatisch"] += len(kri)
            elif not any(flach):
                nicht_bau.append(v_bau); nicht_kri.append(v_kri)
                z["wahr_nicht_arom"] += len(kri)
            else:
                z["klasse_gemischt_verworfen"] += len(kri)

    n = max(1, z["systeme"])
    print(f"\n=== {archiv} -- {z['systeme']} Systeme ===")
    for k in ("ringe_kristall", "wahr_aromatisch", "wahr_nicht_arom",
              "klasse_gemischt_verworfen", "klasse_ohne_baupendant", "unlesbar"):
        if k in z:
            print(f"  {k:<28} {z[k]:>6}")
    if not arom_bau or not nicht_bau:
        print("\n  ⛔ eine der beiden Klassen ist LEER -- keine Schwelle ableitbar.")
        return 1

    def _fehler(t, a, nn):
        se = sum(1 for x in a if x >= t) / len(a)          # Aromat verpasst
        sp = sum(1 for x in nn if x < t) / len(nn)         # Nicht-Aromat faelschlich
        return se, sp, (se + sp) / 2.0

    print(f"\n=== SCHWELLENFELD auf BAU-Frames "
          f"({len(arom_bau)} Aromaten / {len(nicht_bau)} Nicht-Aromaten) ===")
    print(f"  {'Schwelle':>9} {'Aromat verpasst':>16} {'Nicht-Ar. durch':>17} {'ausgewogen':>12}")
    best = (9.9, None)
    t = 0.900
    while t <= 0.999:
        se, sp, bal = _fehler(t, arom_bau, nicht_bau)
        marke = ""
        if abs(t - 0.939) < 1e-9:
            marke = "  <- heutige Schwelle (auf KRISTALLEN geeicht)"
        print(f"  {t:>9.3f} {se*100:>15.2f}% {sp*100:>16.2f}% {bal*100:>11.2f}%{marke}")
        if bal < best[0]:
            best = (bal, t)
        t = round(t + 0.003, 3)

    se0, sp0, bal0 = _fehler(0.939, arom_bau, nicht_bau)
    seB, spB, balB = _fehler(best[1], arom_bau, nicht_bau)
    print(f"\n  HEUTE   0.939 -> ausgewogener Fehler {bal0*100:.2f} %"
          f"  (verpasst {se0*100:.2f} %, faelschlich {sp0*100:.2f} %)")
    print(f"  OPTIMUM {best[1]:.3f} -> ausgewogener Fehler {balB*100:.2f} %"
          f"  (verpasst {seB*100:.2f} %, faelschlich {spB*100:.2f} %)")
    print(f"  In Angstroem fuer C-C: heute {0.939*2*_AE_COV['C']:.3f}, "
          f"neu {best[1]*2*_AE_COV['C']:.3f}  (alte rohe Schwelle war 1.460)")

    ak = sorted(arom_kri); ab = sorted(arom_bau)
    print(f"\n=== DIE VERSCHIEBUNG, die das Ganze verursacht ===")
    print(f"  Aromaten-Median  Kristall {ak[len(ak)//2]:.4f}   Bau {ab[len(ab)//2]:.4f}"
          f"   Differenz {ab[len(ab)//2]-ak[len(ak)//2]:+.4f}")
    print(f"  Aromaten p95     Kristall {ak[int(len(ak)*0.95)]:.4f}   "
          f"Bau {ab[int(len(ab)*0.95)]:.4f}")

    print("\n=== EMPFINDLICHKEITSPROBE der WAHRHEIT (Flachheitsschwelle) ===")
    print("  Haenge das Optimum an der willkuerlichen 0.08, stuende die ganze Eichung")
    print("  auf einer geratenen Zahl.  Dieselbe Rechnung mit vier Flachheitsschwellen:")
    print(f"  {'flach<':>8} {'n_arom':>8} {'n_nicht':>8} {'Optimum':>9} {'ausgew.':>9}")
    for fl in (0.04, 0.06, _AE_FLACH, 0.12, 0.18):
        a = [v for rmse, v, _k, _n in klassen if all(r < fl for r in rmse)]
        nn = [v for rmse, v, _k, _n in klassen if all(r >= fl for r in rmse)]
        if not a or not nn:
            print(f"  {fl:>8.2f} {len(a):>8} {len(nn):>8}      (eine Klasse leer)")
            continue
        bb = (9.9, None)
        t = 0.900
        while t <= 0.999:
            _se, _sp, bal = _fehler(t, a, nn)
            if bal < bb[0]:
                bb = (bal, t)
            t = round(t + 0.003, 3)
        print(f"  {fl:>8.2f} {len(a):>8} {len(nn):>8} {bb[1]:>9.3f} {bb[0]*100:>8.2f}%")
    print("  Liegen die Optima dicht beieinander, traegt die Zahl; streuen sie,")
    print("  ist die WAHRHEIT das Problem und keine Schwelle zu retten.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
