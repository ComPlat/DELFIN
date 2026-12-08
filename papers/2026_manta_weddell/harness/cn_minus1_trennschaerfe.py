#!/usr/bin/env python
"""TRENNSCHAERFE-TEST: warum fehlt dem Bau genau EIN Donor?

WOZU (23.08.2026).  Messung 1 hat ergeben: **92,9 % der Gruppe B treffen das Kristall-CN
NIE**, das CN ist dabei in 92 von 98 Faellen KONSTANT ueber den ganzen Manifold, und die
Abweichung ist zu **78 % negativ** mit dem Modus **exakt -1** (39 von 98).

Genau diese -1 war frueher die TOLERANZ des CN-Tors; sie wurde entfernt mit der Begruendung
"that tolerance is exactly the width of the defect the gate exists to catch: a DECOORDINATED
frame, missing one donor".  Ob dort ein Baufehler oder ein Messfehler steckt, entscheidet
DIESER Test -- nicht Nachdenken.

DREI ERKLAERUNGEN, und das Donormodell hat wirklich drei Wege, einen Donor zu verlieren
(`metric_coord_shape._donors`):

  (a) BAU      der Donor ist WIRKLICH abgefallen -- weit weg, kein Kandidat in Reichweite
  (b) ABSTAND  er liegt KNAPP ausserhalb `MD_FACTOR (1,65) * ideal_bond` -- in der Gasphase
               ist die M-D-Bindung gestreckt.  Der Quelltext des Auges nennt genau das:
               "If a stretched gas-phase bond genuinely falls outside the cutoff, the fix
               belongs in _metal_cns (adaptive cutoff)."
  (c) WINKEL   er besteht den Abstand, wird aber von der Kegelregel verworfen: ein Kandidat
               naeher als `_CONE_MIN` (35 Grad) an einem BEREITS akzeptierten, naeheren
               Donor gilt als abgeschattet.  In einer gestauchten Gasphasen-Geometrie kann
               ein im Kristall 60 Grad entfernter Donor darunter rutschen.

Die drei brauchen VERSCHIEDENE Reparaturen: (a) Konstruktion, (b) adaptiver Abstandsschnitt,
(c) Kegelwinkel.  Sie zu vermengen hiesse, an der falschen Stelle zu bauen.

Kein Bau, kein Schreiben -- reine Lesemessung.

    python cn_minus1_trennschaerfe.py <rows.json> <archiv-verzeichnis> [--max N]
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


import json
import os
import sys
from collections import Counter

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_M2 = os.path.dirname(_HERE)
sys.path.insert(0, os.path.join(_M2, "weddell", "detectors"))
sys.path.insert(0, os.path.join(_M2, "weddell"))

import atropisomer_sign as _FR                                  # noqa: E402
import eye as EYE                                               # noqa: E402
import metric_coord_shape as MCS                                # noqa: E402

# ⚠ NICHT selbst importieren: `bond_diff` liegt zweimal im Baum (`harness/` und
# `weddell/tools/`).  Genommen wird GENAU das Modul, das der Detektor selbst benutzt --
# sonst misst dieser Test eine andere Idealbindung als das Tor, das er erklaeren soll.
bd = MCS.bd                                                     # noqa: E402

CCDC = _paper_path("quality_framework/CCDC_all/clean_v2", workspace=True)

# ⚠ DIESE SCHWELLE ENTSCHEIDET DAS ERGEBNIS, ALSO IST SIE EIN PARAMETER (23.08.2026).
# Sie sagt, bis zu welchem Vielfachen der Idealbindung ein Heteroatom noch als "knapp
# ausserhalb des Schnitts" gilt -- also als GESTRECKTE Bindung statt als zweite Sphaere.
# Mit 2,10 (erster Entwurf) haeuften sich die Treffer bei 2,05 x ideal; das sind bei M-N
# rund 4,3 A und keine Bindung mehr.  Wer die Schwelle waehlt, waehlt die Antwort -- darum
# wird hier NICHT eine Zahl gesetzt, sondern die Empfindlichkeit ueber `--nah` gezeigt.
_NAHBEREICH = float(os.environ.get("_NAH", "1.80"))
if "--nah" in sys.argv:
    _NAHBEREICH = float(sys.argv[sys.argv.index("--nah") + 1])

# ⚠ DASSELBE FUER DIE C-REGEL.  Das Modell schneidet C/Si bei 1,25 x ideal ab, und das
# Fenster (1,25 .. 1,65) ist per Bauart die RUECKGRAT-Zone -- wer dort alles mitzaehlt,
# zaehlt genau das, was die Regel absichtlich wegwirft (gemessen: 59 von 148 streuen
# ueber 1,35-1,65, das ist Rueckgrat).  Nur ein C DICHT am Schnitt ist eine knapp
# verfehlte M-C-Bindung -- gemessen liegen 89 von 148 bei 1,25-1,30.
_C_GRENZE = float(os.environ.get("_CGR", "1.30"))
if "--cgrenze" in sys.argv:
    _C_GRENZE = float(sys.argv[sys.argv.index("--cgrenze") + 1])


def _cns(syms, P):
    try:
        return EYE._metal_cns(list(syms), np.asarray(P, float))
    except Exception:
        return None


def _warum_fehlt(syms, P, m):
    """Warum wurde ein Kandidat am Metall `m` NICHT Donor?  Gibt (n_abstand, n_winkel,
    naechstes_verhaeltnis) zurueck.

    Die Logik spiegelt `_donors` Schritt fuer Schritt -- sonst misst man eine andere Regel
    als die, die das Tor anwendet."""
    n = len(syms)
    ideal = {j: bd._ideal_bond(syms[m], syms[j]) for j in range(n) if j != m}
    # ⚠ NUR ECHTE DONORELEMENTE ALS KANDIDATEN (nachgeschaerft 23.08.).  Der erste Entwurf
    # zaehlte JEDES Nicht-H-Atom im Nahbereich -- und in einem dichten Komplex sitzt fast
    # immer ein Rueckgrat-Kohlenstoff bei 1,7 x Idealbindung.  Damit haette der Test
    # gezeigt, dass IRGENDEIN Atom nah ist, nicht dass DER FEHLENDE DONOR nah ist.  Genau
    # die Verwechslung, gegen die das Donormodell selbst seine C/Si-Sonderregel hat.
    innen, aussen, orgmet = [], [], []
    for j in range(n):
        if j == m or syms[j] == "H" or bd._is_metal(syms[j]):
            continue
        d = float(np.linalg.norm(P[j] - P[m]))
        ib = ideal.get(j) or 2.0
        r = d / ib
        if r < MCS.MD_FACTOR:
            innen.append((r, j))
            # ===== VIERTE URSACHE: DIE ENGERE C/Si-REGEL (23.08.2026) ==================
            # Das Modell laesst C/Si nur bis 1,25 x ideal als Donor gelten (gegen 1,65 fuer
            # Heteroatome), damit Rueckgrat-Kohlenstoff nicht als Donor zaehlt.  Bei einem
            # ORGANOMETALL ist die M-C-Bindung aber genau das: ein Donor.
            # TMC120375 (Os) hat zwei C bei 2,20 A -- eine normale Os-C-Bindung -- und das
            # Auge meldet CN 0.  Mein erster Test hat C/Si ganz ausgeschlossen und daraus
            # "Donor wirklich weg" gemacht.  Das ist die Kategorie, die dabei verschwand.
            if syms[j] in ("C", "Si") and 1.25 < r <= _C_GRENZE:
                orgmet.append((r, j))
        elif r < _NAHBEREICH and syms[j] not in ("C", "Si"):
            aussen.append((r, j))          # Heteroatom -- ein plausibler sigma-Donor
    innen.sort()
    # Kegelregel nachfahren: wer wird von einem NAEHEREN akzeptierten Donor abgeschattet?
    akzeptiert, abgeschattet = [], []
    for r, j in innen:
        vj = P[j] - P[m]
        nj = float(np.linalg.norm(vj))
        if nj < 1e-6:
            continue
        if syms[j] in ("C", "Si") and r > 1.25:
            continue                       # eigene Regel des Modells, kein Kegelfall
        vj = vj / nj
        schatten = False
        for a in akzeptiert:
            va = P[a] - P[m]
            va = va / (np.linalg.norm(va) + 1e-12)
            ang = np.degrees(np.arccos(np.clip(float(np.dot(vj, va)), -1.0, 1.0)))
            if ang < MCS._CONE_MIN:
                schatten = True
                break
        if schatten:
            abgeschattet.append((r, j))
        else:
            akzeptiert.append(j)
    aussen.sort()
    return (len(aussen), len(abgeschattet), (aussen[0][0] if aussen else None),
            len(orgmet), (orgmet[0][0] if orgmet else None))


def main() -> int:
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if not args:
        print(__doc__)
        return 1
    nmax = 100000
    if "--max" in sys.argv:
        nmax = int(sys.argv[sys.argv.index("--max") + 1])

    # ===== MEHRERE POOLS, ENTDOPPELT NACH REFCODE ==================================
    # Die `_off`- und `_on`-Arme desselben Laufs sind grossenteils DIESELBEN Systeme,
    # und die Pools ueberlappen auch untereinander.  Wer sie einfach addiert, zaehlt
    # dasselbe System mehrfach und meldet eine Stichprobe, die es nicht gibt.
    # Erster Treffer gewinnt; die Herkunft wird mitgezaehlt.
    B, gesehen = [], set()
    for spec in args:
        rows_path, _, arch = spec.partition(":")
        if not arch:
            print(f"  (uebersprungen, kein 'zeilen:archiv': {spec})")
            continue
        try:
            raw = json.load(open(rows_path))
        except Exception as exc:
            print(f"  (nicht lesbar: {rows_path}: {exc})")
            continue
        rows = raw if isinstance(raw, list) else raw.get("rows", [])
        neu = 0
        for r in rows:
            rc = r.get("refcode")
            if (rc in gesehen or r.get("topo_correct_frame") is not False
                    or not isinstance(r.get("n_frames"), int) or r["n_frames"] <= 0
                    or not isinstance(r.get("n_broken_frames"), int)
                    or r["n_broken_frames"] >= r["n_frames"]):
                continue
            gesehen.add(rc)
            B.append((r, arch))
            neu += 1
        print(f"  {os.path.basename(rows_path):<34} +{neu} neue B-Systeme")
    print(f"\nGruppe B, entdoppelt: {len(B)} Systeme aus {len(args)} Quellen")

    c = Counter()
    zeilen = []
    for r, arch in B[:nmax]:
        rc = r.get("refcode")
        cp, ap = os.path.join(CCDC, f"{rc}.xyz"), os.path.join(arch, f"{rc}.xyz")
        if not (os.path.exists(cp) and os.path.exists(ap)):
            continue
        try:
            cf, af = _FR._read_frames(cp), _FR._read_frames(ap)
        except Exception:
            continue
        if not cf or not af:
            continue
        ccn = _cns(cf[0][0], cf[0][1])
        if not ccn:
            continue
        fcns = [(_cns(s, P), i) for i, (s, P) in enumerate(af)]
        fcns = [(v, i) for v, i in fcns if v]
        if not fcns:
            continue
        haeufigst = Counter(v for v, _ in fcns).most_common(1)[0][0]
        delta = sum(haeufigst) - sum(ccn)
        # ===== ALLE NEGATIVEN ABWEICHUNGEN, nicht nur -1 ================================
        # Die Frage "liegt der fehlende Donor knapp draussen?" gilt fuer JEDE fehlende
        # Bindung.  Bei -2 fehlen zwei, und dann muessen ZWEI Heteroatome knapp draussen
        # liegen, damit das Instrument die ganze Abweichung erklaert -- eines reicht nicht.
        # Das schaerft die Frage und vervielfacht zugleich die Stichprobe.
        if delta >= 0:
            continue
        fehlend = -delta
        c["negativ"] += 1
        # ===== DER DEFINITIONSFREIE TEST (23.08.2026) ===================================
        # Jede Fensterwahl oben verschiebt das Ergebnis -- ein Zeichen, dass das Signal
        # nicht scharf ist.  Diese Frage braucht KEIN Fenster: wo liegen die M-C-Abstaende
        # im KRISTALL, gemessen mit DEMSELBEN Idealbindungsmodell?
        #   Kristall bei r ~ 1,0-1,1 und Bau bei 1,25-1,30  -> der BAU streckt die Bindung
        #   Kristall AUCH bei 1,25-1,30                     -> die Idealbindungstabelle
        #                                                      ist fuer dieses Paar falsch
        # Ohne Atomzuordnung: der KLEINSTE M-C-Quotient je Seite genuegt fuer die Frage.
        _bidx = next(i for v, i in fcns if v == haeufigst)
        try:
            for _tag, (_s, _P) in (("kri", cf[0]), ("bau", af[_bidx])):
                _P = np.asarray(_P, float)
                _ms = [i for i in range(len(_s)) if bd._is_metal(_s[i])]
                _best = None
                for _m in _ms:
                    for _j in range(len(_s)):
                        if _j == _m or _s[_j] not in ("C", "Si"):
                            continue
                        _ib = bd._ideal_bond(_s[_m], _s[_j]) or 2.0
                        _r = float(np.linalg.norm(_P[_j] - _P[_m])) / _ib
                        if _best is None or _r < _best:
                            _best = _r
                if _best is not None and _best < 2.0:
                    c["MC_%s_bis_%.2f" % (_tag, round(_best * 20) / 20)] += 1
        except Exception:
            pass
        c["fehlend_%d" % min(6, fehlend)] += 1
        if fehlend == 1:
            c["minus1"] += 1
        idx = next(i for v, i in fcns if v == haeufigst)
        syms, P = af[idx]
        P = np.asarray(P, float)
        metals = [i for i in range(len(syms)) if bd._is_metal(syms[i])]
        n_ab, n_wi, naechst, n_om, om_r = 0, 0, None, 0, None
        for m in metals:
            a, w, nx, om, omr = _warum_fehlt(list(syms), P, m)
            n_ab += a
            n_wi += w
            n_om += om
            if nx is not None and (naechst is None or nx < naechst):
                naechst = nx
            if omr is not None and (om_r is None or omr < om_r):
                om_r = omr
        # Die Abweichung ist nur dann VOLLSTAENDIG durch das Instrument erklaert, wenn
        # mindestens so viele plausible Donoren knapp draussen liegen wie Bindungen fehlen.
        # Reihenfolge: die ENGSTE Erklaerung zuerst, damit keine breitere sie verdeckt.
        if n_om >= fehlend:
            c["D_ORGANOMETALL_C_ueber_1_25"] += 1
            if om_r is not None:
                c["orgmet_bis_%.2f" % (min(1.65, round(om_r * 20) / 20))] += 1
        elif n_wi >= fehlend:
            c["C_WINKEL_abgeschattet"] += 1
        elif n_ab >= fehlend:
            c["B_ABSTAND_knapp_draussen"] += 1
            if naechst is not None:
                c["abstand_bis_%.2f" % (min(2.1, round(naechst * 20) / 20))] += 1
        elif (n_ab + n_wi + n_om) > 0:
            c["AB_TEILWEISE_erklaert"] += 1
        else:
            c["A_BAU_donor_wirklich_weg"] += 1
        if fehlend == 1:
            if n_wi >= 1:
                c["m1_C_winkel"] += 1
            elif n_ab >= 1:
                c["m1_B_abstand"] += 1
            else:
                c["m1_A_bau"] += 1
        if len(zeilen) < 10:
            zeilen.append((rc, ccn, haeufigst, n_ab, n_wi,
                           f"{naechst:.2f}" if naechst is not None else "-"))

    print(f"\n  geprueft mit Kristall+Archiv: {c.get('geprueft', c.get('negativ', 0))}"
          f" | negative Abweichung: {c.get('negativ',0)} | davon genau -1: {c.get('minus1',0)}")
    print("  fehlende Bindungen je System: "
          + "  ".join(f"-{k.split('_')[1]}:{c[k]}" for k in sorted(x for x in c if x.startswith("fehlend_"))))
    n = max(1, c.get("negativ", 0))
    print("\n=== WORAN LIEGEN DIE FEHLENDEN BINDUNGEN? (alle negativen Abweichungen) ===")
    for k in ("A_BAU_donor_wirklich_weg", "AB_TEILWEISE_erklaert", "D_ORGANOMETALL_C_ueber_1_25",
              "B_ABSTAND_knapp_draussen", "C_WINKEL_abgeschattet"):
        print(f"  {k:<28} {c.get(k,0):>5}   ({c.get(k,0)*100.0/n:.0f} %)")
    m1 = max(1, c.get("minus1", 0))
    print(f"\n=== NUR DIE -1-FAELLE (die alte Tor-Toleranz), n={c.get('minus1',0)} ===")
    for k, lab in (("m1_A_bau", "A_BAU_donor_wirklich_weg"),
                   ("m1_B_abstand", "B_ABSTAND_knapp_draussen"),
                   ("m1_C_winkel", "C_WINKEL_abgeschattet")):
        print(f"  {lab:<28} {c.get(k,0):>5}   ({c.get(k,0)*100.0/m1:.0f} %)")
    print("\n  --- wie weit DRAUSSEN ist der naechste Kandidat (Vielfaches der Idealbindung,"
          " Schnitt liegt bei %.2f) ---" % MCS.MD_FACTOR)
    for k in sorted(x for x in c if x.startswith("abstand_bis_")):
        print(f"  {k:<28} {c[k]}")
    # ⚠ ENTSCHEIDET, OB `D` EINE ERKLAERUNG IST ODER NUR RUECKGRAT.  Das Fenster
    # (1,25 .. 1,65) ist per Bauart die RUECKGRAT-Zone der C-Regel.  Nur wenn der
    # ausgeschlossene Kohlenstoff dicht bei 1,25 liegt, ist er eine knapp verfehlte
    # M-C-Bindung; streut er ueber das ganze Fenster, zaehlt der Test genau das, was
    # die Regel absichtlich wegwirft.
    print("\n  --- wo liegt der naechste AUSGESCHLOSSENE C/Si (C-Regel schneidet bei 1,25) ---")
    for k in sorted(x for x in c if x.startswith("orgmet_bis_")):
        print(f"  {k:<28} {c[k]}")
    # ===== DER DEFINITIONSFREIE VERGLEICH ==========================================
    # Dieselbe Groesse, dieselbe Formel, einmal am KRISTALL und einmal am BAU.
    # Decken sich die Verteilungen, ist die Idealbindungstabelle das Thema.
    # Liegt der Bau systematisch hoeher, streckt die Konstruktion die Bindung.
    print("\n  --- kuerzeste M-C je System, als Vielfaches der Idealbindung ---")
    print("      r      Kristall    Bau")
    _rk = sorted({k[len("MC_kri_bis_"):] for k in c if k.startswith("MC_kri_bis_")}
                 | {k[len("MC_bau_bis_"):] for k in c if k.startswith("MC_bau_bis_")})
    for _r in _rk:
        print(f"    {_r:>6}  {c.get('MC_kri_bis_'+_r,0):>8}  {c.get('MC_bau_bis_'+_r,0):>6}")
    print("\n  refcode      Kristall -> Bau     aussen  abgeschattet  naechstes r")
    for rc, ccn, hb, a, w, nx in zeilen:
        print(f"  {rc:<12} {str(ccn):>9} -> {str(hb):<9} {a:>5} {w:>12}   {nx}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
