#!/usr/bin/env python3
"""kappe_reichweite_feinsweep.py -- Kappensweep aus den ROHDATEN, ohne zweiten Messlauf.

Liest `results/kappe_reichweite_roh.json` (je System: Armvektor aus dem Pass mit allen
Kappen auf 100000) und rechnet die Kappenregel von `decompose.py:1007-1021` fuer JEDEN
Kappenwert nach.  Kein neuer Messlauf -- die Messung steckt schon in den Armvektoren.

⚠ DIE KAPPENREGEL WIRD IMPORTIERT, NICHT KOPIERT.  `_kappe_lehnt_ab` lebt in
`kappe_reichweite_je_schalter.py` und ist dort gegen den ECHTEN `decompose` geprueft
(2549 von 2549 `_bail`-Meldungen reproduziert).  Eine zweite Abschrift waere eine
zweite Wahrheit; die Kosten des Imports sind ein delfin-Import, einmalig.

Zusaetzlich: die EINE Abweichung zwischen Simulation und `_bail` wird namentlich
ausgeschrieben.  Eine Abweichung von eins ist kein Rundungsfehler, sondern ein Befund.

    /opt/delfin311/bin/python harness/kappe_reichweite_feinsweep.py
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

_HIER = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HIER)
_WS = _paper_path("MANTA2", workspace=True)
ROH = os.environ.get("KAPPE_ROH",
                     os.path.join(_WS, "results/kappe_reichweite_roh_n6000.json"))
LISTEN = os.path.join(_WS, "harness/_faltung_pfadanteil_listen.txt")

# ⚠ ZWEI LAEUFE, ZWEI SYSTEME UNTERSCHIED (27.08.).  Lauf 1 meldete
# LIGAND_TOO_LARGE 2549 / FRAGMENT_SPLIT_FAILED 31, Lauf 2 auf demselben Pool
# 2551 / 29 -- zwei Systeme wanderten.  `decompose` ist auf ~0,03 % des Pools
# nicht bit-deterministisch (die Fragmentspaltung ueber stk/RDKit).  Fuer die
# Verdikte unerheblich, fuer die Zahlenangabe nicht: jede Zahl hier gilt +/- 2.

from kappe_reichweite_je_schalter import _kappe_lehnt_ab, _gruppenlisten   # noqa: E402


def main() -> int:
    d = json.load(open(ROH))
    N = d["n"]
    hc0 = d["kappen_champion"]["hapto_alle"]
    mono0 = d["kappen_champion"]["mono"]
    chel0 = d["kappen_champion"]["chelat"]
    base, offen = d["base"], d["offen"]
    arme_von = {r: (v["arme"], v["pfad"]) for r, v in offen.items() if v["klasse"] == "ok"}
    faellt0 = {r for r, (a, p) in arme_von.items()
               if _kappe_lehnt_ab(a, p, hc0, mono0, chel0)}
    lst = _gruppenlisten(LISTEN)
    legacy, ffrei = lst.get("bauer_LEGACY", set()), lst.get("bauer_FFFREI", set())
    print(f"NENNER {N}   Champion-Kappen: hapto/alle {hc0}, mono {mono0}, chelat {chel0}")
    print(f"heute an der Kappe: {len(faellt0)} von {N}  ({100.0*len(faellt0)/N:.2f} %)")

    # ---- DIE EINE ABWEICHUNG -------------------------------------------------
    ltl = {r for r, v in base.items() if v[0] == "abgelehnt" and v[1] == "LIGAND_TOO_LARGE"}
    print("\n=== DIE ABWEICHUNG SIMULATION <-> _bail, namentlich ===")
    for r in sorted(faellt0 - ltl):
        print(f"    {r}: BASE meldete {base[r][1]} ({base[r][2]}), "
              f"OFFEN-Pfad={arme_von[r][1]}, Arme={arme_von[r][0]}")
    for r in sorted(ltl - faellt0):
        print(f"    UMGEKEHRT {r}: BASE LIGAND_TOO_LARGE, Simulation sagt ok")
    if not (faellt0 ^ ltl):
        print("    keine")

    # ---- FEINSWEEP EINZELN ---------------------------------------------------
    def zeile(name, hc, mo, ch):
        f = {r for r, (a, p) in arme_von.items() if _kappe_lehnt_ab(a, p, hc, mo, ch)}
        g = faellt0 - f
        print(f"    {name:<34}{len(g):>7}{100.0*len(g)/N:>9.2f}%"
              f"{len(g & legacy):>13}{len(g & ffrei):>10}")

    kopf = (f"    {'Kappe':<34}{'gewinnt':>7}{'% von ' + str(N):>10}"
            f"{'heute legacy':>13}{'heute ff':>10}")
    print("\n=== A  CHELATE_BACKBONE allein: DELFIN_FFFREE_CHELATE_HEAVY_CAP = c ===")
    print(kopf)
    for c in (9, 10, 11, 12, 13, 14, 15, 16, 18, 20, 24, 10 ** 6):
        zeile(f"chelat cap {c}" + ("  (Vorgabe des Schalters)" if c == 12 else ""),
              hc0, mono0, c)

    print("\n=== B  MONO allein: DELFIN_FFFREE_MONO_HEAVY_CAP = c  (JOINT_DECLASH ist AN,"
          " Ausgangswert 12) ===")
    print(kopf)
    for c in (13, 14, 15, 16, 17, 18, 19, 20, 22, 24, 30, 10 ** 6):
        zeile(f"mono cap {c}" + ("  (= MONO_REACH_18)" if c == 18 else ""), hc0, c, chel0)

    print("\n=== C  CONFORMER_SEATING allein: DELFIN_FFFREE_SEATING_HEAVY_CAP = c"
          "  (hebt BEIDE Armsorten UND den Hapto-Rumpf) ===")
    print(kopf)
    for c in (9, 10, 12, 14, 15, 18, 19, 20, 24, 10 ** 6):
        zeile(f"seating cap {c}" + ("  (Vorgabe des Schalters)" if c == 24 else ""),
              c, mono0, chel0)

    print("\n=== D  KOMBINATIONEN ===")
    print(kopf)
    for nm, hc, mo, ch in (("chelat 12 + mono 18", hc0, 18, 12),
                           ("chelat 12 + mono 19", hc0, 19, 12),
                           ("chelat 15 + mono 19", hc0, 19, 15),
                           ("chelat 15 + mono 24", hc0, 24, 15),
                           ("seating 24 (= alles auf 24)", 24, mono0, chel0),
                           ("chelat 24 + mono 24", hc0, 24, 24)):
        zeile(nm, hc, mo, ch)

    # ---- ADDITIVITAETSPROBE --------------------------------------------------
    print("\n=== E  SIND DIE ACHSEN ADDITIV? (Einzelsummen gegen die Kombination) ===")
    for ch, mo in ((12, 18), (12, 19), (15, 19), (24, 24)):
        a = faellt0 - {r for r, (x, p) in arme_von.items()
                       if _kappe_lehnt_ab(x, p, hc0, mono0, ch)}
        b = faellt0 - {r for r, (x, p) in arme_von.items()
                       if _kappe_lehnt_ab(x, p, hc0, mo, chel0)}
        ab = faellt0 - {r for r, (x, p) in arme_von.items()
                        if _kappe_lehnt_ab(x, p, hc0, mo, ch)}
        print(f"    chelat {ch:<3} allein {len(a):>5}  +  mono {mo:<3} allein {len(b):>5}"
              f"  =  {len(a)+len(b):>5}   |   zusammen gemessen {len(ab):>5}"
              f"   Schnittmenge {len(a & b):>4}   nur-durch-BEIDE {len(ab)-len(a | b):>4}")

    # ---- DER ABSCHLAG NACH decompose -----------------------------------------
    ok_base = {r for r, v in base.items() if v[0] == "ok"}
    print("\n=== F  DER ABSCHLAG: zerlegbar heisst NICHT FF-frei gebaut ===")
    print(f"    zerlegbar BASE            {len(ok_base):>5} von {N}")
    print(f"      davon FF-frei gebaut    {len(ok_base & ffrei):>5}")
    print(f"      davon legacy gebaut     {len(ok_base & legacy):>5}")
    print(f"      ohne Archivdatei        {len(ok_base - ffrei - legacy):>5}")
    q = len(ok_base & ffrei) / max(1, len(ok_base & (ffrei | legacy)))
    print(f"    ==> DURCHLASSQUOTE hinter decompose = {100.0*q:.1f} %"
          f"   (Nenner {len(ok_base & (ffrei | legacy))} mit Archivdatei)")
    print("    Jede 'gewinnt'-Zahl oben ist eine Zahl AN DER KAPPE, nicht am Bau.")
    print(f"    Erwartung fuer wirklich FF-frei GEBAUTE Systeme = gewinnt x {q:.3f}"
          " -- und das ist eine")
    print("    OBERGRENZE: die neu zugelassenen Liganden sind per Definition die"
          " groessten im Pool,")
    print("    also die, die das Selbstgate am ehesten verwirft.")

    # ---- WAS FUER SYSTEME ----------------------------------------------------
    print(f"\n=== G  CN-VERTEILUNG der {len(faellt0)} an der Kappe scheiternden Systeme ===")
    cnz = Counter((offen[r].get("cn_geom") or "").split("|")[0] for r in faellt0)
    for k, v in cnz.most_common():
        print(f"       cn={k:<4} {v:>6}  ({100.0*v/len(faellt0):5.2f} % von {len(faellt0)})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
