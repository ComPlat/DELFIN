#!/usr/bin/env python3
"""union_delta_wer_baut_besser.py -- FF-frei gegen Legacy AM SELBEN SYSTEM, per Frame.

DAS NATUERLICHE EXPERIMENT.  Unter `DELFIN_FFFREE_UNION` liefern BEIDE Bauer Frames
in dasselbe Archiv (gemessen: `archive_unioniso10k_on` traegt 2280 Systeme mit Frames
beider Bauer, `archive_unioniso10k_off` dieselben 2280 Systeme rein FF-frei).  Damit
faellt der Systemschwere-Confounder weg: dasselbe Molekuel, beide Bauer.

    FF-frei :  Zaehler/Nenner aus dem OFF-Arm  (dort baut nur FF-frei)
    Legacy  :  DIFFERENZ ON - OFF              (die Frames, die die Union HINZUFUEGT)

Die Differenzannahme wird GEPRUEFT, nicht geglaubt: je System muss die Zahl der
FF-Frames im ON-Arm (Etikett + Metall auf Index 0) der Frameszahl im OFF-Arm
entsprechen.  Systeme, bei denen die Union FF-Frames wegdedupliziert hat, werden
getrennt ausgewiesen und aus der STRENGEN Rechnung ausgeschlossen.

Leser und Bauerklassen kommen aus `bauervergleich_paarweise` -- IMPORT, keine
zweite Abschrift.

NUR LESEN.  Kein Bau, kein Auge.

    /opt/delfin311/bin/python harness/union_delta_wer_baut_besser.py [ON_LABEL OFF_LABEL]
"""
from __future__ import annotations

import os
import sys
from collections import Counter

_HIER = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HIER)

from bauervergleich_paarweise import _bauer, _zeilen                # noqa: E402

ON = sys.argv[1] if len(sys.argv) > 2 else "unioniso10k_on"
OFF = sys.argv[2] if len(sys.argv) > 2 else "unioniso10k_off"

ZAEHLER = ["n_broken_frames", "n_hard_frames", "n_decoord_frames",
           "n_duplicate_frames", "battery_failed_frames"]


def main() -> int:
    zon, zoff = _zeilen(ON), _zeilen(OFF)
    bon, boff = _bauer(ON), _bauer(OFF)

    gem = [rc for rc, v in bon.items() if 0 < v["ff_lab"] < v["n"]]
    print(f"ON  = {ON}    OFF = {OFF}")
    print(f"Systeme mit Frames BEIDER Bauer im ON-Archiv: {len(gem)}")
    mit_zeilen = [rc for rc in gem if rc in zon and rc in zoff]
    print(f"davon mit Augen-Zeile in BEIDEN Armen        : {len(mit_zeilen)}"
          f"   <- NENNER aller folgenden Zahlen")

    exakt, weniger, mehr = [], [], []
    for rc in mit_zeilen:
        ff_on = bon[rc]["ff_lab"]
        n_off = boff.get(rc, {}).get("n", 0)
        (exakt if ff_on == n_off else (weniger if ff_on < n_off else mehr)).append(rc)
    print("\n=== PRUEFUNG DER DIFFERENZANNAHME (FF-Frames im ON == Frames im OFF?) ===")
    print(f"    exakt gleich : {len(exakt):>6}   <- STRENGE Menge")
    print(f"    ON hat weniger FF-Frames (Union hat dedupliziert): {len(weniger)}")
    print(f"    ON hat mehr   FF-Frames                          : {len(mehr)}")
    if weniger:
        d = sorted(boff[rc]["n"] - bon[rc]["ff_lab"] for rc in weniger)
        print(f"      verlorene FF-Frames insgesamt: {sum(d)}  (Median je System {d[len(d)//2]})")

    # Groessenbaender: der Kappenbedarf je System, damit sichtbar wird, ob der
    # FF-freie Vorsprung MIT DER LIGANDGROESSE ZERFAELLT -- das ist die einzige
    # Extrapolation, die in das Kappenband hinein ueberhaupt zulaessig ist.
    kb = {}
    try:
        import json as _json
        from kappe_reichweite_je_schalter import _kappenbedarf
        _d = _json.load(open(os.path.join(
            os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
            "results", "kappe_reichweite_roh_n6000.json")))
        for rc, v in _d["offen"].items():
            if v.get("klasse") == "ok":
                rm, rch, rh = _kappenbedarf(v["arme"], v["pfad"])
                kb[rc] = max(rm, rch, rh)
    except Exception as e:
        print(f"\n(Kappenbedarf nicht verfuegbar: {e})")

    baender = []
    if kb:
        for lo, hi in [(0, 3), (3, 5), (5, 6), (6, 7), (7, 8), (8, 12)]:
            m = [rc for rc in exakt if rc in kb and lo < kb[rc] <= hi]
            if len(m) >= 25:
                baender.append((f"GROESSENBAND Kappenbedarf ({lo}, {hi}]", m))
        ohne = [rc for rc in exakt if rc not in kb]
        if len(ohne) >= 25:
            baender.append((f"(nicht in pool_6000, kein Groessenband)", ohne))

    for name, menge in ([("STRENG (nur exakte Differenz)", exakt),
                         ("ALLE gemischten Systeme", mit_zeilen)] + baender):
        print(f"\n=== {name}   n={len(menge)} Systeme ===")
        f_ff = sum(zoff[rc].get("n_frames") or 0 for rc in menge)
        f_on = sum(zon[rc].get("n_frames") or 0 for rc in menge)
        f_lg = f_on - f_ff
        a_ff = sum(bon[rc]["ff_lab"] for rc in menge)
        a_lg = sum(bon[rc]["n"] - bon[rc]["ff_lab"] for rc in menge)
        print(f"    Frames laut AUGE  : FF-frei {f_ff:>7}   Legacy(Delta) {f_lg:>7}")
        print(f"    Frames laut ARCHIV: FF-frei {a_ff:>7}   Legacy        {a_lg:>7}"
              f"   <- zweites Instrument")
        if f_lg <= 0:
            print("    (kein positiver Legacy-Anteil -- Rechnung entfaellt)")
            continue
        print(f"\n    {'Achse':<24}{'FF-frei':>24}{'Legacy (Delta)':>26}{'Sieger':>9}")
        for k in ZAEHLER:
            va = sum(zoff[rc].get(k) or 0 for rc in menge)
            vo = sum(zon[rc].get(k) or 0 for rc in menge)
            vd = vo - va
            qa, qd = 100.0 * va / f_ff, 100.0 * vd / f_lg
            sieger = "FF-frei" if qa < qd else ("Legacy" if qd < qa else "=")
            print(f"    {k:<24}{va:>9}/{f_ff:<7} {qa:6.2f} %"
                  f"{vd:>11}/{f_lg:<7} {qd:6.2f} %{sieger:>9}")

        print("\n    -- SYSTEMACHSEN: was aendert sich, wenn Legacy-Frames DAZUKOMMEN? --")
        for k in ("ccdc_isomer_realized", "poly_match", "ccdc_backbone_realized",
                  "topo_correct_frame", "manifold_clean", "arrangement_complete"):
            c = Counter()
            for rc in menge:
                a, b = zoff[rc].get(k), zon[rc].get(k)
                if a is None or b is None:
                    continue
                c[(bool(a), bool(b))] += 1
            n = sum(c.values())
            if not n:
                continue
            print(f"    {k:<26} n={n:<6} FF-frei allein WAHR "
                  f"{c[(True,True)]+c[(True,False)]:<6} -> mit Legacy WAHR "
                  f"{c[(True,True)]+c[(False,True)]:<6}"
                  f"  gewonnen {c[(False,True)]:<5} verloren {c[(True,False)]}")
        for k in ("poly_cshm_vs_ccdc", "ccdc_backbone_frac", "isomer_coverage_pct",
                  "n_isomers_built", "n_isomers_theory", "best_frame_gate", "frame0_rmsd"):
            paare = [(zoff[rc].get(k), zon[rc].get(k)) for rc in menge
                     if zoff[rc].get(k) is not None and zon[rc].get(k) is not None]
            if not paare:
                continue
            va = sum(p[0] for p in paare) / len(paare)
            vb = sum(p[1] for p in paare) / len(paare)
            bes = sum(1 for a, b in paare if b != a)
            print(f"    {k:<26} n={len(paare):<6} FF-frei allein {va:>9.4f}"
                  f"  -> mit Legacy {vb:>9.4f}   (veraendert: {bes})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
