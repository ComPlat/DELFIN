#!/usr/bin/env python
"""sp3veto6k -- GRUNDRATEN-Scan: jede Kandidatenklasse mit BEIDEN Raten.

WOZU (27.08.2026).  Am 26.08. fiel die As/Sb/Se/Te-These, weil 41,45 % des Pools
so einen Donor tragen.  Die Lehre daraus ist nicht "diese eine These war falsch",
sondern: **jedes Merkmal muss gegen den Nenner**.  Dieses Werkzeug macht das nicht
fuer eine geratene Klasse, sondern systematisch:

  * JEDES Element, das im Kristall irgendeines geaenderten Systems vorkommt
  * jedes Metall einzeln
  * Groessenklassen, Aromatenanteil, Ringzahl
  * die Etikett-Ueberlappung der beiden Arme (wieviel des Konformer-/Isomersatzes
    ueberhaupt gemeinsam ist)

Zu jedem Merkmal stehen BEIDE Raten mit Nenner und ein exaktes Binomial-p gegen
die Grundrate der Unbeschaedigten.  ⚠ Bei n=12 Geschaedigten und ueber 40 geprueften
Merkmalen ist ein p von 0,05 NICHTS -- die Bonferroni-Schwelle steht mit ausgedruckt.

Liest die Ausgaben von `sp3veto_klassenzensus.py` und `sp3veto_stoerungsgroesse.py`.

    python sp3veto_grundraten.py
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from math import comb
from typing import Dict, List, Set, Tuple

_HERE = os.path.dirname(os.path.abspath(__file__))
_R = os.path.join(os.path.dirname(_HERE), "results")


def _gr_binom_p(k: int, n: int, p: float) -> float:
    """P(X >= k) fuer X ~ Bin(n, p) -- einseitig, exakt."""
    if n == 0:
        return float("nan")
    p = min(max(p, 1e-12), 1 - 1e-12)
    return sum(comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(k, n + 1))


def _gr_line(name: str, hs: int, ns: int, hu: int, nu: int) -> Tuple[str, float]:
    ps = hs / ns if ns else float("nan")
    pu = hu / nu if nu else float("nan")
    fac = (ps / pu) if pu else (float("inf") if ps else float("nan"))
    pv = _gr_binom_p(hs, ns, pu) if ns and nu else float("nan")
    return (f"  {name:<26} {hs:>3}/{ns:<3}={ps:6.1%}   {hu:>3}/{nu:<3}={pu:6.1%}"
            f"  {fac:>6.2f}  p={pv:7.4f}"), pv


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--label", default="sp3veto6k")
    ap.add_argument("--dir", default="~/agent_workspace/"
                                     "FORENSIK_2026_08_27_sp3veto")
    a = ap.parse_args()

    with open(os.path.join(_R, f"verdict_{a.label}.json")) as fh:
        V = json.load(fh)
    nw = V["never_worse"]

    def _gr_refs(t):
        o = []
        for x in nw.get(t + "_refs") or []:
            o.append((x.get("rc") or x.get("refcode")) if isinstance(x, dict) else x)
        return [r for r in o if r]

    sieben = ["poly_lost", "poly_type_lost", "poly_cshm_regressed",
              "broken_regressed", "torn_ligand_regressed",
              "tier2_regressed", "ccdc_backbone_lost"]
    alle = [t.split("[")[0] for t in V["landing_gate"]["blocked_by"]
            if not t.startswith("historic_")]
    alle = [t for t in dict.fromkeys(alle) if t != "build_lost"]
    S7: Set[str] = {r for t in sieben for r in _gr_refs(t)}
    SALL: Set[str] = {r for t in alle for r in _gr_refs(t)}

    with open(os.path.join(a.dir, f"stoerung_{a.label}.json")) as fh:
        ST = json.load(fh)
    with open(os.path.join(a.dir, f"zensus_{a.label}.json")) as fh:
        ZE = json.load(fh)

    rcs = [r for r in sorted(ST) if ST[r].get("ok")]
    SCH = [r for r in rcs if r in S7]
    UN = [r for r in rcs if r not in SALL]
    print(f"=== {a.label}: Grundraten-Scan ===")
    print(f"  GESCHAEDIGT (7 Terme) n={len(SCH)}   UNBESCHAEDIGT n={len(UN)}")
    print(f"\n  {'Merkmal':<26} {'GESCHAEDIGT':>15}   {'UNBESCHAEDIGT':>15}"
          f"  {'Faktor':>6}  {'p':>9}")

    lines: List[Tuple[str, float]] = []

    # ---- 1) Elemente ------------------------------------------------------
    elems: Set[str] = set()
    for r in rcs:
        elems |= set(ST[r].get("k_elems") or [])
    for e in sorted(elems):
        hs = sum(1 for r in SCH if e in (ST[r].get("k_elems") or []))
        hu = sum(1 for r in UN if e in (ST[r].get("k_elems") or []))
        ns = sum(1 for r in SCH if ST[r].get("k_elems"))
        nu = sum(1 for r in UN if ST[r].get("k_elems"))
        if hs == 0 and hu == 0:
            continue
        lines.append(_gr_line(f"Element {e}", hs, ns, hu, nu))

    # ---- 2) Metall einzeln -----------------------------------------------
    mets: Set[str] = set()
    for r in rcs:
        mets |= set(ST[r].get("k_metals") or [])
    for m in sorted(mets):
        hs = sum(1 for r in SCH if m in (ST[r].get("k_metals") or []))
        hu = sum(1 for r in UN if m in (ST[r].get("k_metals") or []))
        ns = sum(1 for r in SCH if ST[r].get("k_metals") is not None)
        nu = sum(1 for r in UN if ST[r].get("k_metals") is not None)
        if hs == 0:
            continue
        lines.append(_gr_line(f"Metall {m}", hs, ns, hu, nu))

    # ---- 3) zusammengesetzte Klassen -------------------------------------
    def _pred(fn, name):
        hs = sum(1 for r in SCH if fn(r))
        hu = sum(1 for r in UN if fn(r))
        lines.append(_gr_line(name, hs, len(SCH), hu, len(UN)))

    _pred(lambda r: bool(set(ST[r].get("k_elems") or []) & {"As", "Sb", "Se", "Te"}),
          "schwerer HG-Donor")
    _pred(lambda r: bool(set(ST[r].get("k_elems") or []) & {"P", "As", "Sb", "Bi"}),
          "Pnictogen-Donor")
    _pred(lambda r: bool(set(ST[r].get("k_elems") or []) & {"S", "Se", "Te"}),
          "Chalkogen-Donor")
    _pred(lambda r: (ST[r].get("k_n_atoms") or 0) >= 80, "Kristall >= 80 Atome")
    _pred(lambda r: (ST[r].get("k_n_atoms") or 0) >= 120, "Kristall >= 120 Atome")
    _pred(lambda r: (ST[r].get("k_n_arom_rings") or 0) >= 4, ">= 4 Aromatenringe")
    _pred(lambda r: (ST[r].get("k_arom_frac") or 0) >= 0.30, "Aromatenanteil >= 30 %")
    _pred(lambda r: (ST[r].get("k_arom_frac") or 0) < 0.10, "Aromatenanteil < 10 %")
    _pred(lambda r: len(ST[r].get("k_metals") or []) >= 2, "mehrkernig")
    _pred(lambda r: (ST[r].get("n_frames_off") or 0) >= 40, ">= 40 Frames")
    _pred(lambda r: (ST[r].get("n_frames_veto_fires") or 0) == 0,
          "Verbot feuert NIE (Auslief.)")
    _pred(lambda r: (ST[r].get("n_frames_veto_fires") or 0)
          >= (ST[r].get("n_frames_off") or 1), "Verbot feuert auf ALLEN")

    def _ovl(r):
        n = ST[r].get("n_frames_off") or 0
        return (ST[r].get("n_matched_frames") or 0) / n if n else 1.0
    _pred(lambda r: _ovl(r) < 0.5, "Etikettsatz <50 % gemeinsam")
    _pred(lambda r: _ovl(r) < 0.1, "Etikettsatz <10 % gemeinsam")

    # ---- 4) Merkmale aus dem Klassenzensus (Kristallinstrument) ----------
    for k in ("K_veto_fires", "K_vetoed_fused", "K_vetoed_touching",
              "K_multi_deg4_ring", "K_comp_split", "K_newly_dragged",
              "B_comp_split", "B_multi_deg4_ring", "B_newly_dragged"):
        hs = sum(1 for r in SCH if ZE.get(r, {}).get(k))
        hu = sum(1 for r in UN if ZE.get(r, {}).get(k))
        tag = k.split("_")[0]
        ns = sum(1 for r in SCH if ZE.get(r, {}).get(f"{tag}_ok"))
        nu = sum(1 for r in UN if ZE.get(r, {}).get(f"{tag}_ok"))
        lines.append(_gr_line(f"Zensus {k}", hs, ns, hu, nu))

    for txt, _ in sorted(lines, key=lambda t: t[1]):
        print(txt)

    n_tests = len(lines)
    print(f"\n  geprueft: {n_tests} Merkmale.  Bonferroni-Schwelle"
          f" 0,05/{n_tests} = {0.05/n_tests:.5f}")
    surv = [t for t in lines if t[1] == t[1] and t[1] < 0.05 / n_tests]
    print(f"  Merkmale unter der Bonferroni-Schwelle: {len(surv)}")
    for txt, _ in surv:
        print("   " + txt.strip())
    naive = [t for t in lines if t[1] == t[1] and t[1] < 0.05]
    print(f"  Merkmale unter dem NAIVEN 0,05 (ohne Korrektur): {len(naive)}"
          f"  -- Erwartung bei reinem Zufall {n_tests*0.05:.1f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
