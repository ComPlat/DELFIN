#!/usr/bin/env python3
"""highcn_verdikt_entbuendeln.py -- traegt das HIGHCN-Verdikt EINE Zahl fuer ZWEI Klassen?

FRAGE (27.08.2026).  `verdict_highcn50k.json` (09.08., Pool `pool_highcn_50k.txt`,
204 gemessen) ist ein sauberes Ein-Flaggen-A/B mit einem VERNICHTENDEN Ergebnis:
capability_lost 5 / gained 0, ccdc_isomer_lost 4, poly_cshm_regressed 4,
broken_regressed 4 -- alle drei harten Tore der Doktrin feuern.

ABER: `DELFIN_FFFREE_HIGHCN` oeffnet DREI CN auf einmal ({7,8,9}), und die
Polyeder dahinter sind nicht gleich gut belegt.  Ein Verdikt ueber eine
Flagge, die drei Klassen gleichzeitig oeffnet, ist ein GEBUENDELTES Verdikt --
genau der Fehler vom 02.08.  Wenn der Schaden auf cn=9 (TTP-9, zwei freie
Parameter, `_elements.py:361`) sitzt und cn=7/8 unauffaellig sind, dann sagt
das Verdikt NICHTS ueber einen engeren Schalter.

MESSVERFAHREN.  Fuer JEDEN Refcode des HIGHCN-Pools wird unter der
Champion-Umgebung + HIGHCN=1 der von `decompose` vergebene cn gezogen (das
Instrument aus `kappe_reichweite_je_schalter.py` ueber `cn_schalter_reichweite`,
nicht nachgebaut).  Dann wird die cn-Verteilung gegen die Verlustlisten des
Verdikts gekreuzt: `capability_lost_refs`, `ccdc_isomer_lost_refs`,
`poly_cshm_regressed_refs`, `broken_regressed_refs`, `affected_refs`.

⚠ NENNER.  Jede Quote steht gegen die Zahl der Systeme DIESES cn im Pool,
nie gegen die Poolgroesse.

NUR LESEN.  Kein Bau, kein Auge, kein Schreiben ausserhalb agent_workspace.

    /opt/delfin311/bin/python harness/highcn_verdikt_entbuendeln.py [--procs N]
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

_WS = _paper_path("MANTA2", workspace=True)
sys.path.insert(0, os.path.join(_WS, "harness"))

import cn_schalter_reichweite as C                              # noqa: E402

POOL = os.path.join(_WS, "harness/pools/pool_highcn_50k.txt")
VERDICT = os.path.join(_WS, "results/verdict_highcn50k.json")

_PROCS = 12
for _i, _a in enumerate(sys.argv):
    if _a == "--procs":
        _PROCS = int(sys.argv[_i + 1])


def main() -> int:
    v = json.load(open(VERDICT))
    nw = v["never_worse"]
    zeilen = [ln.strip() for ln in open(POOL) if ln.strip() and "|" in ln]
    N = len(zeilen)
    print(f"POOL    : {os.path.basename(POOL)}   NENNER = {N}")
    print(f"VERDIKT : {os.path.basename(VERDICT)}   affected={v['affected']}"
          f"  byte_identical={v['byte_identical']}  changed={v['changed']}")

    from multiprocessing import Pool as _MP
    erg = {}
    vor = os.path.join(_WS, f"results/highcn_entbuendelt_roh_n{N}.json")
    if os.environ.get("HCE_REUSE", "1") == "1" and os.path.exists(vor):
        erg = {r: {k: tuple(v) for k, v in o.items()}
               for r, o in json.load(open(vor))["erg"].items()}
        print(f"[messlauf] WIEDERVERWENDET aus {os.path.basename(vor)} ({len(erg)} Systeme)")
    else:
        with _MP(processes=_PROCS) as p:
            for rc, out, _dt in p.imap_unordered(C._alle_paesse, zeilen, chunksize=1):
                erg[rc] = out
    print(f"[messlauf] {len(erg)} Systeme")

    # ⚠ ZUERST SICHERN, DANN AUSWERTEN.  Der erste Anlauf ist in der Auswertung
    # gestorben und hat 10 Minuten Messung mitgenommen -- eine Messung, die
    # ueberlebt, ist mehr wert als eine huebsche Tabelle, die es nicht tut.
    roh = os.path.join(_WS, f"results/highcn_entbuendelt_roh_n{len(erg)}.json")
    with open(roh, "w") as fh:
        json.dump({"pool": POOL, "n": len(erg), "verdict": VERDICT,
                   "erg": {r: {k: list(v) for k, v in o.items()} for r, o in erg.items()}},
                  fh)
    print(f"    Rohdaten gesichert -> {roh}")

    # cn unter HIGHCN=1 (P3).  Wer dort nicht zerlegt, hat keinen FF-freien cn --
    # der Bau lief legacy, und HIGHCN kann ihn nicht beruehrt haben.
    def _cn(rc, pname="P3_HIGHCN"):
        o = erg.get(rc)
        if not o:
            return "fehlt"
        k, g, det = o[pname]
        if k != "ok":
            return f"nicht_zerlegt({g or k})"
        return "cn" + (det or "?").split("|")[0]

    print(f"\n=== A  cn-VERTEILUNG des Pools unter HIGHCN=1 (NENNER {len(erg)}) ===")
    c = Counter(_cn(r) for r in erg)
    for k, n in c.most_common():
        print(f"    {k:<34} {n:>4}  ({100.0*n/len(erg):5.1f} % von {len(erg)})")

    # Champion-Kontrolle: welche waren schon OHNE HIGHCN zerlegbar?
    p0 = {r for r in erg if erg[r]["P0_champion"][0] == "ok"}
    p3 = {r for r in erg if erg[r]["P3_HIGHCN"][0] == "ok"}
    print(f"\n    im Champion zerlegbar (P0)  : {len(p0)} von {len(erg)}")
    print(f"    mit HIGHCN zerlegbar (P3)   : {len(p3)} von {len(erg)}")
    print(f"    NEU durch HIGHCN            : {len(p3 - p0)}")
    neu_cn = Counter(_cn(r) for r in (p3 - p0))
    print(f"      davon je cn: " + " ".join(f"{k}:{n}" for k, n in neu_cn.most_common()))

    # ---- Kreuztabelle Verlustliste x cn --------------------------------------
    listen = [
        ("affected", set(v.get("affected_refs") or [])),
        ("capability_lost", set(nw.get("capability_lost_refs") or [])),
        ("ccdc_isomer_lost", set(nw.get("ccdc_isomer_lost_refs") or [])),
        ("poly_cshm_regressed", set(nw.get("poly_cshm_regressed_refs") or [])),
        ("broken_regressed", set(nw.get("broken_regressed_refs") or [])),
        ("poly_lost", set(nw.get("poly_lost_refs") or [])),
        ("ccdc_arrangement_lost", set(nw.get("ccdc_arrangement_lost_refs") or [])),
        ("quality_agg_regressed", set(nw.get("quality_agg_regressed_refs") or [])),
    ]
    cns = [k for k, _ in c.most_common() if k.startswith("cn")]
    print(f"\n=== B  KREUZTABELLE: Verlustklasse x cn ===")
    print(f"    ⚠ NENNER je Spalte = Systeme dieses cn, die HIGHCN NEU zerlegt"
          f" (nur die kann HIGHCN veraendert haben)")
    kopf = "".join(f"{x:>10}" for x in cns)
    nenner = {x: sum(1 for r in (p3 - p0) if _cn(r) == x) for x in cns}
    print(f"    {'Klasse':<24}{'n':>4}{kopf}")
    print(f"    {'(NEU zerlegt je cn)':<24}{len(p3-p0):>4}"
          + "".join(f"{nenner[x]:>10}" for x in cns))
    for name, s in listen:
        row = []
        for x in cns:
            row.append(sum(1 for r in s if r in erg and _cn(r) == x))
        print(f"    {name:<24}{len(s):>4}" + "".join(f"{y:>10}" for y in row))
        fehlt = [r for r in s if r not in erg]
        if fehlt:
            print(f"        (nicht im Pool gemessen: {len(fehlt)} -> {sorted(fehlt)[:6]})")

    aus = os.path.join(_WS, f"results/highcn_entbuendelt_n{len(erg)}.json")
    with open(aus, "w") as fh:
        json.dump({"pool": POOL, "n": len(erg), "verdict": VERDICT,
                   "cn_je_ref": {r: _cn(r) for r in erg},
                   "neu_durch_highcn": sorted(p3 - p0),
                   "p0_zerlegbar": sorted(p0)}, fh)
    print(f"\nRohdaten -> {aus}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
