#!/usr/bin/env python3
"""zweiter_block_bericht.py -- die Aufschluesselung der 1243 als EINREIHBARE Achsen.

Liest die Rohmessung von `zweiter_block_ausstiegsgrund.py` und schluesselt sie so auf,
dass jede Zeile ein VERDIKT tragen kann: Grund -> Untergrund -> Reichweite N von 6000.

Die entscheidende Feinheit: `CHELATE_EMPTY` ist KEIN Grund, sondern ein Sammelbecken.
`_fffree_chelate_isomers` hat vier stille Ausgaenge, die alle dort landen:
    (1) kappa>=4 ohne DELFIN_FFFREE_KAPPA4      -- im Champion AN, also stumm
    (2) aromatischer Donor auf TBP-5/SPY-5      -- KEIN Schalter, hartes return None
    (3) enumerate_chelate_configs leer/Ausnahme -- der POLYA-Kandidat
    (4) jedes Config einzeln verworfen          -- der SELBSTGATE-Kandidat
(3) und (4) sind hier unterscheidbar, weil die Aufzaehlung SEPARAT und ohne Geometrie
nachgerechnet wurde (`nconfigs`) und weil die `ENUMERATED`-Spur nur in (4) faellt.

NUR LESEN.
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
from collections import Counter, defaultdict

_WS = _paper_path("MANTA2", workspace=True)
ROH = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
    _WS, "results/zweiter_block_ausstiegsgrund.json")
N_POOL = 6000


def _untergrund(r):
    """Der WAHRE Ausstieg, nicht das Sammelbecken.

    ⚠ `n` ENTSCHEIDET, NICHT DER LETZTE `_scope_no`.  Die Kontrolle vom 27.08. hat es
    gezeigt: TMC101558 baute 16 Frames UND rief zweimal `_scope_no("PUCKER_TEMPLATE_ORDER")`
    -- das ist ein Geschwister-Emitter, der eine Faltungsvorlage ablehnt, nicht der
    Bauer, der das System abgibt.  Wer nur den letzten Grund liest, zaehlt ein
    gebautes System als Ausstieg.  Erst `n`, dann der Grund.
    """
    if r.get("n") == -1:
        return "ZEITUEBERSCHREITUNG_ODER_AUSNAHME"
    if (r.get("n") or 0) > 0:
        return "GEBAUT (kein Ausstieg)"
    g = r.get("grund")
    iso = r.get("iso") or {}
    if g != "CHELATE_EMPTY":
        return g
    if iso.get("ENUMERATED"):
        return "CHELATE_EMPTY/configs_alle_verworfen"
    if r.get("polya_grund") == "ENUM_LEER":
        return "CHELATE_EMPTY/enumerator_leer"
    if str(r.get("polya_grund", "")).startswith("ENUM_EXC"):
        return "CHELATE_EMPTY/enumerator_ausnahme"
    if r.get("klasse") == "KAPPA4":
        return "CHELATE_EMPTY/kappa4_stumm"
    return "CHELATE_EMPTY/stiller_ausgang"


def main() -> int:
    d = json.load(open(ROH))
    rows = d["rows"]
    N = len(rows)
    print(f"ROH   : {ROH}")
    print(f"LISTE : {d['liste']}   n = {N}   (Pool-Nenner {N_POOL})")
    print()

    print(f"=== 1. AUSSTIEGSGRUND, NENNER = {N} ===")
    print(f"{'Grund':<44}{'n':>7}{'% Block':>10}{'N von 6000':>13}")
    for g, k in Counter(_untergrund(r) for r in rows).most_common():
        print(f"  {str(g):<42}{k:>7}{100.0*k/N:>9.2f}%{k:>13}")
    print()

    print(f"=== 2. ZWEIG x UNTERGRUND, NENNER = {N} ===")
    for (a, b), k in Counter((r.get("klasse"), _untergrund(r))
                             for r in rows).most_common():
        print(f"  {str(a):<12}{str(b):<44}{k:>7}{100.0*k/N:>9.2f}%")
    print()

    print(f"=== 3. GATE-GRUENDE, SYSTEMEBENE (Nenner = {N}) ===")
    gates = defaultdict(int)
    for r in rows:
        for g in (r.get("iso") or {}):
            if g.startswith("GATE_"):
                gates[g] += 1
    print("  (Systeme, in denen dieser Gate-Grund MINDESTENS EINMAL fiel)")
    for g, k in sorted(gates.items(), key=lambda x: -x[1]):
        print(f"  {g:<44}{k:>7}{100.0*k/N:>9.2f}%")
    print()
    print("  -- Systeme, in denen NUR EIN Gate-Grund vorkam (reine Klasse) --")
    rein = Counter()
    for r in rows:
        gs = [g for g in (r.get("iso") or {}) if g.startswith("GATE_")]
        if len(gs) == 1:
            rein[gs[0]] += 1
        elif len(gs) > 1:
            rein["(gemischt)"] += 1
    for g, k in rein.most_common():
        print(f"  {g:<44}{k:>7}{100.0*k/N:>9.2f}%")
    print()

    print("=== 4. CONFIG-EBENE (Nenner = enumerierte Configs) ===")
    tot = Counter()
    for r in rows:
        tot.update(r.get("iso") or {})
    enum = tot.get("ENUMERATED", 0)
    print(f"  ENUMERATED (Summe der Configs)      {enum:>9}")
    for g in ("BUILD_NONE", "SELFGATE"):
        print(f"  {g:<36}{tot.get(g,0):>9}"
              f"{100.0*tot.get(g,0)/max(1,enum):>9.2f}% der enumerierten")
    ngate = sum(v for g, v in tot.items() if g.startswith("GATE_"))
    print(f"  GATE_* (Summe aller Gate-Urteile)   {ngate:>9}")
    for g, k in sorted(((g, v) for g, v in tot.items() if g.startswith("GATE_")),
                       key=lambda x: -x[1]):
        print(f"    {g:<34}{k:>9}{100.0*k/max(1,ngate):>9.2f}% der Gate-Urteile")
    print()

    print("=== 5. GEGENPROBE: hat der FF-freie Bauer hier IRGENDETWAS gebaut? ===")
    c = Counter()
    for r in rows:
        n = r.get("n")
        c["timeout/ausnahme" if n == -1 else ("frames>0" if n else "0 frames")] += 1
    for k, v in c.most_common():
        print(f"  {k:<30}{v:>7}{100.0*v/N:>9.2f}%")
    schlecht = [r["rc"] for r in rows if (r.get("n") or 0) > 0]
    if schlecht:
        print(f"  ⚠ {len(schlecht)} Systeme bauten hier FF-frei, im Archiv aber legacy: "
              f"{schlecht[:12]}")
    print()

    print("=== 6. GEOMETRIE x UNTERGRUND (Top 15) ===")
    for (g, u), k in Counter((r.get("geom"), _untergrund(r))
                             for r in rows).most_common(15):
        print(f"  {str(g):<32}{str(u):<44}{k:>6}")
    print()

    print("=== 7. LAUFZEIT ===")
    ts = sorted(r.get("t", 0.0) for r in rows)
    print(f"  median {ts[len(ts)//2]:.1f}s  p90 {ts[int(0.9*len(ts))]:.1f}s  "
          f"max {ts[-1]:.1f}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
