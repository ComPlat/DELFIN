#!/usr/bin/env python3
"""reach_watch -- misst die Reichweite gebauter Mechanismen NACH und meldet ABFAELLE.

DER BEFUND, AUS DEM ES FOLGT (17.08.2026)
-----------------------------------------
``BACKBONE_REEMBED`` hatte am **01.08.** Reichweite **135/187 = 72 %** -- belegt durch
den Byte-Vergleich der beiden ``actsweep``-Arme, Datei fuer Datei (52 identisch, 135
verschieden, 0 fehlend).  Am **17.08.** meldete die Reichweitensonde auf demselben Pool
``pool_ffonly.txt`` **0/24**.  **Sechzehn Tage unbemerkt**, und das Register behauptete
bis zuletzt 72 %.

Die Sonde in ``loop.py`` hat das jedes Mal RICHTIG gemessen.  Sie hat es nur nie
aufgeschrieben.  Es gab also nichts, wogegen ein Abfall haette auffallen koennen.
**Eine Messung ohne Verlauf kann keine Regression zeigen.**

Dieses Werkzeug schliesst genau diese Luecke -- und nur sie.

WAS ES TUT
----------
Fuer jeden Schalter einer Liste ruft es ``loop.py`` mit ``LOOP_PROBE_ONLY=1``: die
Sonde baut ihre zwei Dutzend Systeme in BEIDEN Armen, vergleicht die SHA256 der
Frames, schreibt den Satz nach ``results/reach_history.jsonl`` -- und der Lauf endet
dort.  Danach vergleicht dieses Werkzeug jeden Schalter gegen SEINE EIGENE letzte
Messung und meldet, was gefallen ist.

⚠ ES BAUT NICHTS SELBST.  Konstruktion laeuft ausschliesslich ueber ``loop.py``
(Oberste Regel).  Dieses Skript ist ein Treiber und ein Vergleicher, sonst nichts.

⚠ NUR GLEICHER POOL WIRD VERGLICHEN.  Zwei Reichweiten ueber verschiedene Pools sind
nicht vergleichbar -- dieselbe Falle, an der ``crystal_scoreboard`` am 16.08. gescheitert
ist (disjunkte Nenner ergaben ein Delta, das nur von der Systemauswahl kam).  Ein
Schalter, dessen letzte Messung auf einem ANDEREN Pool lag, gilt hier als "kein
Vergleich moeglich", nicht als "unveraendert".

⚠ REICHWEITE IST NICHT QUALITAET.  Die Sonde sagt nur, WIE VIELE Systeme sich aendern,
nie ob sie besser werden.  Ein Abfall auf 0 ist trotzdem eindeutig: ein Mechanismus,
der nichts mehr aendert, kann auch nichts mehr verbessern.

BENUTZUNG
---------
    python harness/reach_watch.py --report
        nur auswerten, was schon in reach_history.jsonl steht (kostet nichts)

    python harness/reach_watch.py --flags DELFIN_FFFREE_X,DELFIN_FFFREE_Y \\
        --pool results/pool_ffonly.txt --tier side300 --mem 60G

    python harness/reach_watch.py --dark --pool results/pool_ffonly.txt
        alle in DARK_FLAGS gefuehrten dunklen Schalter nachmessen

Rueckgabe: 1, wenn ein ABFALL gefunden wurde (fuer cron/Hook verwendbar), sonst 0.
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
RESULTS = HERE.parent / "results"
HISTORY = RESULTS / "reach_history.jsonl"

# Die dunklen Schalter aus BAUSTELLEN.md §5b, die einen eigenen Mechanismus tragen.
# BEWUSST KURZ GEHALTEN: ein Waechter, der zu lange laeuft, wird abgeschaltet, und ein
# abgeschalteter Waechter ist schlechter als keiner (Regel vom 16.08., Hook #7).
DARK_FLAGS = [
    "DELFIN_FFFREE_BACKBONE_REEMBED",
    "DELFIN_FFFREE_CONF_COMPLETE",
    "DELFIN_FFFREE_TORSION_RELAX",
    "DELFIN_5L_T6_ROTAMER_DIVERSITY",
    "DELFIN_FFFREE_ME_BOND_LEN",
    "DELFIN_FFFREE_PUCKER_PLANAR",
    "DELFIN_FFFREE_STEREOCENTER_ENUM",
    "DELFIN_FFFREE_ATROPISOMER_ENUM",
]


def _read_history() -> list:
    if not HISTORY.exists():
        return []
    out = []
    for line in HISTORY.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        try:
            out.append(json.loads(line))
        except Exception:
            continue                      # eine kaputte Zeile darf den Verlauf nicht toeten
    return out


def measure_reach(flag: str, pool: str, tier: str, mem: str, probe_n: int) -> int:
    """Eine Reichweitenmessung ueber loop.py.  Gibt den Rueckgabewert von capped.sh."""
    label = "rw_" + flag.replace("DELFIN_FFFREE_", "").replace("DELFIN_", "").lower()[:24]
    env = {**os.environ,
           "LOOP_PROBE_ONLY": "1",
           "LOOP_REACH_PROBE": str(probe_n),
           "LOOP_PARALLEL": os.environ.get("LOOP_PARALLEL", "24")}
    cmd = [str(HERE.parent / "EYE" / "capped.sh"), "--tier", tier, mem, "--",
           sys.executable, str(HERE / "loop.py"),
           "--pool", pool, "--label", label, "--config", "champion",
           "--on", flag, "--off", "", "--ab"]
    print(f"[reach_watch] {flag} ...", flush=True)
    r = subprocess.run(cmd, cwd=str(HERE.parent), capture_output=True, text=True, env=env)
    for ln in (r.stdout or "").splitlines():
        if "REACH" in ln or "ABBRUCH" in ln or "PROBE_ONLY" in ln:
            print("   " + ln.strip())
    # rc=3 heisst "Reichweite null" -- das ist ein ERGEBNIS, kein Fehlschlag.  Der Satz
    # steht dann trotzdem im Verlauf, weil loop.py ihn VOR dem Abbruch schreibt.
    return r.returncode


def report_drops(history: list) -> int:
    """Je Schalter die letzten zwei Messungen AUF DEMSELBEN POOL vergleichen."""
    by_key = defaultdict(list)
    for rec in history:
        by_key[(rec.get("flag"), rec.get("pool"))].append(rec)

    drops, single, cross = [], [], []
    seen_flags = defaultdict(set)
    n_stable = 0
    for (flag, pool), recs in by_key.items():
        seen_flags[flag].add(pool)
        recs.sort(key=lambda r: r.get("ts", ""))
        if len(recs) < 2:
            single.append((flag, pool, recs[-1]))
            continue
        prev, cur = recs[-2], recs[-1]
        if cur.get("pct", 0) < prev.get("pct", 0):
            drops.append((flag, pool, prev, cur))
        else:
            n_stable += 1
    for flag, pools in seen_flags.items():
        if len(pools) > 1:
            cross.append((flag, sorted(pools)))

    print("\n=== REICHWEITEN-WAECHTER ===")
    print(f"    Verlauf: {len(history)} Saetze, {len(by_key)} (Schalter, Pool)-Paare, "
          f"{n_stable} stabil\n")

    if drops:
        print("🔴 ABGEFALLEN:")
        for flag, pool, prev, cur in sorted(drops, key=lambda x: x[3].get("pct", 0)):
            print(f"    {flag}")
            print(f"      {prev.get('pct')} %  ({prev.get('ts')}, {prev.get('delfin_commit')})"
                  f"  ->  {cur.get('pct')} %  ({cur.get('ts')}, {cur.get('delfin_commit')})")
            print(f"      Pool {pool}")
            print(f"      Verdaechtiger Bereich:  git log {prev.get('delfin_commit')}.."
                  f"{cur.get('delfin_commit')}")
    else:
        print("✅ kein Abfall gegenueber der jeweils letzten Messung auf demselben Pool")

    if single:
        print(f"\n⚪ nur EINE Messung (noch kein Vergleich moeglich): {len(single)}")
        for flag, pool, rec in sorted(single):
            print(f"    {flag}  {rec.get('pct')} %  ({rec.get('ts')})")

    if cross:
        print("\n⚠ auf MEHREREN Pools gemessen -- diese Zahlen sind NICHT gegeneinander"
              " zu lesen:")
        for flag, pools in sorted(cross):
            print(f"    {flag}: {', '.join(pools)}")

    return 1 if drops else 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--flags", default="", help="Kommaliste zu messender Schalter")
    ap.add_argument("--dark", action="store_true", help="alle DARK_FLAGS messen")
    ap.add_argument("--pool", default="results/pool_ffonly.txt")
    ap.add_argument("--tier", default="side300")
    ap.add_argument("--mem", default="60G",
                    help="G-SUFFIX PFLICHT -- ein nacktes 450 heisst 450 BYTES")
    ap.add_argument("--probe-n", type=int, default=24)
    ap.add_argument("--report", action="store_true", help="nur auswerten, nichts messen")
    a = ap.parse_args()

    if a.mem[-1:].upper() not in ("G", "M", "K"):
        print(f"[reach_watch] ABBRUCH: --mem {a.mem} hat keinen Einheiten-Suffix. "
              f"Ein nacktes '450' heisst 450 BYTES, und der cgroup toetet damit selbst 'echo'.")
        return 2

    if not a.report:
        flags = [f for f in a.flags.split(",") if f] or (DARK_FLAGS if a.dark else [])
        if not flags:
            print("[reach_watch] nichts zu messen (--flags, --dark oder --report angeben)")
            return 2
        if not (HERE.parent / a.pool).exists():
            print(f"[reach_watch] ABBRUCH: Pool {a.pool} existiert nicht")
            return 2
        for i, flag in enumerate(flags, 1):
            print(f"[reach_watch] ({i}/{len(flags)})", end=" ")
            measure_reach(flag, a.pool, f"{a.tier}{i}", a.mem, a.probe_n)

    return report_drops(_read_history())


if __name__ == "__main__":
    sys.exit(main())
