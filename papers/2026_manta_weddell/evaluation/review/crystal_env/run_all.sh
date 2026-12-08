#!/usr/bin/env bash
# run_all.sh -- interpreter check, part 2 (26.11.2026): waits until the 1-min load is below 270 before each step
# (cap 290 with 16 workers), then (1) 02_nachurteil.py in the delfin env on the three Satz V task files and
# (2) the whole paired crystal floor (4365 metal + 1368 organic) in the delfin env (confirmation; the 250-crystal
# sample was identical).  Outputs under run_ccdc_full/ (_ccdc_: refcodes + crystal findings) and nachurteil_delfin/;
# log run_all.log; marker run_all.DONE.
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd)
S=$HOME/agent_workspace/BEWERTUNG_SATZ_V_2026_11_16/out
R=$HOME/agent_workspace/MANTA2/results
N=$H/nachurteil_delfin
mkdir -p "$N"
gate() { while :; do l=$(cut -d' ' -f1 /proc/loadavg); [ "${l%.*}" -lt 270 ] && break; sleep 30; done; echo "$(date -u +%T) load $l -> $1"; }
for f in pool erw kristalle; do
  gate "nachurteil $f"
  [ "$f" = kristalle ] && src=aufgaben_kristalle.jsonl || src=aufgaben_$f.jsonl
  bash "$H/nachurteil_delfin.sh" "$S/$src" "$N/urteil_${f}_delfin.jsonl" 16 > "$N/nachurteil_${f}_delfin.log" 2>&1
  echo "nachurteil $f rc=$?"
done
gate "full floor"
bash "$H/crystal_floor_delfin.sh" "$H/run_ccdc_full" "$R/pool_6000.txt" "$R/pool_org_2000.txt" delfin
date -u > "$H/run_all.DONE"
