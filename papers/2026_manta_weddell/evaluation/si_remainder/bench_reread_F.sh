#!/usr/bin/env bash
# bench_reread_F.sh TIER PAR [LABEL ...] -- read bench archives with the FINAL WEDDELL version (23.11.2026), one after
# the other in one capped tier: FREEZE2_AUSWERTUNG/eye_teil.sh (complete freeze environment eye_env_RVF_null6k_b.txt
# incl. WEDDELL_ML_COLLAPSE=1).  LABEL = archive label (results/archive_<LABEL>); the reading is rows_RVBF4_<LABEL>.json
# (RVBF4 = bench, freeze version F in its final state; the earlier bench readings RVBF3 used state F3).
set -uo pipefail
TIER=${1:?tier}; PAR=${2:-24}; shift 2
R=$HOME/agent_workspace/MANTA2/results
for L in "$@"; do
  if [ -f "$R/rows_RVBF4_$L.json" ]; then echo "$L: reading exists"; continue; fi
  nice -n 10 ionice -c3 bash "$HOME/agent_workspace/FREEZE2_AUSWERTUNG/eye_teil.sh" "$L" "RVBF4_$L" "$TIER" "$PAR" 150G
  echo "$L rc=$? $(grep -c . "$R/RVBF4_$L.log") log lines; rows: $(ls "$R/rows_RVBF4_$L.json" 2>/dev/null)"
done
