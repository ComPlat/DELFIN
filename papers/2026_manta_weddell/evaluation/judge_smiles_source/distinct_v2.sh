#!/usr/bin/env bash
# distinct_v2.sh [W] -- distinct clean frames on the SMILES-corrected rows for the 10 paper readings (distinct_v2.py):
# prep, distinct.py on the re-read systems only (parameters of FREEZE2_AUSWERTUNG/fair_extern.sh), splice.
# One label at a time, W processes (default 24), nice 15, ionice idle; waits while the 1-min load >= 270.
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd); PY=$HOME/micromamba/envs/delfin/bin/python
S=$HOME/agent_workspace/ANALYSE_2026_10_20_ml_targets/skripte; WK=$H/full_v2/distinct; W=${1:-24}
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p "$WK"
log() { echo "[$(date -Is)] $*"; }
for LT in canon_manta_freeze2_all:manta canon_cmp_rxembed_s1_v3b:rxembed canon_cmp_molassembler_s1_v3:molassembler \
          canon_cmp_mecobi_s1_merged_fix1c:mecobi canon_cmp_mecobi_norelax_s1_merged_fix1b:mecobi_norelax \
          canon_cmp_architector_s1:architector canon_cmp_architector_norelax_s1:architector_norelax \
          canon_cmp_molsimplify_s1:molsimplify canon_cmp_mace_s1:mace canon_cmp_mace_ext_s1:mace_ext; do
  L=${LT%%:*}; T=${LT##*:}
  # DV2_ONLY="tool tool ...": only these tools (used 27.11. to run the rest beside the long rxembed count)
  [ -n "${DV2_ONLY:-}" ] && [[ " $DV2_ONLY " != *" $T "* ]] && continue
  [ -s "$HOME/agent_workspace/MANTA2/results/smiles_v2/distinkt_fair_${L}_ccdc_.json" ] && { log "$L: done before"; continue; }
  while [ "$(cut -d. -f1 /proc/loadavg)" -ge 270 ]; do sleep 60; done
  log "$L: prep"
  "$PY" "$H/distinct_v2.py" prep "$L" "$T" || { log "$L: prep FAILED"; continue; }
  log "$L: distinkt ($W workers)"
  DK_NUR_ENDPUNKT=1 DK_MAX_FRAMES=1000 nice -n 15 ionice -c3 "$PY" "$S/distinct.py" --thr 0.40 --workers "$W" \
      --json "$WK/part_$L.json" "fair=$L,$WK/rows_$L.json,$WK/probe_$L.jsonl" > "$WK/part_$L.log" 2>&1 \
      || { log "$L: distinkt FAILED (see $WK/part_$L.log)"; continue; }
  "$PY" "$H/distinct_v2.py" splice "$L" "$T" || log "$L: splice FAILED"
done
touch "$WK/ALL.done"
log "distinct_v2 fertig"
