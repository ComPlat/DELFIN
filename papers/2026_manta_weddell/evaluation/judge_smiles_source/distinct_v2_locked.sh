#!/usr/bin/env bash
# distinct_v2_locked.sh W TOOL... -- distinct_v2.sh for the given tools with a lock per label (mkdir
# full_v2/distinct/lock_<L>), so several runners can share one list without counting a label twice (27.11.2026).
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd); PY=$HOME/micromamba/envs/delfin/bin/python
S=$HOME/agent_workspace/ANALYSE_2026_10_20_ml_targets/skripte; WK=$H/full_v2/distinct; W=${1:?W}; shift
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
declare -A LAB=([mecobi]=canon_cmp_mecobi_s1_merged_fix1c [mecobi_norelax]=canon_cmp_mecobi_norelax_s1_merged_fix1b
  [architector]=canon_cmp_architector_s1 [architector_norelax]=canon_cmp_architector_norelax_s1
  [molsimplify]=canon_cmp_molsimplify_s1 [mace]=canon_cmp_mace_s1 [mace_ext]=canon_cmp_mace_ext_s1)
log() { echo "[$(date -Is)] $*"; }
for T in "$@"; do
  L=${LAB[$T]:?unknown tool $T}
  [ -s "$HOME/agent_workspace/MANTA2/results/smiles_v2/distinkt_fair_${L}_ccdc_.json" ] && { log "$L: done before"; continue; }
  mkdir "$WK/lock_$L" 2>/dev/null || { log "$L: locked by another runner"; continue; }
  log "$L: prep"
  "$PY" "$H/distinct_v2.py" prep "$L" "$T" || { log "$L: prep FAILED"; continue; }
  log "$L: distinkt ($W workers)"
  DK_NUR_ENDPUNKT=1 DK_MAX_FRAMES=1000 nice -n 15 ionice -c3 "$PY" "$S/distinct.py" --thr 0.40 --workers "$W" \
      --json "$WK/part_$L.json" "fair=$L,$WK/rows_$L.json,$WK/probe_$L.jsonl" > "$WK/part_$L.log" 2>&1 \
      || { log "$L: distinkt FAILED (see $WK/part_$L.log)"; continue; }
  "$PY" "$H/distinct_v2.py" splice "$L" "$T" && log "$L: recounted" || log "$L: splice FAILED"
done
log "runner fertig"
