#!/usr/bin/env bash
# rx_t1_check.sh [RID ...] -- rxembed on one thread (LZ_RX_WORKER=rx_one_v3b_t1.py) gives the same frames as the
# threads=0 run of the server measurement (server/out_main/run/rep1/rxembed/archive, 27.11.2026, kept as it was).
# Same driver arguments as server/runtime_server.sh for the tool rxembed, one slot per system, pinned, new folder
# server/rx_t1_check/; compares each <RID>.xyz byte for byte and prints thread counts seen during the run.
set -euo pipefail
H=$(cd "$(dirname "$0")/.." && pwd); A=$HOME/agent_workspace
source "$H/config.sh"
CPUS=${LZ_CPUS:-72-95,168-191}
OUT=$H/server/rx_t1_check; mkdir -p "$OUT"
S=$H/smoke; DPY=$HOME/micromamba/envs/delfin/bin/python
REF=$H/server/out_main/run/rep1/rxembed/archive
IDS=("$@"); [ ${#IDS[@]} -eq 0 ] && IDS=(TMC016798 TMC001043 TMC092006 TMC166879 TMC135516)
printf '%s\n' "${IDS[@]}" > "$OUT/check.ids"
C=$S/_code_${MANTA_COMMIT:0:12}
TML=$A/ANALYSE_2026_10_20_ml_targets/v8/ml_targets_freeze_ccdc_.tsv
TRE=$A/ANALYSE_2026_10_20_ml_targets/v9/realism_table_ccdc_.json
REAL_HOME=$HOME; export HOME=$OUT/home; mkdir -p "$HOME"
export MPLCONFIGDIR=$OUT/cache/mpl NUMBA_CACHE_DIR=$OUT/cache/numba XDG_CACHE_HOME=$OUT/cache PYTHONNOUSERSITE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 TMC062651_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1 OPENMM_CPU_THREADS=1
export LZ_RX_WORKER=rx_one_v3b_t1.py
mkdir -p "$MPLCONFIGDIR" "$NUMBA_CACHE_DIR"
RUN=$OUT/run; rm -rf "$RUN"; mkdir -p "$RUN"; rm -f "$OUT/status.jsonl"
ARGS=(--tool rxembed --rep 1 --ids "$OUT/check.ids" --inputs "$H/inputs" --envs "$S/_envs" --pkg "$H" --run "$RUN"
      --slots "${#IDS[@]}" --pin 1 --timeout "$LZ_TIMEOUT_S" --seed "$LZ_SEED" --code "$C"
      --manta-config "$MANTA_CONFIG" --manta-threads "$MANTA_THREADS" --table-ml "$TML" --table-real "$TRE"
      --manta-ld-library-path "$A/ANALYSE_2026_10_12_plattform/glibc234/libm_only" --manta-userbase "$REAL_HOME/.local"
      --py-bench-env "$REAL_HOME/micromamba/envs/bench_arch/bin/python" --py-mace-env "$REAL_HOME/micromamba/envs/bench_mace/bin/python"
      --py-manta-env "$DPY"
      --in-manta "${LZ_IN_MANTA#inputs/}" --in-specs "${LZ_IN_SPECS#inputs/}" --in-rxembed "${LZ_IN_RXEMBED#inputs/}"
      --in-molassembler "${LZ_IN_MOLASSEMBLER#inputs/}" --in-mecobi "${LZ_IN_MECOBI#inputs/}")
( while sleep 5; do ps -eLo pid,comm,args | grep -c '[r]x_one_v3b_t1' ; done ) > "$OUT/threads.txt" 2>/dev/null &
TP=$!
taskset -c "$CPUS" "$DPY" "$H/tools/runtime_driver.py" "${ARGS[@]}" --status "$OUT/status.jsonl" || echo "driver rc=$?"
kill "$TP" 2>/dev/null || true
echo "max threads of t1 workers seen: $(sort -n "$OUT/threads.txt" | tail -1)"
same=0; diff=0
for r in "${IDS[@]}"; do
  if cmp -s "$RUN/archive/$r.xyz" "$REF/$r.xyz"; then same=$((same+1)); echo "$r identical"
  else diff=$((diff+1)); echo "$r DIFFERS ($(grep -c '' "$RUN/archive/$r.xyz" 2>/dev/null) vs $(grep -c '' "$REF/$r.xyz") lines)"; fi
done
jq -c 'select(.rid!=null) | [.rid,.status,.wall_s,.n_frames]' "$OUT/status.jsonl"
echo "identical $same, different $diff"
