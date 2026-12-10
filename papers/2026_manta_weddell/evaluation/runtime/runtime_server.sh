#!/usr/bin/env bash
# runtime_server.sh [OUT] -- the runtime measurement on the SERVER (cluster down for two weeks; coordinator 26.11.2026), with
# the package of 16.11.2026 unchanged where possible: the same driver (tools/runtime_driver.py), one-system scripts, inputs,
# limits (21 600 s, MANTA 7 200 s), 144 calib systems, 48 slots, 1 thread per tool call, 5 no-op runs per block,
# two repetitions (rep 2 in reverse tool order), entry order per rep from LZ_SEED.
# Server instead of an exclusive node:
#   * the whole measurement runs under taskset on 48 logical CPUs of 48 distinct physical cores (CPU list below, 24 per
#     socket); the driver pins each slot to one of them (sched_setaffinity), its siblings are left to the machine;
#   * other jobs keep running on the machine: server/runtime_monitor.sh logs, every minute, the load, the busy share of the
#     pinned CPUs and of their SMT siblings, and the running processes by user and command (OUT/monitor.jsonl);
#   * default nice (0) for the measured processes, so that they are not slowed on purpose; nothing else is reniced.
# Interpreters as in the server smoke test (smoke/lz_smoke.sh): rxembed / Molassembler / MeCoBi = the packed env tars
# (smoke/_envs), Architector + molSimplify = micromamba bench_arch, MACE = bench_mace, MANTA = the server build
# interpreter (micromamba delfin, el9 libm) with the code of c3189ce4 (code_sig checked).  Resumable: done_rep<r>_<tool>.
set -euo pipefail
H=$(cd "$(dirname "$0")/.." && pwd); A=$HOME/agent_workspace
source "$H/config.sh"
CPUS=${LZ_CPUS:-72-95,168-191}
OUT=${1:-$H/server/out_main}; mkdir -p "$OUT"
S=$H/smoke; DPY=$HOME/micromamba/envs/delfin/bin/python
log() { echo "[$(date -Is)] $*" | tee -a "$OUT/server.log"; }
( cd "$H/envs" && sha256sum -c --quiet SHA256SUMS ) || { log "FATAL: envs/SHA256SUMS"; exit 2; }
for n in rxembed_env molassembler_env mecobi_env; do [ -x "$S/_envs/$n/bin/python" ] || { log "FATAL: $S/_envs/$n"; exit 2; }; done
C=$S/_code_${MANTA_COMMIT:0:12}
SIG=$("$DPY" "$H/tools/workers/code_sig.py" "$C"); [ "$SIG" = "$MANTA_CODE_SIG" ] || { log "FATAL: code_sig $SIG"; exit 2; }
TML=$A/ANALYSE_2026_10_20_ml_targets/v8/ml_targets_freeze_ccdc_.tsv
TRE=$A/ANALYSE_2026_10_20_ml_targets/v9/realism_table_ccdc_.json
[ "$(sha256sum < "$TML" | cut -d' ' -f1)" = "$MANTA_TABLE_ML_SHA" ] || { log "FATAL: ML table"; exit 2; }
[ "$(sha256sum < "$TRE" | cut -d' ' -f1)" = "$MANTA_TABLE_REAL_SHA" ] || { log "FATAL: realism table"; exit 2; }
cp "$H/config.sh" "$0" "$H/server/runtime_monitor.sh" "$OUT/" 2>/dev/null || true
{ lscpu; echo; uname -a; } > "$OUT/host.txt"
for p in "$S/_envs/rxembed_env/bin/python" "$S/_envs/molassembler_env/bin/python" "$S/_envs/mecobi_env/bin/python" \
         "$HOME/micromamba/envs/bench_arch/bin/python" "$HOME/micromamba/envs/bench_mace/bin/python" "$DPY"; do
    n=$(basename "$(dirname "$(dirname "$p")")"); [ -f "$OUT/versions_$n.json" ] && continue
    if [ "$p" = "$DPY" ]; then "$p" "$H/tools/runtime_versions.py" "$OUT/versions_$n.json"; else PYTHONNOUSERSITE=1 "$p" "$H/tools/runtime_versions.py" "$OUT/versions_$n.json"; fi
done
rm -f "$OUT/monitor.jsonl.stop"; setsid bash "$H/server/runtime_monitor.sh" "$OUT/monitor.jsonl" "$CPUS" &
REAL_HOME=$HOME; export HOME=$OUT/home; mkdir -p "$HOME"
export MPLCONFIGDIR=$OUT/cache/mpl NUMBA_CACHE_DIR=$OUT/cache/numba XDG_CACHE_HOME=$OUT/cache PYTHONNOUSERSITE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 TMC062651_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1 OPENMM_CPU_THREADS=1
mkdir -p "$MPLCONFIGDIR" "$NUMBA_CACHE_DIR"
read -r -a TOOLS <<< "$LZ_TOOLS"
for rep in $(seq 1 "$LZ_REPS"); do
  if [ $((rep % 2)) = 0 ]; then ORDER=(); for ((i=${#TOOLS[@]}-1; i>=0; i--)); do ORDER+=("${TOOLS[$i]}"); done; else ORDER=("${TOOLS[@]}"); fi
  log "rep $rep: ${ORDER[*]} on CPUs $CPUS"
  for t in "${ORDER[@]}"; do
    [ -e "$OUT/done_rep${rep}_$t" ] && { log "rep $rep $t schon fertig"; continue; }
    RUN=$OUT/run/rep$rep/$t; rm -rf "$RUN"; mkdir -p "$RUN"
    TT=$LZ_TIMEOUT_S; [ "$t" = manta ] && TT=$LZ_TIMEOUT_MANTA
    ARGS=(--tool "$t" --rep "$rep" --ids "$H/$LZ_IDS" --inputs "$H/inputs" --envs "$S/_envs" --pkg "$H" --run "$RUN"
          --slots "$LZ_SLOTS" --pin 1 --timeout "$TT" --seed "$LZ_SEED" --code "$C"
          --manta-config "$MANTA_CONFIG" --manta-threads "$MANTA_THREADS" --table-ml "$TML" --table-real "$TRE"
          --manta-ld-library-path "$A/ANALYSE_2026_10_12_plattform/glibc234/libm_only" --manta-userbase "$REAL_HOME/.local"
          --py-bench-env "$REAL_HOME/micromamba/envs/bench_arch/bin/python" --py-mace-env "$REAL_HOME/micromamba/envs/bench_mace/bin/python"
          --py-manta-env "$DPY"
          --in-manta "${LZ_IN_MANTA#inputs/}" --in-specs "${LZ_IN_SPECS#inputs/}" --in-rxembed "${LZ_IN_RXEMBED#inputs/}"
          --in-molassembler "${LZ_IN_MOLASSEMBLER#inputs/}" --in-mecobi "${LZ_IN_MECOBI#inputs/}")
    log "rep $rep $t: no-op x$LZ_NOOP_N"
    taskset -c "$CPUS" "$DPY" "$H/tools/runtime_driver.py" "${ARGS[@]}" --status "$OUT/noop_rep$rep.jsonl" --noop "$LZ_NOOP_N"
    log "rep $rep $t: systems"
    rc=0; taskset -c "$CPUS" "$DPY" "$H/tools/runtime_driver.py" "${ARGS[@]}" --status "$OUT/status_rep$rep.jsonl" || rc=$?
    tar -cf "$OUT/archive_rep${rep}_$t.tar" -C "$RUN" . && rm -rf "$RUN"
    [ "$rc" = 0 ] || { log "FATAL lz_driver $t rep $rep rc=$rc"; touch "$OUT/monitor.jsonl.stop"; exit 2; }
    touch "$OUT/done_rep${rep}_$t"; log "rep $rep $t fertig"
  done
done
touch "$OUT/monitor.jsonl.stop" "$OUT/FERTIG"
log "measurement done"
