#!/usr/bin/env bash
# build_preloop.sh POOL LABEL [PARALLEL] [TIER] -- analysis 2 (referee C, 29.11.2026): MANTA at the PRE-LOOP commit
# 4a7b133e9 (last first-parent commit of ComPlat/DELFIN main before day 1 = 1 July 2026; the loop's locked anchor
# "origin/main 4a7b133e", CLAUDE_MEMORY/project_manta2_campaign_2026_06_30.md), built with the SAME harness and limits
# as the frozen pool build frzdet_a (runs/frzdet_a.conf, MANTA2/harness/freeze/freeze_server_build.sh):
#   * code = git archive of 4a7b133e9 in ~/DELFIN_manta_4a7b133e9d95 (code_sig printed into the log)
#   * same loop.py (--build-only, --config champion = cli_manta._CHAMPION_FLAGS of THAT commit), same _one template
#     (quality extreme, all isomers, deterministic), inherited DELFIN_/WEDDELL_/LOOP_/EYE_/OPENBLAS_ variables removed
#   * threads/build 2, limit 7200 s, 6 GB per build, no build cache, el9-libm, OPENBLAS_CORETYPE=SkylakeX
#   * the two CSD table variables of frzdet_a are not set: the pre-loop code does not read them (grep, 29.11.)
#   * nice 15 / ionice idle (shared machine)
set -euo pipefail
POOLF=${1:?pool}; LAB=${2:?label}; PAR=${3:-30}; TIER=${4:-side2912}; MEMG=200G
M2=$HOME/agent_workspace/MANTA2
LIBM=$HOME/agent_workspace/ANALYSE_2026_10_12_plattform/glibc234/libm_only
PYBASE=$HOME/micromamba/bin/python
PYSIG=$HOME/micromamba/envs/delfin/bin/python
PKG=$HOME/agent_workspace/justus_batch/RUN_2026_10_manta
HERE=$(cd "$(dirname "$0")/.." && pwd)
COMMIT=4a7b133e9d95adc56019d3107f31f197039e3784
TREE=$HOME/DELFIN_manta_${COMMIT:0:12}
die() { echo "ERROR: $*" >&2; exit 1; }
# shellcheck disable=SC1091
source "$PKG/runs/frzdet_a.conf"      # THREADS_PER_BUILD, TIMEOUT_S, PER_BUILD_MEM_GB, CONFIG of the frozen pool build
[ "$THREADS_PER_BUILD" = 2 ] && [ "$TIMEOUT_S" = 7200 ] && [ "$PER_BUILD_MEM_GB" = 6 ] && [ "$CONFIG" = champion ] \
    || die "frzdet_a.conf limits unexpected"
[ -d "$TREE/delfin" ] || die "$TREE fehlt"
[ -f "$LIBM/libm.so.6" ] || die "el9-libm fehlt"
[ -f "$POOLF" ] || die "pool $POOLF"
[ -e "$M2/results/archive_$LAB" ] && die "results/archive_$LAB existiert"
sig=$("$PYSIG" "$PKG/tools/code_sig.py" "$TREE")
CLEAN=()
while IFS='=' read -r k _; do
    case $k in DELFIN_*|WEDDELL_*|LOOP_*|EYE_*|PYTHONHASHSEED|PYTHONSTARTUP|PYTHONPATH|OPENBLAS_*) CLEAN+=(-u "$k");; esac
done < <(env)
SETS=(DELFIN_SRC="$TREE" LOOP_THREADS_PER_BUILD="$THREADS_PER_BUILD" LOOP_PARALLEL="$PAR" LOOP_BUILD_CACHE=
      LOOP_PER_TIMEOUT="$TIMEOUT_S" LOOP_PER_BUILD_MEM_GB="$PER_BUILD_MEM_GB" OPENBLAS_CORETYPE=SkylakeX)
echo "$(date -Is) start $LAB: pool $(basename "$POOLF") ($(wc -l < "$POOLF")) PAR $PAR tier $TIER code ${COMMIT:0:12} sig $sig; env: ${SETS[*]}" >> "$HERE/a2_loop/build_preloop.log"
( cd "$M2" && nohup nice -n 15 ionice -c3 env "${CLEAN[@]}" "${SETS[@]}" bash EYE/capped.sh --tier "$TIER" "$MEMG" -- \
    env LD_LIBRARY_PATH="$LIBM" "$PYBASE" harness/loop.py --build-only --pool "$POOLF" --label "$LAB" \
    --config "$CONFIG" > "results/$LAB.log" 2>&1 & )
echo "started: $LAB -> $M2/results/$LAB.log"
