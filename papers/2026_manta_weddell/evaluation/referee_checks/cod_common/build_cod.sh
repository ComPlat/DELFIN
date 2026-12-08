#!/usr/bin/env bash
# build_cod.sh -- analysis 1 (referee C, 29.11.2026): MANTA at the freeze commit c3189ce42 with the SHIPPED COD tables
# on the 12 609 molecules of the held-out common set.
#
# Recipe = MANTA2/harness/freeze/freeze_server_build.sh with runs/frzcod.conf (the development-pool COD arm of
# 12.11.2026, curated.cod_vs_csd), unchanged except pool and label:
#   * code = git archive of c3189ce42 in ~/DELFIN_manta_c3189ce425ef, code_sig checked against the conf
#   * inherited DELFIN_/WEDDELL_/LOOP_/EYE_/OPENBLAS_/PYTHON* variables removed
#   * EXTRA_ENV of frzcod.conf = OPENBLAS_CORETYPE=SkylakeX only, i.e. WITHOUT the two CSD tables
#     (DELFIN_FFFREE_ML_TARGETS_BV_TABLE, DELFIN_FRAME_REALISM_TABLE) of the frozen build: MANTA falls back to the
#     COD tables shipped in the frozen tree
#   * el9-libm only for loop.py and its build children, threads/build 2, limit 7200 s, 6 GB per build, no cache
# Only difference to the recipe: nice -n 15 / ionice idle (other agents share the machine) and our own tier.
#   bash build_cod.sh [PARALLEL] [TIER]
set -euo pipefail
PAR=${1:-90}; TIER=${2:-side2911}; MEMG=300G
M2=$HOME/agent_workspace/MANTA2
PKG=$HOME/agent_workspace/justus_batch/RUN_2026_10_manta
LIBM=$HOME/agent_workspace/ANALYSE_2026_10_12_plattform/glibc234/libm_only
PYBASE=$HOME/micromamba/bin/python
PYSIG=$HOME/micromamba/envs/delfin/bin/python
HERE=$(cd "$(dirname "$0")/.." && pwd)
POOLF=$HERE/out_ccdc_/pool_common_ccdc_.txt
LAB=manta_frzcod_common_srv
die() { echo "FEHLER: $*" >&2; exit 1; }
# shellcheck disable=SC1091
source "$PKG/runs/frzcod.conf"
[ "$EXTRA_ENV" = "OPENBLAS_CORETYPE=SkylakeX" ] || die "frzcod.conf EXTRA_ENV unexpected: $EXTRA_ENV"
[ "$DELFIN_COMMIT" = c3189ce425ef3883fbf67303941100458998f852 ] || die "commit $DELFIN_COMMIT"
TREE="$HOME/DELFIN_manta_${DELFIN_COMMIT:0:12}"
[ -d "$TREE/delfin" ] || die "$TREE fehlt"
sig=$("$PYSIG" "$PKG/tools/code_sig.py" "$TREE")
[ "$sig" = "$CODE_SIG" ] || die "$TREE: code_sig $sig != $CODE_SIG"
[ -f "$LIBM/libm.so.6" ] || die "el9-libm fehlt"
[ "$(wc -l < "$POOLF")" -eq 12609 ] || die "pool size"
[ -e "$M2/results/archive_$LAB" ] && die "results/archive_$LAB existiert"
CLEAN=()
while IFS='=' read -r k _; do
    case $k in DELFIN_*|WEDDELL_*|LOOP_*|EYE_*|PYTHONHASHSEED|PYTHONSTARTUP|PYTHONPATH|OPENBLAS_*) CLEAN+=(-u "$k");; esac
done < <(env)
SETS=(DELFIN_SRC="$TREE" LOOP_THREADS_PER_BUILD="$THREADS_PER_BUILD" LOOP_PARALLEL="$PAR" LOOP_BUILD_CACHE=
      LOOP_PER_TIMEOUT="$TIMEOUT_S" LOOP_PER_BUILD_MEM_GB="$PER_BUILD_MEM_GB")
for kv in ${EXTRA_ENV//,/ }; do SETS+=("$kv"); done
echo "$(date -Is) start $LAB: PAR $PAR tier $TIER code ${DELFIN_COMMIT:0:12} sig ok; env: ${SETS[*]}" >> "$HERE/a1_cod/build_cod.log"
( cd "$M2" && nohup nice -n 15 ionice -c3 env "${CLEAN[@]}" "${SETS[@]}" bash EYE/capped.sh --tier "$TIER" "$MEMG" -- \
    env LD_LIBRARY_PATH="$LIBM" "$PYBASE" harness/loop.py --build-only --pool "$POOLF" --label "$LAB" \
    --config "$CONFIG" > "results/$LAB.log" 2>&1 & )
echo "gestartet: $LAB -> $M2/results/$LAB.log"
