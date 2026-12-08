#!/usr/bin/env bash
# kalib_build.sh -- Bau fuer den Kalibriersatz B (19.10.2026, Nutzer: "5000 vermeintlich perfekte").
# Gleiches Rezept und gleicher Code wie der (gestoppte) Freeze-Bau (runs/freeze_server.conf, c7fb662a),
# nur ein anderer Pool und ein anderes Label:
#   bash kalib_build.sh POOL_FILE LABEL [PARALLEL] [MEMG]
# Danach: Augenlesung mit dem Freeze-Auge F4 (QUEUE-Zeile) und die Sonde, dann kalib_plan.py.
set -euo pipefail
M2=$HOME/agent_workspace/MANTA2
PKG=$HOME/agent_workspace/justus_batch/RUN_2026_10_manta
LIBM=$HOME/agent_workspace/ANALYSE_2026_10_12_plattform/glibc234/libm_only
REPO=$HOME/ComPlat/DELFIN
PYBASE=$HOME/micromamba/bin/python
PYSIG=$HOME/micromamba/envs/delfin/bin/python
die() { echo "FEHLER: $*" >&2; exit 1; }
POOLF=$(readlink -f "${1:?usage: kalib_build.sh POOL_FILE LABEL [PARALLEL] [MEMG]}"); LAB=${2:?LABEL}
PAR=${3:-240}; MEMG=${4:-500G}
[ -f "$POOLF" ] || die "$POOLF fehlt"
# shellcheck disable=SC1090
source "$PKG/runs/freeze_server.conf"
[ -f "$LIBM/libm.so.6" ] || die "el9-libm fehlt: $LIBM"
TREE="$HOME/DELFIN_manta_${DELFIN_COMMIT:0:12}"
if [ ! -d "$TREE/delfin" ]; then
    mkdir -p "$TREE"
    git -C "$REPO" archive --format=tar "$DELFIN_COMMIT" | tar -x -C "$TREE"
fi
sig=$("$PYSIG" "$PKG/tools/code_sig.py" "$TREE")
[ "$sig" = "$CODE_SIG" ] || die "$TREE: code_sig $sig != $CODE_SIG"
[ -e "$M2/results/archive_$LAB" ] && die "results/archive_$LAB existiert"
CLEAN=()
while IFS='=' read -r k _; do
    case $k in DELFIN_*|WEDDELL_*|LOOP_*|EYE_*|PYTHONHASHSEED|PYTHONSTARTUP|PYTHONPATH|OPENBLAS_*) CLEAN+=(-u "$k");; esac
done < <(env)
SETS=(DELFIN_SRC="$TREE" LOOP_THREADS_PER_BUILD="$THREADS_PER_BUILD" LOOP_PARALLEL="$PAR" LOOP_BUILD_CACHE=
      LOOP_PER_TIMEOUT="$TIMEOUT_S" LOOP_PER_BUILD_MEM_GB="$PER_BUILD_MEM_GB")
for kv in ${EXTRA_ENV//,/ }; do SETS+=("$kv"); done
( cd "$M2" && nohup env "${CLEAN[@]}" "${SETS[@]}" bash EYE/capped.sh --tier side970 "$MEMG" -- \
    env LD_LIBRARY_PATH="$LIBM" "$PYBASE" harness/loop.py --build-only --pool "$POOLF" --label "$LAB" \
    --config "$CONFIG" > "results/$LAB.log" 2>&1 & )
echo "gestartet: $LAB ($(wc -l < "$POOLF") Systeme, code ${DELFIN_COMMIT:0:12}, LOOP_PARALLEL $PAR) -> results/$LAB.log"
