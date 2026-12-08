#!/usr/bin/env bash
# arm_eye.sh -- read one arm archive with the freeze eye (environment of the RVF_null6k_b revalidation,
# QUEUE_DONE.txt line 451, 19.10.2026), as the queue runner launches an eye-only line.
#   bash arm_eye.sh SRC_LABEL DST_LABEL TIER
set -uo pipefail
SRC=${1:?src}; DST=${2:?dst}; TIER=${3:?tier}
M2=$HOME/agent_workspace/MANTA2
ENVF=$HOME/agent_workspace/ANALYSE_2026_10_20_ml_targets/eye_env_RVF_null6k_b.txt
# shellcheck disable=SC2046
XENV=$(sed "s|DELFIN_SRC=[^ ]*|DELFIN_SRC=$HOME/ComPlat/DELFIN_mlt_snap/b632168c4|" "$ENVF")
cd "$M2" && env $XENV EYE_PARALLEL=16 bash EYE/capped.sh --tier "$TIER" 100G -- \
    "$HOME/micromamba/bin/python" harness/loop.py --revalidate "$SRC" --label "$DST" > "results/$DST.log" 2>&1
echo "fertig $DST rc=$?"
