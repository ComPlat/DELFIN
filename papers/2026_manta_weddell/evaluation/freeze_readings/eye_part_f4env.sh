#!/usr/bin/env bash
# eye_part_f4env.sh SRC DST TIER [PAR] [MEM] -- 11.11.2026 control: like eye_part.sh but with the environment file
# harness/freeze/freeze_eye_env.txt (eye F4 switch list, 12.10.) instead of eye_env_RVF_null6k_b.txt, to test
# whether both read identically (the paper calls the eye "version F").
set -uo pipefail
SRC=${1:?src}; DST=${2:?dst}; TIER=${3:?tier}; PAR=${4:-16}; MEM=${5:-100G}
M2=$HOME/agent_workspace/MANTA2
ENVF=$HOME/agent_workspace/MANTA2/harness/freeze/freeze_eye_env.txt
XENV=$(grep -v "^#" "$ENVF" | grep = | tr "\n" " "); XENV="$XENV DELFIN_SRC=$HOME/ComPlat/DELFIN_mlt_snap/b632168c4"
case "$XENV" in *WEDDELL_ML_COLLAPSE=1*) ;; *) echo "FATAL: eye env without WEDDELL_ML_COLLAPSE=1"; exit 2;; esac
# shellcheck disable=SC2086
cd "$M2" && env $XENV EYE_PARALLEL="$PAR" bash EYE/capped.sh --tier "$TIER" "$MEM" -- \
    "$HOME/micromamba/bin/python" harness/loop.py --revalidate "$SRC" --label "$DST" > "results/$DST.log" 2>&1
rc=$?
echo "fertig $DST rc=$rc"
exit $rc
