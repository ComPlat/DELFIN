#!/usr/bin/env bash
# eye_part.sh SRC_LABEL DST_LABEL TIER [EYE_PARALLEL] [MEM] -- skripte/arm_eye.sh with a settable fan-out and cgroup
# ceiling (09.11.2026, freeze 2): the SAME eye environment (eye_env_RVF_null6k_b.txt, all 67 variables incl.
# WEDDELL_ML_COLLAPSE=1, eye library snapshot b632168c4) that read every dev arm; only orchestration differs.
#   defaults EYE_PARALLEL=16, MEM=100G (= arm_eye.sh)
# 27.11.2026: the judge's reference SMILES = the SMILES the tools were built from.  Without EYE_SMILES_POOL the eye
# takes it from MANTA2/Batch.txt, the old input in which hapto entries lost hydrogens (found 26.11.2026; the paper's
# held-out readings were re-read, REVIEW_2026_11_24/smiles_source).  Default pool: the stage-1 pool from
# stage1_v2.txt (Batch_v2); systems not in it (development pool) still fall back to Batch.txt, from which they were
# also built.  EYE_TEIL_POOL=<file> sets another pool, EYE_TEIL_POOL=off reproduces the readings before 27.11.
set -uo pipefail
SRC=${1:?src}; DST=${2:?dst}; TIER=${3:?tier}; PAR=${4:-16}; MEM=${5:-100G}
M2=$HOME/agent_workspace/MANTA2
ENVF=$HOME/agent_workspace/ANALYSE_2026_10_20_ml_targets/eye_env_RVF_null6k_b.txt
XENV=$(sed "s|DELFIN_SRC=[^ ]*|DELFIN_SRC=$HOME/ComPlat/DELFIN_mlt_snap/b632168c4|" "$ENVF")
case "$XENV" in *WEDDELL_ML_COLLAPSE=1*) ;; *) echo "FATAL: eye env without WEDDELL_ML_COLLAPSE=1"; exit 2;; esac
POOL=${EYE_TEIL_POOL:-$HOME/agent_workspace/FREEZE2_AUSWERTUNG/out/stage1_pool_ccdc_.txt}
POOLENV=()
if [ "$POOL" != off ]; then
    [ -s "$POOL" ] || { echo "FATAL: SMILES pool $POOL missing"; exit 2; }
    POOLENV=(EYE_SMILES_POOL="$POOL")
fi
echo "eye_teil $DST: SMILES pool ${POOL}" >&2
# shellcheck disable=SC2086
cd "$M2" && env -u EYE_SMILES_POOL $XENV "${POOLENV[@]}" EYE_PARALLEL="$PAR" bash EYE/capped.sh --tier "$TIER" "$MEM" -- \
    "$HOME/micromamba/bin/python" harness/loop.py --revalidate "$SRC" --label "$DST" > "results/$DST.log" 2>&1
rc=$?
echo "fertig $DST rc=$rc"
exit $rc
