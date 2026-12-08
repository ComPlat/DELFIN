#!/usr/bin/env bash
# FF-FREE BUILDER vs LEGACY -- the question that decides where every further fix goes.
#
# User 2026-07-31: "ist fffree oder legacy besser? sag du es mir."  The honest answer is that
# nobody has measured it.  DELFIN_FFFREE_BUILDER is a champion flag, and there is no ablation
# verdict for it anywhere in results/.  So the two builders have coexisted for weeks without
# anyone asking which one is actually better.
#
# WHY IT MATTERS RIGHT NOW.  Three flags in a row measured ZERO reach because they sit in the
# FF-free chelate machinery (assemble_complex.py) while the systems in the pool took the legacy
# template path: BITE_MEASURED (dead function), TRILAT_BOUNDS (0/57), LP_ORIENT (0/118, beta
# identical to the last digit).  Two finished fixes -- H_FOLLOW and SP_LINEAR -- sit in the same
# place and are very likely in the same position.  Before porting them anywhere, we should know
# which builder is worth investing in.
#
# WHY IT IS AN ABLATION AND NOT AN --on RUN.  --ablate builds the FULL champion as baseline and
# champion-MINUS-FLAG as candidate, judged by the same never-worse gate in reverse.  The two
# outcomes are both decisive and both actionable:
#
#   removal never-worse  ->  legacy is at least as good.  The FF-free builder is then dead
#                            weight: removing it is a large simplification AND a landing, and
#                            all seating work belongs in the template path.
#   removal worse        ->  the FF-free builder earns its place.  Then its BAIL-OUTS are the
#                            target (kappa>=4, aromatic CN5, valence, CN outside 4-6), because
#                            widening its scope is what makes the machinery reach real systems.
#
# What must NOT happen is that we keep improving one of the two by guesswork.  The user's own
# rule covers this exactly: the champion is not sacred, and at equal outcome less code wins.
set -uo pipefail
cd $HOME/agent_workspace/MANTA2

if ! grep -q "FFFREE_BUILDER" $HOME/ComPlat/DELFIN/delfin/smiles_converter.py; then
  echo "[builderAB] FLAG ABSENT from the source -- refusing to measure nothing."; exit 2
fi

: "${B_TIER:=side}" ; : "${B_MEM:=150G}"
export LOOP_PER_TIMEOUT=14400 LOOP_PARALLEL="${LOOP_PARALLEL:-150}" LOOP_DETECT_PARALLEL=96
echo "===== starte builderAB  $(date -u +%H:%M:%S) ====="
bash EYE/capped.sh --tier "$B_TIER" "$B_MEM" -- python harness/loop.py --pool full:1000 \
  --label builderAB --config champion \
  --ablate DELFIN_FFFREE_BUILDER > results/builderAB.log 2>&1
echo "===== builderAB rc=$?  $(date -u +%H:%M:%S) ====="
grep -iE "REACH|BYTE-PARTITION|AFFECTED|removal_never_worse|never_worse|VERDICT|reality" \
  results/builderAB.log | tail -16

# Whichever way it goes, the absolute reading is what says HOW MUCH -- a never-worse verdict
# alone cannot distinguish "identical" from "both equally bad".
for arm in off on; do
  [ -f "results/rows_builderAB_${arm}.json" ] && \
    python harness/loop.py --reality-report "builderAB_${arm}" 2>&1 | head -8
done
