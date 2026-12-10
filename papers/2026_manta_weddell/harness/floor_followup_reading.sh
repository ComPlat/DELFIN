#!/bin/bash
# ============================================================================
#  FLOOR FOLLOW-UP — give every old verdict the historic floor retroactively
#  once rows_HIST1KV2_268f120a.json stands.
#
#  COSTS NO REBUILD: per_system_never_worse() needs only two rows_*.json
#  and computes on the intersection (loop.py:3791).
#
#  ⚠ WHAT THIS DOES NOT ACHIEVE.  Five of the big candidates carry REAL
#     ccdc_*_lost values (gk10kb, gk10k, step1clean, unioniso10k, fastArmPerm).
#     The floor does not make them landable -- it only closes the one term that
#     was UNMEASURED so far.  An unmeasured term never counts as passed, so it
#     belongs closed, but nobody should expect a landing here.
#
#  ⚠ The RUNNING A/Bs do NOT need this: planar6kb, mirrortail6k,
#     stereoff6k, atrop10k, stail10k, dplane6k carry LOOP_HISTORIC_REF already
#     at HIST1KV2_268f120a and measure the floor themselves.  This follow-up is
#     pure bookkeeping for the OLD verdicts.
# ============================================================================
set -u
cd $HOME/agent_workspace/MANTA2 || exit 1

REF=HIST1KV2_268f120a
OUT=results/boden_nachlese_$(date -u +%Y%m%d_%H%M).txt

if [ ! -f "results/rows_${REF}.json" ]; then
  echo "ABORT: results/rows_${REF}.json missing -- the floor run did not get through."
  exit 2
fi

echo "Floor reference: $REF ($(jq -r 'if type=="array" then length else (.rows|length) end' results/rows_${REF}.json 2>/dev/null) rows)" | tee "$OUT"
echo | tee -a "$OUT"

# Descending by sample size -- the big ones first, there is where it gets decided.
for L in unioniso10k gk10kb step1clean gk10k fastArmPerm mirror1326 \
         gemonly covmet sphflex geomreal decoll2 decollapse3; do
  [ -f "results/rows_${L}_on.json" ] || continue
  echo "######## $L ########" | tee -a "$OUT"
  timeout 1800 python harness/loop.py --compare "$REF" "${L}_on" 2>&1 \
    | grep -E "CAPABILITY NEVER-WORSE|⛔|BUILD LOST|n_intersection" | tee -a "$OUT"
  echo | tee -a "$OUT"
done

echo "Done. Result in $OUT" | tee -a "$OUT"
