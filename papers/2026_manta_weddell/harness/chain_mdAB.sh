#!/usr/bin/env bash
# chain_mdAB.sh — the measured metal-donor SEATING distance, A/B'd after bandsAB is done.
#
# This is the strongest landing candidate of the day and it is deliberately NOT the
# functional: md_distance() is a SETTING.  The builder places the donor at that distance
# and that is the end of it -- no weight to tune, no barrier to escape, no gate that can
# reject it, no minimiser that has to converge.  The entire class of defect found in the
# functional today cannot arise here.
#
# What it replaces: COV[metal] + COV[donor].  The crystal-stationarity test convicted that
# reference -- over 107 crystals it made U_topology score OUR OWN FRAMES FIVE TIMES BETTER
# THAN REALITY (ratio 0.20), and the measured band took the crystal force from 52833 to
# 67.39.  This applies the same number one step earlier, where it is free to be right.
#
# CN-keyed, because the element pair alone is NOT safe: Cu|O spans 0.535 A with p50 only
# 0.065 above p10 but 0.470 below p90 -- Jahn-Teller, equatorial ~1.95 vs axial ~2.4.
#
# CHAMPION EYE, not the sharp one: one change per measurement, and seven previous A/Bs
# were judged by it.  The sharp eye gets its own revalidate pass afterwards, free.
set -u
cd $HOME/agent_workspace/MANTA2

WAIT_PID="${1:-}"
if [ -n "$WAIT_PID" ]; then
  echo "===== warte auf PID $WAIT_PID (bandsAB-Kette)  $(date -u +%H:%M:%S) ====="
  while kill -0 "$WAIT_PID" 2>/dev/null; do sleep 60; done
fi
echo "===== starte mdAB  $(date -u +%H:%M:%S) ====="

export DELFIN_FFREE_MD_BANDS=$HOME/agent_workspace/MANTA2/results/bands_v3_md.tsv
export LOOP_PER_TIMEOUT=14400 LOOP_PARALLEL=300 LOOP_DETECT_PARALLEL=128
bash EYE/capped.sh --tier main 700G -- python harness/loop.py --pool full:1000 \
  --label mdAB --config champion \
  --on DELFIN_FFREE_MD_MEASURED --off '' --ab > results/mdAB.log 2>&1
echo "===== mdAB rc=$?  $(date -u +%H:%M:%S) ====="
grep -iE "BYTE-PARTITION|never_worse_ok|VERDICT|build (off|on)" results/mdAB.log | tail -6

# Same archives through the sharp eye -- no rebuild, so it costs only detector time.
export DELFIN_EYE_H_GEOMETRY=1 DELFIN_EYE_ENV_REALISM=1 DELFIN_EYE_ANGLE_REALISM=1
export DELFIN_EYE_TORSION_BAND=1 DELFIN_EYE_TORSION_LAW=1 DELFIN_EYE_ISOMER_HONESTY=1
export DELFIN_EYE_PUCKER_LARGE=1 WEDDELL_METAL_OVERLAP_PAIRFLOOR=1
export WEDDELL_ML_TOL_ASYM=1 WEDDELL_ML_COLLAPSE=1 WEDDELL_CLASH_SMILES_FRAGMENTS=1
for arm in off on; do
  echo "===== scharfes Auge auf mdAB_$arm  $(date -u +%H:%M:%S) ====="
  bash EYE/capped.sh --tier main 700G -- python harness/loop.py \
    --revalidate "mdAB_$arm" --label "mdsharp_$arm" > "results/mdsharp_$arm.log" 2>&1
  echo "  rc=$?  $(date -u +%H:%M:%S)"
done
echo "===== mdAB-KETTE FERTIG  $(date -u +%H:%M:%S) ====="
