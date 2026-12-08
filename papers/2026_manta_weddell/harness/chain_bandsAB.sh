#!/usr/bin/env bash
# chain_bandsAB.sh — the measured-bands A/B, then the sharp eye on the SAME archives.
#
# WHY TWO STEPS AND NOT ONE RUN.  The user asked for both flag sets at once; the
# measurement discipline says one change per measurement, and the user then said to follow
# the data rather than the preference.  Seven previous A/Bs were judged by the CHAMPION
# eye, so changing the eye in the same run would leave bandsAB comparable to none of them
# and an eventual regression unattributable.  Step 2 recovers the sharp eye's view for
# free: --revalidate re-judges the archives step 1 already built, with no rebuild at all.
#
# Waiting is done on a PID, never on a pgrep pattern -- a pattern that appears in this
# script's own command line matches itself and waits forever (three chains hung 26 h on
# exactly that, and it happened again in an interactive shell the same day).
set -u
cd $HOME/agent_workspace/MANTA2

WAIT_PID="${1:-}"
if [ -n "$WAIT_PID" ]; then
  echo "===== warte auf PID $WAIT_PID  $(date -u +%H:%M:%S) ====="
  while kill -0 "$WAIT_PID" 2>/dev/null; do sleep 30; done
fi
echo "===== Tier frei, starte bandsAB  $(date -u +%H:%M:%S) ====="

# --- step 1: the functional, judged by the CHAMPION eye -----------------------------
export DELFIN_FFREE_BOND_BANDS=$HOME/agent_workspace/MANTA2/results/bands_v2.tsv
export DELFIN_FFREE_ANGLE_BANDS=$HOME/agent_workspace/MANTA2/results/bands_v2_angles.tsv
# TIMEOUT 4 h, NOT 1 h.  At 3600 s the previous run discarded 35 of 1000 systems, and they
# were macrocycles and clusters -- the classes carrying most of our defects.  Measuring the
# functional on a pool that silently drops its hardest 3.5 % makes the result look better
# than reality, which is the one thing the never-worse gate must never do.  Completeness is
# not negotiable (user: "die dürfen nicht rausfallen").
#
# The cost is honest: the tail is bounded by the SLOWEST SINGLE system, not by their sum
# (they run concurrently), but that bound is now 4 h per arm instead of 1.  That a
# macrocycle needs more than an hour is itself a defect -- it belongs to the speed task,
# not to a timeout that hides it.
#
# PARALLELISM.  loop.py's default is `min(LOOP_PARALLEL or 128, cores-8)` -- so the 128 is
# the DEFAULT and 376 only the cap; the box ran at 128/384 = 33 %.  Memory is not the
# reason: measured 0.25 GB per build (32 GB for all 128), against capped.sh's 700 G cgroup.
# 300 builds x 0.3 GB ~ 90 GB, twenty-fold headroom.
#
# NOTE FOR THE RECORD: LOOP_PARALLEL_THROTTLE, LOOP_MEM_RESERVE_GB and LOOP_BUILD_MEM_GB
# DO NOT EXIST in loop.py.  They were exported all day today on the strength of a stale
# memory note, doing nothing.  There is no per-build memory ulimit and no admission
# control; the only real guard is the cgroup, which kills the JOB and never the session.
export LOOP_PER_TIMEOUT=14400 LOOP_PARALLEL=300 LOOP_DETECT_PARALLEL=128
bash EYE/capped.sh --tier main 700G -- python harness/loop.py --pool full:1000 \
  --label bandsAB --config champion \
  --on DELFIN_B6_WIRED,DELFIN_FFREE_BOND_BAND,DELFIN_FFREE_TOPO_BAND,DELFIN_FFREE_THETA_SIGNATURE,DELFIN_FFREE_TORSION,DELFIN_FFREE_TORSION_TOL \
  --off '' --ab > results/bandsAB.log 2>&1
echo "===== bandsAB rc=$?  $(date -u +%H:%M:%S) ====="
grep -iE "BYTE-PARTITION|never_worse_ok|VERDICT|build (off|on)" results/bandsAB.log | tail -6

# --- step 2: the SAME archives, re-judged by the sharp eye --------------------------
# All 11 verified axes.  Integration-tested together: 0 hard findings on 20 real crystals,
# 61 on our own build -- so expect the absolute numbers to look far worse than any earlier
# A/B.  That is not a regression, it is the cost of finally looking; what counts is the
# DIFFERENCE between the two arms, both judged by the same eye.
export DELFIN_EYE_H_GEOMETRY=1 DELFIN_EYE_ENV_REALISM=1 DELFIN_EYE_ANGLE_REALISM=1
export DELFIN_EYE_TORSION_BAND=1 DELFIN_EYE_TORSION_LAW=1 DELFIN_EYE_ISOMER_HONESTY=1
export DELFIN_EYE_PUCKER_LARGE=1 WEDDELL_METAL_OVERLAP_PAIRFLOOR=1
export WEDDELL_ML_TOL_ASYM=1 WEDDELL_ML_COLLAPSE=1 WEDDELL_CLASH_SMILES_FRAGMENTS=1
for arm in off on; do
  echo "===== scharfes Auge auf bandsAB_$arm  $(date -u +%H:%M:%S) ====="
  bash EYE/capped.sh --tier main 700G -- python harness/loop.py \
    --revalidate "bandsAB_$arm" --label "sharp_$arm" \
    > "results/sharp_$arm.log" 2>&1
  echo "  rc=$?  $(date -u +%H:%M:%S)"
done
echo "===== KETTE FERTIG  $(date -u +%H:%M:%S) ====="
