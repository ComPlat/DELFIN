#!/usr/bin/env bash
# LP_ORIENT: spend the chelate's one rigid-body freedom on the BOND instead of on sterics.
#
# WHY NOW, and why this is not a repeat of flapAB.  flapAB switched the same idea on and read
# only the eye's summary verdict: valid 9->8 over a reach of 10/141, which says nothing about
# whether the mechanism works -- it says the arm barely fired.  This time the quantity the fix
# is supposed to move is measured DIRECTLY, before and after, against crystals:
#
#   beta = angle of the donor->metal bond out of the donor's own conjugated plane
#          (weddell/tools/pyramid_root.py; the plane is fitted WITHOUT the metal)
#
#   crystals, sp2 N in a planar environment:  p50  3.4-5.5 deg at EVERY denticity, >20deg 1.6-6.5%
#   ours, bidentate:                          p50  9.3 deg,  >20deg 29.4%
#   ours, monodentate:                        p50  0.9 deg,  >20deg  3.6%   <- already correct
#
# The monodentate seat places the metal along the lone pair and lands better than the crystals.
# The bidentate seat (_place_chelate_block) instead picks the rotation about the donor-donor
# axis by a 36-step sweep that maximises the minimum backbone-metal distance -- a STERIC
# criterion for a BONDING constraint.  LP_ORIENT replaces that sweep with the closed form that
# points both lone pairs at the metal (one atan2, no quantisation).
#
# SCOPE, stated honestly: _place_chelate_block runs for dent == 2 only, i.e. ~15% of the sp2-N
# mass.  Denticity >= 3 goes through _orient_chelate_to_vertices, which fits rigidly to ideal
# vertices and has NO orientation freedom left to spend -- there beta is decided by the targets,
# not by a rotation, and the fix has to be the targets (trilateration).  This run is the
# bidentate half, and it is the half that can land today.
set -uo pipefail
cd $HOME/agent_workspace/MANTA2

WAIT_PID="${1:-}"
if [ -n "$WAIT_PID" ]; then
  echo "[lporientAB] waiting for pid $WAIT_PID"
  while kill -0 "$WAIT_PID" 2>/dev/null; do sleep 60; done
fi

# The guard every chain carries: a flag that is not in the source under test cannot be measured.
if ! grep -q "DELFIN_FFREE_LP_ORIENT" $HOME/ComPlat/DELFIN/delfin/manta/assemble_complex.py; then
  echo "[lporientAB] FLAG ABSENT from the source -- refusing to measure nothing."; exit 2
fi

export LOOP_PER_TIMEOUT=14400 LOOP_PARALLEL=200 LOOP_DETECT_PARALLEL=96
echo "===== starte lporientAB  $(date -u +%H:%M:%S) ====="
bash EYE/capped.sh --tier side 150G -- python harness/loop.py --pool full:120 \
  --label lporientAB --config champion \
  --on DELFIN_FFREE_LP_ORIENT --off '' --ab > results/lporientAB.log 2>&1
echo "===== lporientAB rc=$?  $(date -u +%H:%M:%S) ====="
grep -iE "REACH|BYTE-PARTITION|AFFECTED NEVER-WORSE|never_worse_ok|VERDICT|reality" results/lporientAB.log | tail -12

# THE MECHANISM CHECK -- independent of whether the never-worse gate lets it land.  A fix whose
# own target quantity does not move is a wrong mechanism, and that has to be visible even when
# the verdict is negative for some other reason.
for arm in off on; do
  d="results/probe_lporientAB_${arm}"
  [ -d "$d" ] || d="results/archive_lporientAB_${arm}"
  [ -d "$d" ] || { echo "[lporientAB] no archive for arm $arm"; continue; }
  echo "----- beta, arm $arm -----"
  ( cd weddell && nice -n 19 python tools/pyramid_root.py ours "../$d" --jobs 8 2>&1 | tail -14 )
done
