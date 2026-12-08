#!/usr/bin/env bash
# chain_freezeAB.sh — the experiment bandsAB's verdict demands.
#
# WHAT bandsAB SAID (07-31 00:09, full:1000):
#   valid 588 -> 425, cap_LOST 191 vs gained 28, mean_delta 20.729, never_worse_ok=False.
#   Damage on EVERY axis, and the holistic per-axis tax was dominated by ONE number:
#       poly_cshm_vs_ccdc  640.1     (next: torsion 68.6 -- a factor of TEN)
#   That is the coordination polyhedron, and it was ALSO the worst axis in all seven UFF
#   constraint A/Bs -- which have nothing to do with this force-field-free functional.
#   The common factor is therefore not the KIND of force but that anything moves the atoms
#   AFTER the seating at all.
#
# THE ONE ADDED LEVER: DELFIN_FFREE_FREEZE_SPHERE.
#   Metal + donors are held at their seated positions, so M-D lengths and D-M-D angles --
#   both SET from measured tables -- can no longer be re-searched.  poly_cshm cannot rise
#   from a coordinate that never moves: the damage becomes structurally impossible rather
#   than merely smaller.
#
# WHY THE FREEZE ALONE AND NOT ALSO THE REALISM GATE.  Two reasons, both project doctrine.
#   (1) One lever per measurement.  bandsAB moved six at once and can only say "at least
#       one is badly wrong", never which.
#   (2) SIMPLER BEATS COMPLEX at equal outcome.  If the freeze alone removes the damage,
#       the gate is unnecessary code and must not be landed just because it was written.
#   The gate gets its own A/B afterwards, on top of whatever the freeze proves.
#
# COMPARABILITY IS THE POINT: identical pool, identical config, identical band tables
# (bands_v2, the SAME ones bandsAB used -- deliberately NOT the newer v4, because then the
# only difference from bandsAB would no longer be the freeze), identical off-arm.  So
# freezeAB's numbers can be read directly against bandsAB's.
set -u
cd $HOME/agent_workspace/MANTA2

# GUARD: the flag lives in a staged patch that may not be applied yet.  A run whose lever
# does not exist is the exact "counts as effective and is not" failure this project keeps
# paying for -- both arms would be identical and the result would read as "no effect".
if ! grep -q "DELFIN_FFREE_FREEZE_SPHERE" $HOME/ComPlat/DELFIN/delfin/manta/_variational_refiner.py 2>/dev/null; then
  echo "ABBRUCH: DELFIN_FFREE_FREEZE_SPHERE steht nicht in der Quelle."
  echo "  -> staged_patches/b6_freeze_sphere_and_realism_gate.patch zuerst anwenden,"
  echo "     dann beide Selbsttests laufen lassen, DANN diese Kette starten."
  exit 2
fi

WAIT_PID="${1:-}"
if [ -n "$WAIT_PID" ]; then
  echo "===== warte auf PID $WAIT_PID  $(date -u +%H:%M:%S) ====="
  while kill -0 "$WAIT_PID" 2>/dev/null; do sleep 60; done
fi
echo "===== starte freezeAB  $(date -u +%H:%M:%S) ====="

export DELFIN_FFREE_BOND_BANDS=$HOME/agent_workspace/MANTA2/results/bands_v2.tsv
export DELFIN_FFREE_ANGLE_BANDS=$HOME/agent_workspace/MANTA2/results/bands_v2_angles.tsv
export LOOP_PER_TIMEOUT=14400 LOOP_PARALLEL=300 LOOP_DETECT_PARALLEL=128
bash EYE/capped.sh --tier main 700G -- python harness/loop.py --pool full:1000 \
  --label freezeAB --config champion \
  --on DELFIN_B6_WIRED,DELFIN_FFREE_BOND_BAND,DELFIN_FFREE_TOPO_BAND,DELFIN_FFREE_THETA_SIGNATURE,DELFIN_FFREE_TORSION,DELFIN_FFREE_TORSION_TOL,DELFIN_FFREE_FREEZE_SPHERE \
  --off '' --ab > results/freezeAB.log 2>&1
echo "===== freezeAB rc=$?  $(date -u +%H:%M:%S) ====="
grep -iE "BYTE-PARTITION|never_worse_ok|VERDICT|AFFECTED NEVER-WORSE|build (off|on)" results/freezeAB.log | tail -8
echo "--- gegen bandsAB (identischer off-Arm, EIN Hebel Unterschied) ---"
grep -iE "AFFECTED NEVER-WORSE" results/bandsAB.log | tail -1
echo "===== FERTIG  $(date -u +%H:%M:%S) ====="
