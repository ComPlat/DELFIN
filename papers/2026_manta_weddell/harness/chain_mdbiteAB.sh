#!/usr/bin/env bash
# chain_mdbiteAB.sh — the coupled run: measured M-D length AND the derived bite.
#
# WHY COUPLED, AND WHY THAT IS STILL ONE LEVER.
#   mdAB set the measured M-D length alone: valid 155 -> 146, never_worse_ok=False.  The
#   self-test found where that loss comes from, and it is mechanical: _place_chelate_block
#   fits the ligand RIGIDLY.  A rigid body cannot satisfy two vertex directions AND two M-D
#   lengths at once when the ligand's own bite disagrees with the vertex spacing, so the
#   compromise lands in the M-D distances -- measured 0.027 A on ethylenediamine.  Setting r
#   is pointless if the fit then moves the donor off it again.
#
#   The two are tied by one equation:  cos(bite) = (r1^2 + r2^2 - d_DD^2) / (2 r1 r2).
#   Deriving the bite from the ligand's own d_DD and the SAME r the seating uses makes the
#   contradiction impossible by construction.  DELFIN_FFREE_BITE_LAW reads r through
#   MSB.md_distance, so with MD_MEASURED on it automatically uses the measured length --
#   the coupling needs no extra plumbing.
#
#   Against mdAB this run adds exactly ONE flag, on an identical pool, config, table and
#   off-arm.  mdAB is already measured, so the attribution stays clean: whatever moves is
#   the derived bite.  "One lever per measurement" is respected, not bent.
#
# THE PREDICTION THIS TESTS.  If the coupling story is right, mdbiteAB must beat mdAB's
# 155->146 and should beat the 155 baseline.  If it lands where mdAB did, the rigid-fit
# explanation is wrong and the loss is somewhere else entirely.
set -u
cd $HOME/agent_workspace/MANTA2

# GUARD: the lever lives in a staged patch.  A run whose flag does not exist makes both
# arms identical and reads as "no effect" -- the exact failure this project keeps paying
# for.  Refuse loudly instead.
if ! grep -q "DELFIN_FFREE_BITE_LAW" $HOME/ComPlat/DELFIN/delfin/manta/assemble_complex.py 2>/dev/null; then
  echo "ABBRUCH: DELFIN_FFREE_BITE_LAW steht nicht in der Quelle."
  echo "  -> staged_patches/b6_freeze_sphere_and_realism_gate.patch anwenden,"
  echo "     python -m delfin.manta.assemble_complex  (3x OK erwartet),"
  echo "     DANN diese Kette starten."
  exit 2
fi

WAIT_PID="${1:-}"
if [ -n "$WAIT_PID" ]; then
  echo "===== warte auf PID $WAIT_PID  $(date -u +%H:%M:%S) ====="
  while kill -0 "$WAIT_PID" 2>/dev/null; do sleep 60; done
fi
echo "===== starte mdbiteAB  $(date -u +%H:%M:%S) ====="

# EXACTLY the table mdAB used -- the newest M-D measurement.  Not v4/v5: if the table
# changed too, the difference from mdAB would no longer be the bite alone.
export DELFIN_FFREE_MD_BANDS=$HOME/agent_workspace/MANTA2/results/bands_v3_md.tsv
# No D-M-D table is exported ON PURPOSE.  The derived bite needs none -- that is the point:
# d_DD comes from the ligand's own FF-free construction, r from the M-D table, and the
# angle falls out.  It also extrapolates into the bins n<200 dropped, which are precisely
# the exotic systems carrying our defects.
export LOOP_PER_TIMEOUT=14400 LOOP_PARALLEL=300 LOOP_DETECT_PARALLEL=128
bash EYE/capped.sh --tier main 700G -- python harness/loop.py --pool full:1000 \
  --label mdbiteAB --config champion \
  --on DELFIN_FFREE_MD_MEASURED,DELFIN_FFREE_BITE_LAW \
  --off '' --ab > results/mdbiteAB.log 2>&1
echo "===== mdbiteAB rc=$?  $(date -u +%H:%M:%S) ====="
grep -iE "BYTE-PARTITION|AFFECTED NEVER-WORSE|never_worse_ok|VERDICT|build (off|on)" results/mdbiteAB.log | tail -8
echo "--- gegen mdAB (identischer off-Arm, EIN Hebel Unterschied) ---"
grep -iE "BYTE-PARTITION|AFFECTED NEVER-WORSE" results/mdAB.log | tail -2
echo "--- und gegen biteAB (der Biss aus der TABELLE statt gerechnet) ---"
grep -iE "AFFECTED NEVER-WORSE" results/biteAB.log 2>/dev/null | tail -1
echo "===== FERTIG  $(date -u +%H:%M:%S) ====="
