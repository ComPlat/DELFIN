#!/usr/bin/env bash
# chain_biteAB.sh — the measured chelate BITE angle in the seating, A/B'd after mdAB.
#
# The largest quantified seating error we have found.  Measured over real crystals a
# five-membered chelate ring at an octahedral centre bites at 70.6 deg (p10 69.4, p90 72.6
# -- a 3 deg band, one of the best defined numbers in the whole measurement).  The ideal
# octahedron puts those donors 90 deg apart.  Every five-ring chelate is seated 19.4 deg
# too open, and chelates are most of our systems.
#
# It is the quantified form of two things already on record: poly_cshm_vs_ccdc was the
# worst axis in ALL SEVEN UFF-constraint A/Bs, and the earthquake root was written down as
# "rigid polydentates forced onto ideal vertices".  Diagnosed long ago, never measured,
# never fixed.
#
# Why it is a strong candidate: it is a SETTING.  bite_close() rotates the two vertex
# directions onto the measured angle with the BISECTOR FIXED, so the chelate keeps exactly
# the polyhedron edge the isomer enumeration gave it -- isomer identity untouched.  No
# weight, no barrier, no gate, no minimiser that can reject it.
#
# CHAMPION EYE: one change per measurement, comparable with every earlier A/B.  The sharp
# eye follows on the same archives via --revalidate, which needs no rebuild.
set -u
cd $HOME/agent_workspace/MANTA2

WAIT_PID="${1:-}"
if [ -n "$WAIT_PID" ]; then
  echo "===== warte auf PID $WAIT_PID (mdAB-Kette)  $(date -u +%H:%M:%S) ====="
  while kill -0 "$WAIT_PID" 2>/dev/null; do sleep 60; done
fi
echo "===== starte biteAB  $(date -u +%H:%M:%S) ====="

export DELFIN_FFREE_DMD_BANDS=$HOME/agent_workspace/MANTA2/results/bands_v4_dmd.tsv
export LOOP_PER_TIMEOUT=14400 LOOP_PARALLEL=300 LOOP_DETECT_PARALLEL=128
bash EYE/capped.sh --tier main 700G -- python harness/loop.py --pool full:1000 \
  --label biteAB --config champion \
  --on DELFIN_FFREE_BITE_MEASURED --off '' --ab > results/biteAB.log 2>&1
echo "===== biteAB rc=$?  $(date -u +%H:%M:%S) ====="
grep -iE "BYTE-PARTITION|never_worse_ok|VERDICT|build (off|on)" results/biteAB.log | tail -6

export DELFIN_EYE_H_GEOMETRY=1 DELFIN_EYE_ENV_REALISM=1 DELFIN_EYE_ANGLE_REALISM=1
export DELFIN_EYE_TORSION_BAND=1 DELFIN_EYE_TORSION_LAW=1 DELFIN_EYE_ISOMER_HONESTY=1
export DELFIN_EYE_PUCKER_LARGE=1 WEDDELL_METAL_OVERLAP_PAIRFLOOR=1
export WEDDELL_ML_TOL_ASYM=1 WEDDELL_ML_COLLAPSE=1 WEDDELL_CLASH_SMILES_FRAGMENTS=1
for arm in off on; do
  echo "===== scharfes Auge auf biteAB_$arm  $(date -u +%H:%M:%S) ====="
  bash EYE/capped.sh --tier main 700G -- python harness/loop.py \
    --revalidate "biteAB_$arm" --label "bitesharp_$arm" > "results/bitesharp_$arm.log" 2>&1
  echo "  rc=$?  $(date -u +%H:%M:%S)"
done
echo "===== biteAB-KETTE FERTIG  $(date -u +%H:%M:%S) ====="
