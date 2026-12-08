#!/usr/bin/env bash
# chain_poly6AB.sh — the polygon formula only where it is a polygon.
#
# 180 - 360/n is the internal angle of a REGULAR PLANAR polygon.  A seven- or nine-membered
# ring is neither -- it puckers and its sides are unequal -- and a CH2 in a macrocycle is
# set by its own hybridisation, not by the ring's perimeter.
#
# Measured against 1900 CSD angle bins, judged ALONE (the first attempt bundled this with a
# second change and the two cancelled: better median, worse tail, nothing attributable):
#     bins improved 180, worsened 23
#     RMS            15.51 -> 13.70 deg
#     median |res|    3.62 ->  2.88
#     inside own sigma 39.6 -> 44.6 %
# At ring 6 -- 3.06 M of the 4.67 M measured angles -- the formula is right to 5 deg and is
# left untouched.
#
# ALSO MEASURED, AND REJECTED: letting a metal in the triple outrank the ring rule.  It
# looked compelling (M-D-X is the best branch in the law, 86.8 % inside sigma, and the ring
# branch blocks it for every chelate donor) and it scores 135 better against 188 worse.  A
# donor in a chelate ring obeys RING CLOSURE; the ring branch is right there and merely has
# the wrong closure.  That case is not fixable in a signature table -- it needs the 1,3
# distances, which is the seating, which is trilatAB.
set -u
cd $HOME/agent_workspace/MANTA2
if ! grep -q "DELFIN_FFREE_POLY6" $HOME/ComPlat/DELFIN/delfin/manta/_energy_terms.py 2>/dev/null; then
  echo "ABBRUCH: DELFIN_FFREE_POLY6 steht nicht in der Quelle."; exit 2
fi
WAIT_PID="${1:-}"
if [ -n "$WAIT_PID" ]; then
  echo "===== warte auf PID $WAIT_PID  $(date -u +%H:%M:%S) ====="
  while kill -0 "$WAIT_PID" 2>/dev/null; do sleep 60; done
fi
echo "===== starte poly6AB  $(date -u +%H:%M:%S) ====="
# The angle law only steers a build through the signature-theta targets, so the flag that
# switches those on has to be present in BOTH arms; otherwise the lever has nothing to act
# through and the run measures the wiring instead of the idea.
# ...and that has a consequence this comment did not draw until 2026-07-31: with the flag in
# both arms, the "champion" arm is NOT the champion.  That is the same disease that put
# DELFIN_B6_WIRED into both arms of ablateCD and produced an archive of see-saw d8 complexes
# nobody questioned.  loop.py now refuses an undeclared axis, so the intent has to be written
# down.  It is written down here: this run's verdict is about the signature-theta baseline,
# NOT about the shipped champion, and it can therefore not be a landing on its own.
# Expect the enforced reach probe to abort it (rc=3): _signature_theta is reached only through
# U_angle, i.e. only inside the functional, which the champion does not run.
export DELFIN_FFREE_ANGLE_BANDS=$HOME/agent_workspace/MANTA2/results/bands_v5_angles.tsv
export DELFIN_FFREE_THETA_SIGNATURE=1
export LOOP_ALLOW_EXTRA_AXES=1
export LOOP_PER_TIMEOUT=14400 LOOP_PARALLEL=300 LOOP_DETECT_PARALLEL=128
bash EYE/capped.sh --tier main 700G -- python harness/loop.py --pool full:1000 \
  --label poly6AB --config champion \
  --on DELFIN_FFREE_POLY6 --off '' --ab > results/poly6AB.log 2>&1
echo "===== poly6AB rc=$?  $(date -u +%H:%M:%S) ====="
grep -iE "REACH|BYTE-PARTITION|AFFECTED NEVER-WORSE|never_worse_ok|VERDICT" results/poly6AB.log | tail -6
echo "===== FERTIG  $(date -u +%H:%M:%S) ====="
