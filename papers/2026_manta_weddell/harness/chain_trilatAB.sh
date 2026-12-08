#!/usr/bin/env bash
# chain_trilatAB.sh — trilateration: the bite law, generalised to any denticity.
#
# WHERE THE GAP IS, traced in the source: _bite_aware_targets -- which IS the cosine law,
#   cos_t = (r1*r1 + r2*r2 - b_nat*b_nat) / (2*r1*r2)
# -- is called from exactly ONE place, inside _place_chelate_block, and that runs only for
# dent == 2.  Polydentates never receive it.  They go through _orient_chelate_to_vertices,
# whose default per-donor radial rescale moves each donor independently onto its ideal
# radius and, in its own docstring, "splays the ring open".  That is the earthquake root
# stated literally: rigid polydentates forced onto ideal vertices.
#
# And it matches the measurement: tri+ dentate carries the worst metal-out-of-plane tilt
# (p50 13.0 deg, 40 % beyond 20) and supplies 2271 of 4507 planar donors.
#
# THE TRADE-OFF THE CODE BELIEVED WAS UNAVOIDABLE.  Per-donor radial keeps the M-D lengths
# and splays the angles; the rigid-body fit keeps the ligand exact and lets M-D come out
# emergent, sometimes impossible (clathrochelate Co-O 1.49 against ~1.95, a 24 % collapse,
# which is why a cage-crush guard exists).  It only had to choose because the TARGETS were
# ideal polyhedron vertices the ligand cannot reach.
#
# TRILATERATION MOVES THE TARGETS FIRST:
#     |x_i| = r_i            the M-D length
#     |x_i - x_j| = D_ij     the separation the LIGAND already has
# and the coordination angles follow.  k = 2 reduces to the cosine law, so bidentate and
# macrocycle become one rule.  No ideal polyhedron in it, no metal named, no angle table --
# only the k M-D lengths, the one quantity for which no theory exists.
#
# Self-tested, both errors reported side by side (Angstrom):
#   tridentate 2.1 A   radial 0.000/0.420   rigid 0.182/0.000   TRILAT 0.000/0.000
#   tridentate 2.4 A   radial 0.000/0.844   rigid 0.368/0.000   TRILAT 0.000/0.000
#   tetradentate       radial 0.000/1.628   rigid 0.841/0.000   TRILAT 0.706/0.000
# The tetradentate case is over-determined and trilateration does NOT pretend otherwise:
# it holds the ligand exact and leaves a stated 0.706 A M-D residual (better than rigid's
# 0.841) instead of hiding the conflict.  A residual that can be read is a measurement.
#
# THE TARGET NUMBER, reference-free and already measured on the production path: 29 % of
# built chelate bites come out beyond 92 deg, a region real chelates essentially do not
# occupy (49 measured bins, 98 % below 90, none above 95).  That must go toward zero.
set -u
cd $HOME/agent_workspace/MANTA2

if ! grep -q "DELFIN_FFREE_TRILATERATE" $HOME/ComPlat/DELFIN/delfin/manta/assemble_complex.py 2>/dev/null; then
  echo "ABBRUCH: DELFIN_FFREE_TRILATERATE steht nicht in der Quelle."
  exit 2
fi

WAIT_PID="${1:-}"
if [ -n "$WAIT_PID" ]; then
  echo "===== warte auf PID $WAIT_PID  $(date -u +%H:%M:%S) ====="
  while kill -0 "$WAIT_PID" 2>/dev/null; do sleep 60; done
fi
echo "===== starte trilatAB  $(date -u +%H:%M:%S) ====="

export LOOP_PER_TIMEOUT=14400 LOOP_PARALLEL=300 LOOP_DETECT_PARALLEL=128
bash EYE/capped.sh --tier main 700G -- python harness/loop.py --pool full:1000 \
  --label trilatAB --config champion \
  --on DELFIN_FFREE_TRILATERATE --off '' --ab > results/trilatAB.log 2>&1
echo "===== trilatAB rc=$?  $(date -u +%H:%M:%S) ====="
grep -iE "REACH|BYTE-PARTITION|AFFECTED NEVER-WORSE|never_worse_ok|VERDICT|build (off|on)" \
  results/trilatAB.log | tail -8
echo "--- der gebaute Chelatbiss (Kristalle: Mittel 80.4, 98 % unter 90, keiner ueber 95) ---"
for arm in off on; do
  echo "  == $arm =="
  python weddell/tools/flap_audit.py "results/archive_trilatAB_$arm" --bite --frames 3 \
    2>/dev/null | tail -6
done
echo "--- und das Kippen aus der Ebene ---"
for arm in off on; do
  printf "  %s: " "$arm"
  python weddell/tools/flap_audit.py "results/archive_trilatAB_$arm" --top 0 --frames 3 \
    2>/dev/null | sed -n '4p'
done
echo "===== FERTIG  $(date -u +%H:%M:%S) ====="
