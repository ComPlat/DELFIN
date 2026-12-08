#!/usr/bin/env bash
# HYDROGENS RIDE WITH THEIR PARENT.  DELFIN_FFREE_H_FOLLOW=1.
#
# THE DEFECT, found by measuring rather than by reading code (user: "H muessen mitgefuehrt
# werden").  The per-donor rescale in assemble_complex.py moves the DONOR ATOM and nothing
# else -- its hydrogens stay where the embed put them.  A donor that carries hydrogens (an
# amine N-H, a hydroxyl O-H, an agostic C-H) therefore has its heavy atom displaced radially
# while the H stay behind, corrupting the X-H length AND its direction by exactly the
# displacement.  The cage-crush guard does the same.
#
# WHY WE KNOW THE PLACEMENT RULE IS RIGHT AND ONLY THE TAIL IS WRONG.  h_geometry.py over
# 296696 X-H bonds of the champion archive, reference-free:
#
#     median X-H:  aromatic C-H 1.080   methyl 1.109   N-H 1.034   O-H 0.990  (all textbook)
#     the tail:    C|2|2|1 p10 = 0.948 A;  C|1|3|1 spans 0.886-1.237;
#                  direction deviation p90 = 58 deg where its own median is 6
#
# A rule that produces correct medians does not produce that tail.  Being left behind by a
# later move does.
#
# AND THE TRAP WE AVOIDED: CCDC cannot referee this.  Crystal C-H sit at p10/p50/p90 =
# 0.930/0.949/0.960 with a 0.45 deg direction width -- a RIDING MODEL, not a measurement.
# Calibrating our hydrogens against it would have "fixed" ones that were already correct.
#
# Additive in the strict sense: it invents no geometry, it PRESERVES what the embed already
# had, and no heavy atom moves differently than before.  Flag off -> byte-identical.
set -uo pipefail
cd $HOME/agent_workspace/MANTA2

if ! grep -q "H_FOLLOW" $HOME/ComPlat/DELFIN/delfin/manta/assemble_complex.py; then
  echo "[hfollowAB] FLAG ABSENT from the source -- refusing to measure nothing."; exit 2
fi

: "${HF_TIER:=side}" ; : "${HF_MEM:=150G}"
export LOOP_PER_TIMEOUT=14400 LOOP_PARALLEL="${LOOP_PARALLEL:-150}" LOOP_DETECT_PARALLEL=96
echo "===== starte hfollowAB  $(date -u +%H:%M:%S) ====="
bash EYE/capped.sh --tier "$HF_TIER" "$HF_MEM" -- python harness/loop.py --pool full:1000 \
  --label hfollowAB --config champion \
  --on DELFIN_FFREE_H_FOLLOW --off '' --ab > results/hfollowAB.log 2>&1
echo "===== hfollowAB rc=$?  $(date -u +%H:%M:%S) ====="
grep -iE "REACH|BYTE-PARTITION|AFFECTED NEVER-WORSE|never_worse_ok|VERDICT|reality" \
  results/hfollowAB.log | tail -14

# MECHANISM CHECK -- did the quantity the fix targets actually move?  Independent of the
# gate's verdict, because a fix whose own target does not move is a wrong mechanism, and that
# has to stay visible even when the verdict is negative for some other reason.
for arm in off on; do
  d="results/probe_hfollowAB_${arm}"
  [ -d "$d" ] || { echo "[hfollowAB] no archive for arm $arm"; continue; }
  echo "----- X-H geometry, arm $arm -----"
  ( cd weddell && nice -n 19 python tools/h_geometry.py ours "../$d" --jobs 6 --max-sys 300 \
      --out "/tmp/hgeom_${arm}.json" >/dev/null 2>&1 \
    && python tools/h_geometry.py cmp "/tmp/hgeom_${arm}.json" \
         ../results/hgeom_cryst.json --min-n 60 2>&1 | head -12 )
done
