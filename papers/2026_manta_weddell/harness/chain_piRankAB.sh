#!/usr/bin/env bash
# chain_piRankAB.sh — quality in every frame, from RANKING instead of from constructing.
#
# WHAT THE ARCHIVE SAYS (995 built systems, 4507 planar conjugated donors).  A conjugated
# donor's lone pair lies in its pi plane, so the metal lies in that plane; the angle out of
# it is the flapping the user sees.  Measured:
#
#   all frames        p50  7.8 deg     28.8 % beyond 20 deg
#   frame 0 only      p50  5.9 deg     25.0 % beyond 20 deg
#   BEST frame/system p50  3.3 deg  |  WORST frame p50 22.3 deg
#   593 multi-frame systems: best frame already under  5 deg in 59 %
#                                                under 10 deg in 72 %
#
# So in 72 % of systems the pi-planar geometry IS ALREADY BUILT -- it just sits unranked
# beside the tilted one.  Roughly 19 degrees of quality per system are already paid for and
# never collected.
#
# WHY RANKING AND NOT CONSTRUCTION.  Constructing it was tried today and measured: forcing
# the plane in the seating (DELFIN_FFREE_LP_ORIENT) plus uniform polydentate scaling moved
# the median by 0.1 deg on 116 real systems -- nothing.  Ranking needs no new geometry, no
# coupling between r and the bite, and cannot tear a ligand: it only reorders.
#
# THE LEVER ALREADY EXISTS AND IS DARK.  DELFIN_RANK_PI_COPLANAR in _conformer_rank.py,
# default OFF, and already Pareto-gated: it promotes the most-coplanar frame to the front
# ONLY when it gains meaningfully on pi AND worsens NOTHING else (coordination angle,
# non-bonded contact, clash).  That guard exists because ranking on pi alone once produced
# 6 eye-wins against 6 eye-regressions -- a Goodhart failure the gate fixes.  Fifth
# mechanism found this week that was built, correct, and never reached its case.
#
# COMPLETENESS IS UNTOUCHED: nothing is dropped, only ordered.  Whoever takes frame 0 gets
# the better geometry; whoever wants the whole manifold still has it.
set -u
cd $HOME/agent_workspace/MANTA2

if ! grep -q "DELFIN_RANK_PI_COPLANAR" $HOME/ComPlat/DELFIN/delfin/manta/_conformer_rank.py 2>/dev/null; then
  echo "ABBRUCH: DELFIN_RANK_PI_COPLANAR steht nicht in der Quelle."
  exit 2
fi

WAIT_PID="${1:-}"
if [ -n "$WAIT_PID" ]; then
  echo "===== warte auf PID $WAIT_PID  $(date -u +%H:%M:%S) ====="
  while kill -0 "$WAIT_PID" 2>/dev/null; do sleep 60; done
fi
echo "===== starte piRankAB  $(date -u +%H:%M:%S) ====="

export LOOP_PER_TIMEOUT=14400 LOOP_PARALLEL=300 LOOP_DETECT_PARALLEL=128
bash EYE/capped.sh --tier main 700G -- python harness/loop.py --pool full:1000 \
  --label piRankAB --config champion \
  --on DELFIN_RANK_PI_COPLANAR --off '' --ab > results/piRankAB.log 2>&1
echo "===== piRankAB rc=$?  $(date -u +%H:%M:%S) ====="
grep -iE "BYTE-PARTITION|AFFECTED NEVER-WORSE|never_worse_ok|VERDICT|build (off|on)" results/piRankAB.log | tail -8
# The eye judges topology and completeness; the flapping needs its own number, and it is
# the whole point of this run.  Frame 0 only -- ranking changes which frame leads, nothing
# else, so any other frame count would dilute exactly the effect under test.
echo "--- pi-Planaritaet am FUEHRENDEN Frame (das, was der Ranker bewegt) ---"
for arm in off on; do
  printf "%s: " "$arm"
  python weddell/tools/flap_audit.py "results/archive_piRankAB_$arm" --top 0 --frames 1 \
    2>/dev/null | sed -n '4p'
done
echo "===== FERTIG  $(date -u +%H:%M:%S) ====="
