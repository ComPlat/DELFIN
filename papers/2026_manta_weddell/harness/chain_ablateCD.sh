#!/usr/bin/env bash
# chain_ablateCD.sh — confirm that removing U_C and U_D changes nothing.
#
# Both terms measured EXACTLY ZERO force on 107 real crystals and on our own frames, so
# they were removed.  A removal must be confirmed, not assumed: DELFIN_FFREE_TIER_CD=1
# puts them back, so both versions are runnable and the byte partition can decide.
#
# THE ARM CONSTRUCTION MATTERS.  loop.py's --ab builds the baseline with --on '' , so
# putting B6 in --on would compare "B6 with C/D" against "no B6 at all" -- a different
# question entirely.  DELFIN_B6_WIRED is therefore EXPORTED, which _one.py inherits for
# BOTH arms (it only forces the --on flags to 1 and the --off flags to 0, it never clears
# anything else).  The single difference between the arms is then Tier C/D.
#
# EXPECTED: byte-identical.  If it is, the removal is proven to change nothing -- the
# strongest form of never-worse there is -- and DELFIN_FFREE_TIER_CD can be deleted too.
# If it is NOT byte-identical, the zero-force measurement was wrong somewhere and the
# removal must be reverted; that would be the more interesting outcome.
set -u
cd $HOME/agent_workspace/MANTA2

WAIT_PID="${1:-}"
if [ -n "$WAIT_PID" ]; then
  echo "===== warte auf PID $WAIT_PID  $(date -u +%H:%M:%S) ====="
  while kill -0 "$WAIT_PID" 2>/dev/null; do sleep 60; done
fi
echo "===== starte ablateCD  $(date -u +%H:%M:%S) ====="

export DELFIN_B6_WIRED=1                       # both arms
export DELFIN_FFREE_BOND_BANDS=$HOME/agent_workspace/MANTA2/results/bands_v4.tsv
export DELFIN_FFREE_ANGLE_BANDS=$HOME/agent_workspace/MANTA2/results/bands_v4_angles.tsv
export LOOP_PER_TIMEOUT=14400 LOOP_PARALLEL=300 LOOP_DETECT_PARALLEL=128
bash EYE/capped.sh --tier main 700G -- python harness/loop.py --pool full:1000 \
  --label ablateCD --config champion \
  --on DELFIN_FFREE_TIER_CD --off '' --ab > results/ablateCD.log 2>&1
echo "===== ablateCD rc=$?  $(date -u +%H:%M:%S) ====="
grep -iE "BYTE-PARTITION|never_worse_ok|VERDICT|build (off|on)" results/ablateCD.log | tail -6
echo "===== ABLATION FERTIG  $(date -u +%H:%M:%S) ====="
