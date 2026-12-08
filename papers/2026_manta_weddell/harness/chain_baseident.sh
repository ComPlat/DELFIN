#!/usr/bin/env bash
# BASELINE IDENTITY: does the work branch, with every new flag OFF, still build EXACTLY what
# the champion (local main) builds?  User 2026-07-31: "ich will nicht das wir wieder schlechter
# werden ohne das wir es merken."  Every A/B this week used --off "" on the WORK branch as its
# champion arm; if that arm has drifted, all four verdicts compared two moved baselines and the
# claim "all flags default OFF -> byte-identical" in commit a0132d2a is unverified assertion.
# So build the SAME pool from BOTH sources and compare bytes.  Determinism is on by default
# (LOOP_DETERMINISTIC=1), so a difference is code, not scheduling.
set -uo pipefail
cd $HOME/agent_workspace/MANTA2
WT=$HOME/ComPlat/DELFIN/.claude/worktrees/champ-main-check
POOL="${POOL:-full:40}"

WAIT_PID="${1:-}"
if [ -n "$WAIT_PID" ]; then
  echo "[baseident] waiting for pid $WAIT_PID"
  while kill -0 "$WAIT_PID" 2>/dev/null; do sleep 60; done
fi

echo "[baseident] === arm A: local main ($(git -C $WT rev-parse --short HEAD)) ==="
DELFIN_SRC="$WT" EYE/capped.sh --tier side2 400G -- \
  python harness/loop.py --pool "$POOL" --label baseMAIN --config champion --on ''
echo "[baseident] === arm B: work branch ($(git -C $HOME/ComPlat/DELFIN rev-parse --short HEAD)), all flags OFF ==="
EYE/capped.sh --tier side2 400G -- \
  python harness/loop.py --pool "$POOL" --label baseWORK --config champion --on ''

echo "[baseident] === byte comparison ==="
A=results/archive_baseMAIN; B=results/archive_baseWORK
[ -d "$A" ] || A=results/probe_baseMAIN_on
[ -d "$B" ] || B=results/probe_baseWORK_on
# A test that did not run must not render a verdict.  The first attempt printed "BASELINE HAS
# DRIFTED" after loop.py had refused BOTH arms for a missing --on: zero builds, one stale file
# in the glob, and a confident conclusion.  Refuse instead of concluding.
n_expect="${POOL##*:}"
if [ ! -d "$A" ] || [ ! -d "$B" ]; then
  echo "[baseident] ABORT: an arm produced no archive ($A / $B) -- nothing was compared."
  exit 3
fi
n=0; diff_n=0; miss=0
for f in "$A"/*.xyz; do
  b="$B/$(basename "$f")"
  n=$((n+1))
  if [ ! -f "$b" ]; then miss=$((miss+1)); continue; fi
  cmp -s "$f" "$b" || { diff_n=$((diff_n+1)); echo "  DIFFERS: $(basename "$f")"; }
done
echo "[baseident] compared $n systems: $diff_n differ, $miss missing on the work side"
if [ "$n" -lt $(( n_expect / 2 )) ]; then
  echo "[baseident] ABORT: only $n of ~$n_expect systems present -- too little was built to judge."
  exit 3
fi
if [ "$diff_n" -eq 0 ] && [ "$miss" -eq 0 ] && [ "$n" -gt 0 ]; then
  echo "[baseident] VERDICT: work branch with flags OFF is BYTE-IDENTICAL to champion."
else
  echo "[baseident] VERDICT: BASELINE HAS DRIFTED -- every A/B off-arm this week is suspect."
fi
