#!/bin/bash
# PreToolUse guard: a DETECTOR THAT NOTHING CALLS IS NOT A DETECTOR.
#
# WHY (2026-08-03).  The User looked at a built structure, saw donor H folded into the metal and
# sp3 donors built planar, and asked whether the eye should not catch that.  The detectors for
# exactly those two defects EXIST -- find_donor_h_toward_metal.py and
# find_sp3_carbon_donor_geometry.py -- and eye.py calls neither.  Their own docstrings even say
# that nothing else can see these defects.
#
# It was not a regression.  Measured with git: NOT ONE currently-dark detector has ever appeared
# in eye.py, in the whole history.  They arrived on 2026-07-03 in a single commit that MOVED the
# whole battery (107 modules) into weddell/ -- a file move, not a wiring -- and eye.py imports
# every axis BY HAND, one flag and one row block each.  Whatever the move brought along stayed
# silent unless eye.py already knew the name.
#
# The counted state on the day this hook was written:
#     wired 24 | dark WITH a frame interface 25 | standalone tools 41  ->  48 % of axes wired
#
# So the real defect was never the single missing wire.  It was that there was NO LIST, so each
# gap was rediscovered by accident (POLY6 in the parked functional, the 32 two-F flags, now 25
# detectors) and it felt like "always wiring something new" while it was always something OLD.
#
# WHAT IT DOES.  On a Write/Edit to weddell/detectors/{find,metric}_*.py it asks the one question
# nobody was asking: DOES THE EYE CALL THIS?  If not, it says so and points at the census.
# Only files with a FRAME interface count -- a batch analysis or a CSD study has no business in
# eye.py and must not be nagged about.
#
# WARNS, does not forbid: CHECK_WIRED_ACK=1 proceeds.  A guard that cannot be satisfied gets
# switched off, and a switched-off guard is worse than none.
#
# Contract: stdin = PreToolUse JSON.  exit 2 + stderr = BLOCK; exit 0 = ALLOW.

INPUT="$(cat)"
command -v jq >/dev/null 2>&1 || exit 0
[ "${CHECK_WIRED_ACK:-0}" = "1" ] && exit 0

FILE="$(printf '%s' "$INPUT" | jq -r '.tool_input.file_path // empty' 2>/dev/null)"
case "$FILE" in
  */weddell/detectors/find_*.py|*/weddell/detectors/metric_*.py) ;;
  *) exit 0 ;;
esac

EYE=$HOME/agent_workspace/MANTA2/weddell/eye.py
FV=$HOME/agent_workspace/MANTA2/weddell/detectors/full_verdict.py
[ -f "$EYE" ] || exit 0
MOD="$(basename "$FILE" .py)"

# already called somewhere in the eye -> nothing to say
grep -q "$MOD" "$EYE" 2>/dev/null && exit 0
# ... und die ZWEITE Ebene: die Batterie lebt in full_verdict.py mit Adaptern
# (adapt_donor_h_toward_metal usw.).  Nur eye.py zu pruefen meldete am 03.08. 25 Achsen
# als dunkel, die in Wahrheit adaptiert waren -- 48 % statt der echten 96 %.
grep -q "$MOD" "$FV" 2>/dev/null && exit 0

# a NEW file has no interface yet; judge what is being written, else what is on disk
BODY="$(printf '%s' "$INPUT" | jq -r '(.tool_input.content // .tool_input.new_string) // empty' 2>/dev/null)"
HAS_IF=0
printf '%s' "$BODY" | grep -qE '^def (analyze_frame|_scan_frame|inspect_|manifold_|[a-z_]*_frame)\(' && HAS_IF=1
if [ "$HAS_IF" = "0" ] && [ -f "$FILE" ]; then
  grep -qE '^def (analyze_frame|_scan_frame|inspect_|manifold_|[a-z_]*_frame)\(' "$FILE" 2>/dev/null && HAS_IF=1
fi
[ "$HAS_IF" = "1" ] || exit 0        # standalone tool: not an eye case, stay quiet

CENSUS=$HOME/agent_workspace/MANTA2/EYE/detector_wiring_census.sh
{
  echo "STOP (check_detector_wired): $MOD has a FRAME interface and eye.py never calls it."
  echo
  echo "  A detector nothing calls measures nothing.  No build is ever scored on it, no lever can"
  echo "  ever be judged by it, and the gap is invisible until somebody trips over it by accident"
  echo "  -- which is how 25 axes ended up dark without a single one ever having been removed."
  echo
  echo "  Either give it a call site in weddell/eye.py (flag + row columns, like the other axes),"
  echo "  or say plainly in its docstring that it is a standalone tool and drop the frame entry"
  echo "  point.  Both are fine.  Writing it and walking away is not."
  echo
  [ -x "$CENSUS" ] && echo "  Full picture:  bash $CENSUS"
  echo "  Deliberate (work in progress, wiring comes next): re-run with CHECK_WIRED_ACK=1."
} >&2
exit 2
