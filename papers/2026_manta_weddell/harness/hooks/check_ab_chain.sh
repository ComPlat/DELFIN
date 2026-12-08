#!/bin/bash
# PreToolUse guard on writing an A/B chain script (harness/chain_*.sh).
#
# User 2026-07-31: "nimm sie in hook mit auf" -- the three habits that kept costing box time:
# measure on the PRODUCTION path (not a toy), check a number before reporting it, and never
# render a verdict without proven reach.  Two of them collapse into one mechanical question
# that can be asked BEFORE a single system is built:
#
#     can this A/B measure anything at all?
#
# It is the cheapest question in the campaign and it was never asked.  On 2026-07-31 three
# runs answered it the expensive way -- after the build:
#     DELFIN_FFREE_BITE_MEASURED   the flag sat in a function only self-tests call
#     DELFIN_FFREE_TRILAT_BOUNDS   0/57 systems changed
#     DELFIN_FFREE_LP_ORIENT       0/118 changed, both arms identical to the last digit
# Roughly nine hours of box time to learn that the code never ran.
#
# FOUR CHECKS, in rising cost:
#   1  the flag under --on / --ablate EXISTS in the DELFIN source            (block)
#   2  the code that READS it has a live, non-test caller                    (block)
#   3  the chain does not switch the reach probe off                        (block)
#   4  the chain measures its OWN target quantity in both arms              (warn)
#
# Check 4 is the "check the number" habit made mechanical.  A chain that only reads the gate's
# verdict cannot tell a WRONG MECHANISM from a wrong verdict: flapAB reported valid 9->8 over a
# reach of 10/141 and said nothing about whether the mechanism worked.  chain_lporientAB and
# chain_hfollowAB measure beta and X-H geometry in BOTH arms, so a null result is readable
# either way.
#
# Blocks 1-3 (they waste hours), warns on 4.  AB_CHAIN_ACK=1 proceeds.
# Contract: stdin = PreToolUse JSON.  exit 2 + stderr = BLOCK; exit 0 = ALLOW.

INPUT="$(cat)"
command -v jq >/dev/null 2>&1 || exit 0
[ "${AB_CHAIN_ACK:-0}" = "1" ] && exit 0

FILE="$(printf '%s' "$INPUT" | jq -r '.tool_input.file_path // empty' 2>/dev/null)"
BODY="$(printf '%s' "$INPUT" | jq -r '.tool_input.content // .tool_input.new_string // empty' 2>/dev/null)"
case "$FILE" in */harness/chain_*.sh) ;; *) exit 0 ;; esac
[ -z "$BODY" ] && exit 0
printf '%s' "$BODY" | grep -qE '\-\-on|\-\-ablate' || exit 0     # not an A/B chain

SRC=$HOME/ComPlat/DELFIN/delfin

FLAGS="$(printf '%s' "$BODY" \
  | grep -oE '\-\-(on|ablate)[[:space:]]+[A-Z][A-Z0-9_,]*' \
  | sed -E 's/--(on|ablate)[[:space:]]+//' | tr ',' '\n' | sort -u)"
[ -z "$FLAGS" ] && exit 0

# --- 3) reach probe must stay on ---------------------------------------------------------------
if printf '%s' "$BODY" | grep -qE 'LOOP_REACH_PROBE=0'; then
  echo "BLOCKED (ab_chain): this chain switches the REACH PROBE off." >&2
  echo "  The probe is what turns 'zero reach' from a 5-hour discovery into a 20-minute one." >&2
  echo "  AB_CHAIN_ACK=1 to proceed anyway." >&2
  exit 2
fi

for F in $FLAGS; do
  # --- 1) does the flag exist in the source? ---------------------------------------------------
  HIT="$(timeout 12 grep -rn --include=*.py "\"${F}\"\|'${F}'" "$SRC" 2>/dev/null | head -1)"
  if [ -z "$HIT" ]; then
    echo "BLOCKED (ab_chain): ${F} does not exist anywhere in delfin/." >&2
    echo "  Both arms would be byte-identical and the run would measure nothing." >&2
    echo "  AB_CHAIN_ACK=1 to proceed anyway." >&2
    exit 2
  fi
  # --- 2) is the code that reads it reachable from production? ---------------------------------
  HF="${HIT%%:*}"; HL="$(printf '%s' "${HIT#*:}" | cut -d: -f1)"
  FN="$(awk -v L="$HL" 'NR<=L && /^[[:space:]]*def /{f=$0} END{print f}' "$HF" 2>/dev/null \
        | sed 's/^[[:space:]]*def //; s/(.*//')"
  [ -z "$FN" ] && continue                       # module level: always reached on import
  CALLERS="$(timeout 12 grep -rn --include=*.py "\b${FN}(" "$SRC" 2>/dev/null | grep -v "def ${FN}(")"
  LIVE=0
  while IFS= read -r c; do
    [ -z "$c" ] && continue
    cf="${c%%:*}"; rest="${c#*:}"; cl="${rest%%:*}"
    encl="$(awk -v L="$cl" 'NR<=L && /^[[:space:]]*def /{f=$0} END{print f}' "$cf" 2>/dev/null \
            | sed 's/^[[:space:]]*def //; s/(.*//')"
    case "$encl" in *self_test*|test_*|_smoke*) continue ;; esac
    LIVE=$((LIVE+1))
  done <<< "$CALLERS"
  if [ "$LIVE" -eq 0 ]; then
    echo "BLOCKED (ab_chain): ${F} is read inside ${FN}(), which has NO production caller." >&2
    echo "    ${HF##*/delfin/}:${HL}" >&2
    echo "  This is the BITE_MEASURED case exactly -- a correct idea in a dead function." >&2
    echo "  Wire it into the path the champion takes first, then measure." >&2
    echo "  AB_CHAIN_ACK=1 to proceed anyway." >&2
    exit 2
  fi
  echo "[ab_chain] ${F}: read in ${FN}(), ${LIVE} production caller(s) -- reachable." >&2
done

# --- 4) does the chain measure its own target quantity? ----------------------------------------
if ! printf '%s' "$BODY" | grep -qE 'for arm in|weddell/tools|tools/[a-z_]+\.py|reality-report'; then
  echo "WARN (ab_chain): this chain reads only the gate's verdict." >&2
  echo "  Then a negative result cannot be told apart from a wrong mechanism -- flapAB" >&2
  echo "  reported valid 9->8 over a reach of 10/141 and said nothing about the idea." >&2
  echo "  Measure the quantity the fix TARGETS in BOTH arms, as chain_lporientAB does." >&2
fi
exit 0
