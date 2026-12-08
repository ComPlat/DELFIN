#!/bin/bash
# PreToolUse guard on Write/Edit into the CONSTRUCTION SOURCE (user 2026-07-31: "kannst du ab
# jetzt immer pruefen ob du auch in aktiven Pfaden baust? sonst macht das ja keinen Sinn").
#
# WHY.  Three flags in a row measured ZERO reach -- both A/B arms byte-identical, hours of box
# time spent to learn that the code never ran:
#     DELFIN_FFREE_BITE_MEASURED   sat in assemble_multichelate, which only self-tests call
#     DELFIN_FFREE_TRILAT_BOUNDS   0/57 systems changed
#     DELFIN_FFREE_LP_ORIENT       0/118 systems changed, beta identical to the last digit
# Every one of them was a correct idea in a function the champion does not reach for those
# systems.  Nothing in the toolchain asked the one question that would have caught it early:
# WHO CALLS THIS?
#
# WHAT IT DOES.  Finds the function the edit lands inside, then walks the call graph UPWARDS
# through delfin/ and reports what it finds:
#     no caller at all                       -> dead
#     callers are only tests / __main__      -> dead in production (the BITE_MEASURED case)
#     otherwise                              -> prints the chain so the target is visible
#
# WHAT IT CANNOT DO, stated so it is not over-trusted: reachability is STATIC.  A function with
# a live caller can still never run for the systems in a pool, because the caller returns early
# -- _fffree_chelate_isomers bails to legacy on kappa>=4, on aromatic CN5, on a valence error.
# Only a build measures that, which is what the loop's reach probe is for.  This hook removes
# the cheap half of the mistake; the probe still has to catch the rest.
#
# WARNS, does not forbid: CHECK_REACHABLE_ACK=1 proceeds.  A guard that cannot be satisfied
# gets switched off, and a switched-off guard is worse than none.
#
# Contract: stdin = PreToolUse JSON.  exit 2 + stderr = BLOCK; exit 0 = ALLOW.

INPUT="$(cat)"
command -v jq >/dev/null 2>&1 || exit 0
[ "${CHECK_REACHABLE_ACK:-0}" = "1" ] && exit 0

FILE="$(printf '%s' "$INPUT" | jq -r '.tool_input.file_path // empty' 2>/dev/null)"
OLD="$(printf '%s' "$INPUT" | jq -r '.tool_input.old_string // empty' 2>/dev/null)"
case "$FILE" in
  */ComPlat/DELFIN/delfin/*.py) ;;
  *) exit 0 ;;                       # only the construction source has this failure mode
esac
[ -f "$FILE" ] || exit 0             # a brand-new file has no enclosing function yet
[ -z "$OLD" ] && exit 0              # full-file Write: nothing to locate

SRC=$HOME/ComPlat/DELFIN/delfin

# --- the function the edit lands inside ------------------------------------------------------
ANCHOR="$(printf '%s' "$OLD" | head -1 | sed 's/^[[:space:]]*//')"
[ -z "$ANCHOR" ] && exit 0
LINE="$(grep -nF -- "$ANCHOR" "$FILE" 2>/dev/null | head -1 | cut -d: -f1)"
[ -z "$LINE" ] && exit 0
FN="$(awk -v L="$LINE" 'NR<=L && /^[[:space:]]*def /{f=$0} END{print f}' "$FILE" \
      | sed 's/^[[:space:]]*def //; s/(.*//')"
[ -z "$FN" ] && exit 0
case "$FN" in __*) exit 0 ;; esac

# --- who calls it ----------------------------------------------------------------------------
CALLERS="$(timeout 12 grep -rn --include=*.py "\b${FN}(" "$SRC" 2>/dev/null \
           | grep -v "^${FILE}:${LINE}:" | grep -v "def ${FN}(" | grep -v "/\.claude/")"
N="$(printf '%s' "$CALLERS" | grep -c . )"

if [ "$N" -eq 0 ]; then
  echo "STOP (check_reachable): ${FN}() has NO caller anywhere in delfin/." >&2
  echo "  Building here cannot change any output.  Find the function the champion" >&2
  echo "  actually uses for these systems, or wire this one in first." >&2
  echo "  CHECK_REACHABLE_ACK=1 to proceed anyway." >&2
  exit 2
fi

# A caller counts as production by the function it SITS IN, not by the text of the call line.
# The first version filtered the line and let assemble_multichelate through as "live", because
# its two callers read `syms, P = assemble_multichelate(...)` -- nothing in that text says
# self-test; the enclosing _self_test_bite_law() does.  Resolve each caller to its own
# enclosing def and judge that.
LIVE=""
while IFS= read -r c; do
  [ -z "$c" ] && continue
  cf="${c%%:*}"; rest="${c#*:}"; cl="${rest%%:*}"
  encl="$(awk -v L="$cl" 'NR<=L && /^[[:space:]]*def /{f=$0} END{print f}' "$cf" 2>/dev/null \
          | sed 's/^[[:space:]]*def //; s/(.*//')"
  case "$encl" in
    _self_test*|*self_test*|selftest*|test_*|_smoke*|"") continue ;;
  esac
  case "$cf" in *"/test"*|*"_test.py") continue ;; esac
  LIVE="${LIVE}${c}"$'\n'"        [in ${encl}()]"$'\n'
done <<< "$CALLERS"
NL="$(printf '%s' "$LIVE" | grep -c ":" )"
if [ "$NL" -eq 0 ]; then
  echo "STOP (check_reachable): every caller of ${FN}() is a TEST or a __main__ block." >&2
  printf '%s\n' "$CALLERS" | head -4 | sed 's/^/    /' >&2
  echo "  This is the DELFIN_FFREE_BITE_MEASURED case exactly: a correct fix in a function" >&2
  echo "  the production path never calls.  CHECK_REACHABLE_ACK=1 to proceed anyway." >&2
  exit 2
fi

# --- reachable, but say from where, and name the second step of the chain ---------------------
echo "[check_reachable] ${FN}() has ${NL} production caller(s):" >&2
printf '%s\n' "$LIVE" | head -3 | sed 's|.*/delfin/|    delfin/|' >&2
UP="$(printf '%s' "$LIVE" | head -1 | cut -d: -f1)"
UPFN="$(printf '%s' "$LIVE" | head -1 | cut -d: -f2)"
[ -n "$UP" ] && [ -n "$UPFN" ] && {
  P="$(awk -v L="$UPFN" 'NR<=L && /^[[:space:]]*def /{f=$0} END{print f}' "$UP" \
       | sed 's/^[[:space:]]*def //; s/(.*//')"
  [ -n "$P" ] && echo "    ...inside ${P}()  <- check THIS one returns early for your systems" >&2
}
echo "[check_reachable] static only: a live caller can still return early. The loop's" >&2
echo "                  reach probe is what proves a flag reaches a build." >&2
exit 0
