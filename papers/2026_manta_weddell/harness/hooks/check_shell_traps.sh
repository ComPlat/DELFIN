#!/bin/bash
# PreToolUse guard on Bash: the four shell traps this campaign keeps walking into.
#
# User 2026-07-31: "was gehoert alles in die Hook, damit du nicht mehr immer die gleichen
# Fehler machst?"  Each of these is already written down as a rule, and each was walked into
# again anyway -- three of them on the SAME DAY.  A rule that has to be remembered is not a
# rule, it is a hope.
#
#   1) pkill -f / pgrep -f that matches ITS OWN command line.  Hit three times on 2026-07-31:
#      `pkill -f chain_poly6AB.sh` killed the shell issuing it, because that shell's argv
#      contains the pattern; later the same trick returned the caller's own PID and killing it
#      aborted the command while the real queue survived.  Sibling of the known waiter rule
#      ("a waiter must not see itself"), on the kill side.
#   2) kill with an unquoted variable.  In zsh a variable does NOT word-split, so `kill -9
#      $KIDS` passes 64 PIDs as ONE argument and kills NOTHING -- with the error hidden by
#      2>/dev/null.  Recorded 2026-07-30; the fix is `| xargs -r kill -9` and COUNTING after.
#   3) capped.sh with a bare number.  `capped.sh 450` means 450 BYTES, not 450 GB -> instant
#      fake OOM.  Recorded 2026-07-17.
#   4) a long job backgrounded with a plain `&`.  It dies with the session, silently.  That is
#      how four queued A/B chains disappeared on 2026-07-31 while still "waiting": their last
#      log line was the wait announcement and their archives stayed empty.
#
# WARNS by default, blocks only 1) and 3) -- the two that destroy work rather than waste it.
# SHELL_TRAPS_ACK=1 proceeds.  A guard that cannot be satisfied gets switched off.
#
# Contract: stdin = PreToolUse JSON.  exit 2 + stderr = BLOCK; exit 0 = ALLOW.

INPUT="$(cat)"
command -v jq >/dev/null 2>&1 || exit 0
[ "${SHELL_TRAPS_ACK:-0}" = "1" ] && exit 0
CMD="$(printf '%s' "$INPUT" | jq -r '.tool_input.command // empty' 2>/dev/null)"
[ -z "$CMD" ] && exit 0

# A commit message legitimately QUOTES shell snippets -- this very hook was blocked by its own
# commit, which described the pkill trap it guards against.  A guard that cannot document
# itself is over-eager, and over-eager guards get switched off.  Text is not a command.
printf '%s' "$CMD" | grep -qE 'git .*commit' && exit 0

deny() { echo "BLOCKED (shell_traps): $1" >&2; shift; printf '%s\n' "$@" >&2
         echo "  SHELL_TRAPS_ACK=1 to proceed anyway." >&2; exit 2; }
warn() { echo "WARN (shell_traps): $1" >&2; shift; printf '%s\n' "$@" >&2; }

# --- 1) self-matching pkill -------------------------------------------------------------------
# A bracketed pattern ([c]hain) cannot match itself and is the accepted way out.
if printf '%s' "$CMD" | grep -qE 'pkill[[:space:]]+(-[a-zA-Z]+[[:space:]]+)*-?f?[[:space:]]*["'\'']?[A-Za-z0-9_./-]' \
   && ! printf '%s' "$CMD" | grep -q 'pkill[^|;]*\['; then
  deny "pkill -f matches its OWN command line -- it kills this shell, not the target." \
       "  Seen three times on 2026-07-31.  Do one of:" \
       "    pgrep -af PATTERN            # LOOK first, note the real PID" \
       "    kill -9 <PID>                # kill by number" \
       "    pkill -f '[c]hain_foo'       # bracket so the pattern cannot match itself"
fi

# --- 2) kill with an unquoted variable (zsh does not word-split) -------------------------------
if printf '%s' "$CMD" | grep -qE 'kill([[:space:]]+-[0-9A-Za-z]+)?[[:space:]]+\$[A-Za-z_{]' \
   && ! printf '%s' "$CMD" | grep -q 'xargs'; then
  warn "kill with an unquoted variable: in zsh that is ONE argument, so it kills nothing." \
       "  The error is usually hidden by 2>/dev/null.  Use:" \
       "    ... | xargs -r kill -9      and then COUNT what is left."
fi

# --- 3) capped.sh memory without a unit --------------------------------------------------------
if printf '%s' "$CMD" | grep -q 'capped\.sh' \
   && printf '%s' "$CMD" | grep -qE 'capped\.sh([[:space:]]+--tier[[:space:]]+[a-z0-9]+)?[[:space:]]+[0-9]{2,4}([[:space:]]|$)'; then
  deny "capped.sh with a BARE number: that is BYTES, not GB -> instant fake OOM." \
       "  Write the unit: 450G / 700G / 150G."
fi

# --- 4) long job backgrounded without setsid/nohup ---------------------------------------------
if printf '%s' "$CMD" | grep -qE '&[[:space:]]*$|&[[:space:]]*;' \
   && printf '%s' "$CMD" | grep -qE 'chain_[a-zA-Z0-9_]+\.sh|loop\.py|capped\.sh' \
   && ! printf '%s' "$CMD" | grep -qE 'setsid|nohup'; then
  warn "a long job backgrounded with a plain '&' dies with the session, silently." \
       "  Four queued A/B chains vanished that way on 2026-07-31, still 'waiting'." \
       "  Use:  setsid nohup bash harness/chain_X.sh > results/X.log 2>&1 < /dev/null & disown"
fi

exit 0
