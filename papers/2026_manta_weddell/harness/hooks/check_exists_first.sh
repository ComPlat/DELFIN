#!/bin/bash
# PreToolUse guard on Write/Edit (user 2026-07-31: "immer erst schauen ob es das schon gibt,
# nicht doppelt bauen").
#
# WHY THIS EXISTS.  On 2026-07-31 five things were built that were already there, all in one
# day, all the same mistake in different clothes:
#   * B6 was wired again -- it existed and never RAN (an early return 2260 lines above it)
#   * DELFIN_FFREE_BITE_MEASURED was added into assemble_multichelate, which only self-tests call
#   * _bite_aware_targets was rebuilt -- it WAS the cosine law, already in production
#   * _fix_hapto_donor_h was rebuilt -- it existed, merely out of scope
#   * DELFIN_RANK_PI_COPLANAR was rebuilt -- it existed, dark
# Later the same day DELFIN_FFFREE_D8_SQ_ISO turned out to already implement exactly the d8
# square-planar imposition that was about to be written from scratch.  Checking first has been
# the single highest-value habit of the campaign; a habit that depends on remembering is not a
# habit, so it belongs in the toolchain.
#
# WHAT IT DOES.  Reads the content being written, extracts the identifiers that MATTER for this
# failure mode -- new `def` names and new DELFIN_/WEDDELL_/LOOP_ environment flags -- and greps
# the two source trees for them.  If one already exists somewhere else, it says WHERE and stops.
#
# It WARNS, it does not forbid: a duplicate name is sometimes correct (an override, a worktree
# copy, a deliberate re-export).  Set CHECK_EXISTS_ACK=1 in the environment to proceed after
# reading the report.  A guard that cannot be satisfied gets disabled, and a disabled guard is
# worse than none -- this file's neighbour, enforce_loop.sh, carries the same lesson about a
# check that silently turned into a no-op.
#
# Contract: stdin = PreToolUse JSON.  exit 2 + stderr = BLOCK; exit 0 = ALLOW.

INPUT="$(cat)"
command -v jq >/dev/null 2>&1 || exit 0        # fail-open: never break the session

TOOL="$(printf '%s' "$INPUT" | jq -r '.tool_name // empty' 2>/dev/null)"
FILE="$(printf '%s' "$INPUT" | jq -r '.tool_input.file_path // empty' 2>/dev/null)"
BODY="$(printf '%s' "$INPUT" | jq -r '.tool_input.content // .tool_input.new_string // empty' 2>/dev/null)"
# On an Edit, new_string carries the UNCHANGED context around the change as well, and flagging
# a name that was already sitting there is a false alarm -- which is how a guard trains its
# owner to ignore it.  Only what the edit ADDS can be a duplicate, so subtract old_string.
PRIOR="$(printf '%s' "$INPUT" | jq -r '.tool_input.old_string // empty' 2>/dev/null)"
[ -z "$BODY" ] && exit 0
[ -z "$FILE" ] && exit 0
[ "${CHECK_EXISTS_ACK:-0}" = "1" ] && exit 0

case "$FILE" in *.py|*.sh) ;; *) exit 0 ;; esac
# Two kinds of file are EXPECTED to name things that already exist, and flagging them would
# make the guard unsatisfiable -- which is how a guard gets switched off:
#   * this hook directory itself (its own comments cite the very names it looks for)
#   * an A/B chain script, whose entire job is to switch on a flag that must already be in
#     the source -- every one of them even carries a guard that REFUSES to run if it is not.
# A NEW BEHAVIOUR FLAG only means something in the CONSTRUCTION SOURCE.  Everywhere else --
# chain scripts, harness, measurement tools, this hook -- naming a flag is the normal way to
# switch on or configure something that must already exist, and flagging it is a false alarm.
# Three of those in one evening was enough: a guard that cries wolf trains its owner to
# ignore it, which is the failure mode it exists to prevent.  The `def` check stays everywhere.
case "$FILE" in
  */.claude/hooks/*) exit 0 ;;
  */ComPlat/DELFIN/delfin/*) ;;                 # the construction source: flags DO count here
  *) SKIP_FLAGS=1 ;;
esac

# SOURCE TREES ONLY.  The first version pointed grep at all of MANTA2 and took over two
# minutes per Write, because that tree holds hundreds of archives and 382 census files.  A hook
# that costs two minutes gets switched off, and a switched-off guard is worse than none -- the
# same lesson enforce_loop.sh records about a check that quietly became a no-op.  So: source
# directories, source extensions, and a hard timeout.
SRC="$HOME/ComPlat/DELFIN/delfin
$HOME/agent_workspace/MANTA2/harness
$HOME/agent_workspace/MANTA2/weddell/tools
$HOME/agent_workspace/MANTA2/weddell/detectors"
GREP_OPTS="-rl --include=*.py --include=*.sh --exclude-dir=__pycache__ --exclude-dir=.git"
scan() {   # scan <extended-regex> -> files that already contain it
  # shellcheck disable=SC2086
  timeout 12 grep -E $GREP_OPTS "$1" $SRC 2>/dev/null \
    | grep -v "/\.claude/worktrees/" | grep -v "^${FILE}$" | head -2
}

# --- identifiers worth checking -------------------------------------------------------------
# def names: skip dunders and the one-letter helpers that legitimately repeat everywhere.
DEFS="$(printf '%s' "$BODY" | grep -oE '^[[:space:]]*def [a-zA-Z_][a-zA-Z0-9_]{4,}' \
        | sed 's/.*def //' | grep -v '^__' | sort -u)"
# env flags: the exact class that was rebuilt three times on 07-31.
FLAGS="$(printf '%s' "$BODY" | grep -oE '(DELFIN|WEDDELL|LOOP)_[A-Z0-9_]{3,}' | sort -u)"
if [ -n "$PRIOR" ]; then
  OLD_DEFS="$(printf '%s' "$PRIOR" | grep -oE '^[[:space:]]*def [a-zA-Z_][a-zA-Z0-9_]{4,}' | sed 's/.*def //' | sort -u)"
  OLD_FLAGS="$(printf '%s' "$PRIOR" | grep -oE '(DELFIN|WEDDELL|LOOP)_[A-Z0-9_]{3,}' | sort -u)"
  [ -n "$OLD_DEFS" ]  && DEFS="$(printf '%s\n' $DEFS  | grep -vxF "$OLD_DEFS"  || true)"
  [ -n "$OLD_FLAGS" ] && FLAGS="$(printf '%s\n' $FLAGS | grep -vxF "$OLD_FLAGS" || true)"
fi

# Bound the work: a big rewrite can mention dozens of names, and the point is to notice the
# collision, not to enumerate every one of them.
REPORT=""
for n in $(printf '%s\n' $DEFS | head -12); do
  HIT="$(scan "^[[:space:]]*def ${n}\b")"
  [ -n "$HIT" ] && REPORT="${REPORT}
  def ${n}  ->  $(printf '%s' "$HIT" | tr '\n' ' ')"
done
[ "${SKIP_FLAGS:-0}" = "1" ] && FLAGS=""
for f in $(printf '%s\n' $FLAGS | head -12); do
  HIT="$(scan "\b${f}\b")"
  [ -n "$HIT" ] && REPORT="${REPORT}
  flag ${f}  ->  $(printf '%s' "$HIT" | tr '\n' ' ')"
done

[ -z "$REPORT" ] && exit 0

echo "STOP (check_exists_first): this already exists somewhere. Look before you build." >&2
echo "$REPORT" >&2
echo "" >&2
echo "Read those places first. The usual answer on 2026-07-31 was that the mechanism was" >&2
echo "already there and merely DARK, out of SCOPE, or behind a dead code path -- which is a" >&2
echo "different, much cheaper fix than writing it again." >&2
echo "If it is genuinely new (an override, a deliberate second copy), re-run with" >&2
echo "CHECK_EXISTS_ACK=1 in the environment." >&2
exit 2
