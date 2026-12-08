#!/bin/bash
# PreToolUse guard (user 2026-07-07: "der Weg ist vorgegeben, du darfst nicht dein Ding machen").
# Blocks FREESTYLE bash — inline interpreters + ad-hoc scripts — so construction goes ONLY through
# loop.py (capped.sh) and eye-sharpening ONLY through the canonical eye.py / build_eye_package /
# calibrate_full commands.  Read-only inspection (git/ls/grep/cat/find/tail/sed -n/...) stays allowed.
#
# Contract: stdin = PreToolUse JSON.  exit 2 + stderr = BLOCK; exit 0 = ALLOW.

INPUT="$(cat)"
if command -v jq >/dev/null 2>&1; then
  CMD="$(printf '%s' "$INPUT" | jq -r '.tool_input.command // empty' 2>/dev/null)"
else
  CMD="$(printf '%s' "$INPUT" | tr '\n' ' ' | sed -n 's/.*"command"[[:space:]]*:[[:space:]]*"\(.*\)"[[:space:]]*}.*/\1/p')"
fi
[ -z "$CMD" ] && exit 0   # fail-open on unparseable input (never break the session)

deny() {
  echo "BLOCKED by enforce_loop hook: $1" >&2
  echo "Der Weg ist vorgegeben: Konstruktion NUR via loop.py (capped.sh); Auge NUR via eye.py / build_eye_package / calibrate_full. Kein inline-Python, kein ad-hoc Script." >&2
  exit 2
}

# 1) inline interpreter: python -c / python -  /  perl|ruby|node -e|-p
printf '%s' "$CMD" | grep -Eq '(^|[^[:alnum:]_/])(python3?|perl|ruby|node)[[:space:]]+-([cepP]([[:space:]]|$)|[[:space:]]*($|<))' && deny "inline interpreter (python -c / python - / perl|ruby|node -e)"
# 2) here-doc fed to an interpreter (python3 - <<'PY', bash <<EOF running code)
printf '%s' "$CMD" | grep -Eq '(python3?|perl|ruby|node)[^|&;]*<<' && deny "here-doc script fed to an interpreter"
# 3) executing an ad-hoc script from /tmp or a scratchpad dir
printf '%s' "$CMD" | grep -Eq '(^|[^[:alnum:]_/])(bash|sh|source|python3?)[[:space:]]+["'\'']?(/tmp/|/var/tmp/|[^[:space:]]*scratchpad/)' && deny "executing an ad-hoc script from /tmp or scratchpad"

exit 0
