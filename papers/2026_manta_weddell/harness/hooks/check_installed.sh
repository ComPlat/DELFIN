#!/bin/bash
# Hält die kanonischen (versionierten) Wächter gegen die lebenden (unversionierten).
#
#   bash harness/hooks/check_installed.sh             nur melden
#   bash harness/hooks/check_installed.sh --install    fehlende/abweichende zurueckschreiben
#
# Warum es das gibt: .claude/ steht in .gitignore, .git/hooks wird nie versioniert. Die
# lebenden Wächter haben also keine Historie. Ohne diesen Abgleich weiss niemand, ob die
# kanonische Kopie noch der Wahrheit entspricht -- und eine kanonische Kopie, die luegt,
# ist schlimmer als gar keine.
set -u

CANON="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SESS=$HOME/ComPlat/DELFIN/.claude/hooks
GIT=$HOME/ComPlat/DELFIN/.git/hooks
INSTALL=0
[ "${1:-}" = "--install" ] && INSTALL=1

rc=0
check() {   # $1 kanonische Datei  $2 Zielverzeichnis  $3 exec-Bit noetig
  local name="$1" dst="$2/$1" src="$CANON/$1"
  if [ ! -f "$dst" ]; then
    echo "  FEHLT     $dst"
    if [ "$INSTALL" = "1" ]; then
      cp -p "$src" "$dst" && chmod +x "$dst" && echo "            -> zurueckgeschrieben"
    else rc=1; fi
  elif ! cmp -s "$src" "$dst"; then
    echo "  ABWEICHT  $dst"
    diff -u "$src" "$dst" | sed -n '3,12p' | sed 's/^/            /'
    if [ "$INSTALL" = "1" ]; then
      cp -p "$src" "$dst" && chmod +x "$dst" && echo "            -> zurueckgeschrieben"
    else rc=1; fi
  elif [ "$3" = "x" ] && [ ! -x "$dst" ]; then
    echo "  NICHT AUSFUEHRBAR  $dst"
    if [ "$INSTALL" = "1" ]; then chmod +x "$dst" && echo "            -> chmod +x"; else rc=1; fi
  else
    echo "  ok        $dst"
  fi
}

echo "Sitzungs-Hooks (.claude/hooks, referenziert aus settings.json):"
for f in "$CANON"/*.sh; do
  b="$(basename "$f")"
  [ "$b" = "check_installed.sh" ] && continue
  check "$b" "$SESS" x
done

echo ""
echo "git-Hooks (.git/hooks):"
for b in commit-msg pre-push; do check "$b" "$GIT" x; done

echo ""
echo "settings.json -- welche Verzeichnisse haben ueberhaupt Wächter:"
for s in $HOME/ComPlat/DELFIN/.claude/settings.json \
         $HOME/agent_workspace/.claude/settings.json \
         $HOME/.claude/settings.json; do
  if [ -f "$s" ]; then
    n="$(jq -r '[.hooks.PreToolUse[]?.hooks[]?] | length' "$s" 2>/dev/null || echo '?')"
    if [ "$n" = "0" ] || [ -z "$n" ]; then
      echo "  KEINE HOOKS  $s"
      [ "$s" = "$HOME/.claude/settings.json" ] || rc=1
    else
      echo "  $n Hooks    $s"
    fi
  else
    echo "  FEHLT        $s"
    [ "$s" = "$HOME/.claude/settings.json" ] || rc=1
  fi
done

echo ""
if [ "$rc" = "0" ]; then echo "ALLES DECKUNGSGLEICH."
else echo "ABWEICHUNGEN -- mit --install zurueckschreiben."; fi
exit $rc
