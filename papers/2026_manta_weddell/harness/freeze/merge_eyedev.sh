#!/bin/bash
# merge_eyedev.sh -- Augen-Entwicklungszweig (eyedev) in den Hauptbaum mergen, NUR im augenfreien Fenster.
#
#   merge_eyedev.sh REPO [ZWEIG]        REPO = ~/agent_workspace (Freeze-Tag) oder ein Wegwerf-Klon (Probe)
#
# Ablauf (bricht bei jeder Abweichung ab, nichts wird erzwungen):
#   1. REPO steht auf main, MANTA2/weddell und .gitignore ohne uncommittete Aenderungen.
#   2. ZWEIG (Vorgabe eyedev/2026-09-17-identity-map) muss den Blindstellen-Zweig enthalten
#      (eyedev/2026-10-08-blindspots, af44502b2) -- sonst fehlt die Haelfte des Freeze-Auges.
#   3. main darf MANTA2/weddell seit der Merge-Basis NICHT angefasst haben (dann ist der Merge unter
#      MANTA2/weddell exakt der eyedev-Stand); sonst Abbruch mit Dateiliste.
#   4. git merge --no-ff --no-commit; einziger erlaubter Konflikt: .gitignore (beide Seiten haengen nur
#      Zeilen an) -> Vereinigung per git merge-file --union.  Jeder andere Konflikt: merge --abort, Abbruch.
#   5. ccdc_guard ueber die gestagten Pfade (in einem Wegwerf-Klon laeuft kein Hook -> hier explizit).
#   6. Commit als hmaximilian (keine Co-Author-Zeile), danach Pruefung: Baum MANTA2/weddell == ZWEIG.
# Pusht NIE.  Danach (Freeze-Tag): git -C ~/agent_workspace push origin main  (privat).
set -uo pipefail
REPO=${1:?usage: merge_eyedev.sh REPO [ZWEIG]}
BR=${2:-eyedev/2026-09-17-identity-map}
BLIND=${BLIND:-af44502b2}
GUARD=${GUARD:-$HOME/agent_workspace/MANTA2/harness/hooks/ccdc_guard.sh}
cd "$REPO" || exit 2
fail() { echo "ABBRUCH: $*" >&2; exit 1; }

[ "$(git branch --show-current)" = main ] || fail "REPO steht nicht auf main"
git diff --quiet HEAD -- MANTA2/weddell .gitignore || fail "uncommittete Aenderungen unter MANTA2/weddell oder .gitignore"
git rev-parse -q --verify "$BR^{commit}" >/dev/null || BR=origin/$BR
git rev-parse -q --verify "$BR^{commit}" >/dev/null || fail "Zweig $BR unbekannt"
git merge-base --is-ancestor "$BLIND" "$BR" || fail "$BR enthaelt den Blindstellen-Commit $BLIND nicht"
if git merge-base --is-ancestor "$BR" HEAD; then echo "SCHON GEMERGT: $BR ist in main"; exit 0; fi

BASE=$(git merge-base HEAD "$BR")
MAIN_W=$(git diff --name-only "$BASE" HEAD -- MANTA2/weddell)
[ -z "$MAIN_W" ] || fail "main hat MANTA2/weddell seit $BASE geaendert (Konfliktpruefung von Hand): $MAIN_W"
echo "Merge-Basis $(git log -1 --format='%h %cs' "$BASE"); $(git rev-list --count HEAD.."$BR") Commits aus $BR"
echo "Dateien unter MANTA2/weddell, die der Merge aendert:"
git diff --name-status "$BASE" "$BR" -- MANTA2/weddell | sed 's/^/   /'

export GIT_AUTHOR_NAME=hmaximilian GIT_AUTHOR_EMAIL=hmaximilian496@gmail.com
export GIT_COMMITTER_NAME=hmaximilian GIT_COMMITTER_EMAIL=hmaximilian496@gmail.com
MSG="Freeze-Auge in den Hauptbaum: Merge $BR ($(git rev-parse --short=9 "$BR")) im augenfreien Fenster (#523, Satz rv_eye29_null.sh = harness/freeze/freeze_eye_env.txt)"
git merge --no-ff --no-commit "$BR" >/dev/null 2>&1
CONFL=$(git diff --name-only --diff-filter=U)
for f in $CONFL; do
    if [ "$f" != ".gitignore" ]; then
        git merge --abort; fail "unerwarteter Konflikt in $f (nur .gitignore ist vorgesehen)"
    fi
    T=$(mktemp -d)
    git show :1:.gitignore > "$T/base"; git show :2:.gitignore > "$T/ours"; git show :3:.gitignore > "$T/theirs"
    git merge-file --union "$T/ours" "$T/base" "$T/theirs"
    cp "$T/ours" .gitignore; rm -rf "$T"
    git add .gitignore
    echo ".gitignore: Konflikt per Vereinigung beider Seiten geloest"
done
[ -z "$(git diff --name-only --diff-filter=U)" ] || { git merge --abort; fail "Konflikte offen"; }
if [ -x "$GUARD" ]; then
    "$GUARD" commit || { git merge --abort; fail "ccdc_guard sperrt"; }
fi
git commit -q -m "$MSG" || fail "commit gescheitert"
D=$(git diff --name-only "$BR" HEAD -- MANTA2/weddell)
[ -z "$D" ] || fail "nach dem Merge weicht MANTA2/weddell vom Zweig ab: $D"
echo "OK merge $(git rev-parse --short=9 HEAD); MANTA2/weddell == $BR ($(git rev-parse --short=9 "$BR:MANTA2/weddell"))"
