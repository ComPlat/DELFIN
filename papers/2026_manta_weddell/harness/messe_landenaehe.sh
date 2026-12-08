#!/bin/bash
# WIE NAH IST JEDER LAUF AN DER LANDUNG?  -- Sperrsysteme gegen Gewinn
#
# ANLASS (30.08.2026, Nutzer): "3 Systeme nur?  das ist doch quasi eine Landung?
# wo haben wir noch nie so wenig Systeme die blocken?"
#
# `RVU_unioniso10k` gewinnt 204 Faehigkeiten auf 9260 Systemen und wird von DREI
# Systemen gesperrt (TMC124528, TMC128826, TMC167054), die fast jeden Sperrterm zugleich
# ausloesen.  Die Frage ist, ob das die engste Stelle der Kampagne ist.
#
# GEZAEHLT WIRD DIE VEREINIGUNG.  Ein Lauf mit "5 Termen a 3 Systemen" kann drei
# Systeme haben (dieselben drei ueberall) oder fuenfzehn.  Nur die Vereinigung sagt,
# wie viele Bauten repariert werden muessten.  Genau das unterscheidet einen
# Landekandidaten von einem Lauf mit verstreutem Schaden.
#
# ⚠️ ES ZAEHLT NUR, WAS REFS HAT.  Terme ohne `*_refs`-Liste (z.B. reine Zaehler oder
#    boolesche Aggregate wie `quality_agg_regressed`) koennen sperren, ohne hier
#    aufzutauchen.  Die Zahl ist also eine UNTERE Schranke der Sperrsysteme --
#    niemals als "nur so viele" lesen, sondern als "mindestens so viele".
#
# ⚠️ VERDIKTE SIND ALT.  Sie tragen das Tor ihres Laufzeitpunkts.  Zum RANGORDNEN
#    taugt das; fuer eine Landung ist `--compare` (Tor neu) bzw. `--revalidate`
#    (Auge neu) Pflicht.
#
# Gebrauch:  bash harness/messe_landenaehe.sh [mindest-n]

set -u
R="$HOME/agent_workspace/MANTA2/results"
MINN="${1:-200}"

echo "=============================================================================="
echo "LANDENAEHE -- wie viele VERSCHIEDENE Systeme sperren, und was steht dagegen?"
echo "  $(date '+%Y-%m-%d %H:%M:%S')   nur Verdikte mit n >= $MINN"
echo "=============================================================================="
printf "%-34s %7s %7s %8s %8s\n" LAUF n SPERRER cap_gain VERHAELT
echo "---------------------------------------------------------------------------"

for f in "$R"/verdict_*.json; do
  jq -r --arg mn "$MINN" --arg lbl "$(basename "$f" .json | sed 's/^verdict_//')" '
    .never_worse as $nw
    | ($nw.n_intersection // 0) as $n
    | select(($n|type)=="number" and $n >= ($mn|tonumber))
    | ($nw.never_worse_ok) as $ok
    # Vereinigung aller Referenzlisten von Sperrtermen.
    # ⚠ `_gained_refs` und `_unverifiable`/`not_gating` sind KEINE Sperrer und
    #   muessen ausgeschlossen werden, sonst zaehlt man den Ertrag als Schaden.
    | [ $nw | to_entries[]
        | select(.key | test("_refs$"))
        | select(.key | test("gained|unverifiable|not_gating|flaky|equal|improved") | not)
        | select(.value | type == "array")
        | .value[] | if type=="object" then (.rc // .refcode // empty) else . end ]
      | unique as $sp
    | ($nw.capability_gained // 0) as $cg
    | [$lbl, $n, ($sp|length), $cg, $ok] | @tsv' "$f" 2>/dev/null
done | sort -t$'\t' -k3,3n -k4,4nr | awk -F'\t' '
  { v = ($3>0) ? sprintf("%.1f:1", $4/$3) : sprintf("%d:0", $4)
    printf "%-34s %7s %7s %8s %8s%s\n", $1, $2, $3, $4, v, ($5=="true" ? "   ✅ DURCH" : "") }' | head -30

echo
echo "  SPERRER  = Zahl VERSCHIEDENER Systeme ueber alle Sperrterme (Vereinigung)"
echo "  cap_gain = neu gewonnene Faehigkeiten"
echo "  VERHAELT = Gewinn je Sperrsystem -- je hoeher, desto naeher an der Landung"
echo
echo '  ⚠️ Untere Schranke: Terme ohne Referenzliste sind nicht mitgezaehlt.'
