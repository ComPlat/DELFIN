#!/bin/bash
# WAS SIEHT DAS TOR -- UND WAS SIEHT ES NICHT?  (Aufgabe #112, endlich mit Zahlen)
#
# ANLASS (30.08.2026, Nutzer): "natuerlich muss das Tor die radikalen Verbesserungen
# und Aenderungen durchlassen.  dazu muss es alles sehen und beurteilen koennen."
#
# Das Tor traegt rund 34 Sperrterme, und fast alle sind VERLUST-BOEDEN: sie zaehlen
# `true -> false` und schweigen zu `false -> true`.  Ein Mechanismus, der eine
# Kristalleigenschaft ZUM ERSTEN MAL baut, bekommt dafuer nichts gutgeschrieben --
# gemessen heute an TMC212719 (Zn7-Haendigkeit "never built" -> "realised in 10/24"),
# TMC020043 (Co3 ebenso) und TMC144306 (Stereokonfiguration UND SMILES-Topologie).
#
# Dieses Werkzeug zaehlt fuer JEDES `*_realized`-Feld der Zeilen beide Richtungen:
#
#     VERLUST = true  -> false      (hat das Tor in aller Regel als Boden)
#     GEWINN  = false -> true       (sieht das Tor meist NICHT)
#
# Ein Feld mit vielen GEWINNEN und einem Verlustboden ist eine EINSEITIGE Achse:
# der Mechanismus zahlt dort seinen Preis und bekommt seinen Ertrag nicht angerechnet.
#
# ⚠️ ES URTEILT NICHT.  Eine einseitige Achse ist nicht automatisch falsch -- ein
#    Vollstaendigkeitsboden SOLL Verluste hart bestrafen.  Die Zahl sagt nur, WO
#    ein Gegenterm ueberhaupt etwas zu sehen haette, und wie viel.
#
# ⚠️ NIEMALS `// "n"` AUF WAHRHEITSFELDER -- in jq ist `false // "n"` == "n".  Der
#    gesuchte Wert wuerde vom Filter selbst verschluckt.  Darum `tostring`.
#    (Dieselbe Falle steht in harness/hooks/check_stille_pruefung.sh und hat heute
#    frueh schon die Hapto-Messung stillgelegt.)
#
# Gebrauch:  bash harness/messe_toreinseitigkeit.sh <paar>      z.B. RVU_unioniso10k

set -u
R="$HOME/agent_workspace/MANTA2/results"
P="${1:?Paar fehlt}"
O="$R/rows_${P}_off.json"; N="$R/rows_${P}_on.json"
[ -f "$O" ] && [ -f "$N" ] || { echo "Zeilenpaar $P fehlt"; exit 2; }
T=$(mktemp -d) || exit 1
trap 'rm -rf "$T"' EXIT

echo "=============================================================================="
echo "TOR-EINSEITIGKEIT auf $P"
echo "  $(date '+%Y-%m-%d %H:%M:%S')"
echo "=============================================================================="

FELDER=$(jq -r '[.[] | keys] | add | unique | .[] | select(test("_realized$"))' "$O" 2>/dev/null)
[ -z "$FELDER" ] && { echo "keine *_realized-Felder gefunden"; exit 1; }
echo "  $(echo "$FELDER" | wc -l) Felder vom Typ *_realized"
echo

printf "%-34s %8s %8s %9s\n" FELD VERLUST GEWINN VERHAELTNIS
echo "------------------------------------------------------------------"

for f in $FELDER; do
  jq -r --arg k "$f" '.[] | [.refcode, (.[$k]|tostring)] | @tsv' "$O" | sort -k1,1 > "$T/o"
  jq -r --arg k "$f" '.[] | [.refcode, (.[$k]|tostring)] | @tsv' "$N" | sort -k1,1 > "$T/n"
  join -t$'\t' -j1 "$T/o" "$T/n" | awk -v F="$f" '
    BEGIN{FS="\t"; v=0; g=0}
    { a=$2; b=$3
      if (a=="true"  && b=="false") v++
      if (a=="false" && b=="true")  g++ }
    END{ if (v+g>0) {
           r = (v>0) ? sprintf("%.1f:1", g/v) : sprintf("%d:0", g)
           printf "%-34s %8d %8d %9s\n", F, v, g, r } }'
done | sort -k3 -rn

echo
echo "  VERLUST = true -> false   (das Tor hat dafuer in aller Regel einen harten Boden)"
echo "  GEWINN  = false -> true   (das Tor zaehlt das meist NICHT)"
echo
echo '  ⚠️ Eine einseitige Achse ist nicht automatisch falsch.  Die Zahl sagt nur,'
echo '     wo ein Gegenterm etwas zu sehen haette -- entschieden wird mit --compare.'
