#!/usr/bin/env bash
# mirror_traeger.sh -- fuehrt die am 20.08. VORREGISTRIERTE Attributionsregel aus.
#
# WOZU.  `mirrortail6k` misst GEBUENDELT (SHARED_TAIL + MIRROR_ENUM), weil der Spiegel
# allein keine Reichweite hat.  Die Trennung ueber `stail10k` kommt erst ~96 h spaeter.
# Die Regel aus PREREG_2026_08_20_mirrortail6k_stereoff6k.md trennt frueher und
# MECHANISTISCH: liegen die Verluste auf Systemen OHNE Spiegel-Frame, war es der
# SCHWANZ; liegen sie auf Systemen MIT, war es der SPIEGEL -- und das widerspraeche dem
# Kostengesetz, weil eine Isometrie kein Kristallmerkmal verlieren kann.
#
# ⚠ WARUM ES DIESES SKRIPT GIBT.  Die Regel war vorregistriert, aber die Traegerliste war
# NIRGENDS abgelegt -- sie stammte aus einer Ad-hoc-Zaehlung auf einem Teilarchiv (3919
# von 6000).  Eine vorregistrierte Regel, die man zur Entscheidungszeit nicht ausfuehren
# kann, ist wertlos.  Hier wird sie aus dem VOLLSTAENDIGEN Archiv neu erzeugt.
#
# GEBRAUCH
#   harness/mirror_traeger.sh <label>                  -> Traegerquote des ON-Arms
#   harness/mirror_traeger.sh <label> REF1 REF2 ...    -> Attribution der Verlust-Refcodes
#   harness/mirror_traeger.sh <label> --datei liste.txt
set -u

LABEL="${1:-mirrortail6k}"; shift || true
ARC="results/archive_${LABEL}_on"
[ -d "$ARC" ] || { echo "[traeger] kein Archiv: $ARC" >&2; exit 2; }

VERLUSTE=()
if [ "${1:-}" = "--datei" ]; then
  [ -r "${2:-}" ] || { echo "[traeger] Datei nicht lesbar: ${2:-}" >&2; exit 2; }
  while read -r r; do [ -n "$r" ] && VERLUSTE+=("$r"); done < "$2"
else
  while [ $# -gt 0 ]; do VERLUSTE+=("$1"); shift; done
fi

TMP=$(mktemp); trap 'rm -f "$TMP"' EXIT
grep -l "_mirror" "$ARC"/*.xyz 2>/dev/null | xargs -r -n1 basename 2>/dev/null \
  | sed 's/\.xyz$//' | sort > "$TMP"

GESAMT=$(find "$ARC" -maxdepth 1 -name '*.xyz' | wc -l)
TRAEGER=$(wc -l < "$TMP")
[ "$GESAMT" -gt 0 ] || { echo "[traeger] Archiv leer" >&2; exit 2; }
QUOTE=$(awk -v a="$TRAEGER" -v b="$GESAMT" 'BEGIN{printf "%.1f", 100*a/b}')

echo "=== SPIEGEL-TRAEGER  $LABEL ==="
echo "    Systeme im ON-Arm      $GESAMT"
echo "    davon mit _mirror-Frame $TRAEGER  = ${QUOTE} %"
OFFA="results/archive_${LABEL}_off"
if [ -d "$OFFA" ]; then
  OFFT=$(grep -l "_mirror" "$OFFA"/*.xyz 2>/dev/null | wc -l)
  echo "    Kontrolle OFF-Arm       $OFFT   (muss 0 sein, sonst ist die Achse undicht)"
fi

[ "${#VERLUSTE[@]}" -gt 0 ] || { echo; echo "    (keine Verlust-Refcodes uebergeben -- nur Quote)"; exit 0; }

MIT=0; OHNE=0; UNBEKANNT=0; L_MIT=""; L_OHNE=""
for r in "${VERLUSTE[@]}"; do
  if [ ! -f "$ARC/$r.xyz" ]; then UNBEKANNT=$((UNBEKANNT+1)); continue; fi
  if grep -qx "$r" "$TMP"; then MIT=$((MIT+1)); L_MIT="$L_MIT $r"
  else OHNE=$((OHNE+1)); L_OHNE="$L_OHNE $r"; fi
done
N=$((MIT+OHNE))
echo
echo "=== ATTRIBUTION  ${#VERLUSTE[@]} Verlust-Refcodes ==="
[ "$UNBEKANNT" -gt 0 ] && echo "    ⚠ $UNBEKANNT nicht im ON-Arm gebaut -- aus der Rechnung genommen"
[ "$N" -gt 0 ] || { echo "    keiner der Refcodes ist im Archiv -- keine Attribution moeglich"; exit 0; }

ANT=$(awk -v a="$MIT" -v b="$N" 'BEGIN{printf "%.1f", 100*a/b}')
ERW=$(awk -v q="$QUOTE" -v b="$N" 'BEGIN{printf "%.1f", q*b/100}')
echo "    MIT Spiegel-Frame   $MIT von $N = ${ANT} %   (erwartet bei Gleichverteilung: $ERW)"
echo "    OHNE Spiegel-Frame  $OHNE"
echo "    mit:  ${L_MIT# }"
echo "    ohne: ${L_OHNE# }"
echo
# Die Schwellen stehen so in der Vorregistrierung und werden hier NICHT nachjustiert.
UNTEN=$(awk -v q="$QUOTE" 'BEGIN{printf "%.1f", q-10}')
OBEN=$(awk -v q="$QUOTE" 'BEGIN{printf "%.1f", q+10}')
if awk -v a="$ANT" -v u="$UNTEN" 'BEGIN{exit !(a<u)}'; then
  echo "    ⇒ URTEIL: der SCHWANZ war es (Verluste meiden die Traeger)."
  echo "      Der Spiegel ist unbelastet -- MIRROR_ENUM allein erneut messen,"
  echo "      sobald ein Traeger ohne SHARED_TAIL existiert."
elif awk -v a="$ANT" -v o="$OBEN" 'BEGIN{exit !(a>o)}'; then
  echo "    ⇒ URTEIL: der SPIEGEL war es -- und das WIDERSPRICHT dem Kostengesetz."
  echo "      Eine Isometrie kann kein Kristallmerkmal verlieren.  Also ist entweder"
  echo "      der Spiegel keine Isometrie (Implementierungsfehler) oder das Auge zaehlt"
  echo "      falsch.  BEIDES ist ein groesserer Befund als das Verdikt -- verfolgen,"
  echo "      nicht wegbuchen."
else
  echo "    ⇒ URTEIL: gleichverteilt (${QUOTE} % ± 10 pp) -- KEINE Attribution moeglich."
  echo "      Auf stail10k warten, nicht raten."
fi
