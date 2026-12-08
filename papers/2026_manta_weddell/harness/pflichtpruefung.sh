#!/bin/bash
# DIE PFLICHTPRUEFUNG VOR JEDEM VERDIKT -- (a) GESCHEITERT, (b) Zeilen/Archiv, (c) Arme.
#
# ANLASS (29.08.2026, 09:5x).  Pruefung (a) lautet `grep -c GESCHEITERT <label>.log = 0`.
# Beim laufenden `RVbvA2` meldete sie **12** -- und alle zwoelf stammten vom VORGAENGER.
# Der Log wird bei gleichem Label ANGEHAENGT, nicht ueberschrieben:
#
#     Zeile  2:  fan-out 128 -> 13   Deckel 120G   (ALT, 00:40, gescheitert)
#     Zeile  4:  fan-out 128 -> 13   Deckel 120G   (ALT)
#     Zeile 21:  fan-out 128 -> 21   Deckel 193G   (NEU, 09:16, laeuft)
#
# Ein Wiederholungslauf erbt damit die Fehler seines Vorgaengers.  Wer (a) naiv liest,
# verwirft ein gutes Ergebnis -- die teuerste Art von Fehlalarm, weil sie AUSSIEHT wie
# Sorgfalt.  Genau umgekehrt: er zaehlt Zeilen, die ein anderer Lauf geschrieben hat.
#
# 🔑 DIE REGEL: (a) zaehlt NUR ab dem LETZTEN Laufkopf.  Der Kopf ist die Zeile
#    "RE-VALIDATE (no build)" bzw. "[loop][ab]" -- alles davor gehoert einem anderen Lauf.
#
# ⚠️ ES URTEILT NICHT.  Es druckt die drei Zahlen und die Stempel; die Entscheidung
#    trifft `--compare`.  Ein Pruefer, der selbst urteilt, waere ein zweites Tor neben
#    dem ersten.
#
# Gebrauch:  bash harness/pflichtpruefung.sh <label_off> <label_on> [archiv_off] [archiv_on]
#            bash harness/pflichtpruefung.sh RVUH_off RVUH_on unionhapto10k_off unionhapto10k_on

set -u
R="$HOME/agent_workspace/MANTA2/results"
LO="${1:-}"; LN="${2:-}"; AO="${3:-}"; AN="${4:-}"
[ -z "$LO" ] && { echo "Gebrauch: pflichtpruefung.sh <label_off> <label_on> [archiv_off] [archiv_on]"; exit 2; }

echo "=============================================================================="
echo "PFLICHTPRUEFUNG   $LO  gegen  $LN"
echo "  $(date '+%Y-%m-%d %H:%M:%S')"
echo "=============================================================================="

# ── (a) GESCHEITERT, NUR AB DEM LETZTEN LAUFKOPF ─────────────────────────────
echo
echo "(a) GESCHEITERT -- nur der LETZTE Lauf zaehlt"
for L in "$LO" "$LN"; do
  f="$R/$L.log"
  if [ ! -f "$f" ]; then printf "    %-16s (kein Log)\n" "$L"; continue; fi
  # letzter Laufkopf: RE-VALIDATE oder [loop][ab] BUILD
  kopf=$(grep -n "RE-VALIDATE (no build)\|\[loop\]\[ab\] BUILD" "$f" 2>/dev/null | tail -1 | cut -d: -f1)
  ges=$(wc -l < "$f")
  if [ -n "$kopf" ]; then
    neu=$(tail -n +"$kopf" "$f" | grep -c GESCHEITERT)
    alt=$(head -n "$((kopf-1))" "$f" | grep -c GESCHEITERT)
  else
    neu=$(grep -c GESCHEITERT "$f"); alt=0; kopf="?"
  fi
  m=""; [ "$neu" != "0" ] && m="  ⛔"
  printf "    %-16s NEU %3s%s   (alt %3s, Kopf bei Zeile %s von %s)\n" "$L" "$neu" "$m" "$alt" "$kopf" "$ges"
  [ "$alt" != "0" ] && [ "$neu" = "0" ] && \
    printf "      ⚠ %s alte GESCHEITERT im Log -- ein naives grep -c wuerde hier FALSCH ablehnen\n" "$alt"
done

# ── (b) ZEILEN GEGEN ARCHIV ──────────────────────────────────────────────────
echo
echo "(b) Zeilenzahl gegen Archivgroesse"
for pair in "$LO:$AO" "$LN:$AN"; do
  L="${pair%%:*}"; A="${pair##*:}"
  # ⚠ `jq length` liefert bei FEHLENDER Datei nichts (nicht "-"), weil jq mit Fehler
  #   abbricht und `||` den leeren Erfolg nicht ersetzt.  `${n:-0}` fing das nicht,
  #   weil n dann LEER und nicht ungesetzt ist -> `$((a - ))` = Syntaxfehler.
  #   Aufgefallen am 29.08. 19:09: RVbvB2 hatte noch keine Zeilen, und die Pruefung
  #   warf mitten im Bericht `operand expected`.  Ein Pruefwerkzeug, das bei einem
  #   FEHLENDEN Arm abstuerzt, versagt genau dann, wenn man es am noetigsten braucht.
  n=$(jq length "$R/rows_$L.json" 2>/dev/null)
  [ -z "$n" ] && n=0
  if [ -n "$A" ] && [ -d "$R/archive_$A" ]; then
    a=$(ls "$R/archive_$A" 2>/dev/null | wc -l)
    d=$((a - n))
    _m=""; [ "$n" = "0" ] && _m="   ⛔ ARM HAT KEINE ZEILEN -- kein Vergleich moeglich"
    printf "    %-16s %6s Zeilen / %6s Archiv   Differenz %s%s\n" "$L" "$n" "$a" "$d" "$_m"
  else
    printf "    %-16s %6s Zeilen   (kein Archiv angegeben)\n" "$L" "$n"
  fi
done
echo "    ⚠ Eine Differenz ist NICHT automatisch ein Fehler: Systeme ohne Kristall im"
echo "      CCDC-Satz bekommen korrekt keine Zeile.  Erst die Chunkstatistik unten"
echo "      entscheidet, ob etwas VERLOREN ging."

# ── CHUNKSTATISTIK ───────────────────────────────────────────────────────────
echo
echo "    Chunkstatistik (0 gescheitert / 0 verloren = das Auge hat nichts eingebuesst)"
for L in "$LO" "$LN"; do
  f="$R/chunkstat_rows_$L.json"
  if [ -f "$f" ]; then
    printf "    %-16s %s\n" "$L" "$(jq -c '{n_chunks,n_chunks_failed,n_systems_lost}' "$f" 2>/dev/null)"
  else
    printf "    %-16s (keine)\n" "$L"
  fi
done

# ── (c) ARME GEGENEINANDER + STEMPEL ─────────────────────────────────────────
echo
echo "(c) Arme gegeneinander"
T=$(mktemp -d) || exit 1
trap 'rm -rf "$T"' EXIT
jq -r '.[].refcode' "$R/rows_$LO.json" 2>/dev/null | sort -u > "$T/o"
jq -r '.[].refcode' "$R/rows_$LN.json" 2>/dev/null | sort -u > "$T/n"
printf "    distinkt %s / %s · nur off %s · nur on %s · GEMEINSAM %s\n" \
  "$(wc -l < "$T/o")" "$(wc -l < "$T/n")" \
  "$(comm -23 "$T/o" "$T/n" | wc -l)" "$(comm -13 "$T/o" "$T/n" | wc -l)" \
  "$(comm -12 "$T/o" "$T/n" | wc -l)"
_no=$(comm -23 "$T/o" "$T/n" | head -6 | tr '\n' ' ')
_nn=$(comm -13 "$T/o" "$T/n" | head -6 | tr '\n' ' ')
[ -n "$_no" ] && echo "    nur off: $_no"
[ -n "$_nn" ] && echo "    nur on:  $_nn"

echo
echo "    Augenstempel (muessen GLEICH sein, sonst misst der Vergleich das Instrument)"
for L in "$LO" "$LN"; do
  printf "    %-16s %s\n" "$L" "$(jq -r '.eye_version // "kein Stempel"' "$R/eyever_$L.json" 2>/dev/null || echo 'kein Stempel')"
done
echo
# ⚠ KEINE BACKTICKS IN DOPPELTEN ANFUEHRUNGSZEICHEN.  Hier stand die Zeile mit
#   Backticks um den Befehlsnamen -- die Shell hat ihn AUSGEFUEHRT ("loop.py: command
#   not found").  Dieselbe Falle, die die Commit-Regel dieses Projekts fuer
#   Nachrichten verbietet, nur eine Ebene tiefer.  Einfache Anfuehrungszeichen.
echo '  ⚠️ DIESES WERKZEUG URTEILT NICHT.  Es druckt die Zahlen; entschieden wird mit'
echo '     loop.py --compare und DELFIN_SRC=$HOME/DELFIN_dev.'
