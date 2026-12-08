#!/bin/bash
# ============================================================================
#  WIE TIEF UND WIE LANGE FAELLT DIE LEBENDE BAUERZAHL BEI EINEM GESUNDEN LAUF?
#
#  ANLASS (27.08.2026).  Der Laeufer bucht die ANGEMELDETE Bauerzahl aus
#  /proc/PID/environ und behaelt sie, bis der Job endet.  Im Schwanz rechnen aber
#  nur noch ein bis zwei Systeme -- gemessen 15:38: 138 von 214 Einheiten
#  reserviert, aber ungenutzt, Maschinenlast 124 von 384 Kernen, Schlange steht.
#
#  ⛔ EIN NAIVER FIX WAERE FALSCH.  Wer statt der Anmeldung einfach die LEBENDE
#     Zahl bucht, laesst einen neuen Job in eine kurzzeitige Delle -- und dann
#     rampen beide hoch.  Tragfaehig ist nur eine Regel, die den SCHWANZ von der
#     DELLE unterscheidet.  Dafuer braucht es zwei Zahlen, die bisher niemand hat:
#         wie TIEF faellt die Zahl bei einem gesunden Lauf?
#         wie LANGE bleibt sie unten?
#     Dieses Skript misst genau das -- an Laeufen, die MITTEN im Pool sind, nicht
#     im Schwanz.
#
#  🔴 KORREKTUR 27.08. ABENDS -- DIESES SKRIPT HAT SICH SELBST BELOGEN.
#     Der urspruengliche Filter war `grep "$PY"` auf die KOMMANDOZEILE.  Damit
#     zaehlte er jeden Prozess mit, in dessen Zeile der Python-Pfad VORKOMMT --
#     also auch Monitorschalen und diese Messung selbst.  Fuer `mclen6k` meldete
#     er 64 "Bauer"; die Gegenprobe ueber `/proc/PID/exe` sagt: es sind
#     tatsaechlich 64, aber der Textfilter hatte das nur ZUFAELLIG richtig --
#     bei `arylabl6k` meldete er 49 statt 48.
#
#     ⇒ Gezaehlt wird ab jetzt ueber das AUSGEFUEHRTE PROGRAMM (`/proc/PID/exe`),
#       nicht ueber Text.  Ein Programmpfad laesst sich nicht in eine fremde
#       Kommandozeile schreiben; eine Zeichenkette schon.  Das ist die siebte
#       Wiederholung derselben Falle an einem Tag -- und die einzige Fassung,
#       die sie strukturell ausschliesst.
#
#  Gebrauch:  bash harness/bauerzahl_delle_messen.sh <label> [sekunden] [takt]
# ============================================================================
set -u
LABEL="${1:?Label noetig, z.B. arylabl6k}"
DAUER="${2:-600}"
TAKT="${3:-2}"
PY="envs/delfin/bin/python"

# Zaehlt die Prozesse, die WIRKLICH der delfin-Interpreter sind.
lebende(){
  local n=0 p e
  for p in $(pgrep -f "archive_${LABEL}" 2>/dev/null); do
    e=$(readlink -f "/proc/$p/exe" 2>/dev/null) || continue
    case "$e" in *"$PY"*) n=$((n+1)) ;; esac
  done
  echo "$n"
}
AUS="$HOME/agent_workspace/MANTA2/results/bauerdelle_${LABEL}.txt"

# Angemeldete Zahl EINMAL zu Beginn -- sie aendert sich im Lauf nicht.
p=$(pgrep -f "archive_${LABEL}" 2>/dev/null | head -1)
ANG=$(tr '\0' '\n' < "/proc/$p/environ" 2>/dev/null | grep -m1 '^LOOP_PARALLEL=' | cut -d= -f2)
ANG=${ANG:-0}

ende=$(( $(date +%s) + DAUER ))
n=0; min=99999; summe=0
: > "$AUS.roh"
while [ "$(date +%s)" -lt "$ende" ]; do
  leb=$(lebende)
  echo "$(date +%s) $leb" >> "$AUS.roh"
  n=$((n+1)); summe=$((summe+leb))
  [ "$leb" -lt "$min" ] && min=$leb
  sleep "$TAKT"
done

{
  echo "=========================================================================="
  echo "BAUERZAHL-DELLE  $LABEL"
  echo "=========================================================================="
  echo "  angemeldet (LOOP_PARALLEL)     $ANG"
  echo "  Stichproben                    $n  (alle ${TAKT}s ueber ${DAUER}s)"
  echo "  Mittel lebend                  $(( summe / (n>0?n:1) ))"
  echo "  MINIMUM lebend                 $min"
  echo "  tiefste Delle                  $(( ANG - min )) Bauer unter der Anmeldung"
  echo ""
  echo "  Verteilung (lebend -> wie oft):"
  awk '{print $2}' "$AUS.roh" | sort -n | uniq -c | awk '{printf "     %3s Bauer  %4s mal\n", $2, $1}'
  echo ""
  echo "  Laengste zusammenhaengende Strecke unter der Anmeldung:"
  awk -v a="$ANG" '{ if ($2 < a) {c++; if (c>m) m=c} else c=0 } END {printf "     %d Stichproben\n", m+0}' "$AUS.roh"
  echo ""
  echo "  ⇒ LESART: ist die tiefste Delle klein und kurz, darf die Buchung der"
  echo "     lebenden Zahl folgen, sobald sie laenger als diese Strecke unten"
  echo "     bleibt.  Ist sie tief oder lang, taugt `lebend` NICHT als Buchung"
  echo "     und es braucht einen festen Zuschlag."
  echo "  ⚠️ Gemessen an einem Lauf MITTEN im Pool.  Im Schwanz ist die Zahl"
  echo "     dauerhaft niedrig -- das ist kein Widerspruch, das ist der Fall,"
  echo "     den die Regel erkennen soll."
} > "$AUS"
cat "$AUS"
