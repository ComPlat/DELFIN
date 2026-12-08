#!/bin/bash
# ============================================================================
#  WELLE_START -- startet den Laeufer erst, wenn die Maschine wirklich frei ist,
#  und NIE nach der Zeitwand.  10.09.2026.
#
#  Warum das in Code steht und nicht im Gedaechtnis: der Laeufer startet jede
#  Zeile, sobald Einheiten frei sind (Deckel 340); mit drei laufenden 48ern
#  waeren 196 frei und alle vier Zeilen der Welle liefen sofort -- gegen die
#  drei Augenphasen, deren Verdikte wir heute brauchen.  Und ein 6000er-A/B,
#  der nach dem 11.09. frueh startet, ist am 15.09. 06:00 UTC (Strom) nicht
#  fertig und damit verloren.
# ============================================================================
set -u
cd $HOME/agent_workspace/MANTA2 || exit 1
LOG=results/queue_runner.log
say(){ echo "[$(date -u '+%F %T')] WELLE: $*" >> "$LOG"; }
WAND=$(date -u -d '2026-09-11 06:00' +%s)      # spaetester Start (Strom 15.09. 06:00 UTC)
say "warte auf verdict_tfdlokal6k (oder tfdlokal6k_compare.log, Register #428/#429), verdict_declashH6k, verdict_mirrfix6k -- Wand $(date -u -d @$WAND '+%F %T')"
until { [ -f results/verdict_tfdlokal6k.json ] || [ -f results/tfdlokal6k_compare.log ]; } && [ -f results/verdict_declashH6k.json ] \
      && [ -f results/verdict_mirrfix6k.json ]; do
  if [ "$(date -u +%s)" -gt "$WAND" ]; then
    say "ZU SPAET -- Wand ueberschritten, Laeufer NICHT gestartet. Welle nach dem Neustart."
    exit 1
  fi
  sleep 300
done
say "drei Verdikte da"
until [ "$(ps -eo cmd --no-headers | grep -c '[_]one_.*champion')" -eq 0 ]; do sleep 120; done
if [ "$(date -u +%s)" -gt "$WAND" ]; then
  say "ZU SPAET -- Wand ueberschritten, Laeufer NICHT gestartet."
  exit 1
fi
if pgrep -f "bash harness/queue_runner.sh" >/dev/null 2>&1; then
  say "Laeufer laeuft schon -- nichts zu tun."
  exit 0
fi
say "0 Champion-Bauer, $(grep -v '^\s*#' harness/QUEUE.txt | grep -vc '^\s*$') aktive Zeilen -- Laeufer startet (Deckel 340)"
MAXB=340 nohup bash harness/queue_runner.sh >> "$LOG" 2>&1 &
say "Laeufer PID $!"
