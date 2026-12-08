#!/usr/bin/env bash
# nachlese_stichtag.sh SRC ROWS STOPZEIT -- Nachtrag 6, Abschluss zum Stichtag (23.11.2026): die Nachlese wurde
# vor ihrem Ende angehalten (nachlese_stop.sh).  Statt loop.py fuehrt chunk_merge.py die FERTIGEN Augen-Chunks
# zusammen (byte-gleich zu loop.py geprueft), danach genau die Schritte von nachlese.sh (vereine, liste) mit
# demselben Log.  Was ohne Urteil bleibt, zaehlt je Werkzeug als "nicht gelesen".
# Beispiel: bash nachlese_stichtag.sh canon_cmp_rxembed_s1_v3b RVF_canon_cmp_rxembed_s1_v3b 2026-11-23T22:00:05+00:00
set -uo pipefail
SRC=${1:?archiv-label}; ROWS=${2:?rows-label}; STOP=${3:?stopzeit}
H=$(cd "$(dirname "$0")" && pwd); O=$H/out; R=$HOME/agent_workspace/MANTA2/results
PY=$HOME/micromamba/bin/python
DST=${SRC}_nl6; NACH=RVF_${DST}; ZIEL=${ROWS}_nt6
log() { echo "[$(date -Is)] $*" | tee -a "$O/nachlese.log"; }
[ -e "$R/rows_$ZIEL.json" ] && { log "$ZIEL gibt es schon -- nichts zu tun"; exit 0; }
[ -e "$R/rows_$NACH.json" ] && { log "FATAL: rows_$NACH.json gibt es schon"; exit 2; }
N=$(find "$R/archive_$DST" -name '*.xyz' | wc -l)
log "$NACH: zum Stichtag $STOP angehalten (Nutzer), $N Systeme waren nachzulesen; Zusammenfuehrung der fertigen Chunks (chunk_merge.py)"
nice -n 10 ionice -c3 "$PY" "$H/chunk_merge.py" "$NACH" "$R/rows_$NACH.json" | tee -a "$O/nachlese.log" || exit 2
nice -n 10 "$PY" "$H/nachlese.py" vereine "$ROWS" "$NACH" "$ZIEL" | tee -a "$O/nachlese.log"
nice -n 10 "$PY" "$H/nachlese.py" liste "$SRC" "$ZIEL" > "$O/nicht_gelesen_$ZIEL.txt"
REST=$(wc -l < "$O/nicht_gelesen_$ZIEL.txt")
log "$ZIEL fertig: $REST Systeme bleiben ohne Urteil (nicht gelesen)"
log "$ZIEL: Nachlese zum Stichtag $STOP abgebrochen, nicht verlaengert; $REST Systeme bleiben ohne Urteil (Liste out/nicht_gelesen_$ZIEL.txt)"
