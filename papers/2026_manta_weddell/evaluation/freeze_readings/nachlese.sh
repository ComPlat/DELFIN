#!/usr/bin/env bash
# nachlese.sh SRC ROWS [EYE_PAR] [MEM] [TIER] -- Nachtrag 6 (19.11.2026): liest die Systeme nach, die in der Hauptlesung kein
# WEDDELL-Urteil bekamen (Augen-Chunk ueber dem Zeitlimit).  Gleiche Regel fuer MANTA und jedes Vergleichswerkzeug:
#   * derselbe Richter, dieselbe Umgebung wie eye_teil.sh (eye_env_RVF_null6k_b.txt, Bibliothek b632168c4),
#     einzige Aenderungen: EYE_TIMEOUT_FACTOR 2.5 -> 6 (Hoechstwert von loop.py) und kleinere Chunks (4 MB);
#   * die Hauptlesung bleibt Zeile fuer Zeile unveraendert, die Nachlese fuellt nur Luecken;
#   * Ergebnis rows_<ROWS>_nt6.json; was danach noch fehlt, zaehlt je Werkzeug als "nicht gelesen".
# Beispiel: bash nachlese.sh canon_cmp_molassembler_s1_v3 RVF_canon_cmp_molassembler_s1_v3 48 700G
set -uo pipefail
SRC=${1:?archiv-label}; ROWS=${2:?rows-label}; PAR=${3:-48}; MEM=${4:-700G}; TIER=${5:-side973}
H=$(cd "$(dirname "$0")" && pwd); O=$H/out; M2=$HOME/agent_workspace/MANTA2; R=$M2/results
PY=$HOME/micromamba/bin/python
DST=${SRC}_nl6; NACH=RVF_${DST}; ZIEL=${ROWS}_nt6
log() { echo "[$(date -Is)] $*" | tee -a "$O/nachlese.log"; }
[ -e "$R/rows_$ZIEL.json" ] && { log "$ZIEL gibt es schon -- nichts zu tun"; exit 0; }
[ -f "$R/rows_$ROWS.json" ] || { log "FATAL: rows_$ROWS.json fehlt (Hauptlesung nicht fertig?)"; exit 2; }
if [ ! -d "$R/archive_$DST" ]; then
  nice -n 10 "$PY" "$H/nachlese.py" mach "$SRC" "$ROWS" "$DST" | tee -a "$O/nachlese.log" || exit 2
fi
N=$(find "$R/archive_$DST" -name '*.xyz' | wc -l)
log "$SRC: $N Systeme ohne Urteil"
if [ "$N" -eq 0 ]; then
  ln -s "rows_$ROWS.json" "$R/rows_$ZIEL.json"; log "$ZIEL = Hauptlesung (keine Luecke)"; exit 0
fi
ENVF=$HOME/agent_workspace/ANALYSE_2026_10_20_ml_targets/eye_env_RVF_null6k_b.txt
XENV=$(sed -e "s|DELFIN_SRC=[^ ]*|DELFIN_SRC=$HOME/ComPlat/DELFIN_mlt_snap/b632168c4|" \
           -e "s|EYE_TIMEOUT_FACTOR=[^ ]*|EYE_TIMEOUT_FACTOR=6|" "$ENVF")
case "$XENV" in *WEDDELL_ML_COLLAPSE=1*EYE_TIMEOUT_FACTOR=6*|*EYE_TIMEOUT_FACTOR=6*WEDDELL_ML_COLLAPSE=1*) ;;
  *) log "FATAL: Augen-Umgebung unvollstaendig"; exit 2;; esac
# shellcheck disable=SC2086
(cd "$M2" && env $XENV EYE_CHUNK_REF_MB=4 EYE_PARALLEL="$PAR" nice -n 10 ionice -c3 bash EYE/capped.sh --tier "$TIER" "$MEM" -- \
   "$PY" harness/loop.py --revalidate "$DST" --label "$NACH" > "results/$NACH.log" 2>&1); rc=$?
log "$NACH Auge rc=$rc, $(grep -c GESCHEITERT "$R/$NACH.log") Chunk-Meldungen GESCHEITERT"
[ -f "$R/rows_$NACH.json" ] || { log "FATAL: rows_$NACH.json fehlt"; exit 2; }
nice -n 10 "$PY" "$H/nachlese.py" vereine "$ROWS" "$NACH" "$ZIEL" | tee -a "$O/nachlese.log"
REST=$(nice -n 10 "$PY" "$H/nachlese.py" liste "$SRC" "$ZIEL" | wc -l)
log "$ZIEL fertig: $REST Systeme bleiben ohne Urteil (nicht gelesen)"
