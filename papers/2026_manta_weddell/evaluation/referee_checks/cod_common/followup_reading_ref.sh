#!/usr/bin/env bash
# followup_reading_ref.sh SRC ROWS [EYE_PAR] [MEM] [TIER] -- FREEZE2_AUSWERTUNG/followup_reading.sh (addendum 6 re-read of the systems the
# main reading left without a verdict), unchanged in every step that touches the judge:
#   same judge and environment as eye_part.sh (eye_env_RVF_null6k_b.txt, library b632168c4), EYE_TIMEOUT_FACTOR 6,
#   4 MB chunks, the main reading stays line for line, result rows_<ROWS>_nt6.json, same followup_reading.py.
# Only differences: the log goes to this analysis' folder, and EYE_SMILES_POOL = the stage-1 pool (as eye_part.sh since
# 27.11.2026; the original followup_reading.sh predates that fix and did not pass it).
set -uo pipefail
SRC=${1:?archiv-label}; ROWS=${2:?rows-label}; PAR=${3:-48}; MEM=${4:-300G}; TIER=${5:-side2914}
FZ=$HOME/agent_workspace/FREEZE2_AUSWERTUNG; M2=$HOME/agent_workspace/MANTA2; R=$M2/results
O=$(cd "$(dirname "$0")" && pwd)
PY=$HOME/micromamba/bin/python
DST=${SRC}_nl6; NACH=RVF_${DST}; ZIEL=${ROWS}_nt6
POOL=$FZ/out/stage1_pool_ccdc_.txt
log() { echo "[$(date -Is)] $*" | tee -a "$O/nachlese_ref.log"; }
[ -e "$R/rows_$ZIEL.json" ] && { log "$ZIEL gibt es schon -- nichts zu tun"; exit 0; }
[ -f "$R/rows_$ROWS.json" ] || { log "FATAL: rows_$ROWS.json fehlt"; exit 2; }
[ -s "$POOL" ] || { log "FATAL: $POOL"; exit 2; }
if [ ! -d "$R/archive_$DST" ]; then
  nice -n 10 "$PY" "$FZ/followup_reading.py" mach "$SRC" "$ROWS" "$DST" | tee -a "$O/nachlese_ref.log" || exit 2
fi
N=$(find "$R/archive_$DST" -name '*.xyz' | wc -l)
log "$SRC: $N systems without a verdict"
if [ "$N" -eq 0 ]; then
  ln -s "rows_$ROWS.json" "$R/rows_$ZIEL.json"; log "$ZIEL = Hauptlesung (keine Luecke)"; exit 0
fi
ENVF=$HOME/agent_workspace/ANALYSE_2026_10_20_ml_targets/eye_env_RVF_null6k_b.txt
XENV=$(sed -e "s|DELFIN_SRC=[^ ]*|DELFIN_SRC=$HOME/ComPlat/DELFIN_mlt_snap/b632168c4|" \
           -e "s|EYE_TIMEOUT_FACTOR=[^ ]*|EYE_TIMEOUT_FACTOR=6|" "$ENVF")
case "$XENV" in *WEDDELL_ML_COLLAPSE=1*EYE_TIMEOUT_FACTOR=6*|*EYE_TIMEOUT_FACTOR=6*WEDDELL_ML_COLLAPSE=1*) ;;
  *) log "FATAL: Augen-Umgebung unvollstaendig"; exit 2;; esac
# shellcheck disable=SC2086
(cd "$M2" && env -u EYE_SMILES_POOL $XENV EYE_SMILES_POOL="$POOL" EYE_CHUNK_REF_MB=4 EYE_PARALLEL="$PAR" nice -n 10 ionice -c3 \
   bash EYE/capped.sh --tier "$TIER" "$MEM" -- "$PY" harness/loop.py --revalidate "$DST" --label "$NACH" > "results/$NACH.log" 2>&1); rc=$?
log "$NACH eye rc=$rc, $(grep -c GESCHEITERT "$R/$NACH.log") chunk reports FAILED"
[ -f "$R/rows_$NACH.json" ] || { log "FATAL: rows_$NACH.json fehlt"; exit 2; }
nice -n 10 "$PY" "$FZ/followup_reading.py" vereine "$ROWS" "$NACH" "$ZIEL" | tee -a "$O/nachlese_ref.log"
REST=$(nice -n 10 "$PY" "$FZ/followup_reading.py" liste "$SRC" "$ZIEL" | wc -l)
log "$ZIEL done: $REST systems remain without a verdict (not read)"
