#!/usr/bin/env bash
# versionen_build.sh -- dieselben Molekuele mit JEDEM Konstruktions-Stand von origin/main bauen (19.10.2026).
# Nutzer: "willst du das mal mit allen versionen bauen und untersuchen? gibt es eine die das gut gebaut hat
# oder war das schon immer schlecht". Jeder Stand baut mit SEINEM eigenen Champion
# (delfin.cli_manta._apply_construction_env im jeweiligen Baum, --config champion), Rezept wie der Freeze-Bau
# (el9-libm, SkylakeX, 2 Threads, 6 G, 7200 s), Code per git archive, nichts wird ausgecheckt.
#   bash versionen_build.sh VERSIONEN.tsv POOL.txt [GLEICHZEITIG] [PARALLEL_JE_STAND] [PRAEFIX=ver]
# Label je Stand: <PRAEFIX>_<c9>  (results/archive_<PRAEFIX>_<c9>), Baum ~/DELFIN_ver/<c9>, Protokoll results/<PRAEFIX>_<c9>.log.
set -uo pipefail
M2=$HOME/agent_workspace/MANTA2
REPO=$HOME/ComPlat/DELFIN
LIBM=$HOME/agent_workspace/ANALYSE_2026_10_12_plattform/glibc234/libm_only
PYBASE=$HOME/micromamba/bin/python
VERS=$(readlink -f "${1:?VERSIONEN.tsv}"); POOLF=$(readlink -f "${2:?POOL}"); K=${3:-6}; PAR=${4:-8}; PFX=${5:-ver}
log() { echo "[$(date -Is)] $*"; }
CLEAN=()
while IFS='=' read -r k _; do
    case $k in DELFIN_*|WEDDELL_*|LOOP_*|EYE_*|PYTHONHASHSEED|PYTHONSTARTUP|PYTHONPATH|OPENBLAS_*) CLEAN+=(-u "$k");; esac
done < <(env)
n=0
while IFS=$'\t' read -r c d _; do
    [ -z "$c" ] && continue
    c9=${c:0:9}; LAB="${PFX}_$c9"; TREE="$HOME/DELFIN_ver/$c9"
    [ -e "$M2/results/archive_$LAB" ] && { log "$LAB schon gebaut"; continue; }
    if [ ! -d "$TREE/delfin" ]; then
        mkdir -p "$TREE" && git -C "$REPO" archive --format=tar "$c" | tar -x -C "$TREE" || { log "$c: archive FEHLER"; continue; }
    fi
    while [ "$(jobs -rp | wc -l)" -ge "$K" ]; do sleep 30; done
    n=$((n + 1))
    log "starte $LAB ($d) als Stufe side8$((n % 60 + 10))"
    ( cd "$M2" && env "${CLEAN[@]}" DELFIN_SRC="$TREE" LOOP_THREADS_PER_BUILD=2 LOOP_PARALLEL="$PAR" LOOP_BUILD_CACHE= \
        LOOP_PER_TIMEOUT=7200 LOOP_PER_BUILD_MEM_GB=6 OPENBLAS_CORETYPE=SkylakeX \
        bash EYE/capped.sh --tier "side8$((n % 60 + 10))" 120G -- \
        env LD_LIBRARY_PATH="$LIBM" "$PYBASE" harness/loop.py --build-only --pool "$POOLF" --label "$LAB" \
        --config champion > "results/$LAB.log" 2>&1; log "fertig $LAB rc=$?" ) &
done < "$VERS"
wait
log "alle Staende fertig"
