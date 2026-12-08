#!/usr/bin/env bash
# freeze_server_build.sh -- Server-Teil des Freeze-Baus (Batch_v2, inputs/freeze/server.txt), 19.10.2026.
#
#   bash freeze_server_build.sh RUN [PARALLEL] [MEMG] [SUFFIX] [TIER]
#     RUN       runs/RUN.conf im Clusterpaket (freeze_server, von new_run.sh mit dem Freeze-Hash geschrieben)
#     PARALLEL  LOOP_PARALLEL (Vorgabe 240 = MAXB)      MEMG  capped.sh-Speicher (Vorgabe 500G)
#     SUFFIX    Label-Endung (Vorgabe srv; Clusterteil auf dem Server: srv2)
#     TIER      capped.sh-Stufe (Vorgabe side970; je Stufe laeuft nur EIN Job, parallele Bauten brauchen eigene)
#
# Genau das Rezept, das auf dem Server bytegleich zum Cluster gebaut hat (manta_pilot_srvL234,
# pilot_il GLEICH 15.10.): ANALYSE_2026_10_12_plattform/start_varianten.sh "voll" --
#   * Code = git archive des Freeze-Hashs (~/DELFIN_manta_<c12>), Signatur == CODE_SIG des Laufs
#   * geerbte DELFIN_/WEDDELL_/LOOP_/EYE_/OPENBLAS_-Variablen entfernt, PYTHONHASHSEED ungesetzt
#   * el9-libm (glibc 2.34) NUR fuer loop.py und die Bau-Kinder, erst innerhalb von capped.sh gesetzt
#   * OPENBLAS_CORETYPE=SkylakeX, LOOP_THREADS_PER_BUILD und LOOP_PER_TIMEOUT aus der conf,
#     LOOP_PER_BUILD_MEM_GB aus der conf (oom zensiert wie Zeitlimit), Build-Cache aus
# Label = <LABEL>_srv (results/archive_<LABEL>_srv), Log results/<LABEL>_srv.log.
set -euo pipefail
M2=$HOME/agent_workspace/MANTA2
PKG=$HOME/agent_workspace/justus_batch/RUN_2026_10_manta
LIBM=$HOME/agent_workspace/ANALYSE_2026_10_12_plattform/glibc234/libm_only
REPO=$HOME/ComPlat/DELFIN
PYBASE=$HOME/micromamba/bin/python
PYSIG=$HOME/micromamba/envs/delfin/bin/python
die() { echo "FEHLER: $*" >&2; exit 1; }
RUN=${1:?usage: freeze_server_build.sh RUN [PARALLEL] [MEMG] [SUFFIX] [TIER]}; PAR=${2:-240}; MEMG=${3:-500G}; SUF=${4:-srv}; TIER=${5:-side970}
f="$PKG/runs/$RUN.conf"; [ -f "$f" ] || die "$f fehlt"
# shellcheck disable=SC1090
source "$f"
[ -n "${PER_BUILD_MEM_GB:-}" ] || die "$f: PER_BUILD_MEM_GB fehlt (Freeze: beide Seiten gleich)"
[ -f "$LIBM/libm.so.6" ] || die "el9-libm fehlt: $LIBM"
TREE="$HOME/DELFIN_manta_${DELFIN_COMMIT:0:12}"
if [ ! -d "$TREE/delfin" ]; then
    mkdir -p "$TREE"
    git -C "$REPO" archive --format=tar "$DELFIN_COMMIT" | tar -x -C "$TREE"
fi
sig=$("$PYSIG" "$PKG/tools/code_sig.py" "$TREE")
[ "$sig" = "$CODE_SIG" ] || die "$TREE: code_sig $sig != $CODE_SIG"
POOLF="$M2/results/pool_${RUN}.txt"
[ -f "$POOLF" ] || cp "$PKG/$POOL" "$POOLF"
cmp -s "$POOLF" "$PKG/$POOL" || die "$POOLF weicht vom Pool des Laufs ab"
LAB="${LABEL}_${SUF}"
[ -e "$M2/results/archive_$LAB" ] && die "results/archive_$LAB existiert"
CLEAN=()
while IFS='=' read -r k _; do
    case $k in DELFIN_*|WEDDELL_*|LOOP_*|EYE_*|PYTHONHASHSEED|PYTHONSTARTUP|PYTHONPATH|OPENBLAS_*) CLEAN+=(-u "$k");; esac
done < <(env)
SETS=(DELFIN_SRC="$TREE" LOOP_THREADS_PER_BUILD="$THREADS_PER_BUILD" LOOP_PARALLEL="$PAR" LOOP_BUILD_CACHE=
      LOOP_PER_TIMEOUT="$TIMEOUT_S" LOOP_PER_BUILD_MEM_GB="$PER_BUILD_MEM_GB")
for kv in ${EXTRA_ENV//,/ }; do SETS+=("$kv"); done
( cd "$M2" && nohup env "${CLEAN[@]}" "${SETS[@]}" bash EYE/capped.sh --tier "$TIER" "$MEMG" -- \
    env LD_LIBRARY_PATH="$LIBM" "$PYBASE" harness/loop.py --build-only --pool "$POOLF" --label "$LAB" \
    --config "$CONFIG" > "results/$LAB.log" 2>&1 & )
echo "gestartet: $LAB  ($(wc -l < "$POOLF") Systeme, LOOP_PARALLEL $PAR, threads/build $THREADS_PER_BUILD,"
echo "           mem/build ${PER_BUILD_MEM_GB}G, capped $MEMG, extra '$EXTRA_ENV', code ${DELFIN_COMMIT:0:12}) -> results/$LAB.log"
