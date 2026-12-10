#!/usr/bin/env bash
# eye_job.sh COND PKGDIR OUTJSON -- one WEDDELL reading of a small package, in the environment of the paper
# readings (FREEZE2_AUSWERTUNG/eye_part.sh -> loop.py --revalidate -> eye_validate -> eye.py validate):
#   * eye_env_RVF_null6k_b.txt (DELFIN_SRC -> snapshot b632168c4, as eye_part.sh), WEDDELL_ML_COLLAPSE=1 checked
#   * the defaults eye_validate sets (NH_STEREO, STEREO_G15, COVALENT_BONDS, UNIVERSAL_LOCAL_GEOM, THEORY_FOLD=0,
#     ISOMER_VALID_FRAME, ON_LOCAL_GEOM, LONE_PAIR) and its thread pins (EYE_PIN_THREADS=1)
#   * same interpreter (loop.PY = delfin env), cwd MANTA2, same command `eye.py validate PKG ON --json OUT`
# COND batch : no EYE_SMILES_POOL (eye reads Batch.txt, as the paper readings did if the suspicion holds)
# COND v2    : EYE_SMILES_POOL = POOL (env var V2POOL), the Batch_v2 SMILES the tools were built from
# Waits while the 1-min load is >= LOADMAX (default 270); nice 15, ionice idle, memory cap 24G, timeout 6 h
# (EYE_JOB_TIMEOUT overrides it; 27.11.: 24h for the one system that needs longer, molassembler TMC169185).
set -uo pipefail
COND=${1:?cond}; PKG=${2:?pkg}; OUT=${3:?out}; LOADMAX=${LOADMAX:-270}
M2=$HOME/agent_workspace/MANTA2
PY=$HOME/micromamba/envs/delfin/bin/python
ENVF=$HOME/agent_workspace/ANALYSE_2026_10_20_ml_targets/eye_env_RVF_null6k_b.txt
XENV=$(sed "s|DELFIN_SRC=[^ ]*|DELFIN_SRC=$HOME/ComPlat/DELFIN_mlt_snap/b632168c4|" "$ENVF")
case "$XENV" in *WEDDELL_ML_COLLAPSE=1*) ;; *) echo "FATAL: eye env without WEDDELL_ML_COLLAPSE=1"; exit 2;; esac
DEF=(DELFIN_EYE_NH_STEREO=1 DELFIN_EYE_STEREO_G15=1 DELFIN_EYE_COVALENT_BONDS=1 DELFIN_EYE_UNIVERSAL_LOCAL_GEOM=1
     DELFIN_EYE_THEORY_FOLD=0 DELFIN_EYE_ISOMER_VALID_FRAME=1 DELFIN_EYE_ON_LOCAL_GEOM=1 DELFIN_EYE_LONE_PAIR=1
     OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 DELFIN_DETECTOR_JOBS=1)
case "$COND" in
  batch) POOLENV=() ;;
  v2) POOLENV=(EYE_SMILES_POOL="${V2POOL:?V2POOL}") ;;
  *) echo "FATAL: COND batch|v2"; exit 2;;
esac
while :; do
  l=$(cut -d' ' -f1 /proc/loadavg); l=${l%.*}
  [ "$l" -lt "$LOADMAX" ] && break
  sleep 60
done
mkdir -p "$(dirname "$OUT")"
t0=$(date +%s)
# shellcheck disable=SC2086
(cd "$M2" && env -u EYE_SMILES_POOL $XENV "${DEF[@]}" "${POOLENV[@]}" \
   systemd-run --user --scope -p MemoryMax=24G -p MemorySwapMax=0 --quiet \
   nice -n 15 ionice -c3 timeout "${EYE_JOB_TIMEOUT:-6h}" "$PY" weddell/eye.py validate "$PKG" ON --json "$OUT") > "$OUT.log" 2>&1
rc=$?
echo "$COND $PKG rc=$rc sec=$(( $(date +%s) - t0 ))" >> "$(dirname "$OUT")/jobs.done"
exit $rc
