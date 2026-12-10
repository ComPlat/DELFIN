#!/usr/bin/env bash
# crystal_floor_delfin.sh OUTDIR POOL_METAL POOL_ORG [TAG] -- PENDINGS_2026_11_23/crystal_floor_F.sh with ONE change:
# the judge runs under ~/micromamba/envs/delfin/bin/python (the interpreter of the final readings, harness/loop.py
# line 37) instead of ~/micromamba/bin/python (base 3.13, no stk).  Same eye env file, same DELFIN_SRC snapshot, same
# loop defaults, same paired_floor.py --graph-map, same capped.sh tier; workers 16, nice 15, ionice 3 (review budget).
# Outputs OUTDIR/paired_floor_{metal,org}_gmap_<TAG>.jsonl (+ .meta.json, .log, dumps); OUTDIR must carry _ccdc_
# (refcodes and crystal findings, gitignored).  Read-only on the eye code.  Writes OUTDIR/DONE_<TAG> at the end.
set -uo pipefail
OUT=$1; PM=$2; PO=$3; TAG=${4:-delfin}
case "$OUT" in *_ccdc_*) ;; *) echo "FATAL: OUTDIR without _ccdc_"; exit 2;; esac
mkdir -p "$OUT"
TIER=side983
M2=$HOME/agent_workspace/MANTA2
PY=$HOME/micromamba/envs/delfin/bin/python
CHK=$("$PY" "$(dirname "$(readlink -f "$0")")/env_check.py")
echo "$CHK" > "$OUT/env_check_${TAG}.txt"
echo "$CHK" | grep -E "^  (PIL|stk) +ok" | wc -l | grep -qx 2 || { echo "FATAL: PIL/stk not importable in $PY"; exit 3; }
ENVF=$HOME/agent_workspace/ANALYSE_2026_10_20_ml_targets/eye_env_RVF_null6k_b.txt
XENV=$(sed "s|DELFIN_SRC=[^ ]*|DELFIN_SRC=$HOME/ComPlat/DELFIN_mlt_snap/b632168c4|" "$ENVF")
case "$XENV" in *WEDDELL_ML_COLLAPSE=1*) ;; *) echo "FATAL: eye env without WEDDELL_ML_COLLAPSE=1"; exit 2;; esac
LOOPDEF="DELFIN_EYE_NH_STEREO=1 DELFIN_EYE_STEREO_G15=1 DELFIN_EYE_COVALENT_BONDS=1 DELFIN_EYE_UNIVERSAL_LOCAL_GEOM=1
 DELFIN_EYE_THEORY_FOLD=0 DELFIN_DETECTOR_JOBS=1 DELFIN_EYE_ISOMER_VALID_FRAME=1 DELFIN_EYE_ON_LOCAL_GEOM=1
 DELFIN_EYE_LONE_PAIR=1"
CC=$HOME/agent_workspace/quality_framework/CCDC_all
for set in "metal $PM clean_v2" "org $PO clean_org"; do
  read -r name pool cdir <<< "$set"
  # shellcheck disable=SC2086
  (cd "$M2/weddell" && env $LOOPDEF $XENV PAIRED_FLOOR_DIR="$CC/$cdir" OMP_NUM_THREADS=1 \
     nice -n 15 ionice -c3 bash "$M2/EYE/capped.sh" --tier "$TIER" 120G -- \
     "$PY" tools/paired_floor.py --pool "$pool" --out "$OUT/paired_floor_${name}_gmap_${TAG}.jsonl" \
     --workers 16 --graph-map --dump "$OUT/paired_floor_dump_${name}_gmap_${TAG}") > "$OUT/paired_floor_${name}_gmap_${TAG}.log" 2>&1
  echo "$name rc=$? $(tail -2 "$OUT/paired_floor_${name}_gmap_${TAG}.log" | head -1)"
done
date -u > "$OUT/DONE_${TAG}"
