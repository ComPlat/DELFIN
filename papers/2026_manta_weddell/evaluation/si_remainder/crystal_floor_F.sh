#!/usr/bin/env bash
# crystal_floor_F.sh [TIER] -- the paired crystal floor (WEDDELL's crystal flag rate) read with the FINAL WEDDELL
# version (23.11.2026): weddell/tools/paired_floor.py --graph-map on the same crystal sets that gave the paper's
# 4.7 % / 5.4 % (metal: own clean_v2 crystals of pool_6000, 4365; organic: clean_org crystals of pool_org_2000,
# 1368), in the complete freeze eye environment (eye_env_RVF_null6k_b.txt incl. WEDDELL_ML_COLLAPSE=1, plus the
# defaults harness/loop.py sets before the eye, as BEWERTUNG_SATZ_V_2026_11_16/skripte/nachurteil.sh).
# Outputs results/paired_floor_{metal,org}_gmap_F.jsonl (+ .meta.json, .log); dumps of flagged crystals in
# results/paired_floor_dump_{metal,org}_gmap_F/.  Read-only on the eye code.
set -uo pipefail
TIER=${1:-side983}
M2=$HOME/agent_workspace/MANTA2
R=$M2/results
ENVF=$HOME/agent_workspace/ANALYSE_2026_10_20_ml_targets/eye_env_RVF_null6k_b.txt
XENV=$(sed "s|DELFIN_SRC=[^ ]*|DELFIN_SRC=$HOME/ComPlat/DELFIN_mlt_snap/b632168c4|" "$ENVF")
case "$XENV" in *WEDDELL_ML_COLLAPSE=1*) ;; *) echo "FATAL: eye env without WEDDELL_ML_COLLAPSE=1"; exit 2;; esac
LOOPDEF="DELFIN_EYE_NH_STEREO=1 DELFIN_EYE_STEREO_G15=1 DELFIN_EYE_COVALENT_BONDS=1 DELFIN_EYE_UNIVERSAL_LOCAL_GEOM=1
 DELFIN_EYE_THEORY_FOLD=0 DELFIN_DETECTOR_JOBS=1 DELFIN_EYE_ISOMER_VALID_FRAME=1 DELFIN_EYE_ON_LOCAL_GEOM=1
 DELFIN_EYE_LONE_PAIR=1"
CC=$HOME/agent_workspace/quality_framework/CCDC_all
for set in "metal pool_6000.txt clean_v2" "org pool_org_2000.txt clean_org"; do
  read -r name pool cdir <<< "$set"
  # shellcheck disable=SC2086
  (cd "$M2/weddell" && env $LOOPDEF $XENV PAIRED_FLOOR_DIR="$CC/$cdir" OMP_NUM_THREADS=1 \
     nice -n 10 ionice -c3 bash "$M2/EYE/capped.sh" --tier "$TIER" 120G -- \
     "$HOME/micromamba/bin/python" tools/paired_floor.py --pool "$R/$pool" --out "$R/paired_floor_${name}_gmap_F.jsonl" \
     --workers 24 --graph-map --dump "$R/paired_floor_dump_${name}_gmap_F") > "$R/paired_floor_${name}_gmap_F.log" 2>&1
  echo "$name rc=$? $(tail -2 "$R/paired_floor_${name}_gmap_F.log" | head -1)"
done
