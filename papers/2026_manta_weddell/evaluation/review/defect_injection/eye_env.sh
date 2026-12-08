#!/usr/bin/env bash
# eye_env.sh CMD ... -- run CMD in the complete final WEDDELL environment, exactly as
# PENDINGS_2026_11_23/crystal_floor_F.sh sets it: eye_env_RVF_null6k_b.txt (incl. WEDDELL_ML_COLLAPSE=1)
# with DELFIN_SRC -> DELFIN_mlt_snap/b632168c4, plus the defaults harness/loop.py sets before the eye
# (LOOPDEF, placed before the file so the file wins as with setdefault).  nice 15, ionice idle,
# single-threaded BLAS.  Read-only on the eye code.
set -uo pipefail
ENVF=$HOME/agent_workspace/ANALYSE_2026_10_20_ml_targets/eye_env_RVF_null6k_b.txt
XENV=$(sed "s|DELFIN_SRC=[^ ]*|DELFIN_SRC=$HOME/ComPlat/DELFIN_mlt_snap/b632168c4|" "$ENVF")
case "$XENV" in *WEDDELL_ML_COLLAPSE=1*) ;; *) echo "FATAL: eye env without WEDDELL_ML_COLLAPSE=1"; exit 2;; esac
LOOPDEF="DELFIN_EYE_NH_STEREO=1 DELFIN_EYE_STEREO_G15=1 DELFIN_EYE_COVALENT_BONDS=1 DELFIN_EYE_UNIVERSAL_LOCAL_GEOM=1
 DELFIN_EYE_THEORY_FOLD=0 DELFIN_DETECTOR_JOBS=1 DELFIN_EYE_ISOMER_VALID_FRAME=1 DELFIN_EYE_ON_LOCAL_GEOM=1
 DELFIN_EYE_LONE_PAIR=1"
# shellcheck disable=SC2086
exec env $LOOPDEF $XENV PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    NUMEXPR_NUM_THREADS=1 nice -n 15 ionice -c3 "$@"
