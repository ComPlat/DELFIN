#!/usr/bin/env bash
# nachurteil_delfin.sh AUFGABEN ERGEBNIS [ARBEITER] -- BEWERTUNG_SATZ_V_2026_11_16/skripte/nachurteil.sh with ONE
# change: ~/micromamba/envs/delfin/bin/python (interpreter of the final readings, harness/loop.py line 37) instead of
# ~/micromamba/bin/python (base 3.13, no stk); nice 15 instead of 10 (review budget).  Same eye env, same loop
# defaults, same 02_nachurteil.py.  Read-only on WEDDELL.  ERGEBNIS must be a new file (never the original urteil_*).
set -euo pipefail
case "$2" in *BEWERTUNG_SATZ_V_2026_11_16*) echo "FATAL: write outside the Satz V folder"; exit 2;; esac
ENVF=$HOME/agent_workspace/ANALYSE_2026_10_20_ml_targets/eye_env_RVF_null6k_b.txt
XENV=$(sed "s|DELFIN_SRC=[^ ]*|DELFIN_SRC=$HOME/ComPlat/DELFIN_mlt_snap/b632168c4|" "$ENVF")
case "$XENV" in *WEDDELL_ML_COLLAPSE=1*) ;; *) echo "FATAL: eye env without WEDDELL_ML_COLLAPSE=1"; exit 2;; esac
LOOPDEF="DELFIN_EYE_NH_STEREO=1 DELFIN_EYE_STEREO_G15=1 DELFIN_EYE_COVALENT_BONDS=1 DELFIN_EYE_UNIVERSAL_LOCAL_GEOM=1
 DELFIN_EYE_THEORY_FOLD=0 DELFIN_DETECTOR_JOBS=1 DELFIN_EYE_ISOMER_VALID_FRAME=1 DELFIN_EYE_ON_LOCAL_GEOM=1
 DELFIN_EYE_LONE_PAIR=1"
# shellcheck disable=SC2086
exec env $LOOPDEF $XENV OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice -n 15 ionice -c3 \
    "$HOME/micromamba/envs/delfin/bin/python" \
    "$HOME/agent_workspace/BEWERTUNG_SATZ_V_2026_11_16/skripte/02_nachurteil.py" "$1" "$2" "${3:-16}"
