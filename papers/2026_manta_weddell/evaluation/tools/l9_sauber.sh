#!/usr/bin/env bash
# l9_sauber.sh -- 11.11.2026: the clean re-measurement of landing 9 under the shipped tables: s6k_main (state before
# landing 9, code 29196d55c, no bond-valence switches) against l9_cod (main at landing 9 with the shipped COD tables).
# s6k_base is NOT clean (it already had the bond-valence switches with the leaky CSD table).  Starts at 22:00 UTC.
set -uo pipefail
A=$HOME/agent_workspace/ANALYSE_2026_10_20_ml_targets; R=$HOME/agent_workspace/MANTA2/results; P=$R/pool_6000.txt
RW=$HOME/agent_workspace/ANALYSE_2026_10_19_goodhart_sonde/reichweite; PY=$HOME/micromamba/envs/delfin/bin/python; L=$A/logs_s6k
until [ "$(date +%H)" -ge 22 ]; do sleep 300; done
cd "$A"
bash $HOME/agent_workspace/FREEZE2_AUSWERTUNG/canon_par.sh s6k_main canon_s6k_main 32
( cd $RW && PYTHONSAFEPATH=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nice -n 15 $PY rw_probe.py \
    $A/v6/probe_canon_s6k_main_ccdc_.jsonl $R/archive_canon_s6k_main "$P" --crystal ) > $L/probe_canon_s6k_main.out 2>&1 &
nice -n 15 bash skripte/arm_eye.sh canon_s6k_main RVF_canon_s6k_main side957 > $L/eye_canon_s6k_main.out 2>&1
wait
bash skripte/auswertung_canon.sh s6k_main l9_cod > $L/ausw_s6kmain_l9cod.out 2>&1
echo "l9_sauber fertig $(date -Is)"
