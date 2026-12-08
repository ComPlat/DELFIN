#!/usr/bin/env bash
# probe_beide.sh -- 14.11.2026: crystal-calibrated geometry check (rw_probe.py --crystal) on the canonical archives
# of the two freeze arms (frzdet_a = frozen CSD tables, frzcod = shipped COD tables), then distinkt.py (0.40 A,
# clean = no hard WEDDELL finding and no severe probe class), as auswertung_canon.sh. Outputs carry _ccdc_.
set -uo pipefail
W=$HOME/agent_workspace; R=$W/MANTA2/results; O=$W/FREEZE2_AUSWERTUNG/cod_csd
RW=$W/ANALYSE_2026_10_19_goodhart_sonde/reichweite; PY=$HOME/micromamba/envs/delfin/bin/python
P=$R/pool_6000.txt
for a in frzdet_a frzcod; do
  ( cd $RW && PYTHONSAFEPATH=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nice -n 15 ionice -c3 $PY rw_probe.py \
      $O/probe_canon_manta_${a}_srv_ccdc_.jsonl $R/archive_canon_manta_${a}_srv "$P" --crystal ) > $O/probe_$a.out 2>&1 &
done
wait
cd $W/ANALYSE_2026_10_20_ml_targets
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nice -n 15 ionice -c3 $PY skripte/distinkt.py --thr 0.40 --workers 48 \
    --json $O/distinkt_ccdc_.json \
    csd=canon_manta_frzdet_a_srv,rows_RVF_canon_manta_frzdet_a_srv.json,$O/probe_canon_manta_frzdet_a_srv_ccdc_.jsonl \
    cod=canon_manta_frzcod_srv,rows_RVF_canon_manta_frzcod_srv.json,$O/probe_canon_manta_frzcod_srv_ccdc_.jsonl \
    > $O/distinkt_ccdc_.out 2>&1
echo "probe_beide fertig $(date -Is)"
