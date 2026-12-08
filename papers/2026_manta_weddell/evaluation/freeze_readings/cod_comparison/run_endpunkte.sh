#!/usr/bin/env bash
# run_endpunkte.sh -- 14.11.2026: endpoints per molecule, COD (frzcod) against frozen CSD tables (frzdet_a).
set -uo pipefail
W=$HOME/agent_workspace; R=$W/MANTA2/results; O=$W/FREEZE2_AUSWERTUNG/cod_csd
cd $O
nice -n 15 ionice -c3 $HOME/micromamba/bin/python -I endpunkte.py --pool $R/pool_6000.txt \
  --ids-dev $W/ANALYSE_2026_10_20_ml_targets/v7/dev300_bank.ids --distinkt $O/distinkt_ccdc_.json \
  --probe $O/probe_canon_manta_frzdet_a_srv_ccdc_.jsonl $O/probe_canon_manta_frzcod_srv_ccdc_.jsonl \
  --priv $O/entries_ccdc_.csv --out $O/endpunkte_cod_csd.json \
  csd=$R/rows_RVF_canon_manta_frzdet_a_srv.json,$R/build_manta_frzdet_a_srv.json \
  cod=$R/rows_RVF_canon_manta_frzcod_srv.json,$R/build_manta_frzcod_srv.json
