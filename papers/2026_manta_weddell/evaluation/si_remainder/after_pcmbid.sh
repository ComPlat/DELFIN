#!/usr/bin/env bash
# after_pcmbid.sh -- waits for the end of the version-F reading of pcmbid6k_off (rows_RVF_pcmbid6k_off.json) and
# writes the final same-build outputs next to the provisional ones (23.11.2026):
#   headline_pcmbid6k_off_RVF.json, iso_pcmbid6k_off_RVF_vs_RV12.json, nach_pcmbid.fertig
# Afterwards (by hand, in the draft):  python gen_curated_pendings.py ~/draft_SMILES2xyz/data/curated_numbers.json --write
#                                       && make -C ~/draft_SMILES2xyz numbers check-numbers
set -uo pipefail
P=$HOME/agent_workspace/PENDINGS_2026_11_23
R=$HOME/agent_workspace/MANTA2/results
PY=$HOME/micromamba/bin/python
while ! grep -q 'job exited' "$R/RVF_pcmbid6k_off.log"; do sleep 60; done
[ -f "$R/rows_RVF_pcmbid6k_off.json" ] || { echo "FATAL: no rows_RVF_pcmbid6k_off.json"; exit 2; }
cd "$P" || exit 2
nice -n 10 "$PY" headline_paths.py --rows "$R/rows_RVF_pcmbid6k_off.json" --archive "$R/archive_pcmbid6k_off" \
    --pool "$R/pool_6000.txt" --label pcmbid6k_off_RVF --out headline_pcmbid6k_off_RVF.json || exit 2
nice -n 10 "$PY" isomers_reading.py --rows "$R/rows_RVF_pcmbid6k_off.json" --ref "$R/rows_RV12_pcmbid6k_off.json" \
    --pool "$R/pool_6000.txt" --label pcmbid_RVF_vs_RV12 --out iso_pcmbid6k_off_RVF_vs_RV12.json || exit 2
date -Is > nach_pcmbid.fertig
