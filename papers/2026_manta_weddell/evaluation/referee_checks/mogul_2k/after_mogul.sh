#!/usr/bin/env bash
# after_mogul.sh -- analysis 3: waits for the end of mogul2k_sample.py, then writes the aggregates
# (a3_mogul/mogul2k_summary.json + .txt; no refcodes).
set -uo pipefail
H=$(cd "$(dirname "$0")/.." && pwd); O=$H/out_ccdc_/mogul2k
until grep -q "^\[mogul2k\] fertig" "$O/run.log"; do sleep 300; done
nice -n 15 "$HOME/micromamba/bin/python" -I "$H/a3_mogul/mogul2k_summary.py" "$O/results_ccdc_.jsonl" "$O/sample_ccdc_.txt" \
    "$H/a3_mogul/mogul2k_summary.json" > "$H/a3_mogul/mogul2k_summary.txt" 2>&1
echo "[$(date -Is)] summary rc=$?"
