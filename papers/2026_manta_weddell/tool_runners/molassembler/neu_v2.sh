#!/usr/bin/env bash
# neu_v2.sh -- 11.11.2026: Molassembler rerun with the deduplicated stereoisomer enumeration (mas_one.py v2):
# calibration set first (and its external identity check), then stage1.  Old runs: out/v1_doppelte_isomere_*.
cd "$(dirname "$0")"
S=$HOME/agent_workspace/justus_batch/competitors/stages_v2/stage1_v2.txt
bash mas_lauf.sh molassembler_calib calib.ids batch 21600 8
( cd $HOME/agent_workspace/MESSUNG_EXTERN && nice -n 10 env_x2m/bin/python ident.py \
    $HOME/agent_workspace/KONKURRENZ_MOLASSEMBLER/runner/out/molassembler_calib/archive_molassembler_calib \
    kalib_ccdc_/calib.ids kalib_ccdc_/molassembler.jsonl --workers 8 --max-frames 100 > kalib_ccdc_/molassembler_v2.log 2>&1 )
echo "[$(date -Is)] Kalibrierung v2 und externe Pruefung fertig"
bash mas_lauf.sh molassembler_s1 "$S" batch 21600 16
echo "[$(date -Is)] stage1 v2 fertig"
