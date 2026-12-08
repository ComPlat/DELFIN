#!/usr/bin/env bash
# add_mogul2k_tail_to_draft.sh TAIL_JSON CURATED_JSON -- write curated_numbers.json entry "mogul_2k_tail"
# from the aggregate output of mogul2k_tail.py (no refcodes).
set -euo pipefail
T=${1:?tail json}; C=${2:?curated_numbers.json of the draft}
jq --slurpfile t "$T" '
  .mogul_2k_tail = {
    value: $t[0],
    definition: "post hoc (question of the author, 30.11.2026) on the frames of mogul_2k: per Mogul score band (<0.5, 0.5-0.7, 0.7-0.9, >=0.9) the share of first frames WEDDELL reads as not clean (emitted frame 0 not clean, as in mogul_2k), with a 95 % Wilson interval, and the mean number of WEDDELL findings per frame (hard and soft); per tool and pooled with (pooled) and without Molassembler (pooled_nomas)",
    source: "agent_workspace REFEREE_C_2026_11_29/a3_mogul (mogul2k_tail.py, mogul2k_tail.json)",
    status: "measured" }' "$C" > "$C.tmp" && mv "$C.tmp" "$C"
jq '.mogul_2k_tail.value | {n_frames, pooled_nomas_lt05_n, pooled_nomas_lt05_notclean_pct, manta_lt05_notclean_pct}' "$C"
