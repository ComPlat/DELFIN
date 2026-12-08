#!/usr/bin/env bash
# rx_wrap_v3b.sh RID -- one system for rx_lauf_v3b.sh (env: PY A O TO); input from $O/input.tsv
#   columns: rid, source, geometry_note, geometry list (or "default"), SMILES   (rx_input_v3.py)
# Same claim/skip/rc logic as rx_wrap.sh (14.11. version); only the input columns and rx_one_v3b.py differ.
rid=$1
C="$O/claim"; mkdir -p "$C"
grep -qE "\"rid\": ?\"$rid\"," "$O/status.jsonl" && exit 0
if ! mkdir "$C/$rid" 2>/dev/null; then
    p=$(cat "$C/$rid/pid" 2>/dev/null); { [ -z "$p" ] || kill -0 "$p" 2>/dev/null; } && exit 0
fi
echo $$ > "$C/$rid/pid"
IFS=$'\t' read -r _r src note geoms smi < <(awk -F'\t' -v r="$rid" '$1==r{print; exit}' "$O/input.tsv")
tmpf="$O/out_$rid.tmp"
RX_WALL_S="$TO" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 timeout -k 30 "$TO" "$PY" -I "$(dirname "$0")/rx_one_v3b.py" \
    "$rid" "$src" "$geoms" "$note" "$smi" "$A/$rid.xyz" > "$tmpf" 2>"$O/err_$rid.log"
rc=$?
out=$(tail -n 1 < "$tmpf"); rm -f "$tmpf"
[ -n "$out" ] || out="{\"rid\": \"$rid\", \"status\": \"$( { [ "$rc" -eq 124 ] || [ "$rc" -eq 137 ]; } && echo timeout || echo fail)\", \"rc\": $rc, \"source\": \"$src\", \"geometry\": \"$geoms\", \"geometry_note\": \"$note\", \"n_frames\": 0, \"time_s\": null}"
[ -s "$O/err_$rid.log" ] || rm -f "$O/err_$rid.log"; rm -f "$A/$rid.xyz.part"
{ flock 9; printf '%s\n' "$out" >> "$O/status.jsonl"; } 9>>"$O/status.lock"
