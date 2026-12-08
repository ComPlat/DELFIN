#!/usr/bin/env bash
# mas_wrap_v3.sh RID -- one system for mas_lauf_v3.sh (env: PY A O TO SHAPES); SMILES from $O/input.tsv.
# Same claim/skip/rc logic as mas_wrap.sh (14.11. version); differences: mas_one_v3.py (its stdout carries only the
# JSON status line, C++ notes go to stderr), SHAPES argument, python -I, wall_s added.  15.11.2026.
rid=$1
C="$O/claim"; mkdir -p "$C"
grep -qE "\"rid\": ?\"$rid\"," "$O/status.jsonl" && exit 0
if ! mkdir "$C/$rid" 2>/dev/null; then
    p=$(cat "$C/$rid/pid" 2>/dev/null); { [ -z "$p" ] || kill -0 "$p" 2>/dev/null; } && exit 0
fi
echo $$ > "$C/$rid/pid"
smi=$(awk -F'\t' -v r="$rid" '$1==r{print $2; exit}' "$O/input.tsv")
tmpf="$O/out_$rid.tmp"
t0=$(date +%s.%N)
MAS_WALL_S="$TO" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 timeout -k 30 "$TO" "$PY" -I "$(dirname "$0")/mas_one_v3.py" \
    "$rid" "$smi" "$A/$rid.xyz" "$SHAPES" > "$tmpf" 2>"$O/err_$rid.log"
rc=$?
el=$(awk -v a="$t0" -v b="$(date +%s.%N)" 'BEGIN{printf "%.2f", b-a}')
out=$(grep "^{" "$tmpf" | tail -n 1); rm -f "$tmpf"
[ -n "$out" ] || out="{\"rid\": \"$rid\", \"status\": \"$( { [ "$rc" -eq 124 ] || [ "$rc" -eq 137 ]; } && echo timeout || echo fail)\", \"rc\": $rc, \"wrapper\": \"mas_one_v3\", \"shapes_mode\": \"$SHAPES\", \"n_frames\": 0}"
out=$(jq -c --argjson w "$el" --argjson rc "$rc" '. + {wall_s: $w, rc: $rc}' <<<"$out" | sed 's/":/": /g; s/,"/, "/g')
# C++ notes (DG triangle-inequality messages) can fill MB per system: keep the last 200 lines only
if [ -s "$O/err_$rid.log" ]; then tail -n 200 "$O/err_$rid.log" > "$O/err_$rid.log.t" && mv "$O/err_$rid.log.t" "$O/err_$rid.log"; else rm -f "$O/err_$rid.log"; fi
rm -f "$A/$rid.xyz.part"
{ flock 9; printf '%s\n' "$out" >> "$O/status.jsonl"; } 9>>"$O/status.lock"
