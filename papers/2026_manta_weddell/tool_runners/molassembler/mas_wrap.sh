#!/usr/bin/env bash
# rx_wrap.sh RID -- one system for mas_lauf.sh (env: PY A O TO); SMILES from $O/input.tsv.
rid=$1
# 12.11.2026: a second worker pool runs on the same label; each system is claimed (claim/<rid>/pid) before it runs.
# Skip when the system is already in status.jsonl or claimed by a live wrapper; a claim of a dead process is taken over.
C="$O/claim"; mkdir -p "$C"
grep -qE "\"rid\": ?\"$rid\"," "$O/status.jsonl" && exit 0  # 14.11.: status lines are written without the space
if ! mkdir "$C/$rid" 2>/dev/null; then
    p=$(cat "$C/$rid/pid" 2>/dev/null); { [ -z "$p" ] || kill -0 "$p" 2>/dev/null; } && exit 0
fi
echo $$ > "$C/$rid/pid"
rid=$1; smi=$(awk -F'\t' -v r="$rid" '$1==r{print $2; exit}' "$O/input.tsv")
# 13.11.2026: rc read from timeout itself (before: ${PIPESTATUS[0]} after out=$(...) was the substitution status,
# so a timeout or crash without a JSON line was recorded as fail with rc 0).
tmpf="$O/out_$rid.tmp"
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 timeout -k 30 "$TO" "$PY" "$(dirname "$0")/mas_one.py" "$rid" "$smi" "$A/$rid.xyz" > "$tmpf" 2>"$O/err_$rid.log"
rc=$?
out=$(grep "^{" "$tmpf" | tail -n 1); rm -f "$tmpf"
[ -n "$out" ] || out="{\"rid\": \"$rid\", \"status\": \"$( { [ "$rc" -eq 124 ] || [ "$rc" -eq 137 ]; } && echo timeout || echo fail)\", \"rc\": $rc}"
[ -s "$O/err_$rid.log" ] || rm -f "$O/err_$rid.log"; rm -f "$A/$rid.xyz.part"
{ flock 9; printf '%s\n' "$out" >> "$O/status.jsonl"; } 9>>"$O/status.lock"
