#!/usr/bin/env bash
# mecobi_wrap_v3b.sh RID -- one system for mecobi_run_v3b.sh (v3b 15.11.2026: mc_one_v3b.py instead of mc_one_v3.py, MC_WALL_S = TO) (env: PY A O TO); input line from $O/input.jsonl.
# Own process; OMP/MKL/OpenBLAS/xtb 1 thread; hard time limit TO: GNU timeout (without --foreground) puts itself
# as its own process group and sends TERM, after 30 s KILL to the WHOLE group -- MeCoBi's xtb children (subprocess
# without a new session) sit in the same group and die with it. Claim like rx_wrap.sh (second worker pool possible).
# 13.11.2026: the return value of timeout is written into a file; ${PIPESTATUS[0]} after out=$(...) is the
# status of the command substitution, not the one of timeout (in rx_wrap.sh/mas_wrap.sh such a time limit was
# booked as "fail" instead of "timeout" when no JSON line came).
rid=$1
C="$O/claim"; mkdir -p "$C"
grep -qF "\"rid\": \"$rid\"," "$O/status.jsonl" && exit 0
if ! mkdir "$C/$rid" 2>/dev/null; then
    p=$(cat "$C/$rid/pid" 2>/dev/null); { [ -z "$p" ] || kill -0 "$p" 2>/dev/null; } && exit 0
fi
echo $$ > "$C/$rid/pid"
jq -c --arg r "$rid" 'select(.rid==$r)' "$O/input.jsonl" > "$O/in/$rid.json"
T="$O/tmp/$rid"; mkdir -p "$T"
t0=$(date +%s.%N)
out=$( { cd "$T" && PYTHONNOUSERSITE=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MECOBI_XTB_THREADS=1 \
         MC_WALL_S="$TO" MC_TMP="$T" PATH="$(dirname "$PY"):$PATH" \
         timeout --kill-after=30 "$TO" "$PY" "$(dirname "$0")/mc_one_v3b.py" "$O/in/$rid.json" "$A/$rid.xyz" 2>"$O/err_$rid.log"
         echo $? > "$O/in/$rid.rc"; } | grep "^{" | tail -n 1 )
rc=$(cat "$O/in/$rid.rc" 2>/dev/null || echo 255)
el=$(awk -v a="$t0" -v b="$(date +%s.%N)" 'BEGIN{printf "%.2f", b-a}')
if [ -z "$out" ]; then
    st=fail; { [ "$rc" -eq 124 ] || [ "$rc" -eq 137 ]; } && st=timeout
    out="{\"rid\": \"$rid\", \"status\": \"$st\", \"rc\": $rc, \"time_s\": $el}"
fi
# wall_s = wall time of the whole process (with the Python/torch import); time_s = time inside mc_one.py
out=$(jq -c --argjson w "$el" '. + {wall_s: $w}' <<<"$out" | sed 's/":/": /g; s/,"/, "/g')
[ -s "$O/err_$rid.log" ] || rm -f "$O/err_$rid.log"; rm -f "$A/$rid.xyz.part"; rm -rf "$T"
{ flock 9; printf '%s\n' "$out" >> "$O/status.jsonl"; } 9>>"$O/status.lock"
