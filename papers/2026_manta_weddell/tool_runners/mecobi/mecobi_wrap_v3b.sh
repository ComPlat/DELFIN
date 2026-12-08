#!/usr/bin/env bash
# mecobi_wrap_v3b.sh RID -- ein System fuer mecobi_lauf_v3b.sh (v3b 15.11.2026: mc_one_v3b.py statt mc_one_v3.py, MC_WALL_S = TO) (env: PY A O TO); Eingabezeile aus $O/input.jsonl.
# Eigener Prozess; OMP/MKL/OpenBLAS/xtb 1 Faden; hartes Zeitlimit TO: GNU timeout (ohne --foreground) setzt sich
# als eigene Prozessgruppe und schickt TERM, nach 30 s KILL an die GANZE Gruppe -- MeCoBis xtb-Kinder (subprocess
# ohne neue Sitzung) liegen in derselben Gruppe und sterben mit. Claim wie rx_wrap.sh (zweiter Arbeiterpool moeglich).
# 13.11.2026: der Rueckgabewert von timeout wird in eine Datei geschrieben; ${PIPESTATUS[0]} nach out=$(...) ist der
# Status der Kommandosubstitution, nicht der von timeout (in rx_wrap.sh/mas_wrap.sh wurde so ein Zeitlimit als
# "fail" statt "timeout" gebucht, wenn keine JSON-Zeile kam).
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
# wall_s = Wandzeit des ganzen Prozesses (mit Python-/torch-Import); time_s = Zeit innerhalb mc_one.py
out=$(jq -c --argjson w "$el" '. + {wall_s: $w}' <<<"$out" | sed 's/":/": /g; s/,"/, "/g')
[ -s "$O/err_$rid.log" ] || rm -f "$O/err_$rid.log"; rm -f "$A/$rid.xyz.part"; rm -rf "$T"
{ flock 9; printf '%s\n' "$out" >> "$O/status.jsonl"; } 9>>"$O/status.lock"
