#!/usr/bin/env bash
# reread_label.sh TOOL LABEL [PAR] -- the SMILES-source correction (run_full_v2.sh) for ONE further reading made with
# the old judge SMILES before 27.11.2026 (e.g. the rxembed ablation canon_cmp_rxembed_s1_cs2000): every affected
# stage-1 system (affected_stage1.txt) with a package in MANTA2/results/eyepkg_RVF_<LABEL> is read again with the
# Batch_v2 SMILES (eye_job.sh v2), then make_rows_v2.py TOOL=LABEL and distinct_v2.sh-style recount for that label.
# Outputs full_v2/out/<TOOL>/<RC>.json; rows and distinct counts in MANTA2/results/smiles_v2 (read via rows_dir).
# Readings made after 27.11.2026 through FREEZE2_AUSWERTUNG/eye_part.sh use the pool already and need no re-read.
set -uo pipefail
T=${1:?tool}; L=${2:?label}; PAR=${3:-48}
H=$(cd "$(dirname "$0")" && pwd); R=$HOME/agent_workspace/MANTA2/results; F=$H/full_v2
PY=$HOME/micromamba/envs/delfin/bin/python; S=$HOME/agent_workspace/ANALYSE_2026_10_20_ml_targets/skripte
export V2POOL=$F/pool_v2_stage1.txt
[ -s "$V2POOL" ] || { echo "FATAL: $V2POOL"; exit 2; }
LIST=$F/joblist_$T.txt; : > "$LIST"
while read -r rc; do
  on=$R/eyepkg_RVF_$L/${rc}_ON.xyz
  [ -e "$on" ] || continue
  d=$F/jpkg/$T/$rc; mkdir -p "$d"
  for suf in _ON.xyz _CCDC.xyz; do [ -e "$d/$rc$suf" ] || ln -s "$(readlink -f "$R/eyepkg_RVF_$L/$rc$suf")" "$d/$rc$suf"; done
  o=$F/out/$T/$rc.json
  [ -s "$o" ] || echo "$(stat -Lc %s "$on") v2 $d $o" >> "$LIST"
done < "$H/affected_stage1.txt"
echo "$T ($L): $(wc -l < "$LIST") jobs"
sort -k1,1nr "$LIST" | cut -d' ' -f2- | xargs -P "$PAR" -L 1 bash "$H/eye_job.sh"
"$PY" "$H/make_rows_v2.py" "$R/smiles_v2" "$T=$L" || { echo "make_rows FAILED"; exit 1; }
WK=$F/distinct
if [ -s "$HOME/agent_workspace/FREEZE2_AUSWERTUNG/out/distinkt_fair_${L}_ccdc_.json" ]; then
  "$PY" "$H/distinct_v2.py" prep "$L" "$T" && \
  DK_NUR_ENDPUNKT=1 DK_MAX_FRAMES=1000 nice -n 15 ionice -c3 "$PY" "$S/distinct.py" --thr 0.40 --workers 24 \
      --json "$WK/part_$L.json" "fair=$L,$WK/rows_$L.json,$WK/probe_$L.jsonl" > "$WK/part_$L.log" 2>&1 && \
  "$PY" "$H/distinct_v2.py" splice "$L" "$T" || echo "distinct FAILED for $L"
else
  echo "no paper distinct file for $L yet: distinct not recounted"
fi
touch "$F/$T.done"
echo "reread_label $T $L fertig"
