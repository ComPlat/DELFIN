#!/usr/bin/env bash
# summe.sh NAME KEEP_IDS [ARM_LABEL] -- freeze-2 numbers on one subset (09.11.2026): eye aggregates (eye_sum.py), M-L
# against the paired crystal floor (k2_arms.py), distinct clean frames (distinct.py, thr 0.40).  ARM_LABEL defaults to
# the union canon_manta_freeze2_all (vereinen.py).  Output out/summe_NAME_ccdc_.txt (+ distinkt json).
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd); O=$H/out; R=$HOME/agent_workspace/MANTA2/results
S=$HOME/agent_workspace/ANALYSE_2026_10_20_ml_targets/skripte; PY=$HOME/micromamba/envs/delfin/bin/python
N=${1:?name}; K=${2:?keep ids}; L=${3:-canon_manta_freeze2_all}
ROWS=$R/rows_RVF_$L.json; PRB=$O/probe_${L}_ccdc_.jsonl; BJ=$R/build_$L.json; [ -f "$BJ" ] || BJ=$R/build_${L#canon_}.json
for f in "$ROWS" "$PRB" "$K" "$BJ"; do [ -f "$f" ] || { echo "FATAL: no $f"; exit 2; }; done
W=$O/sub_$N; mkdir -p "$W"
jq -r 'keys[]' "$BJ" | sort > "$W/all.ids"
sed 's/[|;].*//' "$K" | sort -u > "$W/keep.ids"
comm -23 "$W/all.ids" "$W/keep.ids" > "$W/drop.ids"
nk=$(wc -l < "$W/keep.ids"); nin=$(comm -12 "$W/all.ids" "$W/keep.ids" | wc -l)
$PY "$S/subset.py" "$W/drop.ids" "$ROWS" "$W/rows.json"
$PY "$S/subset.py" "$W/drop.ids" "$PRB" "$W/probe_ccdc_.jsonl"
{ echo "## $N: keep list $nk ids, in the archive's pool $nin"
  echo "build status: $(jq -r --rawfile k "$W/keep.ids" '($k|split("\n")|map(select(length>0))|map({(.):1})|add) as $s | [to_entries[]|select($s[.key])|.value]|group_by(.)|map("\(.[0]) \(length)")|join(", ")' "$BJ")"
  $PY "$S/eye_sum.py" "frz=$W/rows.json"
  $PY "$S/k2_arms.py" "frz=$W/probe_ccdc_.jsonl"
  $PY "$S/distinct.py" --thr 0.40 --workers "${DK_WORKERS:-96}" --json "$O/distinkt_${N}_ccdc_.json" "frz=$L,$W/rows.json,$W/probe_ccdc_.jsonl"
} > "$O/summe_${N}_ccdc_.txt" 2>&1
echo "summe $N fertig $(date -Is)"
