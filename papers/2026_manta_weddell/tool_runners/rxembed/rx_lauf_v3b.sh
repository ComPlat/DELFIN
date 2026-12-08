#!/usr/bin/env bash
# rx_lauf_v3b.sh LABEL INPUT_TSV TIMEOUT_S JOBS -- rxembed v3b (pinned 9c0ba5a6, env ../env) over the systems of INPUT_TSV
# (rx_input_v3.py output: rid, source, geometry_note, geometry list, SMILES; the input rule is fixed there).
# Output out/LABEL/archive_LABEL/<RID>.xyz, out/LABEL/status.jsonl, build_LABEL.json (rid -> status). Resumable.
# Parallelism: xargs -P JOBS; SIGUSR1 to the xargs process raises it by one, SIGUSR2 lowers it.
# Never touches out/rxembed_s1 or out/rxembed_calib* (v1/v2 runs, covalent-vs-dative ablation).
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd); PY=$H/../env/bin/python
L=${1:?label}; IN=${2:?input.tsv}; TO=${3:-21600}; J=${4:-16}
case $L in *_v3b*) ;; *) echo "label must contain _v3b"; exit 2;; esac
O=$H/out/$L; A=$O/archive_$L; mkdir -p "$A"
[ -s "$O/input.tsv" ] || cp "$IN" "$O/input.tsv"
cmp -s "$IN" "$O/input.tsv" || { echo "input.tsv in $O differs from $IN -- refusing"; exit 2; }
touch "$O/status.jsonl"
jq -r .rid "$O/status.jsonl" | sort > "$O/done.ids"; cut -f1 "$O/input.tsv" | sort | comm -23 - "$O/done.ids" > "$O/todo.ids"
echo "[$(date -Is)] $L: $(wc -l < "$O/input.tsv") Systeme, offen $(wc -l < "$O/todo.ids"), Limit $TO s, $J parallel"
export PY A O TO
# todo in input order (input.tsv order), not sorted
awk 'NR==FNR{t[$1]=1; next} ($1 in t){print $1}' "$O/todo.ids" FS='\t' "$O/input.tsv" | (cd "$H" && xargs -P "$J" -n 1 bash "$H/rx_wrap_v3b.sh")
jq -s 'map({(.rid): .status}) | add' "$O/status.jsonl" > "$O/build_$L.json"
echo "[$(date -Is)] $L fertig: $(jq -r '[.[]]|group_by(.)|map("\(.[0]) \(length)")|join(", ")' "$O/build_$L.json")"
