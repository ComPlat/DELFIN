#!/usr/bin/env bash
# mas_lauf_v3.sh LABEL IDS_FILE [SHAPES] [TIMEOUT_S] [JOBS] -- Molassembler 3.0.1 v3 (mas_one_v3.py: arrows as plain
# bonds, iterative enumeration, every shape of the CN) over a set of systems on the SERVER (calibration, smoke tests).
#   SHAPES all (default) | default (v2's single inferred shape; parity test against v2)
# Input: the SMILES MANTA got (SMILES2XYZ/Batch_v2.txt), as mas_lauf.sh "batch".  Output out/LABEL/archive_LABEL/<RID>.xyz,
# out/LABEL/status.jsonl, build_LABEL.json and out/LABEL/collected/LABEL/{archive_LABEL,build_LABEL.json} (cmp_teil.sh).
# Never writes into a directory of an older wrapper.  Stage 1 runs on bwUniCluster (justus_batch/RUN_2026_11_molassembler_v3).
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd); PY=$H/../env/bin/python
L=${1:?label}; IDS=${2:?ids}; SHAPES=${3:-all}; TO=${4:-21600}; J=${5:-8}
case $SHAPES in all|default) ;; *) echo "SHAPES all|default"; exit 2;; esac
O=$H/out/$L; A=$O/archive_$L
if [ -d "$O" ] && [ ! -f "$O/wrapper_v3.txt" ]; then echo "FATAL: $O existiert und ist kein v3-Lauf"; exit 2; fi
mkdir -p "$A"; echo "$(date -Is) mas_one_v3.py mas_wrap_v3.sh shapes=$SHAPES" >> "$O/wrapper_v3.txt"
if [ ! -s "$O/input.tsv" ]; then
  awk -F';' 'NR==FNR{split($0,f,/[;|]/); k[f[1]]=1; next} ($1 in k){print $1"\t"$2}' "$IDS" "$HOME/agent_workspace/SMILES2XYZ/Batch_v2.txt" > "$O/input.tsv.part" && mv "$O/input.tsv.part" "$O/input.tsv"
fi
touch "$O/status.jsonl"
jq -r .rid "$O/status.jsonl" | sort > "$O/done.ids"; cut -f1 "$O/input.tsv" | sort | comm -23 - "$O/done.ids" > "$O/todo.ids"
echo "[$(date -Is)] $L: $(wc -l < "$O/input.tsv") Systeme, offen $(wc -l < "$O/todo.ids"), Limit $TO s, $J parallel, shapes=$SHAPES"
export PY A O TO SHAPES
nice -n 15 ionice -c3 xargs -P "$J" -n 1 bash "$H/mas_wrap_v3.sh" < "$O/todo.ids"
jq -s 'map({(.rid): .status}) | add' "$O/status.jsonl" > "$O/build_$L.json"
rm -rf "$O/collected/$L"; mkdir -p "$O/collected/$L"; cp -al "$A" "$O/collected/$L/archive_$L"; cp "$O/build_$L.json" "$O/collected/$L/build_$L.json"
echo "[$(date -Is)] $L fertig: $(jq -r '[.[]]|group_by(.)|map("\(.[0]) \(length)")|join(", ")' "$O/build_$L.json")"
