#!/usr/bin/env bash
# rx_lauf.sh LABEL IDS_FILE SPEC TIMEOUT_S JOBS -- rxembed (pinned 9c0ba5a6, env ../env) over a set of systems.
#   SPEC batch  : the SMILES MANTA got (Batch_v2, charge-separated covalent form)
#   SPEC jensen : the dative form rxembed prefers (csd_smiles.csv smiles_csd_api_fixed, same group's data set)
# Output out/LABEL/archive_LABEL/<RID>.xyz, out/LABEL/status.jsonl, build_LABEL.json (rid -> status). Resumable.
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd); PY=$H/../env/bin/python
L=${1:?label}; IDS=${2:?ids}; SPEC=${3:?batch|jensen}; TO=${4:-21600}; J=${5:-8}
O=$H/out/$L; A=$O/archive_$L; mkdir -p "$A"
case $SPEC in
  batch)  awk -F';' 'NR==FNR{k[$1]=1; next} ($1 in k){print $1"\t"$2}' "$IDS" "$HOME/agent_workspace/SMILES2XYZ/Batch_v2.txt" > "$O/input.tsv";;
  jensen) awk -F',' 'NR==FNR{k[$1]=1; next} ($1 in k) && $3!=""{print $1"\t"$3}' "$IDS" "$H/../csd_smiles_ccdc_.csv" > "$O/input.tsv";;
  *) echo "spec?"; exit 2;;
esac
touch "$O/status.jsonl"
jq -r .rid "$O/status.jsonl" | sort > "$O/done.ids"; cut -f1 "$O/input.tsv" | sort | comm -23 - "$O/done.ids" > "$O/todo.tsv"
echo "[$(date -Is)] $L: $(wc -l < "$O/input.tsv") Systeme, offen $(wc -l < "$O/todo.tsv"), Limit $TO s, $J parallel"
export PY A O TO
cut -f1 "$O/todo.tsv" | (cd "$H" && nice -n 10 xargs -P "$J" -n 1 bash "$H/rx_wrap.sh")
jq -s 'map({(.rid): .status}) | add' "$O/status.jsonl" > "$O/build_$L.json"
echo "[$(date -Is)] $L fertig: $(jq -r '[.[]]|group_by(.)|map("\(.[0]) \(length)")|join(", ")' "$O/build_$L.json")"
