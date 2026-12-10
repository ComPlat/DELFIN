#!/usr/bin/env bash
# mecobi_run_v3b.sh SET [TIMEOUT_S] [JOBS] [LABEL] -- MeCoBi v0.1.1 (tag, 1e6b047e; env ../env) over a set of systems.
#   SET calib : runner/calib.ids (144 development systems, the same as rxembed/Molassembler; no lockbox)
#   SET s1    : justus_batch/competitors/stages_v2/stage1_v2.txt (like mas_run.sh molassembler_s1) -- ONLY TO BE STARTED BY THE USER
#   SET <path>: any list (first ;- or |-column = refcode), LABEL then mandatory
# Level B (follow-up 3): MECOBI_RELAX=0 bash mecobi_run.sh SET ... -> relax=False, default label mecobi_norelax_<set>;
#   without MECOBI_RELAX (=1) level A unchanged.  out/LABEL/relax.txt keeps the setting fixed (mixing forbidden).
# Input: SMILES from SMILES2XYZ/Batch_v2.txt (the same as MANTA), decomposition mc_convert.py.
# Output out/LABEL/archive_LABEL/<RID>.xyz, out/LABEL/status.jsonl, build_LABEL.json, and the storage
# out/LABEL/collected/LABEL/{archive_LABEL,build_LABEL.json}, which FREEZE2_AUSWERTUNG/cmp_part.sh reads. Resumable.
# Per system its own process (mecobi_wrap.sh), OMP/xtb 1 thread, hard time limit with killing of the process group.
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd); PY=$H/../env/bin/python
SET=${1:?calib|s1|pfad}; TO=${2:-21600}; J=${3:-16}
export MECOBI_RELAX=${MECOBI_RELAX:-1}; T0=mecobi; [ "$MECOBI_RELAX" = 0 ] && T0=mecobi_norelax
case $SET in
  calib) IDS=$H/calib.ids;               L=${4:-${T0}_calib_v3b};;
  s1)    IDS=$HOME/agent_workspace/justus_batch/competitors/stages_v2/stage1_v2.txt; L=${4:-${T0}_s1_v3b};;
  *)     IDS=$SET;                       L=${4:?label fuer eigene Liste};;
esac
O=$H/out/$L; A=$O/archive_$L
# v3 (15.11.2026): never into a run directory of an older wrapper (v1/v2 outputs stay untouched for provenance)
if [ -d "$O" ] && [ ! -f "$O/wrapper_v3b.txt" ]; then echo "FATAL: $O existiert und ist kein v3b-Lauf"; exit 2; fi
mkdir -p "$A" "$O/in" "$O/tmp"; echo "$(date -Is) mc_one_v3b.py mc_convert_v3.py mecobi_wrap_v3b.sh" >> "$O/wrapper_v3b.txt"
if [ -f "$O/relax.txt" ]; then [ "$(cat "$O/relax.txt")" = "relax=$MECOBI_RELAX" ] || { echo "FATAL: $L war $(cat "$O/relax.txt"), jetzt relax=$MECOBI_RELAX"; exit 2; }
else echo "relax=$MECOBI_RELAX" > "$O/relax.txt"; fi
if [ ! -s "$O/input.jsonl" ]; then
  PYTHONNOUSERSITE=1 nice -n 15 "$PY" "$H/mc_convert_v3.py" "$IDS" "$HOME/agent_workspace/SMILES2XYZ/Batch_v2.txt" \
      "$O/input.jsonl.part" "$O/input_ccdc_.csv" && mv "$O/input.jsonl.part" "$O/input.jsonl" || { echo "Konvertierung gescheitert"; exit 2; }
fi
touch "$O/status.jsonl"
# not-expressible systems (decomposition) immediately as a status line, without a process
jq -r 'select(.status=="not_expressible") | .rid' "$O/input.jsonl" | while read -r r; do
  grep -qF "\"rid\": \"$r\"," "$O/status.jsonl" || \
    jq -c --arg r "$r" 'select(.rid==$r) | {rid, status, reason, time_s: 0}' "$O/input.jsonl" | sed 's/":/": /g; s/,"/, "/g' >> "$O/status.jsonl"
done
jq -r .rid "$O/status.jsonl" | sort > "$O/done.ids"
jq -r 'select(.status=="ok") | .rid' "$O/input.jsonl" | sort | comm -23 - "$O/done.ids" > "$O/todo.ids"
echo "[$(date -Is)] $L: $(wc -l < "$O/input.jsonl") systems, open $(wc -l < "$O/todo.ids"), limit $TO s, $J parallel, relax=$MECOBI_RELAX"
export PY A O TO
nice -n 15 ionice -c3 xargs -P "$J" -n 1 bash "$H/mecobi_wrap_v3b.sh" < "$O/todo.ids"
jq -s 'map({(.rid): .status}) | add' "$O/status.jsonl" > "$O/build_$L.json"
rm -rf "$O/collected/$L"; mkdir -p "$O/collected/$L"; cp -al "$A" "$O/collected/$L/archive_$L"; cp "$O/build_$L.json" "$O/collected/$L/build_$L.json"
echo "[$(date -Is)] $L done: $(jq -r '[.[]]|group_by(.)|map("\(.[0]) \(length)")|join(", ")' "$O/build_$L.json")"
