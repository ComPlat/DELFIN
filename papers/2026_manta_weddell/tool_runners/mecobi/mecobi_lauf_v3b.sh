#!/usr/bin/env bash
# mecobi_lauf_v3b.sh SET [TIMEOUT_S] [JOBS] [LABEL] -- MeCoBi v0.1.1 (Tag, 1e6b047e; env ../env) ueber eine Systemmenge.
#   SET calib : runner/calib.ids (144 Entwicklungssysteme, dieselben wie rxembed/Molassembler; keine Lockbox)
#   SET s1    : justus_batch/competitors/stages_v2/stage1_v2.txt (wie mas_lauf.sh molassembler_s1) -- NUR VOM NUTZER ZU STARTEN
#   SET <pfad>: beliebige Liste (erste ;- bzw. |-Spalte = Refcode), LABEL dann Pflicht
# Ebene B (Nachtrag 3): MECOBI_RELAX=0 bash mecobi_lauf.sh SET ... -> relax=False, Vorgabelabel mecobi_norelax_<set>;
#   ohne MECOBI_RELAX (=1) unveraendert Ebene A.  out/LABEL/relax.txt haelt die Einstellung fest (Mischen verboten).
# Eingabe: SMILES aus SMILES2XYZ/Batch_v2.txt (dieselben wie MANTA), Zerlegung mc_convert.py.
# Ausgabe out/LABEL/archive_LABEL/<RID>.xyz, out/LABEL/status.jsonl, build_LABEL.json, und die Ablage
# out/LABEL/collected/LABEL/{archive_LABEL,build_LABEL.json}, die FREEZE2_AUSWERTUNG/cmp_teil.sh liest. Fortsetzbar.
# Je System eigener Prozess (mecobi_wrap.sh), OMP/xtb 1 Faden, hartes Zeitlimit mit Toeten der Prozessgruppe.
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
# nicht eingebbare Systeme (Zerlegung) sofort als Statuszeile, ohne Prozess
jq -r 'select(.status=="not_expressible") | .rid' "$O/input.jsonl" | while read -r r; do
  grep -qF "\"rid\": \"$r\"," "$O/status.jsonl" || \
    jq -c --arg r "$r" 'select(.rid==$r) | {rid, status, reason, time_s: 0}' "$O/input.jsonl" | sed 's/":/": /g; s/,"/, "/g' >> "$O/status.jsonl"
done
jq -r .rid "$O/status.jsonl" | sort > "$O/done.ids"
jq -r 'select(.status=="ok") | .rid' "$O/input.jsonl" | sort | comm -23 - "$O/done.ids" > "$O/todo.ids"
echo "[$(date -Is)] $L: $(wc -l < "$O/input.jsonl") Systeme, offen $(wc -l < "$O/todo.ids"), Limit $TO s, $J parallel, relax=$MECOBI_RELAX"
export PY A O TO
nice -n 15 ionice -c3 xargs -P "$J" -n 1 bash "$H/mecobi_wrap_v3b.sh" < "$O/todo.ids"
jq -s 'map({(.rid): .status}) | add' "$O/status.jsonl" > "$O/build_$L.json"
rm -rf "$O/collected/$L"; mkdir -p "$O/collected/$L"; cp -al "$A" "$O/collected/$L/archive_$L"; cp "$O/build_$L.json" "$O/collected/$L/build_$L.json"
echo "[$(date -Is)] $L fertig: $(jq -r '[.[]]|group_by(.)|map("\(.[0]) \(length)")|join(", ")' "$O/build_$L.json")"
