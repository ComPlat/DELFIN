#!/usr/bin/env bash
# run_sample.sh [PAR] -- the stratified sample s150: every (tool, system) read twice, batch and v2 SMILES, one
# system per eye process (eye_job.sh), at most PAR (default 24) processes at once, largest packages first.
# Already finished outputs are skipped (rerunnable).
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd); S=$H/s150; PAR=${1:-24}
export V2POOL=$S/pool_v2_sample.txt
LIST=$S/joblist.txt; : > "$LIST"
for t in manta rxembed molassembler mecobi; do
  for on in "$S"/pkg/$t/*_ON.xyz; do
    rc=$(basename "$on" _ON.xyz); d=$S/jpkg/$t/$rc; mkdir -p "$d"
    for suf in _ON.xyz _CCDC.xyz; do [ -e "$d/$rc$suf" ] || ln -s "$(readlink -f "$S/pkg/$t/$rc$suf")" "$d/$rc$suf"; done
    sz=$(stat -Lc %s "$on")
    for c in batch v2; do
      o=$S/out/$c/$t/$rc.json
      [ -s "$o" ] || echo "$sz $c $d $o" >> "$LIST"
    done
  done
done
echo "$(wc -l < "$LIST") jobs"
sort -k1,1nr "$LIST" | cut -d' ' -f2- | xargs -P "$PAR" -L 1 bash "$H/eye_job.sh"
echo sample done
