#!/usr/bin/env bash
# run_pilot.sh -- two Cp/arene systems x 4 tools x {batch, v2}: timing + does the batch condition reproduce the paper rows
H=$(cd "$(dirname "$0")" && pwd); S=$H/s150; P=$H/pilot
export V2POOL=$S/pool_v2_sample.txt
jobs=()
for rc in TMC005090 TMC119674; do
  for t in manta rxembed molassembler mecobi; do
    d=$P/pkg/$t/$rc; mkdir -p "$d"
    for suf in _ON.xyz _CCDC.xyz; do [ -e "$d/$rc$suf" ] || ln -s "$(readlink -f "$S/pkg/$t/$rc$suf")" "$d/$rc$suf"; done
    for c in batch v2; do jobs+=("$c $d $P/out/$c/$t/$rc.json"); done
  done
done
printf '%s\n' "${jobs[@]}" | xargs -P 8 -L 1 bash "$H/eye_job.sh"
echo pilot done
