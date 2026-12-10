#!/usr/bin/env bash
# run_full_v2.sh [PAR] -- re-read every affected stage1 molecule (affected_stage1.txt, 2 270; contains the 1 371 of
# the common set) for all 10 paper tool readings with the Batch_v2 SMILES (eye_job.sh v2), one system per eye process,
# largest packages first, at most PAR (default 96) processes; eye_job.sh waits while load >= LOADMAX (270).
# Outputs full_v2/out/<tool>/<RC>.json; finished outputs are skipped (rerunnable). Done marker full_v2/ALL.done.
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd); R=$HOME/agent_workspace/MANTA2/results; F=$H/full_v2; PAR=${1:-96}
mkdir -p "$F"
sed 's/;/|/' "$HOME/agent_workspace/justus_batch/competitors/stages_v2/stage1_v2.txt" > "$F/pool_v2_stage1.txt"
export V2POOL=$F/pool_v2_stage1.txt
LIST=$F/joblist.txt; : > "$LIST"
for L in manta:canon_manta_freeze2:canon_manta_freeze2_srv rxembed:canon_cmp_rxembed_s1_v3b \
         molassembler:canon_cmp_molassembler_s1_v3 mecobi:canon_cmp_mecobi_s1_merged_fix1c \
         mecobi_norelax:canon_cmp_mecobi_norelax_s1_merged_fix1b architector:canon_cmp_architector_s1 \
         architector_norelax:canon_cmp_architector_norelax_s1 molsimplify:canon_cmp_molsimplify_s1 \
         mace:canon_cmp_mace_s1 mace_ext:canon_cmp_mace_ext_s1; do
  IFS=: read -ra parts <<< "$L"; t=${parts[0]}
  while read -r rc; do
    for p in "${parts[@]:1}"; do
      on=$R/eyepkg_RVF_$p/${rc}_ON.xyz
      [ -e "$on" ] || continue
      d=$F/jpkg/$t/$rc; mkdir -p "$d"
      for suf in _ON.xyz _CCDC.xyz; do [ -e "$d/$rc$suf" ] || ln -s "$(readlink -f "$R/eyepkg_RVF_$p/$rc$suf")" "$d/$rc$suf"; done
      o=$F/out/$t/$rc.json
      [ -s "$o" ] || echo "$(stat -Lc %s "$on") v2 $d $o" >> "$LIST"
      break
    done
  done < "$H/affected_stage1.txt"
done
echo "$(wc -l < "$LIST") jobs" | tee "$F/start.log"
sort -k1,1nr "$LIST" | cut -d' ' -f2- | xargs -P "$PAR" -L 1 bash "$H/eye_job.sh"
touch "$F/ALL.done"
echo all done
