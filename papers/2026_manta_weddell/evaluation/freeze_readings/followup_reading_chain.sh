#!/usr/bin/env bash
# followup_reading_chain.sh -- addendum 6: follow-up read in sequence for all comparison tools (MANTA runs separately),
# Molassembler v3 only after its main reading (out/cmp_molassembler_s1_v3.fertig).  rxembed v3b joins in
# as soon as collected and read: bash followup_reading.sh canon_cmp_rxembed_s1_v3b RVF_canon_cmp_rxembed_s1_v3b 27 250G side974
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd)
for l in cmp_architector_s1 cmp_architector_norelax_s1 cmp_molsimplify_s1 cmp_mace_s1 cmp_mace_ext_s1 \
         cmp_mecobi_s1_merged_fix1c cmp_mecobi_norelax_s1_merged_fix1b; do
  bash "$H/followup_reading.sh" "canon_$l" "RVF_canon_$l" 27 250G side974
done
until [ -e "$H/out/cmp_molassembler_s1_v3.fertig" ]; do sleep 600; done
bash "$H/followup_reading.sh" canon_cmp_molassembler_s1_v3 RVF_canon_cmp_molassembler_s1_v3 27 250G side974
echo "[$(date -Is)] chain finished" >> "$H/out/followup_reading.log"
