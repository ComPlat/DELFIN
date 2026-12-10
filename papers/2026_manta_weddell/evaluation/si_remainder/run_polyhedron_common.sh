#!/usr/bin/env bash
# run_polyhedron_common.sh -- polyhedron defaults on the held-out common set (polyhedron_common.py) in one capped tier.
#   bash run_polyhedron_common.sh [TIER]
# The fair readings named in draft data/final_inputs.yaml (stage1_fair.tools); class fields from the frozen MANTA
# reading (common-set rows cut by subset_rows.py), then architector / molSimplify / epic-MACE for systems MANTA did
# not build.  Molassembler and rxembed: archives only (tau4 needs no reading).  LABEL=CANON@ORIG: the original
# archive gives the first emitted frame (the canonical one is md5-sorted).
set -uo pipefail
TIER=${1:-side983}
P=$HOME/agent_workspace/PENDINGS_2026_11_23
M2=$HOME/agent_workspace/MANTA2
R=$M2/results
ROWS="$P/rows_freeze2nt6_common_ccdc_.json,$R/rows_RVF_canon_cmp_architector_s1_nt6.json,$R/rows_RVF_canon_cmp_molsimplify_s1_nt6.json,$R/rows_RVF_canon_cmp_mace_s1_nt6.json"
TOOLS=(
  "manta=$R/archive_canon_manta_freeze2_all@$R/archive_manta_freeze2,$R/archive_manta_freeze2_srv"
  "architector=$R/archive_canon_cmp_architector_s1@$R/archive_cmp_architector_s1"
  "architector_norelax=$R/archive_canon_cmp_architector_norelax_s1@$R/archive_cmp_architector_norelax_s1"
  "molsimplify=$R/archive_canon_cmp_molsimplify_s1@$R/archive_cmp_molsimplify_s1"
  "mace=$R/archive_canon_cmp_mace_s1@$R/archive_cmp_mace_s1"
  "mace_ext=$R/archive_canon_cmp_mace_ext_s1@$R/archive_cmp_mace_ext_s1"
  "mecobi=$R/archive_canon_cmp_mecobi_s1_merged_fix1c@$R/archive_cmp_mecobi_s1_merged_fix1c"
  "mecobi_norelax=$R/archive_canon_cmp_mecobi_norelax_s1_merged_fix1b@$R/archive_cmp_mecobi_norelax_s1_merged_fix1b"
  "molassembler=$R/archive_canon_cmp_molassembler_s1_v3@$R/archive_cmp_molassembler_s1_v3"
  "rxembed=$R/archive_canon_cmp_rxembed_s1_v3b@$R/archive_cmp_rxembed_s1_v3b"
)
for t in "${TOOLS[@]}"; do s=${t#*=}; [ -d "${s%%@*}" ] || { echo "FATAL: missing ${t#*=}"; exit 2; }; done
cd "$M2" && nice -n 10 ionice -c3 bash EYE/capped.sh --tier "$TIER" 80G -- \
    "$HOME/micromamba/bin/python" "$P/polyhedron_common.py" "$ROWS" "$P/common_ids_ccdc_.txt" "$P/polyhedron_common.json" "${TOOLS[@]}"
