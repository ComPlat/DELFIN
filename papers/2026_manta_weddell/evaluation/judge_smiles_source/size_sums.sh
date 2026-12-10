#!/usr/bin/env bash
# size_sums.sh -- bytes of the eye-package frame files (_ON.xyz) of the affected molecules per tool reading
H=$(cd "$(dirname "$0")" && pwd); R=$HOME/agent_workspace/MANTA2/results
sumf() { # idsfile dirs...
  local ids=$1; shift
  local n=0 b=0
  while read -r rc; do
    for d in "$@"; do
      if [ -e "$d/${rc}_ON.xyz" ]; then n=$((n+1)); b=$((b+$(stat -Lc %s "$d/${rc}_ON.xyz"))); break; fi
    done
  done < "$ids"
  echo "$n $b"
}
for L in canon_manta_freeze2:canon_manta_freeze2_srv canon_cmp_rxembed_s1_v3b canon_cmp_molassembler_s1_v3 canon_cmp_mecobi_s1_merged_fix1c canon_cmp_mecobi_norelax_s1_merged_fix1b canon_cmp_architector_s1 canon_cmp_architector_norelax_s1 canon_cmp_molsimplify_s1 canon_cmp_mace_s1 canon_cmp_mace_ext_s1; do
  dirs=(); IFS=: read -ra parts <<< "$L"; for p in "${parts[@]}"; do dirs+=("$R/eyepkg_RVF_$p"); done
  for s in common stage1 full; do
    [ "$s" = full ] && [ "${parts[0]}" != canon_manta_freeze2 ] && continue
    echo "$L $s $(sumf "$H/affected_$s.txt" "${dirs[@]}")"
  done
done
