#!/bin/bash
# levelc_convert.sh -- 28.11.2026: GFN2-xTB runs of level C (all-frame set for the generators with measured k,
# best-3 set for Molassembler and rxembed) -> deposit format (xtb_to_archive.py), one new folder per run under
# justus_returned/ebene_c_xtb/LEVEL_C_CONVERTED/<run>; plus the level-C frame lists (ebene_c_frames.tsv of the
# C_ec_* selections that enter the paper) under LEVEL_C_CONVERTED/selection/<label>.tsv.
# MeCoBi without relaxation: only the fix1b run (the one the paper uses).  Nothing in the runs is modified.
set -u
AW=$HOME/agent_workspace
SRC=$AW/justus_returned/ebene_c_xtb
DST=$SRC/LEVEL_C_CONVERTED
PY=$HOME/micromamba/envs/xtb_env/bin/python
CONV=$AW/DATENARCHIV_PAPER/oeffentlich/xtb_to_archive.py
mkdir -p "$DST/selection" "$DST/logs"
RUNS="architector_norelax_s1_c1000all_xtb mace_s1_c1000all_xtb mace_ext_s1_c1000all_xtb manta_freeze2_s1_c1000all_xtb
mecobi_norelax_fix1b_s1_c1000all_xtb molsimplify_s1_c1000all_xtb molassembler_v3_s1_c455top3_xtb rxembed_v3b_s1_c455top3_xtb"
for r in $RUNS; do
  if [ -d "$DST/$r" ]; then echo "$(date -Is) $r: exists, skipped"; continue; fi
  echo "$(date -Is) $r: start"
  nice -n 15 "$PY" -I "$CONV" --run "$SRC/$r" --out "$DST/$r" > "$DST/logs/$r.log" 2>&1
  rc=$?
  if [ $rc -ne 0 ]; then
    echo "$(date -Is) $r: rc=$rc, retry with --partial"
    nice -n 15 "$PY" -I "$CONV" --run "$SRC/$r" --out "$DST/$r" --partial > "$DST/logs/$r.partial.log" 2>&1
    rc=$?
  fi
  echo "$(date -Is) $r: done rc=$rc"
done
for l in architector_norelax_s1_k3 mace_s1_k9 mace_ext_s1_k9 manta_freeze2_s1_k6 mecobi_norelax_fix1b_s1_k3 \
         molsimplify_s1_k3 molassembler_v3_s1_k3_c455 rxembed_v3b_s1_k3_c455; do
  cp -n "$SRC/C_ec_$l/ebene_c_frames.tsv" "$DST/selection/$l.tsv"
done
echo "$(date -Is) all done"
touch "$DST/logs/ALL_DONE"
