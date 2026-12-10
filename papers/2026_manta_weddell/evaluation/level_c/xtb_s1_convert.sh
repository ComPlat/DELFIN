#!/bin/bash
# xtb_s1_convert.sh -- 28.11.2026: the six October GFN2-xTB server runs on stage 1 (Architector as shipped,
# epic-MACE, molSimplify; all-frame "cgall" and best-3 "top3") -> deposit format (xtb_to_archive.py) in
# justus_returned/runs_2026_10_xtb_server/XTB_S1_CONVERTED/<run> (layout item st_xtb_s1).  Waits for
# levelc_convert.sh (one heavy reader at a time).  Nothing in the runs is modified.
set -u
AW=$HOME/agent_workspace
SRC=$AW/justus_returned/runs_2026_10_xtb_server
DST=$SRC/XTB_S1_CONVERTED
PY=$HOME/micromamba/envs/xtb_env/bin/python
CONV=$AW/DATENARCHIV_PAPER/oeffentlich/xtb_to_archive.py
until [ -e "$AW/justus_returned/ebene_c_xtb/LEVEL_C_CONVERTED/logs/ALL_DONE" ]; do sleep 60; done
mkdir -p "$DST/logs"
for r in architector_s1_cgall_xtb architector_s1_top3_xtb mace_s1_cgall_xtb mace_s1_top3_xtb \
         molsimplify_s1_cgall_xtb molsimplify_s1_top3_xtb; do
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
touch "$DST/logs/ALL_DONE"
echo "$(date -Is) all done"
