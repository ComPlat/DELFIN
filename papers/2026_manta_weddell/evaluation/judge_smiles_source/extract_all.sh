#!/usr/bin/env bash
# extract_all.sh -- paper rows (final readings) of the affected common molecules, one process per tool
H=$(cd "$(dirname "$0")" && pwd); R=$HOME/agent_workspace/MANTA2/results; PY=$HOME/micromamba/envs/delfin/bin/python
for tl in manta:canon_manta_freeze2_all rxembed:canon_cmp_rxembed_s1_v3b molassembler:canon_cmp_molassembler_s1_v3 mecobi:canon_cmp_mecobi_s1_merged_fix1c; do
  t=${tl%%:*}; L=${tl##*:}
  PYTHONSAFEPATH=1 nice -n 15 ionice -c3 "$PY" "$H/extract_paper_rows.py" "$R/rows_RVF_${L}_nt6.json" "$H/affected_common.txt" "$H/paper_rows/$t.json" > "$H/paper_rows/$t.log" 2>&1 &
done
wait
cat "$H"/paper_rows/*.log
