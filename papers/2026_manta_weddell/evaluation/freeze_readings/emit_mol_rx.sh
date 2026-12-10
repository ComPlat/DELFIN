#!/usr/bin/env bash
# emit_mol_rx.sh (22.11.2026) -- the reading-independent first-frame inputs of the fair comparison for Molassembler
# and rxembed, ahead of their readings: emit map (draft data/emit_map.py) and the audit of the EMITTED frame 0
# (audit_f0_emit.sh).  Same calls as fair_extern.sh; cached there, so the final run skips them.
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd); O=$H/out; R=$HOME/agent_workspace/MANTA2/results
PY=$HOME/micromamba/envs/delfin/bin/python; W=${FX_WORKERS:-24}; IDS=$O/stage1_ids_ccdc_.txt
NI=(nice -n 15 ionice -c3)
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
log() { echo "[$(date -Is)] $*"; }
LABELS=(canon_cmp_molassembler_s1_v3 canon_cmp_rxembed_s1_v3b)
for L in "${LABELS[@]}"; do
    E=$O/emit_map_${L}.json
    if [ -s "$E" ]; then log "emit map $L: cached"; continue; fi
    "${NI[@]}" $PY "$HOME/draft_SMILES2xyz/data/emit_map.py" "$L" "$R/archive_${L#canon_}" "$IDS" "$E.tmp" "$W" \
        > "$O/emit_map_${L}.log" 2>&1 && mv "$E.tmp" "$E" && log "emit map $L: done" || log "emit map $L: FAILED"
done
FX_WORKERS=$W bash "$H/audit_f0_emit.sh" "${LABELS[@]}"
log "emit_mol_rx fertig"
