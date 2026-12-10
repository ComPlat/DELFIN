#!/usr/bin/env bash
# audit_f0_emit.sh [CANON_LABEL ...] -- geometry audit of the EMITTED frame 0 (pre-registration addendum 1).
# fair_extern.sh audited frame 0 of the canonical archive (md5-sorted, canon_one.sh), which is not the frame the
# tool emitted first (found 20.11.2026: emitted frame 0 = canonical frame 0 for only 3-61 % of systems per tool).
# Same audit, same table, same flags, on the original archive (archive_<L without canon_>); MANTA's original
# archive is split over server and cluster, so a symlink directory of the stage-1 ids is used.
# -> out/audit_f0emit_<L>_ccdc_.jsonl ; read by the draft's data/fair_heldout.py.
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd); O=$H/out; R=$HOME/agent_workspace/MANTA2/results
S=$HOME/agent_workspace/ANALYSE_2026_10_20_ml_targets/skripte; PY=$HOME/micromamba/envs/delfin/bin/python
TAB=$HOME/agent_workspace/ANALYSE_2026_10_20_ml_targets/v8/geom_audit/geom_table_ccdc_.json
W=${FX_WORKERS:-32}; [ "$W" -gt 48 ] && W=48
NI=(nice -n 15 ionice -c3)
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
LABELS=("$@"); [ ${#LABELS[@]} -eq 0 ] && LABELS=(canon_cmp_architector_s1 canon_cmp_architector_norelax_s1
    canon_cmp_molsimplify_s1 canon_cmp_mace_s1 canon_cmp_mace_ext_s1 canon_cmp_mecobi_s1_merged_fix1c
    canon_cmp_mecobi_norelax_s1_merged_fix1b canon_manta_freeze2_all)
log() { echo "[$(date -Is)] $*"; }
POOL=$O/stage1_pool_ccdc_.txt; IDS=$O/stage1_ids_ccdc_.txt
for L in "${LABELS[@]}"; do
    if [ "$L" = canon_manta_freeze2_all ]; then
        ARCH=$O/emit_arch_manta_freeze2_all
        if [ ! -d "$ARCH" ]; then
            mkdir -p "$ARCH"
            while read -r rid; do
                for d in "$R/archive_manta_freeze2_srv" "$R/archive_manta_freeze2"; do
                    [ -e "$d/$rid.xyz" ] && { ln -sf "$d/$rid.xyz" "$ARCH/$rid.xyz"; break; }
                done
            done < "$IDS"
        fi
    else
        ARCH=$R/archive_${L#canon_}
    fi
    [ -d "$ARCH" ] || { log "SKIP $L: no $ARCH"; continue; }
    A=$O/audit_f0emit_${L}_ccdc_.jsonl
    if [ -s "$A" ]; then log "audit $L: cached"; continue; fi
    log "audit $L: start ($W workers) on $ARCH"
    "${NI[@]}" $PY "$S/geom_audit.py" arm --arm "$L" --archive "$ARCH" --pool "$POOL" --ids "$IDS" --table "$TAB" \
        --first-frames 1 --keep-heldout --workers "$W" --out "$A.tmp" > "$O/audit_f0emit_${L}_ccdc_.log" 2>&1 \
        && mv "$A.tmp" "$A" && log "audit $L: done $(wc -l < "$A")" || log "audit $L: FAILED (see log)"
done
