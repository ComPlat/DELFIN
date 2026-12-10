#!/usr/bin/env bash
# read.sh LABEL [K] -- Ebene C, step 3: the reading AFTER the relaxation, with the SAME chain as Ebene A
# (FREEZE2_AUSWERTUNG: canonical order canon_par.sh, probe rw_probe.py --crystal, eye eye_part.sh = the complete
# arm_eye environment eye_env_RVF_null6k_b.txt incl. WEDDELL_ML_COLLAPSE=1, eye library snapshot b632168c4), then
# the package's post-xTB programs unchanged:
#   1 post_xtb_reading.py prepare   every relaxed unit (frame, spin) once -> MANTA2/results/archive_ecx_<L>
#   2 canon_par.sh + rw_probe.py + eye_part.sh on archive_canon_ecx_<L>  -> rows_RVF_canon_ecx_<L>.json
#     (eye stamp must equal $EYE_STAMP_EXPECTED), remap_rows.py back onto the reading archive's order
#   3 post_xtb_reading.py read      hard_<T>.tsv, post_<T>.tsv.gz (transitions clean/hard, graph, CN, isomer, RMSD)
#   4 choose_spin.py --hard         spin per molecule by rule + metrics (Methods), never by energy across spins
#   5 k_check.py                     k per tool (smallest k >= 3 with hit rate >= 95 %)
# Needs xtb.sh collect first.  Never overwrites (each output is new; a re-run continues after the last finished step).
# Env: TIER (side1116), EYE_PAR (16), EYE_MEM (100G), TAG (suffix of the outputs), SELTAG (suffix of the select.sh stage),
#      RDNAME (default <L>_c1000all_xtb)
H=$(cd "$(dirname "$0")" && pwd); source "$H/config.sh"
L=${1:?label}; TAG=${TAG:-}
ec_tool "$L"
RD=$XD/${RDNAME:-${L}_c1000all_xtb}
COL=$RD/collected
[ -d "$COL" ] || { echo "FATAL: $COL fehlt (xtb.sh collect)"; exit 2; }
PRE=$(ls -d "$SD"/stage0_"${L}"_c1000all"${SELTAG:-}"_* 2>/dev/null | tail -1)/frames_$TOOLNAME.tsv.gz
[ -f "$PRE" ] || { echo "FATAL: Auswahlstufe (select.sh) fehlt"; exit 2; }
XL=ecx_$L$TAG
ST=$SD/post_$L$TAG
PY=$HOME/micromamba/envs/xtb_env/bin/python
log() { echo "[$(date -Is)] $*"; }
if [ ! -d "$R/archive_$XL" ]; then
    "${NUS[@]}" nice -n 15 "$PY" "$XPKG/server/post_xtb_reading.py" prepare --collected "$COL" --label "${L}_c1000_xtb" --tool "$TOOLNAME" \
        --out-archive "$R/archive_$XL" --stage-dir "$ST" || { log "FATAL prepare"; exit 2; }
fi
if [ ! -f "$R/eyever_RVF_canon_$XL.json" ]; then     # the stamp is issued only by a successful eye run
    bash "$FZ/canon_par.sh" "$XL" "canon_$XL" 16 || { log "FATAL canon"; exit 2; }
    P=$FZ/out/batch_v2_pool_ccdc_.txt
    RW=$HOME/agent_workspace/ANALYSE_2026_10_19_goodhart_sonde/reichweite
    ( cd "$RW" && PYTHONSAFEPATH=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nice -n 15 "$HOME/micromamba/envs/delfin/bin/python" \
        rw_probe.py "$SD/probe_canon_${XL}_ccdc_.jsonl" "$R/archive_canon_$XL" "$P" --crystal ) > "$SD/probe_$XL.log" 2>&1 &
    pp=$!
    nice -n 10 bash "$FZ/eye_part.sh" "canon_$XL" "RVF_canon_$XL" "${TIER:-side1116}" "${EYE_PAR:-16}" "${EYE_MEM:-100G}" > "$SD/eye_$XL.log" 2>&1
    erc=$?; wait $pp; prc=$?
    log "probe rc=$prc, eye rc=$erc"
    [ $prc -eq 0 ] && [ $erc -eq 0 ] && [ -f "$R/eyever_RVF_canon_$XL.json" ] || { log "FATAL probe/eye"; exit 2; }
fi
grep -q "\"eye_version\": \"$EYE_STAMP_EXPECTED\"" "$R/eyever_RVF_canon_$XL.json" || { log "FATAL: Augenstempel"; exit 2; }
RM=$SD/rows_remap_$XL.json
[ -f "$RM" ] || "${NUS[@]}" nice -n 15 "$PY" "$H/remap_rows.py" --rows "$R/rows_RVF_canon_$XL.json" --canon "$R/archive_canon_$XL" \
    --orig "$R/archive_$XL" --out "$RM" || { log "FATAL remap"; exit 2; }
if [ ! -f "$ST/post_$TOOLNAME.tsv.gz" ]; then
    "${NUS[@]}" nice -n 15 "$PY" "$XPKG/server/post_xtb_reading.py" read --stage-dir "$ST" --rows "$RM" --tool "$TOOLNAME" --pre "$PRE" \
        --eyever "$R/eyever_RVF_canon_$XL.json" --weddell-detectors "$M2/weddell/detectors" || { log "FATAL read"; exit 2; }
fi
CH=$SD/choice_$L$TAG
[ -f "$CH/spin_choice_$TOOLNAME.tsv" ] || python3 "$XPKG/tools/choose_spin.py" --collected "$COL" --tool "$TOOLNAME" \
    --out-dir "$CH" --hard "$ST/hard_$TOOLNAME.tsv" || { log "FATAL choose_spin"; exit 2; }
KT=$SD/ktest_$L$TAG
[ -d "$KT" ] || "${NUS[@]}" nice -n 15 "$PY" "$XPKG/server/k_check.py" --tool "$TOOLNAME" --pre "$PRE" --post "$ST/post_$TOOLNAME.tsv.gz" \
    --collected "$COL" --threads "$EC_THREADS" --spin-choice "$CH/spin_choice_$TOOLNAME.tsv" --out-dir "$KT" || { log "FATAL k_test"; exit 2; }
log "fertig $L: $ST, $CH, $KT"
