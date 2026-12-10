#!/usr/bin/env bash
# finish.sh LABEL K -- Ebene C, step 4: the Ebene-C frames (k best per isomer, chosen spin, relaxed; build_c.py) read
# by EXACTLY the Ebene-A chain (FREEZE2_AUSWERTUNG/cmp_part.sh: canonical order, probe, eye with the frozen
# environment) -> MANTA2/results/rows_RVF_canon_cmp_ec_<L>_k<K>.json, the input of the common endpoint programs;
# plus the two additional measures (extra_metrics.py).  K = the tool's k from k_check.py (>= 3).
# Env: TIER (side1117), EYE_PAR (16), EYE_MEM (100G), TAG, SELTAG, RDNAME, IDS, CONVERGED_ONLY (1 = drop unconverged units)
H=$(cd "$(dirname "$0")" && pwd); source "$H/config.sh"
L=${1:?label}; K=${2:?k}; TAG=${TAG:-}
ec_tool "$L"
RD=$XD/${RDNAME:-${L}_c1000all_xtb}
PRE=$(ls -d "$SD"/stage0_"${L}"_c1000all"${SELTAG:-}"_* | tail -1)/frames_$TOOLNAME.tsv.gz
ST=$SD/post_$L$TAG; CH=$SD/choice_$L$TAG
LAB=ec_${L}_k$K$TAG
OUT=$XD/C_$LAB
CO=(); [ "${CONVERGED_ONLY:-0}" = 1 ] && CO=(--converged-only)
[ -d "$OUT" ] || python3 "$H/build_c.py" --pre "$PRE" --stage "$ST" --reading-archive "$R/archive_ecx_$L$TAG" \
    --choice "$CH/spin_choice_$TOOLNAME.tsv" --units "$RD/collected/frames_spins.tsv.gz" --ids "${IDS:-$LIST1000}" \
    --k "$K" --label "$LAB" --out-run "$OUT" "${CO[@]}" || { echo "FATAL build_c"; exit 2; }
[ -f "$FZ/out/cmp_$LAB.fertig" ] || EYE_PAR=${EYE_PAR:-16} EYE_MEM=${EYE_MEM:-100G} \
    bash "$FZ/cmp_part.sh" "$OUT" "$LAB" "${TIER:-side1117}" > "$SD/cmp_$LAB.log" 2>&1 || { echo "FATAL cmp_teil"; exit 2; }
grep -q "\"eye_version\": \"$EYE_STAMP_EXPECTED\"" "$R/eyever_RVF_canon_cmp_$LAB.json" || { echo "FATAL: Augenstempel"; exit 2; }
[ -f "$SD/extra_$LAB.json" ] || python3 "$H/extra_metrics.py" --post "$ST/post_$TOOLNAME.tsv.gz" --cframes "$OUT/ebene_c_frames.tsv" \
    --tool "$TOOLNAME" --out-json "$SD/extra_$LAB.json" --out-tsv "$SD/extra_$LAB.tsv"
echo "fertig $LAB: rows $R/rows_RVF_canon_cmp_$LAB.json, Zusatzmasse $SD/extra_$LAB.json"
