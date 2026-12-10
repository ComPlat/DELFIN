#!/usr/bin/env bash
# select.sh LABEL [LEVEL] [K] -- Ebene C, step 1: rank and select the frames of one tool on the 1000 CREST/GOAT
# molecules by the FROZEN WEDDELL reading before relaxation (Methods, final xTB protocol, "Which frames").
#   LEVEL cgall (default) = every distinct graph-valid frame (Methods "level a" on the 1000; k is measured on it)
#   LEVEL top K           = only rank_in_iso <= K (if the user decides to relax only the best k on the 1000)
# Program: the package's server/select_frames.py UNCHANGED (rank cls, n_topo, n_hard, sev, own order; graph rule
# 06.10.2026; byte-identical repeats never selected), fed with the frozen reading re-indexed onto the tool's own
# frame order (remap_rows.py).  Interpreter = the one of the 08./12.10. selections (micromamba xtb_env: RDKit
# 2025.3.3 for the SMILES graph rule, numpy 1.26.4).
# Writes (never overwrites): $SD/rows_remap_<L>.json, $SD/stage0_<L>_<lvl>_<date>/ (frames_<L>.tsv.gz with WEDDELL
# types: server-private), $MAN/sel_<lvl>_<L>.tsv.gz (+ SHA256SUMS; ids, frame numbers, isomer keys, ranks, sha).
#   Env: TIER (side1114), CAP (40G), WORKERS (8), IDS (default the 1000 list; a smaller list for tests),
#        TAG (suffix of the outputs, e.g. _smoke)
H=$(cd "$(dirname "$0")" && pwd); source "$H/config.sh"
L=${1:?label}; LEVEL=${2:-cgall}; K=${3:-3}
ec_tool "$L"
IDS=${IDS:-$LIST1000}; TAG=${TAG:-}
PY=$HOME/micromamba/envs/xtb_env/bin/python
case $LEVEL in
    cgall) LAB=c1000all; SEL=(--level cgall --ids "$IDS");;
    top)   LAB=c1000top$K; SEL=(--level top --k "$K" --ids "$IDS");;
    *) echo "LEVEL cgall|top"; exit 1;;
esac
mkdir -p "$SD" "$MAN"
RM=$SD/rows_remap_${L}${TAG}.json
if [ ! -f "$RM" ]; then
    "${NUS[@]}" nice -n 15 "$PY" "$H/remap_rows.py" --rows "$ROWS" --canon "$CANON" --orig "$R/archive_cmp_$L" --out "$RM" --ids "$IDS" \
        || { echo "FATAL remap"; exit 2; }
fi
STAGE=$SD/stage0_${L}_${LAB}${TAG}_$(date +%Y%m%d)
M=$MAN/sel_${LAB}_${L}${TAG}.tsv.gz
"$M2/EYE/capped.sh" --tier "${TIER:-side1114}" "${CAP:-40G}" -- "${NUS[@]}" nice -n 15 "$PY" "$XPKG/server/select_frames.py" \
    --tool "$TOOLNAME" --archive "$R/archive_cmp_$L" --rows "$RM" --smiles "$SMILES" "${SEL[@]}" \
    --spin-table "$SPIN_TABLE" --none-slots "$EC_NONE_SLOTS" --stage-dir "$STAGE" --manifest "$M" \
    --eyever "$EYEVER" --workers "${WORKERS:-8}" --weddell-detectors "$M2/weddell/detectors" || { echo "FATAL select"; exit 2; }
python3 "$XPKG/tools/check_no_crystal_data.py" "$MAN" || { echo "FATAL: Kristalldaten im Manifestordner"; exit 2; }
echo "Stufe: $STAGE"
echo "Manifest: $M"
