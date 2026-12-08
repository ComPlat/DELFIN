#!/bin/bash
# identity_probe.sh -- identity_check Original gegen Kopie mit dem FREEZE-AUGE (Satz freeze_eye_env.txt).
#
#   identity_probe.sh ORIG_WEDDELL COPY_REPO RESULTS LABEL OUT [SAMPLE] [WORKERS] [MEM]
#
#   ORIG_WEDDELL  Weddell-Ordner des Originals (Freeze-Tag: ~/agent_workspace/MANTA2/weddell nach dem Merge)
#   COPY_REPO     Klon von DELFIN_weddell auf dem Freeze-Zweig (cwd + PYTHONPATH der Kopie)
#   RESULTS       Ordner mit rows_rows_<LABEL>__chunk*.json, eyepkg_<LABEL>, eyever_<LABEL>.json
#   LABEL         eine ABGESCHLOSSENE Lesung mit genau dem Freeze-Auge (Probe 09.10.: RV29_null6k_b im
#                 Blindstellen-Baum; Freeze-Tag: die erste --revalidate-Lesung nach dem Merge)
#   SAMPLE        0 = voller Pool (Freeze-Tag), sonst Stichprobe (Probe: 200)
# Die Schalter kommen aus dem Augenstempel (eyever_<LABEL>.json, eye_switches) UND aus freeze_eye_env.txt
# (--env, auch WEDDELL_ML_COLLAPSE, das der Stempel nicht fuehrt).  Die Kopie liest die Tabellen des
# Originals ueber einen Linkordner OUT/calibration_original (nie im Repo).  0 Differenzen verlangt (Exit 0).
set -uo pipefail
ORIG=${1:?ORIG_WEDDELL}; COPY=${2:?COPY_REPO}; RES=${3:?RESULTS}; LABEL=${4:?LABEL}; OUT=${5:?OUT}
SAMPLE=${6:-0}; WORKERS=${7:-32}; MEM=${8:-200G}
HERE=$(cd "$(dirname "$0")" && pwd)
PY=$HOME/micromamba/envs/delfin/bin/python
CAPPED=$HOME/agent_workspace/MANTA2/EYE/capped.sh
AW=$HOME/agent_workspace
case "$MEM" in *G) ;; *) echo "MEM braucht G-Suffix"; exit 2;; esac
for p in "$RES/eyepkg_$LABEL" "$RES/eyever_$LABEL.json"; do [ -e "$p" ] || { echo "fehlt: $p"; exit 2; }; done
ls "$RES"/rows_rows_"$LABEL"__chunk*.json >/dev/null 2>&1 || { echo "keine rows fuer $LABEL"; exit 2; }
mkdir -p "$OUT/calibration_original"
# Tabellen, die die Sync ausschliesst und das Original liest (Liste = EXCLUDE der Kopie, nur Datentabellen)
for f in _donor_hyb_bands.tsv _ml_multiple_bond_bands.tsv _hydride_prior.json _ml_prior.json _org_bond_prior.json \
         _metal_overlap_floor.json _core_p999_bands.py _bond_sig_bands.py _torsion_landscape.json _torsion_bands.tsv \
         _torsion_sigbands.tsv _torsion_l1.tsv _pyramid_env_ceilings.py; do
    [ -f "$ORIG/detectors/$f" ] && ln -sfn "$ORIG/detectors/$f" "$OUT/calibration_original/$f"
done
ENVARGS=()
while IFS= read -r kv; do ENVARGS+=(--env "$kv"); done < <("$PY" "$HERE/eye_env.py" line | tr ' ' '\n' | grep -E '^(DELFIN_EYE_|WEDDELL_|EYE_)')
cd "$COPY" || exit 2
export PYTHONPATH=$COPY
exec "$CAPPED" --tier side940 "$MEM" -- "$PY" -m delfin.weddell.tools.identity_check \
    --original-eye "$ORIG" \
    --rows "$RES/rows_rows_${LABEL}__chunk*.json" \
    --package "$RES/eyepkg_$LABEL" \
    --stamp "$RES/eyever_$LABEL.json" "${ENVARGS[@]}" \
    --crystal-dir "$AW/quality_framework/CCDC_all/clean_v2" \
    --smiles-pool "$AW/MANTA2/Batch.txt" \
    --champion-history "$AW/MANTA2/docs/champion_best_hist.tsv" \
    --calibration-dir "$OUT/calibration_original" \
    --sample "$SAMPLE" --workers "$WORKERS" --frame-check 50 --out "$OUT"
