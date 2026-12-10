#!/usr/bin/env bash
# Render Fig. 3 once per Fig. 3a candidate (preview only), keep panel a of each as PNG, then restore the
# committed figure outputs of the draft.
set -u
S=/tmp/session_scratch
D=~/draft_SMILES2xyz
F=~/agent_workspace/REFEREE_C_2026_11_29/fig3a
mkdir -p "$S/fig3a_prev"
cd "$D" || exit 1
for k in "$S"/fig3a_cands/*/; do
  k=${k%/}
  n=$(basename "$k")
  ~/micromamba/bin/python -I "$F/cfg_for_candidate.py" figures/figures_config.yaml "$k" "$D/figures/_preview_config.yaml"
  PYTHONHASHSEED=0 ~/micromamba/bin/python figures/make_main_figures.py --config "$D/figures/_preview_config.yaml" \
      --only fig5 --no-gallery > "$S/fig3a_prev/$n.log" 2>&1
  cp figures/main/fig5_comparison.png "$S/fig3a_prev/$n.png"
  echo "$n $(grep 'content ends' "$S/fig3a_prev/$n.log")"
done
rm -f "$D/figures/_preview_config.yaml"
git checkout -- figures/main/
git status --short figures/ | head
