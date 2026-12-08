#!/usr/bin/env bash
# Preview of turns for the rxembed cell of Fig. 3a: render the figure once per turn with a config copy that fixes
# per_tool.rxembed.turn, keep the rxembed box of panel a, then restore the committed figure outputs.
set -u
S=/tmp/session_scratch
D=~/draft_SMILES2xyz
F=~/agent_workspace/REFEREE_C_2026_11_29/fig3a
mkdir -p "$S"
cd "$D" || exit 1
for t in "0,0" "0,90" "0,180" "0,270" "90,0" "90,90" "90,180" "90,270" "270,0" "270,90" "45,45" "315,45" "45,315" "135,45" "60,120" "300,240"; do
  rx=${t%,*}; ry=${t#*,}
  sed "s|view: {mode: pyramid, atoms: \[9\], readable: true},|view: {mode: pyramid, atoms: [9], readable: true}, turn: [$rx, $ry, 0],|" \
      figures/figures_config.yaml > figures/_preview_config.yaml
  PYTHONHASHSEED=0 ~/micromamba/bin/python figures/make_main_figures.py --config "$D/figures/_preview_config.yaml" \
      --only fig5 --no-gallery > /dev/null 2>&1
  ~/micromamba/bin/python -I "$F/crop_box.py" figures/main/fig5_comparison.png "$S/T_${rx}_${ry}.png" 1 "turn $rx,$ry"
done
rm -f figures/_preview_config.yaml
git checkout -- figures/main/
