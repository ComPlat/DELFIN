#!/usr/bin/env bash
# REALISTISCHE Isomer-Abdeckung: ein Isomer zaehlt nur, wenn ein SAUBERER Frame es realisiert.
#
# User 2026-08-01: "wir wollen ja nur realistische vollstaendige abdeckung. auf krampf alle
# bringt nichts, gibt ja isomere die sind nur mit sehr schlechter geometrie erreichbar."
#
# Der Default des Auges zaehlt ein Isomer als GEBAUT, auch wenn nur ein TOPOLOGIE-KAPUTTER Frame
# es realisiert (find_isomer_coverage.py:1020 -- der Gate ist env-verriegelt und AUS).  Damit ist
# jede bisherige Abdeckungszahl die GROSSZUEGIGE Lesung, und sie belohnt genau das, was der User
# nicht will: ein Isomer mit unbrauchbarer Geometrie erzwingen.
#
# Warum das die Rangfolge kippen kann, gemessen 2026-08-01 auf builderAB:
#     ffree   Isomere 347/701 = 49,5 %   manifold_clean 107/187 = 57,2 %   broken_frac 0,300
#     legacy  Isomere 506/707 = 71,5 %   manifold_clean  13/188 =  6,9 %   broken_frac 0,471
# Legacy baut MEHR Isomere und hat FAST KEIN sauberes Manifold.  Ob sein Vorsprung real ist oder
# aus kaputten Frames besteht, entscheidet genau dieser Schalter.
#
# KEIN BAU.  --revalidate laeuft das Auge ueber die BESTEHENDEN Archive, beide Arme mit
# DERSELBEN Achse -- also eine ehrliche Neu-Ablesung, kein A/B mit einer geheimen Variablen.
set -uo pipefail
cd $HOME/agent_workspace/MANTA2

for A in champ minus; do
  [ -d "results/archive_builderAB_${A}" ] || { echo "[realcov] archive_builderAB_${A} fehlt"; exit 2; }
done

export DELFIN_EYE_ISOMER_VALID_FRAME=1
export LOOP_DETECT_PARALLEL="${LOOP_DETECT_PARALLEL:-96}"

for A in champ minus; do
  echo "===== revalidate builderAB_${A} -> _VF   $(date -u +%H:%M:%S) ====="
  bash EYE/capped.sh --tier "${RC_TIER:-side2}" "${RC_MEM:-150G}" -- \
    python harness/loop.py --revalidate "builderAB_${A}" --label "builderAB_${A}_VF" \
    > "results/realcov_${A}.log" 2>&1
  echo "===== builderAB_${A} rc=$?  $(date -u +%H:%M:%S) ====="
done

echo
echo "===== REALISTISCHE vs GROSSZUEGIGE ABDECKUNG ====="
for A in champ minus; do
  N=$([ "$A" = champ ] && echo "ffree " || echo "legacy")
  for V in "" "_VF"; do
    R="results/rows_builderAB_${A}${V}.json"
    [ -f "$R" ] || continue
    jq -r --arg n "$N" --arg v "$([ -z "$V" ] && echo 'alle Frames ' || echo 'nur SAUBERE')" \
      '[.[]|select((.n_isomers_theory//0)>0 and .dedup_method=="coverage_fingerprint")] as $R
       | "  \($n) \($v)  \($R|map(.n_isomers_built)|add)/\($R|map(.n_isomers_theory)|add)
           = \(((100*($R|map(.n_isomers_built)|add))/($R|map(.n_isomers_theory)|add)*10|floor)/10) %   n=\($R|length)  vollstaendig=\($R|map(select(.n_isomers_built >= .n_isomers_theory))|length)"' "$R" | tr -d '\n' | sed 's/  */ /g'; echo
  done
done
