#!/bin/bash
# ============================================================================
#  BODEN-NACHLESE — jedem alten Verdikt nachtraeglich den historischen Boden
#  geben, sobald rows_HIST1KV2_268f120a.json steht.
#
#  KOSTET KEINEN NEUBAU: per_system_never_worse() braucht nur zwei rows_*.json
#  und rechnet auf der Schnittmenge (loop.py:3791).
#
#  ⚠️ WAS DAS NICHT LEISTET.  Fuenf der grossen Kandidaten tragen ECHTE
#     ccdc_*_lost-Werte (gk10kb, gk10k, step1clean, unioniso10k, fastArmPerm).
#     Der Boden macht sie nicht landefaehig -- er schliesst nur den einen Term,
#     der bisher UNGEMESSEN war.  Ein ungemessener Term zaehlt nie als bestanden,
#     also gehoert er geschlossen, aber niemand sollte hier eine Landung erwarten.
#
#  ⚠️ Die LAUFENDEN A/Bs brauchen das hier NICHT: planar6kb, mirrortail6k,
#     stereoff6k, atrop10k, stail10k, dplane6k tragen LOOP_HISTORIC_REF bereits
#     auf HIST1KV2_268f120a und messen den Boden selbst.  Diese Nachlese ist
#     reine Buchhaltung fuer die ALTEN Urteile.
# ============================================================================
set -u
cd $HOME/agent_workspace/MANTA2 || exit 1

REF=HIST1KV2_268f120a
OUT=results/boden_nachlese_$(date -u +%Y%m%d_%H%M).txt

if [ ! -f "results/rows_${REF}.json" ]; then
  echo "ABBRUCH: results/rows_${REF}.json fehlt -- der Bodenlauf ist nicht durch."
  exit 2
fi

echo "Bodenreferenz: $REF ($(jq -r 'if type=="array" then length else (.rows|length) end' results/rows_${REF}.json 2>/dev/null) Zeilen)" | tee "$OUT"
echo | tee -a "$OUT"

# Nach Stichprobengroesse absteigend -- die grossen zuerst, dort entscheidet es sich.
for L in unioniso10k gk10kb step1clean gk10k fastArmPerm mirror1326 \
         gemonly covmet sphflex geomreal decoll2 decollapse3; do
  [ -f "results/rows_${L}_on.json" ] || continue
  echo "######## $L ########" | tee -a "$OUT"
  timeout 1800 python harness/loop.py --compare "$REF" "${L}_on" 2>&1 \
    | grep -E "CAPABILITY NEVER-WORSE|⛔|BUILD LOST|n_intersection" | tee -a "$OUT"
  echo | tee -a "$OUT"
done

echo "Fertig. Ergebnis in $OUT" | tee -a "$OUT"
