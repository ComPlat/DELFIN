#!/bin/bash
# IST `ccdc_hapto_mode_lost` EIN VERLUST ODER EINE WACHSENDE KONJUNKTION?
#
# ANLASS (30.08.2026).  `unionhapto31` scheitert an GENAU EINEM Term --
# `ccdc_hapto_mode_lost = 1`, System TMC144306.  Alle 33 anderen Sperrterme null,
# cap_gained=3, good_regr=0, tier2=0.  Und TMC144306 ist im Kandidatenarm besser:
#
#   n_hapto_modes_built   11 -> 31        (fast verdreifacht)
#   hapto_deficit         17 -> 15        (GESUNKEN)
#   n_hapto_rings         14 -> 19        (fuenf Ringe mehr erkannt)
#   stereo_config_realized  false -> true (C14,C18,C20 erstmals gebaut)
#   smiles_ccdc_realized    false -> true (bv_sev 2,1 -> 0,0)
#   ccdc_hapto_modes_realized  true -> FALSE   <-- der Sperrterm
#
# 🔑 DIE URSACHE steht in find_hapto_bridging_completeness.py:254 :
#
#     ccdc_bools = [e["ccdc_mode_built"] for e in per_ring if ... is not None]
#     out["ccdc_hapto_modes_realized"] = all(ccdc_bools)
#
#   Ein `all()` ueber die RINGLISTE.  Waechst die Zahl erkannter Ringe, treten neue
#   Glieder in die Konjunktion ein.  Ein Kandidat kann diesen Term durch BESSERES
#   BAUEN nie gewinnen -- jeder zusaetzlich erkannte Ring kann `all()` nur schwerer
#   machen.  Das ist die Kerndefektklasse "Aggregation ueber eine wachsende Menge".
#
# ⚠ DIESE DATEI BEWEIST DAS NICHT.  Sie misst nur, wie oft ein `true -> false` mit
#   einer GEWACHSENEN Ringzahl zusammenfaellt.  Faellt der Term auch bei GLEICHER
#   Ringzahl, ist er dort ein echter Verlust und die These trifft nur einen Teil.
#
# Gebrauch:  bash harness/messe_haptokonjunktion.sh [paar ...]

set -u
R="$HOME/agent_workspace/MANTA2/results"
T=$(mktemp -d) || exit 1
trap 'rm -rf "$T"' EXIT

if [ "$#" -gt 0 ]; then PAARE="$*"; else
  PAARE=$(cd "$R" && ls rows_*_off.json 2>/dev/null | sed 's/^rows_//;s/_off\.json$//' \
          | while read -r b; do [ -f "$R/rows_${b}_on.json" ] && echo "$b"; done)
fi

echo "=============================================================================="
echo "ccdc_hapto_mode_lost -- Verlust oder wachsende Konjunktion?"
echo "  $(date '+%Y-%m-%d %H:%M:%S')"
echo "=============================================================================="
printf "%-24s %7s %8s %8s %8s\n" PAAR VERLUST RINGE+ RINGE= RINGE-

# ⚠ NIEMALS `// "n"` AUF EIN WAHRHEITSFELD.  In jq ist `false // "n"` == "n", weil der
#   Alternativoperator `false` GENAUSO wie `null` als leer behandelt.  Der erste Entwurf
#   dieser Datei tat genau das und meldete beim Selbsttest an `unionhapto31` NULL Verluste,
#   obwohl TMC144306 nachweislich einer ist -- der gesuchte Wert `false` wurde vom Filter selbst
#   verschluckt.  `tostring` bildet null->"null", false->"false", true->"true" und laesst
#   die drei Faelle unterscheidbar.  (Dieselbe Falle steht in harness/hooks/check_stille_pruefung.sh.)
_dump() {
  jq -r '.[] | [.refcode, (.ccdc_hapto_modes_realized|tostring), (.n_hapto_rings|tostring),
                (.n_hapto_modes_built|tostring), (.hapto_deficit|tostring)] | @tsv' "$1" 2>/dev/null
}

TV=0; TP=0; TG=0; TM=0
: > "$T/faelle.txt"
for P in $PAARE; do
  [ -f "$R/rows_${P}_off.json" ] && [ -f "$R/rows_${P}_on.json" ] || continue
  _dump "$R/rows_${P}_off.json" | sort -k1,1 > "$T/o"
  _dump "$R/rows_${P}_on.json"  | sort -k1,1 > "$T/n"
  [ -s "$T/o" ] && [ -s "$T/n" ] || continue

  join -t$'\t' -j1 "$T/o" "$T/n" 2>/dev/null | awk -v P="$P" -v SUMF="$T/_sum" '
    BEGIN{FS=OFS="\t"; v=0; p=0; g=0; m=0}
    {
      # ⚠ `or` ist in gawk ein SCHLUESSELWORT (bitweises Oder) -- als Variablenname
      #   ergibt es einen Syntaxfehler.  Deshalb heissen die Felder hier a_* / b_*.
      rc=$1; a_real=$2; a_ring=$3; a_built=$4; a_def=$5
      b_real=$6; b_ring=$7; b_built=$8; b_def=$9
      if (a_real!="true" || b_real!="false") next   # nur echte true -> false
      v++
      if (a_ring=="null" || b_ring=="null") { g++; next }
      if ((b_ring+0) > (a_ring+0)) { p++
        print P, rc, "ringe " a_ring "->" b_ring, "gebaut " a_built "->" b_built, "defizit " a_def "->" b_def > "/dev/stderr" }
      else if ((b_ring+0) < (a_ring+0)) m++
      else g++
    }
    END{if (v>0) printf "%-24s %7d %8d %8d %8d\n", P, v, p, g, m
        printf "S\t%d\t%d\t%d\t%d\n", v, p, g, m > SUMF}
  ' 2>>"$T/faelle.txt"

  if [ -f "$T/_sum" ]; then
    read -r _ a b c d < "$T/_sum"
    TV=$((TV+a)); TP=$((TP+b)); TG=$((TG+c)); TM=$((TM+d)); rm -f "$T/_sum"
  fi
done

echo "------------------------------------------------------------------------------"
printf "%-24s %7s %8s %8s %8s\n" SUMME "$TV" "$TP" "$TG" "$TM"
echo
echo "  VERLUST = ccdc_hapto_modes_realized  true -> false"
echo "  RINGE+  = davon mit GEWACHSENER Ringzahl -> neue Glieder in der all()-Konjunktion"
echo "  RINGE=  = gleiche Ringzahl -> die Konjunktionsthese erklaert es NICHT"
echo "  RINGE-  = gesunkene Ringzahl -> etwas anderes ist passiert"
echo
echo "  Faelle mit gewachsener Ringzahl:"
sort -u "$T/faelle.txt" | head -30
echo
echo '  ⚠️ Es misst die Koinzidenz, nicht die Ursache.  Der Beweis waere, den'
echo '     KRISTALLMODUS je Ring herauszuschreiben (per_ring liegt im Detektor vor,'
echo '     das Auge schreibt nur den kollabierten Wahrheitswert).'
