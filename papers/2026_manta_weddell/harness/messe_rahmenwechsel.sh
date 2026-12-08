#!/bin/bash
# WIE VIELE `good_regressions` DER KAMPAGNE SIND RAHMENWECHSEL, KEIN SCHADEN?
#
# ANLASS (30.08.2026).  `RVMIR_1326` scheitert an zwei `good_regressions` (TMC212719, TMC022675)
# und einem `tier2_regressed` (TMC020043).  Bei ALLEN DREI gilt:
#
#   * `best_frame_gate`, `broken_frac`, `n_isomers_missing` sind zwischen den Armen BITGLEICH
#   * `best_valid_rmsd` wird BESSER
#   * der gesamte Toranstieg kommt aus `_caq` (eye.py:3276-3297), dem Term ueber die
#     Achsen des BESTEN GUELTIGEN FRAMES
#
# Die Arithmetik schliesst auf drei Nachkommastellen:
#   TMC212719  graph_geom_bv_sev 0.0->8.03   =>  2*(8.03-2)/2               = +6.030  (beob. +6.030)
#   TMC022675  coord 2.18->4.18, donor 1.77->5.27 => 2*(1.0+1.635)          = +5.270  (beob. +5.270)
#   TMC020043  graph_geom 9.15->0.0          =>  2*(0-(9.15-2)/2)           = -7.150  (beob. -7.150)
#
# 🔑 DER MECHANISMUS: der Spiegel baut ZUM ERSTEN MAL die Haendigkeit des Kristalls
#    (TMC212719 "Zn7 never built with the crystal's handedness in any of 12 frames" -> "realised
#    in 10/24 frames").  Damit wird ein ANDERER Frame der beste gueltige.  `_caq` liest die
#    Achsen dieses NEUEN Frames -- und vergleicht damit zwei VERSCHIEDENE Frames miteinander.
#
# ⚠ Der Kommentar bei eye.py:3273 nennt `_caq` "best-valid-frame -> diversity-safe".  Das
#   stimmt nur, solange der beste Frame DERSELBE bleibt.  Wechselt seine Identitaet, ist die
#   Aussage falsch -- und genau diesen Wechsel loest jeder additive Mechanismus aus, der ein
#   fehlendes Isomer/eine fehlende Haendigkeit erstmals baut.
#
# Die Wache dafuer EXISTIERT: `_frame_switched` (loop.py:2164), seit dem 25.08. verdrahtet an
# tier2 (:2943) und zwei weiteren Stellen -- aber NICHT an `good_regressions` (:3044).
#
# DIESES WERKZEUG URTEILT NICHT.  Es zaehlt nur, wie gross die betroffene Menge ist, damit
# ueber das Einreihen nach gemessener Reichweite entschieden werden kann (Regel 4: nichts
# unter 100 Systemen).
#
# Gebrauch:  bash harness/messe_rahmenwechsel.sh [paar ...]     (ohne Argument: alle Paare)

set -u
R="$HOME/agent_workspace/MANTA2/results"
T=$(mktemp -d) || exit 1
trap 'rm -rf "$T"' EXIT
SEVERE=5.0   # loop.py:1916  per_system_never_worse(..., severe=5.0)
EPS=0.001    # loop.py:2162  _t2_bvrmsd_eps

if [ "$#" -gt 0 ]; then PAARE="$*"; else
  PAARE=$(cd "$R" && ls rows_*_off.json 2>/dev/null | sed 's/^rows_//;s/_off\.json$//' \
          | while read -r b; do [ -f "$R/rows_${b}_on.json" ] && echo "$b"; done)
fi

echo "=============================================================================="
echo "RAHMENWECHSEL statt SCHADEN -- wie viele good_regressions sind ein Frame-Tausch?"
echo "  $(date '+%Y-%m-%d %H:%M:%S')   severe=$SEVERE  eps=$EPS"
echo "=============================================================================="
printf "%-24s %6s %6s %6s %6s\n" PAAR GOODREG WECHSEL ECHT UNKLAR

# ⚠ `.//"n"` faengt NULL, nicht FEHLEN.  Ein fehlendes Feld liefert bei jq `null`, und
#   `null // "n"` ergibt "n" -- beide Faelle landen also korrekt als "n" und werden unten
#   ausgeschlossen, statt still als 0 gezaehlt zu werden.
_dump() {
  jq -r '.[] | [.refcode, (.manifold_gate // "n"), (.topo_correct_frame // false),
                (.best_frame_gate // "n"), (.broken_frac // "n"),
                (.n_isomers_missing // "n"), (.best_valid_rmsd // "n")] | @tsv' "$1" 2>/dev/null
}

TOT_G=0; TOT_W=0; TOT_E=0; TOT_U=0
: > "$T/wechsel_alle.txt"
for P in $PAARE; do
  [ -f "$R/rows_${P}_off.json" ] && [ -f "$R/rows_${P}_on.json" ] || continue
  _dump "$R/rows_${P}_off.json" | sort -k1,1 > "$T/o" 2>/dev/null
  _dump "$R/rows_${P}_on.json"  | sort -k1,1 > "$T/n" 2>/dev/null
  [ -s "$T/o" ] && [ -s "$T/n" ] || continue

  join -t$'\t' -j1 "$T/o" "$T/n" 2>/dev/null | awk -v SEV="$SEVERE" -v EPS="$EPS" -v P="$P" -v SUMF="$T/_sum" '
    BEGIN{FS=OFS="\t"; g=0; w=0; e=0; u=0}
    {
      rc=$1
      # off: 2=gate 3=topo 4=bfg 5=bfrac 6=miss 7=bvr   |  on: 8..13
      og=$2; ot=$3; obfg=$4; obf=$5; omi=$6; obv=$7
      ng=$8; nt=$9; nbfg=$10; nbf=$11; nmi=$12; nbv=$13
      if (og=="n" || ng=="n") next
      if (ot!="true") next                       # _valid(B) -- nur GUTE Systeme sind good_regressions
      if ((ng-og) <= SEV) next                   # sev = Anstieg groesser als severe
      g++
      # Ist der Anstieg VOLLSTAENDIG _caq?  Dann sind die drei anderen Terme unveraendert.
      rein_caq = (obfg==nbfg && obf==nbf && omi==nmi)
      # Hat der beste gueltige Frame die Identitaet gewechselt und ist BESSER geworden?
      hat_bv = (obv!="n" && nbv!="n")
      besser = (hat_bv && (nbv+0) < (obv+0) - EPS)
      if (!hat_bv)            { u++; next }      # ohne bvrmsd nicht entscheidbar
      if (rein_caq && besser) { w++; print P, rc, og, ng, obv, nbv > "/dev/stderr"; next }
      e++
    }
    END{if (g>0) printf "%-24s %6d %6d %6d %6d\n", P, g, w, e, u
        printf "SUM\t%d\t%d\t%d\t%d\n", g, w, e, u > SUMF}
  ' 2>>"$T/wechsel_alle.txt"

  if [ -f "$T/_sum" ]; then
    read -r _ a b c d < "$T/_sum"
    TOT_G=$((TOT_G+a)); TOT_W=$((TOT_W+b)); TOT_E=$((TOT_E+c)); TOT_U=$((TOT_U+d))
    rm -f "$T/_sum"
  fi
done

echo "------------------------------------------------------------------------------"
printf "%-24s %6s %6s %6s %6s\n" SUMME "$TOT_G" "$TOT_W" "$TOT_E" "$TOT_U"
echo
echo "  GOODREG = Systeme mit gueltigem Frame im Grundarm und Toranstieg > $SEVERE"
echo "  WECHSEL = davon: Anstieg VOLLSTAENDIG aus _caq UND bester Frame BESSER geworden"
echo "            -> der Vergleich haelt zwei VERSCHIEDENE Frames gegeneinander"
echo "  ECHT    = Anstieg mit veraendertem broken_frac / best_frame_gate / n_isomers_missing"
echo "            ODER ohne Verbesserung des besten Frames -> die Wache wuerde NICHT greifen"
echo "  UNKLAR  = kein best_valid_rmsd in einem der Arme -> nicht entscheidbar"
echo
echo "  Einzelfaelle (Paar, System, Tor off->on, bvrmsd off->on):"
sort -u "$T/wechsel_alle.txt" | head -40
echo
echo '  ⚠️ ES URTEILT NICHT.  Es misst die Menge.  Ob die Wache an good_regressions'
echo '     gehoert, entscheidet ein A/B mit loop.py --compare, nicht diese Tabelle.'
