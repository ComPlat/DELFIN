#!/bin/bash
# ============================================================================
#  DIE PFLICHTPRUEFUNG VOR JEDEM --compare AUF REVALIDIERTEN LABELN
#
#  Gebrauch:   bash harness/rv_pflichtpruefung.sh              # alle RV-Label
#              bash harness/rv_pflichtpruefung.sh A B          # ein Armpaar
#
#  ⛔ BEIDE ERSTEN SCHRITTE DER ALTEN FASSUNG WAREN FEHLALARM-QUELLEN, und zwar
#     an EINEM makellosen Lauf am selben Abend (28.08.2026).  Darum steht diese
#     Pruefung jetzt in EINEM Skript statt in drei Kopfzeilen:
#
#  (1) ALT:  `grep -c "GESCHEITERT" results/<label>.log`  -> muss 0 sein
#      🔴 Die Logdatei wird ueber Neulaeufe hinweg ANGEHAENGT.  `RVU_unioniso10k_off`
#         meldete 4 Treffer, der Stempel des Laufs sagte 0 -- beides stimmte: die
#         vier Zeilen stammten aus dem GESCHEITERTEN Vorlauf (Zeile 3-6), der
#         aktuelle Start stand in Zeile 9.  Ein Label, das nach einem Fehlschlag
#         neu gelesen wurde, faellt mit der alten Regel IMMER durch.
#      ✅ NEU: der laufeigene Stempel `eyever_<label>.json` -> `eye_chunks_failed`
#         und `eye_systems_lost`, beide 0.
#
#  (2) ALT:  Zeilenzahl gegen die ARCHIVGROESSE -> "nahe 100 %"
#      🔴 Falscher Nenner.  Das Auge urteilt gegen den KRISTALL; Systeme ohne
#         Kristalldatei bekommen per Konstruktion keine Zeile.  `RVU_unioniso10k_off`:
#         9725 Zeilen gegen 9776 Archivdateien = 99,48 %, sah nach 51 Verlusten aus.
#         Alle 51 lagen IM Augenpaket, ALLE ohne `_CCDC.xyz` -- die historischen
#         CSD-Platzhalterfamilien (QQQ*, ZZZ*, TMC121627, TMC166017).  Gegen den
#         richtigen Nenner: 9725 von 9725 = 100,0 %.
#      ✅ NEU: Zeilen gegen die Zahl der `_CCDC.xyz` im Augenpaket.
#
#  (3) UNVERAENDERT: die Zeilenzahlen der ARME GEGENEINANDER.  Asymmetrischer
#      Verlust laesst `build_lost` (HARTER Term) auf blossen Messluecken feuern.
#      ⚠️ Und symmetrischer Verlust ist UNSICHTBARER, nicht harmloser -- deshalb
#         prueft Schritt 1 den Verlust je Arm ABSOLUT, nicht die Differenz.
#
#  ⚠️ WAS DIESES SKRIPT NICHT ERSETZT: `--compare` prueft dasselbe selbst und
#     verweigert.  Der Zweck hier ist, es VOR dem Lauf zu wissen -- und die
#     Kandidatenliste auf einen Blick zu haben.
# ============================================================================
set -u
RES="$HOME/agent_workspace/MANTA2/results"

pruefe(){   # $1 = Label -> setzt globale FAILED/LOST/ROWS/CC/URTEIL
  local l="$1" st="$RES/eyever_$1.json"
  FAILED="-"; LOST="-"; ROWS="-"; CC="-"; URTEIL="⚠️ kein Stempel (Lauf vor 27.08.?)"
  [ -f "$st" ] || return 0
  FAILED=$(jq -r '.eye_chunks_failed // "-"' "$st" 2>/dev/null)
  LOST=$(jq -r '.eye_systems_lost // "-"' "$st" 2>/dev/null)
  [ -f "$RES/rows_$l.json" ] && ROWS=$(jq 'length' "$RES/rows_$l.json" 2>/dev/null)
  CC=$(ls "$RES/eyepkg_$l"/_chunk_*/*_CCDC.xyz 2>/dev/null | wc -l)
  if [ "$FAILED" = "-" ]; then URTEIL="⚠️ Stempel ohne Verlustzahl"
  elif [ "$FAILED" != "0" ]; then URTEIL="⛔ CHUNKVERLUST ($LOST Systeme) -- neu lesen"
  elif [ "$CC" = "0" ]; then URTEIL="⚠️ Augenpaket weg -- Nenner unpruefbar"
  elif [ "$ROWS" != "$CC" ]; then URTEIL="⚠️ Zeilen $ROWS != Kristalle $CC"
  else URTEIL="✅ Schritt 1+2 bestanden"; fi
}

if [ "$#" -ge 2 ]; then
  echo "=== ARMPAAR $1 gegen $2 ==="
  for l in "$1" "$2"; do
    pruefe "$l"
    printf "  %-28s failed=%-4s lost=%-6s rows=%-7s CCDC=%-7s %s\n" \
           "$l" "$FAILED" "$LOST" "$ROWS" "$CC" "$URTEIL"
  done
  pruefe "$1"; A="$ROWS"; pruefe "$2"; B="$ROWS"
  echo "  ---- Schritt 3: die ARME GEGENEINANDER ----"
  if [ "$A" = "-" ] || [ "$B" = "-" ]; then
    echo "    ⚠️ mindestens ein Arm hat keine Zeilen -- kein Vergleich moeglich."
  else
    d=$(( A > B ? A-B : B-A )); hi=$(( A > B ? A : B ))
    p=$(awk -v d="$d" -v h="$hi" 'BEGIN{printf "%.2f", h?100*d/h:0}')
    echo "    Zeilen $A gegen $B   Differenz $d   Schieflage $p %"
    awk -v p="$p" 'BEGIN{ if (p+0 > 10) print "    ⛔ ueber der 10-Prozent-Latte -- NICHT vergleichen.";
                          else print "    ✅ unter der Latte." }'
  fi
  echo "  ⚠️ Schritt 3 sieht SYMMETRISCHEN Verlust NICHT -- dafuer ist Schritt 1 da."
else
  printf "  %-28s %7s %7s %8s %8s  %s\n" LABEL failed lost rows CCDC URTEIL
  for f in "$RES"/eyever_*.json; do
    [ -e "$f" ] || continue
    l=$(basename "$f" .json); l=${l#eyever_}
    pruefe "$l"
    printf "  %-28s %7s %7s %8s %8s  %s\n" "$l" "$FAILED" "$LOST" "$ROWS" "$CC" "$URTEIL"
  done
fi
