#!/bin/bash
# DAS REPARIERTE TOR UEBER ALLE 296 ARMPAARE -- wer geht jetzt durch?
#
# ANLASS (29.08.2026, 12:5x).  Zwei Wachen sind heute nacht ins Tor gekommen
# (`poly_type_lost` mit Rahmenwechsel, `torn` Zweig 0 mit Manifoldwachstum).  Auf
# `unioniso10k` haben sie zwei Sperrterme vollstaendig entfernt.  Die Frage ist,
# ob irgendein ANDERER Lauf dadurch das Tor passiert -- also LANDET.
#
# WARUM DAS BILLIG IST.  `--compare` liest zwei fertige `rows_*.json` und rechnet
# nur das TOR neu.  Es baut nichts, es misst nichts nach, und es schreibt KEINE
# Verdiktdatei (`loop.py:4302`) -- es kann also keine Geschichte ueberschreiben.
#
# ⚠️ DREI AUSGAENGE, NICHT ZWEI.  `--compare` verweigert von sich aus, wenn
#    Augenchunks gestorben sind oder die Arme ungleich gemessen wurden.  Eine
#    Verweigerung ist KEIN "nein" -- wer sie als `False` bucht, meldet zu wenige
#    Kandidaten und merkt es nie.  Darum: DURCH / GESPERRT / VERWEIGERT.
#
# ⚠️ WAS ES NICHT SAGT.  `--compare` erneuert das TOR, nicht das AUGE.  Ein Paar,
#    dessen Zeilen Wochen alt sind, wird hier mit heutigem Tor auf altem Auge
#    gelesen.  Das taugt zum RANGORDNEN von Kandidaten, nicht zum Landen --
#    fuer eine Landung ist `--revalidate` Pflicht.  Die Stempelspalte steht
#    daneben, damit dieser Vorbehalt sichtbar bleibt.
#
# Gebrauch:  nohup bash harness/torsweep.sh <paarliste> <ausgabe.tsv> &

set -u
M="$HOME/agent_workspace/MANTA2"
R="$M/results"
LISTE="${1:?Paarliste fehlt}"
OUT="${2:?Ausgabedatei fehlt}"
LOG="${OUT%.tsv}.log"

printf "PAAR\tSTATUS\tn\tcap_LOST\tcap_gained\tgood_regr\tstempel_gleich\n" > "$OUT"
: > "$LOG"

i=0; ges=$(wc -l < "$LISTE")
while read -r L; do
  i=$((i+1))
  [ -z "$L" ] && continue
  echo "[$(date '+%H:%M:%S')] $i/$ges  $L" >> "$LOG"

  aus=$(cd "$M" && DELFIN_SRC=$HOME/DELFIN_dev \
        nice -n 19 timeout 900 python3 harness/loop.py --compare "${L}_off" "${L}_on" 2>&1)
  echo "$aus" >> "$LOG"

  # Stempelgleichheit -- ein Vergleich ueber zwei verschiedene Augen misst das Instrument
  so=$(jq -r '.eye_version // "-"' "$R/eyever_${L}_off.json" 2>/dev/null || echo "-")
  sn=$(jq -r '.eye_version // "-"' "$R/eyever_${L}_on.json" 2>/dev/null || echo "-")
  st="nein"; [ "$so" = "$sn" ] && [ "$so" != "-" ] && st="ja"

  if echo "$aus" | grep -q "VERWEIGERT"; then
    printf "%s\tVERWEIGERT\t-\t-\t-\t-\t%s\n" "$L" "$st" >> "$OUT"
    continue
  fi

  zeile=$(echo "$aus" | grep -m1 "CAPABILITY NEVER-WORSE")
  if [ -z "$zeile" ]; then
    printf "%s\tKEIN_URTEIL\t-\t-\t-\t-\t%s\n" "$L" "$st" >> "$OUT"
    continue
  fi

  n=$(echo "$zeile"     | grep -o 'n=[0-9]*'                | head -1 | cut -d= -f2)
  cl=$(echo "$zeile"    | grep -o 'cap_LOST=[0-9]*'         | head -1 | cut -d= -f2)
  cg=$(echo "$zeile"    | grep -o 'cap_gained=[0-9]*'       | head -1 | cut -d= -f2)
  gr=$(echo "$zeile"    | grep -o 'good_regressions=[0-9]*' | head -1 | cut -d= -f2)
  ok=$(echo "$zeile"    | grep -o 'never_worse_ok=[A-Za-z]*'| head -1 | cut -d= -f2)

  stat="GESPERRT"; [ "$ok" = "True" ] && stat="DURCH"
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$L" "$stat" "${n:--}" "${cl:--}" "${cg:--}" "${gr:--}" "$st" >> "$OUT"
done < "$LISTE"

echo "[$(date '+%H:%M:%S')] SWEEP FERTIG" >> "$LOG"
touch "${OUT%.tsv}.done"
