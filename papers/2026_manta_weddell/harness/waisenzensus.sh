#!/bin/bash
# WELCHE BAUPROZESSE RECHNEN FUER NIEMANDEN MEHR?
#
# ANLASS (29.08.2026, 04:5x -- der teuerste Betriebsfehler der Kampagne).
# Beim Nachgehen einer verwaisten Beobachtungsschleife kam heraus, dass real 526
# Bauprozesse liefen, nicht die sieben Laeufe, die ich stundenlang gemeldet hatte.
# Vier Labels fehlten in JEDER Meldung -- sp3veto6k, mclen6k, dplane6k, aromrad6k,
# je 64 Bauer.  Alle 256 waren WAISEN: Elternprozess `init`, ihre `loop.py` laengst
# tot, ihre Archive seit zwei bis fuenf Tagen unveraendert, drei der vier Laeufe
# laengst beurteilt.  Sie rechneten fuer niemanden -- 295051 s CPU = 81 Kernstunden,
# davon `dplane6k` allein 70.
#
# 🔑 DER SCHADEN IST DIE UNSICHTBARKEIT, NICHT DIE CPU.  Der Warteschlangenlaeufer
#    bucht, was ER gestartet hat; Waisen aus toten Sitzungen stehen in keiner
#    Buchung.  Er buchte 270 von 340 Einheiten -- und 256 Prozesse standen daneben,
#    von denen er nichts wusste.
#
# ⛔ UND HIER MEINE EIGENE UEBERTREIBUNG, SOFORT ZURUECKGENOMMEN (29.08., 04:58).
#    Ich hatte geschrieben, das erklaere den gescheiterten Augenlauf `RVBV_uni_off`
#    vollstaendig.  DAS IST FALSCH, und die Rechnung sagt es klar: CPU-Zeit gegen
#    Laufzeit ergibt sp3veto6k 0,040 Kerne, mclen6k 0,080, dplane6k 1,015,
#    aromrad6k 0,034 -- ZUSAMMEN 1,17 Kerne von 384.  Die 256 waren blockiert oder
#    wartend, nicht rechnend; auch der Speicher war unauffaellig (445 von 1511 G).
#    Der Augenlauf starb an der CHUNKGROESSE (815 Systeme je Chunk gegen ~101 in den
#    Laeufen, die durchliefen) -- meine erste Diagnose, die ich mit einer schoeneren
#    Geschichte ueberschrieben hatte.
#    Der Fund bleibt trotzdem richtig: 256 tote Prozesse, 81 Kernstunden ueber Tage,
#    drei der vier Laeufe laengst beurteilt.  Aufraeumen ist Hygiene, keine Heilung.
#
# ⚠️ WARUM EINE FESTE LABELLISTE NICHT REICHT.  Ich habe die Labels aus dem Auftrag
#    abgefragt statt aufzuzaehlen, was laeuft.  Eine Liste kann nur finden, was schon
#    bekannt ist -- und genau das Unbekannte ist hier das Problem.  Dieses Werkzeug
#    ZAEHLT AUF.
#
# 🔁 DRITTES AUFTRETEN, DESHALB EIN WERKZEUG:
#      * 72 Waisen nach einem Elternkill (28.08. nachts)
#      * 320 Waisen ueber 6 Tage (BAUSTELLEN #65, `rt_topo`)
#      * 256 Waisen ueber 5 Tage (29.08., dieser Fall)
#
# ⚠️ ES TOETET NICHTS.  Es berichtet.  Ein Bauer ohne Eltern KANN legitim sein --
#    kurz nach einem Neustart, oder waehrend der Elternprozess selbst gerade wechselt.
#    Entschieden wird mit der zweiten Zahl: seit wann ist das ARCHIV unveraendert?
#    Schreibt es noch, arbeitet er; steht es seit Tagen, rechnet er ins Leere.
#
# Gebrauch:  bash harness/waisenzensus.sh [max_alter_stunden]     (Vorgabe 2)

set -u
M2="$HOME/agent_workspace/MANTA2"
SCHWELLE_H="${1:-2}"

echo "=============================================================================="
echo "WAISENZENSUS -- welche Bauprozesse rechnen fuer niemanden mehr?"
echo "  $(date '+%Y-%m-%d %H:%M:%S')   Archiv-Stillstand ab ${SCHWELLE_H} h gilt als verdaechtig"
echo "=============================================================================="

TMP=$(mktemp) || exit 1
trap 'rm -f "$TMP"' EXIT

# ── SELBSTTEST, UND ER ENTSCHEIDET ────────────────────────────────────────────
# Die ganze Aussage dieses Zensus haengt an EINER Annahme: Feld 4 in
# `/proc/PID/stat` ist die Eltern-PID.  Stimmt der Index nicht, meldet das Werkzeug
# stumm "0 Waisen" -- und ein Nullbefund, dem man nicht trauen kann, ist schaedlicher
# als gar keiner (derselbe Fehler wie beim Feuerzensus am 14.08., der Befunde erfand).
# Gegenprobe gegen eine UNABHAENGIGE Quelle: die Shell kennt ihre eigene Eltern-PID
# in `$PPID`, ohne /proc zu lesen.  Beide muessen uebereinstimmen.
_pp_proc=$(awk '{print $4}' "/proc/$$/stat" 2>/dev/null)
if [ "$_pp_proc" != "${PPID:-x}" ]; then
  echo "  ⛔ SELBSTTEST FEHLGESCHLAGEN: /proc/\$\$/stat Feld 4 = '${_pp_proc:-leer}',"
  echo "     die Shell meldet PPID = '${PPID:-unbekannt}'.  Der Feldindex stimmt auf"
  echo "     diesem Kernel NICHT -- jede Waisen-Aussage waere erfunden.  Abbruch."
  exit 2
fi
echo "  ✅ Selbsttest: Eltern-PID aus /proc stimmt mit \$PPID ueberein ($_pp_proc)."

# ── AUFZAEHLEN, NICHT ABFRAGEN ────────────────────────────────────────────────
# ⚠ Nur ueber `/proc/PID/exe` auf Python pruefen.  `pgrep -f` allein matcht die
#   EIGENE Kommandozeile -- diese Falle hat die Kampagne 15-mal getroffen, zuletzt
#   beim Zaehlen der Bauer eines Labels, das gar nicht mehr lief.
for p in $(pgrep -f "archive_" 2>/dev/null); do
  [ "$p" = "$$" ] && continue
  exe=$(readlink "/proc/$p/exe" 2>/dev/null) || continue
  case "$exe" in *python*) ;; *) continue ;; esac
  lbl=$(tr '\0' '\n' < "/proc/$p/cmdline" 2>/dev/null \
        | grep -oE "archive_[A-Za-z0-9_]+" | head -1)
  [ -n "$lbl" ] || continue
  ppid=$(awk '{print $4}' "/proc/$p/stat" 2>/dev/null)
  cpu=$(awk '{print int(($14+$15)/100)}' "/proc/$p/stat" 2>/dev/null)
  printf "%s\t%s\t%s\t%s\n" "$lbl" "$ppid" "${cpu:-0}" "$p" >> "$TMP"
done

GES=$(wc -l < "$TMP")
echo
echo "  Bauprozesse insgesamt: $GES"
if [ "$GES" = "0" ]; then echo "  (nichts laeuft)"; exit 0; fi

echo
printf "  %-28s %6s %6s %10s  %s\n" "ARCHIV" "PROZ" "WAISE" "CPU (s)" "ARCHIV ZULETZT GESCHRIEBEN"
echo "  ----------------------------------------------------------------------------"
JETZT=$(date +%s)
WAISEN_GES=0; CPU_GES=0
cut -f1 "$TMP" | sort -u | while read -r lbl; do
  n=$(awk -F'\t' -v l="$lbl" '$1==l' "$TMP" | wc -l)
  w=$(awk -F'\t' -v l="$lbl" '$1==l && $2==1' "$TMP" | wc -l)
  c=$(awk -F'\t' -v l="$lbl" '$1==l && $2==1 {s+=$3} END{print s+0}' "$TMP")
  d="$M2/results/$lbl"
  if [ -d "$d" ]; then
    mt=$(stat -c %Y "$d" 2>/dev/null || echo "$JETZT")
    h=$(( (JETZT - mt) / 3600 ))
    if [ "$w" -gt 0 ] && [ "$h" -ge "$SCHWELLE_H" ]; then
      stand="⛔ seit ${h} h unveraendert -- rechnet ins Leere"
    elif [ "$w" -gt 0 ]; then
      stand="⚠ seit ${h} h -- Waise, aber noch frisch: NICHT anfassen"
    else
      stand="seit ${h} h"
    fi
  else
    stand="(kein Archivverzeichnis)"
  fi
  printf "  %-28s %6d %6d %10d  %s\n" "$lbl" "$n" "$w" "$c" "$stand"
done

WAISEN_GES=$(awk -F'\t' '$2==1' "$TMP" | wc -l)
CPU_GES=$(awk -F'\t' '$2==1 {s+=$3} END{print s+0}' "$TMP")
echo "  ----------------------------------------------------------------------------"
printf "  WAISEN: %d von %d Prozessen (%d %%), zusammen %d s = %d Kernstunden\n" \
  "$WAISEN_GES" "$GES" "$(( WAISEN_GES * 100 / GES ))" "$CPU_GES" "$(( CPU_GES / 3600 ))"

if [ "$WAISEN_GES" -gt 0 ]; then
  cat <<'ENDE'

  ⚠️ EIN WAISE IST NICHT AUTOMATISCH MUELL.  Entschieden wird mit der zweiten Zahl
     (Archiv-Stillstand), nicht mit der Elternschaft allein.  Schreibt das Archiv
     noch, arbeitet der Prozess -- dann in Ruhe lassen.

  ⛔ BEIM BEENDEN: PIDs IN EINE DATEI, DANN `while read`.  In zsh zerlegt
     `for p in $LISTE` eine unquotierte Variable NICHT -- die Schleife laeuft EINMAL
     mit der ganzen Zeichenkette, `kill` bekommt ein unsinniges Argument und die
     Pruefung meldet faelschlich Erfolg.  Genau so habe ich am 29.08. gemeldet,
     256 Prozesse beendet zu haben, waehrend alle 256 weiterliefen.
ENDE
fi
