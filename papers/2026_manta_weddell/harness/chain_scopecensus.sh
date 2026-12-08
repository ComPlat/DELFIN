#!/usr/bin/env bash
# SCOPE-ZENSUS: warum sehen 808 von 995 Systemen den FF-freien Bauer nie?
#
# User 2026-08-01: "ausrollen ... groessten klassen zuerst und abarbeiten bis alle fffree
# laufen und besser als legacy sind".
#
# WARUM GELTUNGSBEREICH UND NICHT QUALITAET DIE ARBEIT IST -- gemessen auf 934 identischen
# Systemen, identischer Nenner, ein Isomer zaehlt nur mit SAUBEREM Frame:
#     ffree   2071/4096 = 50,5 %   vollstaendig 420   Kristall-Isomer 627/861   saubere Manifolds 57,2 %
#     legacy  2215/4096 = 54,0 %   vollstaendig 463   Kristall-Isomer 646/861   saubere Manifolds  6,9 %
# 3,5 Punkte auseinander bei der Menge, Faktor ACHT bei der einzigen Groesse, die zaehlt.
# Der Abstand zu "legacy abschalten" ist also nicht, dass FF-frei schlechter baut -- sondern
# dass er fuer vier Fuenftel des Korpus gar nicht erst baut.
#
# _fffree_isomers hatte VIERZEHN stille `return None`.  Jeder ist jetzt benannt (_scope_no,
# DELFIN_FFFREE_ISO_TRACE=1, default stumm -> byte-identisch), jeder traegt CN + Geometrie.
# Dieser Lauf zaehlt sie aus: aus 808 anonymen Durchfaellen wird eine nach Groesse sortierte
# Arbeitsliste.
#
# KEIN A/B, KEIN URTEIL.  Ein Champion-Lauf, dessen stderr mitgelesen wird.  Die Zahlen sagen,
# WO gearbeitet wird, nicht OB etwas landet.
set -uo pipefail
cd $HOME/agent_workspace/MANTA2

export DELFIN_FFFREE_ISO_TRACE=1 LOOP_ALLOW_EXTRA_AXES=1
export LOOP_PER_TIMEOUT=14400 LOOP_PARALLEL="${LOOP_PARALLEL:-240}" LOOP_DETECT_PARALLEL=96

# --debug all IST DER GANZE PUNKT.  loop.py:209 sagt es selbst: "BUILD SUBPROCESS stderr is
# normally discarded (only the JSON status line on stdout is read)".  _scope_no schreibt per
# os.write(2, ...), also genau dorthin -- ein erster Zensuslauf lief eine Stunde und lieferte
# NULL Treffer.  Mit --debug all landet der stderr JEDES Systems in results/debug_<rid>.log,
# und dort steht der Trace.  Nicht neu gebaut, sondern der vorhandene Mechanismus benutzt.
echo "===== scope census $(date -u +%H:%M:%S) ====="
# BEWEISE NIE LOESCHEN, AUCH NICHT "ALTE" (2026-08-01).  Hier stand `rm -f results/debug_*.log`,
# damit die Zaehlung nicht von einem frueheren Lauf verfaelscht wird -- und genau das hat die
# 895 Debugdateien des ERSTEN Zensus vernichtet, bevor der zweite Lauf ueberhaupt lief.  Die
# Aggregatzahlen (580/215/20) ueberlebten nur, weil sie zufaellig im Queue-Log standen; die
# Gruende PRO SYSTEM waren weg.  Wegraeumen statt loeschen -- Platten sind billiger als Messungen.
_OLD="results/debug_prev_$(date -u +%H%M%S)"
if ls results/debug_*.log >/dev/null 2>&1; then
  mkdir -p "$_OLD" && mv results/debug_*.log "$_OLD"/ 2>/dev/null
  echo "  $(ls "$_OLD" | wc -l) aeltere Debugdateien nach $_OLD verschoben (nicht geloescht)"
fi
bash EYE/capped.sh --tier "${SC_TIER:-side}" "${SC_MEM:-450G}" -- \
  python harness/loop.py --pool "${SC_POOL:-full:1000}" --label scopecensus \
  --config champion --on '' --debug all > results/scopecensus.log 2>&1
echo "===== rc=$?  $(date -u +%H:%M:%S) ====="

echo
echo "===== WARUM FF-FREI NICHT BAUT (nach Haeufigkeit) ====="
echo "  Debugdateien: $(ls results/debug_*.log 2>/dev/null | wc -l)"
grep -ho "\[FFREE_SCOPE\] [A-Z_]*" results/debug_*.log 2>/dev/null \
  | sed 's/\[FFREE_SCOPE\] //' | sort | uniq -c | sort -rn
echo
echo "===== SYSTEME je Grund (nicht Aufrufe -- ein System kann mehrfach ablehnen) ====="
for f in results/debug_*.log; do
  [ -f "$f" ] || continue
  grep -ho "\[FFREE_SCOPE\] [A-Z_]*" "$f" 2>/dev/null | sed 's/\[FFREE_SCOPE\] //' | sort -u
done | sort | uniq -c | sort -rn
echo
echo "===== die groesste Klasse, nach CN und Geometrie ====="
TOP=$(grep -ho "\[FFREE_SCOPE\] [A-Z_]*" results/debug_*.log 2>/dev/null | sed 's/\[FFREE_SCOPE\] //' \
      | sort | uniq -c | sort -rn | head -1 | awk '{print $2}')
echo "  groesste: ${TOP:-keine}"
[ -n "${TOP:-}" ] && grep -ho "\[FFREE_SCOPE\] ${TOP} .*" results/debug_*.log 2>/dev/null \
  | sed "s/\[FFREE_SCOPE\] ${TOP} //" | awk '{print $1, $2}' | sort | uniq -c | sort -rn | head -15
echo
echo "  (zaehlt AUFRUFE, nicht Systeme -- ein System kann mehrfach ablehnen; die Rangfolge"
echo "   der Klassen ist davon unberuehrt, die Absolutzahl NICHT mit 808 verwechseln)"
