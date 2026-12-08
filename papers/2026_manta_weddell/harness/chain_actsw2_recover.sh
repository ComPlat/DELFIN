#!/usr/bin/env bash
# actsw2 RETTUNG nach OOM.
#
# WAS PASSIERT IST: der Aktivierungs-Sweep starb 2026-08-01 11:08:16 im OOM-Killer
# (tier side, MemoryMax=150G) -- NACH den Bauten, in der seriellen Gate-Phase, also kurz vor
# dem Ergebnis.  36 der 40 Kandidaten-Archive liegen fertig auf Platte.
#
# URSACHE, und sie ist meine eigene: LOOP_SWEEP_JOBS=5 war gestern eingefuehrt, damit der
# Straggler-Schwanz nicht 40x bezahlt wird.  Fuenf gleichzeitige Bauten (je LOOP_PARALLEL/5
# Prozesse) plus das Auge passen nicht in 150G.  Die Parallelisierung war richtig, die
# Speicherzuteilung nicht mitgezogen.
#
# RETTUNG: --reuse-build ueberspringt jedes vorhandene Archiv (loop.py _abl_build), also kostet
# der Neulauf nur noch die 4 fehlenden Bauten + das Gate.  MEHR Speicher, WENIGER Gleichzeitigkeit.
# Das Label MUSS actsw2 bleiben -- die Archive heissen archive_actsw2_act_<FLAG>.
set -uo pipefail
cd $HOME/agent_workspace/MANTA2

N=$(ls -d results/archive_actsw2_act_* 2>/dev/null | wc -l)
echo "[recover] $N vorhandene Kandidaten-Archive werden wiederverwendet"
[ "$N" -gt 0 ] || { echo "[recover] nichts wiederzuverwenden -- Abbruch statt Blindstart"; exit 2; }

export DELFIN_FFFREE_ISO_TRACE=1 LOOP_ALLOW_EXTRA_AXES=1
export LOOP_PER_TIMEOUT=14400 LOOP_PARALLEL=180 LOOP_DETECT_PARALLEL=64 LOOP_SWEEP_JOBS=2

echo "===== actsw2 recovery $(date -u +%H:%M:%S) ====="
bash EYE/capped.sh --tier "${AS_TIER:-side}" "${AS_MEM:-450G}" -- \
  python harness/loop.py --pool /tmp/pool_ffonly.txt --label actsw2 --config champion \
  --activate-sweep /tmp/dark_reachable.txt --reuse-build > results/actsw2_recover.log 2>&1
echo "===== rc=$? $(date -u +%H:%M:%S) ====="
grep -A50 "SUMMARY" results/actsw2_recover.log | head -50
