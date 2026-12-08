#!/usr/bin/env bash
# Reaktive Nacht-Kette: arbeitet eine Warteschlange ab und VERZWEIGT auf das Verdikt.
# Kein fester Ablauf -- was als Naechstes passiert, haengt davon ab, was der Lauf ergeben hat.
#
#   never_worse_ok + affected>0        -> auf 10000 hochfahren (Landing-Beweis)
#   10000 ebenfalls sauber             -> LANDEKANDIDAT melden (Landen bleibt manuell)
#   hartes Kriterium gebrochen         -> Kandidat verwerfen, Grund notieren, naechster
#   affected == 0                      -> kein Beweis moeglich, Kandidat als reichweitenlos ablegen
#
# Volle CPU: LOOP_PARALLEL wird bewusst NICHT gesetzt -> build() faechert auf Kerne-8 = 376.
# Speicherschutz bleibt: der Pro-Build-Deckel ist das, was den OOM verhindert, nicht weniger Worker.
set -u
cd $HOME/agent_workspace/MANTA2
M=$HOME/agent_workspace/MANTA2
LOG=$M/results/NIGHT_CHAIN.log
ENVV="LOOP_BUILD_MEM_GB=48 LOOP_MEM_RESERVE_GB=500"

say () { echo "[$(date +%H:%M)] $*" | tee -a "$LOG"; }

verdict () {  # $1 = label -> kompaktes Verdikt auf stdout
  jq -c '{affected,byte_identical,never_worse_ok,
          nw:{cap_lost:.never_worse.capability_lost,cap_gained:.never_worse.capability_gained,
              isomers_lost:.never_worse.isomers_lost,ccdc_isomer_lost:.never_worse.ccdc_isomer_lost,
              build_lost_hard:.never_worse.build_lost_hard,
              poly_cshm_regressed:.never_worse.poly_cshm_regressed,
              broken_regressed:.never_worse.broken_regressed,
              n_improved:.never_worse.n_improved,n_worse:.never_worse.n_worse,
              mean_delta:.never_worse.mean_delta,
              topology_floor_ok:.never_worse.topology_floor_ok,
              worst_axes:.never_worse.quality_agg_worst_axes}}' \
     "$M/results/verdict_$1.json" 2>/dev/null || echo '{"error":"kein verdikt"}'
}

run_ab () {  # $1=label $2=pool $3...=zusaetzliche env
  local lbl="$1" pool="$2"; shift 2
  say ">>> $lbl startet (Pool $(basename "$pool"))"
  env $ENVV "$@" EYE/capped.sh --tier main 700G -- \
    python harness/loop.py --pool "$pool" --label "$lbl" --config champion \
    --on DELFIN_FFFREE_METAL_SIGMA_COUNT --off "" --ab > "$M/results/$lbl.log" 2>&1
  say "<<< $lbl fertig: $(verdict "$lbl")"
}

# Ein Kandidat = "flag=wert[,flag=wert...]|Klartextname".
# Ablauf je Kandidat: Probe (35) -> bei Reichweite full:1000 -> bei never-worse full:10000.
try_candidate () {
  local spec="$1" name="$2" tag="$3"
  local envs; envs=$(echo "$spec" | tr ',' ' ')
  say "=== KANDIDAT: $name ==="

  run_ab "${tag}P" "$SP/pool_probe.txt" $envs
  local aff; aff=$(jq -r '.affected // 0' "$M/results/verdict_${tag}P.json" 2>/dev/null || echo 0)
  if [ "${aff:-0}" -lt 3 ]; then
    say "!! $name: Reichweite $aff von 35 -- kein Beweis moeglich, Ursache im Bau-Pfad. UEBERSPRUNGEN."
    return 1
  fi
  say "   $name: Reichweite $aff von 35, weiter auf full:1000"

  run_ab "${tag}1k" "$M/results/pool_full_1000.txt" $envs
  local ok hard iso
  ok=$(jq -r '.never_worse_ok'                    "$M/results/verdict_${tag}1k.json" 2>/dev/null)
  hard=$(jq -r '.never_worse.topology_floor_ok'   "$M/results/verdict_${tag}1k.json" 2>/dev/null)
  iso=$(jq -r '.never_worse.ccdc_isomer_lost // 0' "$M/results/verdict_${tag}1k.json" 2>/dev/null)
  if [ "$hard" = "false" ] || [ "${iso:-0}" -gt 0 ]; then
    say "!! $name: HARTES Kriterium gebrochen (topology_floor=$hard, ccdc_isomer_lost=$iso). VERWORFEN."
    return 1
  fi
  if [ "$ok" != "true" ]; then
    say "?? $name: never_worse_ok=false ohne hartes Kriterium -- Detail pruefen, KEIN 10000."
    return 1
  fi

  say "   $name: full:1000 sauber -> Landing-Beweis auf full:10000"
  run_ab "${tag}10k" "$M/results/pool_full_10000.txt" $envs
  ok=$(jq -r '.never_worse_ok' "$M/results/verdict_${tag}10k.json" 2>/dev/null)
  if [ "$ok" = "true" ]; then
    say "🏆 $name: LANDEKANDIDAT -- full:10000 never-worse. Flags: $spec"
  else
    say "!! $name: auf 10000 gerissen, was auf 1000 hielt. VERWORFEN."
  fi
}

SP=/tmp/session_scratch

# 10000er-Pool anlegen, falls er fehlt (aus Batch.txt, deterministisch die ersten 10000)
if [ ! -s "$M/results/pool_full_10000.txt" ]; then
  head -10000 "$M/Batch.txt" > "$M/results/pool_full_10000.txt"
  say "pool_full_10000.txt angelegt ($(wc -l < "$M/results/pool_full_10000.txt") Zeilen)"
fi

say "===== NACHT-KETTE START ====="
# Auf eine evtl. noch laufende Kette warten, damit sich nichts ueberlappt.
while pgrep -f "harness/loop.py" > /dev/null; do sleep 60; done
say "Box frei, Warteschlange beginnt"

try_candidate "DELFIN_FFFREE_MULTIBOND_LEN=1" "Referenzlaengen (Pyykko-Ordnungsradien)" "mbl"
try_candidate "DELFIN_FFFREE_HAPTO_EXEMPT_LENGTH=1" "Hapto-Laengengate" "hap"
try_candidate "DELFIN_FRAME_RANK_QUALITY=1" "Frame-Sortierung (beste zuerst)" "rnk"

say "===== NACHT-KETTE FERTIG ====="
