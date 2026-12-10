#!/usr/bin/env bash
# chain.sh -- level C for every tool except MANTA (user 14.11.2026: "yes, all frames, start as recommended"):
# every graph-valid frame on the 1000 CREST/GOAT molecules (level a, select.sh cgall), as in the Methods; k is measured
# afterwards (read.sh k_test) and finish.sh LABEL K runs by hand once k is known.  One sub-chain per tool, started as
# soon as its level-A/B reading exists (FREEZE2_AUSWERTUNG/out/cmp_<L>.fertig):
#   select.sh L cgall -> xtb.sh prepare L -> [xtb.sh seed L OLD_RD] -> xtb.sh run L PAR -> xtb.sh collect L -> read.sh L
# Only ONE xtb run at a time (flock out/xtb.lock); readings may overlap.  PAR (x 48 cores x 1 thread) is chosen when a
# run starts: 2 if the 5-min load is below 220, else 1.  Each finished step leaves out/<L>.<step>.ok (resumable).
# Stop: touch out/EC_STOPP (sub-chains end before their next step; a running xtb shard set finishes its shards).
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd); O=$H/out; mkdir -p "$O"
FZ=$HOME/agent_workspace/FREEZE2_AUSWERTUNG/out; XS=$HOME/agent_workspace/justus_returned/runs_2026_10_xtb_server
log() { echo "[$(date -Is)] $*"; }
step() {  # step L NAME CMD... -- run once, marker on success
    local L=$1 N=$2; shift 2
    [ -e "$O/$L.$N.ok" ] && return 0
    [ -e "$O/EC_STOPP" ] && { log "$L: EC_STOPP vor $N"; return 1; }
    log "$L: $N start"
    if "$@" > "$O/$L.$N.log" 2>&1; then touch "$O/$L.$N.ok"; log "$L: $N ok"; else log "$L: $N FEHLER rc=$? (siehe $O/$L.$N.log)"; return 1; fi
}
run_xtb() {
    local L=$1 par=1 l  # I from the calling chain
    l=$(cut -d' ' -f2 /proc/loadavg | cut -d. -f1); [ "$l" -lt 220 ] && par=2
    log "$L: xtb run with PAR $par (load $l)"
    TIER=side12${I}2 flock "$O/xtb.lock" nice -n 15 ionice -c3 bash "$H/xtb.sh" run "$L" "$par"
}
chain() {  # chain I L [OLD_RD] -- I = tool index, own capped tiers side12<I>1 (select), 2 (xtb), 3 (read)
    local I=$1 L=$2 OLD=${3:-}
    until [ -e "$FZ/cmp_$L.fertig" ]; do [ -e "$O/EC_STOPP" ] && return 1; sleep 600; done
    step "$L" select  env WORKERS=4 TIER=side12${I}1 nice -n 15 bash "$H/select.sh" "$L" cgall || return 1
    step "$L" prepare env TIER=side12${I}2 bash "$H/xtb.sh" prepare "$L" || return 1
    if [ -n "$OLD" ]; then step "$L" seed env TIER=side12${I}2 bash "$H/xtb.sh" seed "$L" "$XS/$OLD" || return 1; fi
    step "$L" run     run_xtb "$L" || return 1
    step "$L" collect env TIER=side12${I}2 bash "$H/xtb.sh" collect "$L" || return 1
    step "$L" read    env EYE_PAR=12 TIER=side12${I}3 nice -n 10 bash "$H/read.sh" "$L" || return 1
    log "$L: level C done up to the reading (k_test in the read log); finish.sh $L K by hand"
}
log "sub-chain start: $*"
# chain_part.sh "I:LABEL[:OLD_RD]" ... -- the same chain for the named tools only (14.11.2026: molSimplify and MACE,
# whose selection the preparation agent had already written, restarted after their select step was marked done).
for spec in "$@"; do IFS=: read -r i l old <<<"$spec"; chain "$i" "$l" "$old" & done
wait
log "SUB-CHAIN DONE: $*"
