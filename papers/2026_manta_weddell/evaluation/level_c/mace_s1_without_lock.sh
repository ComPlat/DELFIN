#!/usr/bin/env bash
# mace_s1_without_lock.sh -- 14.11.: mace_s1 is fully seeded (94464/94464 units reused), so its xtb "run" only packs
# shard tars (local_shard.sh skips final units) and needs no xtb.lock; the lock is held ~2 days by mace_ext_s1.
# Same commands and markers as chain.sh; the blocked chain in chain_part.sh later finds the markers and skips.
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd); O=$H/out; L=mace_s1
st() { local N=$1; shift; [ -e "$O/$L.$N.ok" ] && return 0; echo "[$(date -Is)] $L: $N start (ohne Lock)"
  if "$@" > "$O/$L.$N.manuell.log" 2>&1; then touch "$O/$L.$N.ok"; echo "[$(date -Is)] $L: $N ok"; else echo "[$(date -Is)] $L: $N FEHLER"; exit 1; fi; }
st run     env TIER=side1222 nice -n 15 ionice -c3 bash "$H/xtb.sh" run "$L" 1
st collect env TIER=side1222 bash "$H/xtb.sh" collect "$L"
st read    env EYE_PAR=12 TIER=side1223 nice -n 10 bash "$H/read.sh" "$L"
echo "[$(date -Is)] $L: done up to the reading"
