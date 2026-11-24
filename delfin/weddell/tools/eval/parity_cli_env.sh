#!/usr/bin/env bash
# parity_cli_env.sh IDS ARCH WORK PAR PYBIN SRC [VAR=VALUE ...] -- 03.11.2026: the public CLI (python -m delfin.cli_manta)
# from source tree SRC under interpreter PYBIN (no install), PAR builds in parallel, nice 10, then parity_compare.py
# against ARCH.  Separates library versions from the entry path in the parity gate.
set -uo pipefail
# parity_cli_env.sh IDS ARCH WORK PAR PYBIN SRC [VAR=VALUE ...]
# The private home layout is gone:
#   WEDDELL_POOL_FILE  <id>|<SMILES> pool file (required)
#   WEDDELL_EVAL_TOOLS_DIR  folder holding parity_compare.py (default: alongside this script)
IDS=$(readlink -f "$1"); ARCH=$2; WORK=$3; PAR=$4; PYBIN=$5; SRC=$6; shift 6
P=${WEDDELL_POOL_FILE:?WEDDELL_POOL_FILE must name the pool file}
A=${WEDDELL_EVAL_TOOLS_DIR:-$(cd "$(dirname "$0")" && pwd)}
mkdir -p "$WORK/out"; cd "$WORK"
grep -F -f <(sed 's/$/|/' "$IDS") "$P" > pool.txt
export WORK PYBIN SRC EXTRA_S="$*"
build() { rid=${1%%|*}; smi=${1#*|}; [ -f "$WORK/out/$rid/manifest.json" ] && return 0
          env $EXTRA_S PYTHONPATH="$SRC" nice -n 10 "$PYBIN" -m delfin.cli_manta "$smi" -o "$WORK/out/$rid" > "$WORK/out/$rid.log" 2>&1; }
export -f build
while read -r line; do printf '%s\0' "$line"; done < pool.txt | xargs -0 -P "$PAR" -I{} bash -c 'build "$1"' _ {}
"$PYBIN" "$A/parity_compare.py" out "$ARCH" "$IDS" > compare.txt
tail -n 1 compare.txt; echo "parity cli env fertig $(date -Is)"
