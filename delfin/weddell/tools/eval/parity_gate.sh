#!/usr/bin/env bash
# parity_gate.sh HASH IDS ARCH WORK PAR [VAR=VALUE ...] -- 03.11.2026, after the DELFIN audit manta-p1/p01.
# What a user gets: fresh clone of HASH, clean venv (python 3.12), pip install . (dependencies as pip resolves them),
# public CLI delfin-manta (champion) on every rid of IDS (SMILES from pool_6000), PAR builds in parallel, nice 10;
# then parity_compare.py against the harness archive ARCH.  Extra VAR=VALUE go into every build (table paths).
set -uo pipefail
# parity_gate.sh HASH IDS ARCH WORK PAR [VAR=VALUE ...]
# All inputs are arguments; the private home layout is gone:
#   DELFIN_REPO    repo to clone (default: this package's origin)
#   DELFIN_PY      interpreter used to bootstrap the venv (default: python3.12)
#   WEDDELL_POOL_FILE  <id>|<SMILES> pool file (required)
#   WEDDELL_EVAL_TOOLS_DIR  folder holding parity_compare.py (default: alongside this script)
HASH=$1; IDS=$(readlink -f "$2"); ARCH=$3; WORK=$4; PAR=$5; shift 5
P=${WEDDELL_POOL_FILE:?WEDDELL_POOL_FILE must name the pool file}
REPO=${DELFIN_REPO:-$(cd "$(dirname "$0")" && git rev-parse --show-toplevel 2>/dev/null || true)}
A=${WEDDELL_EVAL_TOOLS_DIR:-$(cd "$(dirname "$0")" && pwd)}
PY312=${DELFIN_PY:-python3.12}
mkdir -p "$WORK/out"; cd "$WORK"
[ -d clone ] || { git clone -q --no-checkout "$REPO" clone && git -C clone checkout -q "$HASH"; }
if [ ! -x venv/bin/python ]; then
    "$PY312" -m venv venv && venv/bin/pip install -q --upgrade pip && venv/bin/pip install -q ./clone \
        || { echo "install failed"; exit 4; }
fi
venv/bin/pip freeze | grep -iE "^(rdkit|numpy|scipy|openbabel|delfin)" > versions.txt
grep -F -f <(sed 's/$/|/' "$IDS") "$P" > pool.txt
export WORK
EXTRA=("$@")
build() { rid=${1%%|*}; smi=${1#*|}; [ -f "$WORK/out/$rid/manifest.json" ] && return 0
          env "${EXTRA[@]}" nice -n 10 "$WORK/venv/bin/delfin-manta" "$smi" -o "$WORK/out/$rid" > "$WORK/out/$rid.log" 2>&1; }
export -f build; export EXTRA_S="${EXTRA[*]}"
while read -r line; do printf '%s\0' "$line"; done < pool.txt | \
    xargs -0 -P "$PAR" -I{} bash -c 'EXTRA=($EXTRA_S); build "$1"' _ {}
venv/bin/python "$A/parity_compare.py" out "$ARCH" "$IDS" > compare.txt
tail -n 1 compare.txt; echo "parity gate $HASH fertig $(date -Is)"
