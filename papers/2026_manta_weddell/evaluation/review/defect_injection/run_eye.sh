#!/usr/bin/env bash
# run_eye.sh DATA PHASE [WORKERS] [MEM] -- the UNCHANGED `weddell/eye.py validate <chunk> ON --json` on every
# chunk of DATA/pkg_PHASE, in the final eye environment (eye_env.sh = crystal_floor_F.sh environment), with
# EYE_SMILES_POOL=DATA/pool_PHASE.txt so the eye finds the SMILES of every variant name.  WORKERS (default 24)
# chunk processes in parallel inside one capped.sh cgroup (tier side1124, MEM default 80G).  Finished chunks
# (rows file present) are skipped, so the script resumes.  Rows: DATA/rows_PHASE/chunkNNNN.json.
set -uo pipefail
DATA=${1:?data}; PHASE=${2:?phase}; W=${3:-24}; MEM=${4:-80G}
[ "$W" -gt 24 ] && W=24
H=$(cd "$(dirname "$0")" && pwd)
M2=$HOME/agent_workspace/MANTA2
case "$DATA" in *_ccdc_*) ;; *) echo "FATAL: DATA must be a *_ccdc_* folder"; exit 2;; esac
mkdir -p "$DATA/rows_$PHASE" "$DATA/logs_$PHASE"
POOLF=$DATA/pool_$PHASE.txt
# interpreter = the one harness/loop.py runs the eye with (PY, line 37), not the micromamba base python
PYBIN=${PYBIN:-$HOME/micromamba/envs/delfin/bin/python}
"$PYBIN" -c "import PIL, stk" || { echo "FATAL: $PYBIN cannot import PIL and stk"; exit 2; }
[ -s "$POOLF" ] || { echo "FATAL: no $POOLF"; exit 2; }
ls -d "$DATA/pkg_$PHASE"/chunk* > "$DATA/chunks_$PHASE.txt"
echo "[$(date -Is)] $PHASE: $(wc -l < "$DATA/chunks_$PHASE.txt") chunks, $W workers, load $(cut -d' ' -f1 /proc/loadavg)"
cat > "$DATA/one_$PHASE.sh" <<EOF
#!/usr/bin/env bash
c=\$1; n=\$(basename "\$c"); out="$DATA/rows_$PHASE/\$n.json"
[ -s "\$out" ] && exit 0
t0=\$(date +%s)
cd "$M2/weddell" && EYE_SMILES_POOL="$POOLF" timeout 7200 bash "$H/eye_env.sh" "$PYBIN" eye.py validate "\$c" ON --json "\$out.tmp" > "$DATA/logs_$PHASE/\$n.log" 2>&1
rc=\$?
[ \$rc -eq 0 ] && [ -s "\$out.tmp" ] && mv "\$out.tmp" "\$out"
echo "\$n rc=\$rc t=\$(( \$(date +%s) - t0 ))s" >> "$DATA/done_$PHASE.txt"
EOF
chmod +x "$DATA/one_$PHASE.sh"
# shellcheck disable=SC2016
bash "$M2/EYE/capped.sh" --tier side1124 "$MEM" -- \
    xargs -a "$DATA/chunks_$PHASE.txt" -P "$W" -n 1 bash "$DATA/one_$PHASE.sh"
echo "[$(date -Is)] $PHASE fertig: $(ls "$DATA/rows_$PHASE" | grep -c 'json$') rows files"
