#!/bin/bash
# competitors_array.slurm -- Architector / molSimplify / epic-MACE over the held-out set on
# JUSTUS 2: one shard per array task = one node job, 48 cores, 72 h; run_shard*.py pulls the
# systems of the shard from ONE queue with 48 single-threaded builds (no idle cores except the
# tail of the job).  Input: Batch_v2 SMILES (H-corrected), see README_competitors.md section 14.
#
# Shard layouts (shards/, tools/plan_justus.py, census/plan_justus_72h*.json):
#   Architector          SET=h20k (20 x 1057), extra_b00..b13 (10 x 1000), extra_b14 (1 x 80)
#   molSimplify, MACE    SET=h20k_L (4 x 5285), extra_b00_L..b13_L (2 x 5000), extra_b14_L (1 x 80)
#   all tools            SET=pilot (2 x 240 = first 480 of h20k, RUN=pilot), SET=repro500 (1 x 500)
# Submit from the bundle directory (JUSTUS_CHECKLISTE_MORGEN.md); keep <= ~1000 cores = 20 jobs:
#   COMMON="PKG=$PWD,ENV_PREFIX=$WS/bench_env,OUTROOT=$WS/out_competitors"
#   sbatch --array=0-1      --export=ALL,$COMMON,TOOL=architector,SET=pilot,RUN=pilot competitors_array.slurm
#   sbatch --array=0-19%12  --export=ALL,$COMMON,TOOL=architector,SET=h20k,SPEED_FACTOR=$F competitors_array.slurm
#   sbatch --array=0-3      --export=ALL,$COMMON,TOOL=molsimplify,SET=h20k_L,SPEED_FACTOR=$F competitors_array.slurm
#   sbatch --array=0        --export=ALL,$COMMON,TOOL=architector,SET=repro500,RUN=repro,SPEED_FACTOR=$F competitors_array.slurm
#
# Variables: TOOL (architector|molsimplify|mace), SET (a directory under shards/), RUN (label
#   suffix, default "main"; "repro" / "pilot" never mix with the first run), WORKERS (48), MODE
#   (Architector: full = n_symmetries = n_conformers = 10, exactly as the local pilot; MACE:
#   paper|extended), TIMEOUT (21600 s = 6 h per system, every CN -- the same budget as MANTA,
#   justus_array.slurm), SPEED_FACTOR (default 1.0): the pilot's measured cluster/local slowdown;
#   the effective limit is ceil(TIMEOUT x SPEED_FACTOR) and is recorded in run_meta_*.json and in
#   every _meta (timeout_s).  Use the SAME factor for MANTA's justus_array.slurm.
# Resources (tools/plan_justus.py, upper bound f = 1.5): Architector job <= 48 h, MACE <= 40 h,
#   molSimplify <= 10 h, so --time 72 h holds up to f ~ 2; a job killed at the walltime resumes
#   where it stopped when the same index is resubmitted with the same SPEED_FACTOR.  Memory: peak
#   RSS per build is recorded (rss_gb in _meta; proof 0.3-0.8 GB); 48 x 1.5 GB -> --mem=80G.
#SBATCH --job-name=bench_comp
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=48
#SBATCH --mem=80G
#SBATCH --time=72:00:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
#SBATCH --signal=B:USR1@600

set -euo pipefail
: "${PKG:?PKG (bundle dir) not set}"
: "${ENV_PREFIX:?ENV_PREFIX (bench env prefix) not set}"
: "${OUTROOT:?OUTROOT (output root, a workspace) not set}"
: "${TOOL:?TOOL (architector|molsimplify|mace) not set}"
: "${SET:?SET (shard set under shards/) not set}"
RUN=${RUN:-main}
WORKERS=${WORKERS:-48}
TIMEOUT_BASE=${TIMEOUT:-21600}
SPEED_FACTOR=${SPEED_FACTOR:-1.0}
TIMEOUT=$(awk -v t="$TIMEOUT_BASE" -v f="$SPEED_FACTOR" 'BEGIN{x=t*f; printf "%d", (x==int(x))?x:int(x)+1}')
# mace: own env (ENV_PREFIX = the bench_mace env, env_mace/install_mace_env.sh), own runner/worker
# (run_shard_mace.py -> mace_worker.py), own code sums and env check; MODE = MACE geometry set
# (paper = OH/SP as in the JCTC paper, default; extended = + TET/SPY/TBP/SAN of the GitHub state).
if [ "$TOOL" = mace ]; then
    MODE=${MODE:-paper}; RUNNER=run_shard_mace.py; CODESUMS=SHA256SUMS_code_mace; VERIFY=env_mace/verify_mace_env.py
else
    MODE=${MODE:-full}; RUNNER=run_shard.py; CODESUMS=SHA256SUMS_code; VERIFY=env/verify_bench_env.py
fi
TASK=${SLURM_ARRAY_TASK_ID:?not an array task}
SH=$(printf "%04d" "$TASK")
SD="$PKG/shards/$SET"
TAG="${TOOL}_$(basename "$SET")_${RUN}"
CH="$OUTROOT/$TAG/chunk_$SH"
TARS="$OUTROOT/$TAG/tars"
PY="$ENV_PREFIX/bin/python"
mkdir -p "$CH" "$TARS" "$OUTROOT/$TAG/failed"
printf '{"timeout_base_s": %s, "speed_factor": "%s", "timeout_s": %s}\n' "$TIMEOUT_BASE" "$SPEED_FACTOR" "$TIMEOUT" > "$CH/timeout.json"

export PYTHONNOUSERSITE=1
unset PYTHONPATH PYTHONSTARTUP LD_LIBRARY_PATH || true
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export OMP_STACKSIZE=1G PYTHONHASHSEED=0
# numba/mendeleev/matplotlib write caches: keep them on node-local disk, never in $HOME
export NUMBA_CACHE_DIR="${TMPDIR:-/tmp}/numba_$SLURM_JOB_ID" MPLCONFIGDIR="${TMPDIR:-/tmp}/mpl_$SLURM_JOB_ID"

echo "[$(date -Is)] $TAG task $TASK host $(hostname) cpus ${SLURM_CPUS_PER_TASK:-?} timeout ${TIMEOUT}s (base $TIMEOUT_BASE x $SPEED_FACTOR)"
if [ -e "$TARS/chunk_$SH.tar.gz" ]; then echo "chunk_$SH already packed"; exit 0; fi

# 1. integrity of the shard, its specs and the worker code
( cd "$SD" && grep -E "  (shard|specs)_$SH\.(txt|jsonl)\$" SHA256SUMS | sha256sum -c --quiet ) \
    || { echo "FATAL: shard/specs $SH sha256 mismatch"; exit 2; }
( cd "$PKG" && sha256sum -c --quiet "$CODESUMS" ) || { echo "FATAL: worker code changed"; exit 2; }
# 2. environment
"$PY" "$PKG/$VERIFY" --json "$CH/verify.json" > /dev/null \
    || { echo "FATAL: $VERIFY failed, see $CH/verify.json"; exit 2; }

# 3. run (resumable: systems with a final _meta are skipped)
trap 'echo "[$(date -Is)] USR1: walltime near -- resubmit this index, finished systems are kept"' USR1
"$PY" "$PKG/$RUNNER" "$TOOL" "$SD/shard_$SH.txt" "$SD/specs_$SH.jsonl" "$CH" \
    --workers "$WORKERS" --timeout "$TIMEOUT" --timeout-high 0 --mode "$MODE" \
    --python "$PY" > "$CH/run_shard.out" 2>&1 &
wait $! || { echo "run_shard exited non-zero"; exit 3; }

# 4. completeness: every refcode of the shard has a final _meta
NS=$(grep -c . "$SD/shard_$SH.txt")
NM=$(grep -l '"final": true' "$CH"/archive/_meta/*.json 2>/dev/null | wc -l)
if [ "$NM" != "$NS" ]; then
    echo "FATAL: $NM final metas for $NS systems -- chunk left for resubmission"
    touch "$OUTROOT/$TAG/failed/chunk_$SH"; exit 4
fi

# 5. pack archive + logs; the work dirs of failed systems (tool.log + tool scratch) go into their
#    own tar chunk_NNNN.work.tar.gz -- nothing is deleted before it is packed (Nutzer 06.10.2026)
cp "$SD/shard_$SH.txt" "$CH/shard.txt"
tar czf "$TARS/chunk_$SH.tar.gz.part" -C "$OUTROOT/$TAG" \
    "chunk_$SH/archive" "chunk_$SH/logs" "chunk_$SH/shard.txt" "chunk_$SH/verify.json" \
    "chunk_$SH/run_shard.out" "chunk_$SH/timeout.json" $(cd "$OUTROOT/$TAG" && ls chunk_$SH/run_meta_*.json)
mv "$TARS/chunk_$SH.tar.gz.part" "$TARS/chunk_$SH.tar.gz"
( cd "$TARS" && sha256sum "chunk_$SH.tar.gz" > "chunk_$SH.tar.gz.sha256" )
if [ -d "$CH/work" ] && [ -n "$(ls -A "$CH/work")" ]; then
    tar czf "$TARS/chunk_$SH.work.tar.gz.part" -C "$OUTROOT/$TAG" "chunk_$SH/work"
    mv "$TARS/chunk_$SH.work.tar.gz.part" "$TARS/chunk_$SH.work.tar.gz"
    ( cd "$TARS" && sha256sum "chunk_$SH.work.tar.gz" > "chunk_$SH.work.tar.gz.sha256" )
fi
rm -rf "$CH" "$OUTROOT/$TAG/failed/chunk_$SH" "${TMPDIR:-/tmp}/numba_$SLURM_JOB_ID" "${TMPDIR:-/tmp}/mpl_$SLURM_JOB_ID"
echo "[$(date -Is)] $TAG task $TASK done: $(cat "$TARS/chunk_$SH.tar.gz.sha256")"
