#!/usr/bin/env bash
#SBATCH --job-name=delfin_job
#SBATCH --partition=cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=40
#SBATCH --threads-per-core=1
#SBATCH --mem=240G
#SBATCH --time=48:00:00
#SBATCH --output=delfin_%j.out
#SBATCH --error=delfin_%j.err
#SBATCH --signal=B:SIGTERM@120

set -euo pipefail

# ========================================================================
# DELFIN Central SLURM Submit Script
# ========================================================================
#
# Single submit script for all SLURM clusters. Site-specific features
# (module loading, ORCA staging, venv tarball, runtime wheel cache) are
# activated via environment variables so the same script works everywhere.
#
# MODES (set via DELFIN_MODE environment variable):
#   delfin | delfin-recalc | delfin-recalc-classic | orca | build
#   | hyperpol_xtb | tadf_xtb | censo_anmr | delfin-co2-chain
#   | auto (default: auto)
#
# SITE-SPECIFIC FEATURES:
#   DELFIN_AUTO_RESOURCES=1  Parse CONTROL.txt to derive sbatch args
#   DELFIN_MODULES="mod1 mod2"  Modules to load (module purge + load)
#   DELFIN_STAGE_ORCA=1      Stage ORCA + OpenMPI to node-local SSD
#   DELFIN_STAGE_VENV=1      Run the venv from node-local disk (cached tar;
#                            DEFAULT on: falls back to the venv where it is
#                            when the local disk has no room or no tar can be
#                            packed. DELFIN_STAGE_VENV=0 runs from HOME)
#   DELFIN_RUNTIME_CACHE=1   Build/use runtime wheel cache
#
# RESOURCE PARAMETERS (via sbatch command-line overrides):
#   --time, --ntasks, --cpus-per-task, --mem, --job-name
#
# STAGE-IN / STAGE-OUT:
#   DELFIN_STAGE_IO=1 (default)  Copy workspace to local SSD
#   DELFIN_SYNC_INTERVAL=900     Periodic sync interval (seconds)
#
# AUTO RESOURCES (when DELFIN_AUTO_RESOURCES=1):
#   DELFIN_PARTITION=cpu         Default partition
#   DELFIN_HIGHMEM_PARTITION=highmem  Partition for high-memory jobs
#   DELFIN_NODE_CORES=96         Cores per node
#   DELFIN_NODE_MEM_MB=393216    RAM per node in MB
#   DELFIN_HIGHMEM_MB=2359296    RAM per highmem node in MB
#   DELFIN_FORCE_EXCLUSIVE=0     Force --exclusive
#
# ENVIRONMENT VARIABLES (passed through to job):
#   DELFIN_MODE, DELFIN_JOB_NAME, DELFIN_INP_FILE, DELFIN_XYZ_FILE,
#   DELFIN_WORKFLOW_LABEL, DELFIN_PAL, DELFIN_MAXCORE, DELFIN_ORCA_BASE,
#   BUILD_MULTIPLICITY, GUPPY_*, DELFIN_CO2_SPECIES_DELTA, etc.
#
# DELFIN_PRE_INP_FILE (ORCA mode only, optional):
#   A second ORCA input to run FIRST, in the same run directory and with the
#   same ORCA binary and MPI setup as the main input.  It is how an MLIP
#   pre-optimised job works: run 1 optimises the structure with an external
#   potential and writes <base>.xyz, run 2 (DELFIN_INP_FILE) reads that
#   geometry.  Two ORCA runs, not one input with $new_job -- ORCA carries
#   %method ProgExt into the second job of a $new_job file, so the DFT job
#   called orca-mlips again and reported the MLIP energy.
#   If the pre-input run fails (non-zero exit, or no 'ORCA TERMINATED
#   NORMALLY' in its .out) the main input is NOT started: the wrapper says
#   so, syncs the results back and exits non-zero.
#   Unset, the wrapper behaves exactly as before.
#
# WHERE DELFIN RUNS FROM (set by the submitting dashboard):
#   DELFIN_VENV              The venv/conda prefix the dashboard runs in
#   DELFIN_REPO              Its git checkout, for editable installs
#   DELFIN_OMPI_HOME         The OpenMPI that ORCA is linked against
#   DELFIN_VENV_CACHE_DIR    Where venv tars are cached
#                            (default: $HOME/.cache/delfin/venv)
#   DELFIN_VENV_TAR          Use this tar instead of the cache
#
# ========================================================================

# ======================================================================
# Section 0: Auto-resource detection (optional, pre-SLURM)
# ======================================================================
if [ -z "${SLURM_JOB_ID:-}" ] && [ "${DELFIN_AUTO_RESOURCES:-0}" = "1" ]; then
    control_file="${DELFIN_CONTROL:-$PWD/CONTROL.txt}"
    pal_default=40
    maxcore_default=6000
    pal="$pal_default"
    maxcore="$maxcore_default"
    if [ -f "$control_file" ]; then
        pal_found="$(awk -F= '/^[[:space:]]*PAL[[:space:]]*=/ {gsub(/[^0-9]/,"",$2); print $2; exit}' "$control_file")"
        maxcore_found="$(awk -F= '/^[[:space:]]*maxcore[[:space:]]*=/ {gsub(/[^0-9]/,"",$2); print $2; exit}' "$control_file")"
        [ -n "$pal_found" ] && pal="$pal_found"
        [ -n "$maxcore_found" ] && maxcore="$maxcore_found"
    fi

    ntasks="1"
    cpus_per_task="$pal"
    mem_mb=$((pal * maxcore))

    node_cores="${DELFIN_NODE_CORES:-96}"
    node_mem_mb="${DELFIN_NODE_MEM_MB:-$((384 * 1024))}"
    highmem_mb="${DELFIN_HIGHMEM_MB:-$((2304 * 1024))}"
    partition="${DELFIN_PARTITION:-cpu}"
    highmem_partition="${DELFIN_HIGHMEM_PARTITION:-highmem}"
    exclusive=0

    if [ "$maxcore" -ge 9500 ] && [ "$partition" != "$highmem_partition" ]; then
        partition="$highmem_partition"
        node_mem_mb="$highmem_mb"
    elif [ "$mem_mb" -gt "$node_mem_mb" ] && [ "$partition" != "$highmem_partition" ]; then
        partition="$highmem_partition"
        node_mem_mb="$highmem_mb"
    fi
    if [ "$cpus_per_task" -ge $((node_cores * 9 / 10)) ] || [ "$mem_mb" -ge $((node_mem_mb * 9 / 10)) ]; then
        exclusive=1
    fi
    if [ "${DELFIN_FORCE_EXCLUSIVE:-0}" = "1" ]; then
        exclusive=1
    fi
    if [ "$mem_mb" -gt "$node_mem_mb" ]; then
        echo "ERROR: Requested mem ${mem_mb}MB exceeds partition capacity (${node_mem_mb}MB)."
        echo "Set DELFIN_PARTITION=${highmem_partition} (or adjust PAL/maxcore) and submit again."
        exit 1
    fi

    sbatch_args=(
        --partition="${partition}"
        --nodes=1
        --ntasks="${ntasks}"
        --cpus-per-task="${cpus_per_task}"
        --threads-per-core=1
        --mem="${mem_mb}M"
    )
    [ "$exclusive" -eq 1 ] && sbatch_args+=(--exclusive)

    echo "Auto resources: PAL=${pal} maxcore=${maxcore} -> --ntasks=${ntasks} --cpus-per-task=${cpus_per_task} --mem=${mem_mb}M --partition=${partition}"
    [ "$exclusive" -eq 1 ] && echo "Auto resources: requesting --exclusive (near full node)"
    sbatch "${sbatch_args[@]}" "$0" "$@"
    exit 0
fi

# A job whose inputs were approved by content (delfin.remote.jobs: the
# digest of the approved sums, kept by sbatch in the job's environment)
# starts only on those inputs: what a queue wait may have changed is not
# run. A requeued job's folder holds its own results, so only the first
# start is checked. Unset, nothing here runs.
if [ -n "${DELFIN_APPROVED_SHA256:-}" ] && [ "${SLURM_RESTART_COUNT:-0}" = "0" ]; then
    if ! command -v sha256sum >/dev/null 2>&1; then
        echo "ERROR: sha256sum (GNU coreutils) is not on this node: the job's inputs cannot be checked; the job does not run." >&2
        exit 3
    fi
    if ! ( cd "${SLURM_SUBMIT_DIR:-$PWD}" \
           && [ "$(sha256sum < .delfin-approved.sha256 | cut -d' ' -f1)" = "$DELFIN_APPROVED_SHA256" ] \
           && sha256sum --quiet --strict -c .delfin-approved.sha256 >&2 ); then
        echo "ERROR: the job's inputs are not the approved ones; the job does not run." >&2
        exit 3
    fi
    # No file beside the approved ones: sha256sum -c reads only the files
    # the sums name. Allowed besides: this job's own Slurm log files.
    _extra="$(cd "${SLURM_SUBMIT_DIR:-$PWD}" \
        && find . ! -type d ! -path ./.delfin-approved.sha256 \
               ! -path "./delfin_${SLURM_JOB_ID:-}.out" ! -path "./delfin_${SLURM_JOB_ID:-}.err" \
               ! -path "./slurm-${SLURM_JOB_ID:-}.out" -printf '%P\n' | LC_ALL=C sort \
        | { grep -vxF -f <(sed 's/^[0-9a-f]\{64\}  //' .delfin-approved.sha256) || true; } \
        | head -5 | tr -c '[:print:]\n' '?' | tr '\n' ' ')" || _extra="(the folder could not be listed)"
    if [ -n "$_extra" ]; then
        echo "ERROR: the job's folder holds files that were not approved (${_extra% }); the job does not run." >&2
        exit 3
    fi
fi

# ======================================================================
# Section 1: Configuration
# ======================================================================
MODE="${DELFIN_MODE:-auto}"
INP_FILE="${DELFIN_INP_FILE:-}"
# The run that goes before the main one (an MLIP pre-optimisation), or empty
# -- then nothing about this script changes.  See the header.
PRE_INP_FILE="${DELFIN_PRE_INP_FILE:-}"
OVERRIDE="${DELFIN_OVERRIDE:-}"
DISPLAY_JOB_NAME="${DELFIN_JOB_NAME:-${SLURM_JOB_NAME:-delfin_job}}"

export DELFIN_JOB_ID="${DELFIN_JOB_ID:-${SLURM_JOB_ID:-0}}"
export DELFIN_JOB_NAME="$DISPLAY_JOB_NAME"

STAGE_IO="${DELFIN_STAGE_IO:-1}"
SYNC_INTERVAL="${DELFIN_SYNC_INTERVAL:-900}"

# ======================================================================
# Section 2: PAL / SLURM sanity check
# ======================================================================
PAL_FROM_CONTROL=""
MAXCORE_FROM_CONTROL=""
CONTROL_PATH="${SLURM_SUBMIT_DIR:-$PWD}/CONTROL.txt"
if [ -f "$CONTROL_PATH" ]; then
    PAL_FROM_CONTROL="$(awk -F= '/^[[:space:]]*PAL[[:space:]]*=/ {gsub(/[^0-9]/,"",$2); print $2; exit}' "$CONTROL_PATH")"
    MAXCORE_FROM_CONTROL="$(awk -F= '/^[[:space:]]*maxcore[[:space:]]*=/ {gsub(/[^0-9]/,"",$2); print $2; exit}' "$CONTROL_PATH")"
fi

if [ -n "${SLURM_JOB_ID:-}" ]; then
    SLURM_TASKS="${SLURM_NTASKS:-1}"
    SLURM_CPT="${SLURM_CPUS_PER_TASK:-1}"
    if [ -n "$PAL_FROM_CONTROL" ]; then
        if [ "$SLURM_TASKS" -gt 1 ] && [ "$SLURM_CPT" -eq 1 ]; then
            echo "WARNING: SLURM allocation is --ntasks=${SLURM_TASKS} --cpus-per-task=${SLURM_CPT}."
            echo "         For ORCA stability, prefer --ntasks=1 --cpus-per-task=${PAL_FROM_CONTROL}."
        fi
        if [ "$SLURM_TASKS" -ne 1 ] && [ "$SLURM_CPT" -ne "$PAL_FROM_CONTROL" ]; then
            echo "WARNING: CONTROL.txt PAL=${PAL_FROM_CONTROL} but SLURM has ntasks=${SLURM_TASKS}, cpus-per-task=${SLURM_CPT}."
            if [ -n "$MAXCORE_FROM_CONTROL" ]; then
                echo "         Suggested: sbatch --ntasks=1 --cpus-per-task=${PAL_FROM_CONTROL} --mem=$((PAL_FROM_CONTROL * MAXCORE_FROM_CONTROL))M"
            fi
        fi
    fi
fi

# ======================================================================
# Section 3: Module loading (optional)
# ======================================================================
if [ -n "${DELFIN_MODULES:-}" ]; then
    module purge 2>/dev/null || true
    for _mod in $DELFIN_MODULES; do
        module load "$_mod" 2>/dev/null || echo "WARNING: Failed to load module $_mod"
    done
fi

# Initialize LD_LIBRARY_PATH if not set
export LD_LIBRARY_PATH="${LD_LIBRARY_PATH:-}"

# ======================================================================
# Section 4: Software base auto-detection (optional)
# ======================================================================
# Locate the base directory that contains delfin, orca, openmpi, etc.
# Set DELFIN_SOFTWARE_BASE explicitly or let the script search upwards.
SOFTWARE_BASE="${DELFIN_SOFTWARE_BASE:-}"
DELFIN_DIR=""
if [ -z "$SOFTWARE_BASE" ] && [ -n "${SLURM_SUBMIT_DIR:-}" ]; then
    _search_dir="$SLURM_SUBMIT_DIR"
    while [ "$_search_dir" != "/" ] && [ ! -d "$_search_dir/software/delfin" ]; do
        _search_dir="$(dirname "$_search_dir")"
    done
    if [ -d "$_search_dir/software/delfin" ]; then
        SOFTWARE_BASE="$_search_dir/software"
    fi
fi

if [ -n "$SOFTWARE_BASE" ]; then
    DELFIN_DIR="$SOFTWARE_BASE/delfin"
fi

# The submitting dashboard says where its checkout is. The upward search above
# only ever finds one laid out as <somewhere>/software/delfin.
if [ -n "${DELFIN_REPO:-}" ] && [ -f "${DELFIN_REPO}/pyproject.toml" ] && [ -d "${DELFIN_REPO}/delfin" ]; then
    DELFIN_DIR="$DELFIN_REPO"
fi

# Normalise SLURM scratch hints early. A submit from DELFIN's PC
# (delfin.remote.jobs) brings no TMPDIR of the login node -- one there need
# not exist here -- and names the node's own /tmp (DELFIN_TMP_FALLBACK) to
# take before the network /scratch below.
if [ -z "${TMPDIR:-}" ] && [ -n "${SLURM_TMPDIR:-}" ]; then
    export TMPDIR="$SLURM_TMPDIR"
fi
if { [ -z "${TMPDIR:-}" ] || [ ! -d "$TMPDIR" ]; } && [ -n "${DELFIN_TMP_FALLBACK:-}" ] \
        && [ -d "$DELFIN_TMP_FALLBACK" ] && [ -w "$DELFIN_TMP_FALLBACK" ]; then
    export TMPDIR="$DELFIN_TMP_FALLBACK"
fi
STAGE_BASE="${TMPDIR:-${BEEOND_MOUNTPOINT:-}}"

# ======================================================================
# Section 5: ORCA + OpenMPI staging to SSD (optional)
# ======================================================================
ORCA_LOCAL=""
OMPI_LOCAL=""
OMPI_HOME="${DELFIN_OMPI_HOME:-}"
ORCA_BASE="${DELFIN_ORCA_BASE:-}"

if [ -n "$SOFTWARE_BASE" ]; then
    [ -z "$OMPI_HOME" ] && [ -d "$SOFTWARE_BASE/openmpi-4.1.8" ] && OMPI_HOME="$SOFTWARE_BASE/openmpi-4.1.8"
    if [ -z "$ORCA_BASE" ]; then
        # Auto-detect ORCA directory
        for _candidate in "$SOFTWARE_BASE"/orca_*; do
            [ -d "$_candidate" ] && ORCA_BASE="$_candidate" && break
        done
    fi
fi

if [ "${DELFIN_STAGE_ORCA:-0}" = "1" ] && [ -n "${STAGE_BASE:-}" ] && [ -d "${STAGE_BASE}" ]; then
    if [ -n "$OMPI_HOME" ] && [ -d "$OMPI_HOME" ]; then
        OMPI_LOCAL="$STAGE_BASE/openmpi_${SLURM_JOB_ID}"
        echo "Staging OpenMPI to local SSD ($OMPI_LOCAL)..."
        cp -a "$OMPI_HOME" "$OMPI_LOCAL" && OMPI_HOME="$OMPI_LOCAL" \
            || echo "WARNING: OpenMPI staging failed, using HOME."
    fi
    if [ -n "$ORCA_BASE" ] && [ -d "$ORCA_BASE" ]; then
        ORCA_LOCAL="$STAGE_BASE/orca_${SLURM_JOB_ID}"
        echo "Staging ORCA to local SSD ($ORCA_LOCAL)..."
        cp -a "$ORCA_BASE" "$ORCA_LOCAL" && ORCA_BASE="$ORCA_LOCAL" \
            || echo "WARNING: ORCA staging failed, using HOME."
    fi
    [ -n "$OMPI_LOCAL" ] || [ -n "$ORCA_LOCAL" ] && echo "ORCA + OpenMPI staged to local SSD."
fi

if [ -n "$OMPI_HOME" ] && [ -d "$OMPI_HOME" ]; then
    echo "Using custom OpenMPI from $OMPI_HOME"
    # ${VAR:+:$VAR}: an empty LD_LIBRARY_PATH (set to "" above) must not
    # leave a trailing ":" -- the loader reads an empty entry as the job's
    # working directory, where ORCA runs.
    export PATH="$OMPI_HOME/bin${PATH:+:$PATH}"
    export LD_LIBRARY_PATH="$OMPI_HOME/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
fi

if [ -n "$ORCA_BASE" ] && [ -d "$ORCA_BASE" ]; then
    export PATH="$ORCA_BASE${PATH:+:$PATH}"
    export LD_LIBRARY_PATH="$ORCA_BASE${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
    export ORCA_DIR="$ORCA_BASE"
    export ORCA_PLOT="$ORCA_BASE/orca_plot"
    export DELFIN_ORCA_BASE="$ORCA_BASE"
fi

# ======================================================================
# Section 6: MPI configuration for ORCA stability
# ======================================================================
export OMPI_MCA_pml=ob1
export OMPI_MCA_btl=self,tcp,vader
# On kernels with kernel.yama.ptrace_scope>=1 (e.g. BwUniCluster3 sets =3),
# process_vm_readv() returns EPERM and OpenMPI's vader BTL spams stderr
# with "Read -1, expected N, errno = 1" for every failed CMA attempt
# (cosmetic — vader falls back to double-copy and the job still runs).
# Disable CMA so vader never tries it, and silence the unused-component warning.
export OMPI_MCA_btl_vader_single_copy_mechanism=none
export OMPI_MCA_btl_base_warn_component_unused=0
export OMPI_MCA_mpi_show_mca_params_file=0
export OMPI_MCA_mpi_yield_when_idle=1
export OMPI_MCA_coll_hcoll_enable=0
unset OMPI_MCA_btl_tcp_if_include 2>/dev/null || true
unset OMPI_MCA_btl_tcp_if_exclude 2>/dev/null || true
export OMPI_MCA_hwloc_base_binding_policy=none
export OMPI_MCA_rmaps_base_mapping_policy=core
export OMPI_MCA_rmaps_base_oversubscribe=true

# ======================================================================
# Section 7: Venv staging (optional)
# ======================================================================
# Python started from a venv on a network HOME makes tens of thousands of
# metadata calls per job (measured: ~150,000 getxattr). A tar is read as one
# file instead, and the venv then runs from the node-local disk.
#
# The tar is a cache, not an artifact: its name is a hash of what the venv
# holds, so it is rebuilt exactly when the venv changes. A hand-made
# delfin_venv.tar went on being unpacked for months after pip had put
# fifty-five new packages into the venv it was taken from, and nothing said so.

# What a venv holds, as a short hash. Only directory listings are read -- no
# stat, no file contents -- so asking costs next to nothing on HOME.
#
# A tree without pyvenv.cfg is an environment, not a venv (the xtb one), and
# its bin/ holds the executables themselves: replacing bin/xtb changes nothing
# a listing of site-packages would see, so such a tree's *contents* are hashed
# too -- every file under bin/, lib/ and share/, by name, size and mtime. Its
# tar would otherwise be reused for a tree it was not taken from, and a
# changed share/xtb/param_*.txt sits a directory deeper than one level, which
# is where that check used to stop. It is ~600 files for the xtb env, so the
# full depth costs nothing next to the tar it saves from being packed.
# A real venv (pyvenv.cfg present) keeps the listing-only key it always had.
venv_cache_key() {
    local venv="$1" site
    {
        readlink -f "$venv" 2>/dev/null || printf '%s\n' "$venv"
        if [ -f "$venv/pyvenv.cfg" ]; then
            cat "$venv/pyvenv.cfg" 2>/dev/null || true
        else
            printf '== no pyvenv.cfg\n'
            find "$venv/bin" "$venv/lib" "$venv/share" \
                -printf '%P %s %T@\n' 2>/dev/null | LC_ALL=C sort || true
        fi
        for site in "$venv"/lib/python3*/site-packages; do
            [ -d "$site" ] || continue
            printf '== %s\n' "${site#"$venv"/}"
            { ls -1 -f "$site" 2>/dev/null | grep -v -x -e '.' -e '..' -e '__pycache__' | LC_ALL=C sort; } || true
        done
    } | sha256sum | cut -c1-16
}

# The tar for the venv as it is now, packed once under a lock when there is
# none yet. Prints its path; every word of progress goes to stderr.
ensure_venv_tar() {
    local venv="$1" cache_dir key tar_path partial lock_opened=0
    cache_dir="${DELFIN_VENV_CACHE_DIR:-$HOME/.cache/delfin/venv}"
    key="$(venv_cache_key "$venv")"
    tar_path="$cache_dir/venv-$key.tar"
    mkdir -p "$cache_dir" || return 1
    if [ -f "$tar_path" ]; then
        printf '%s\n' "$tar_path"
        return 0
    fi
    if command -v flock >/dev/null 2>&1; then
        exec 8>"$cache_dir/.lock"
        flock 8
        lock_opened=1
    fi
    if [ ! -f "$tar_path" ]; then
        echo "Packing $venv into $tar_path (once per change of the venv)..." >&2
        partial="$tar_path.partial.${SLURM_JOB_ID:-$$}"
        # Exit 1 is GNU tar saying a file changed while it was read -- a byte
        # code cache written by some other python using this venv -- and the
        # archive is complete. Taking it as a failure left the job without a
        # staged venv. Only 2 and above are failures.
        local tar_rc=0
        tar -cf "$partial" --warning=no-file-changed -C "$(dirname "$venv")" "$(basename "$venv")" || tar_rc=$?
        if [ "$tar_rc" -le 1 ] && [ -s "$partial" ]; then
            mv -f "$partial" "$tar_path"
            # This one and the one before it stay: a job that started a moment
            # ago may still be unpacking that. Only the cache's own tars go.
            { ls -1t "$cache_dir"/venv-*.tar 2>/dev/null | tail -n +3 | while IFS= read -r old_tar; do
                rm -f "$old_tar"
            done; } || true
        else
            rm -f "$partial"
        fi
    fi
    if [ "$lock_opened" -eq 1 ]; then
        flock -u 8
        exec 8>&-
    fi
    [ -f "$tar_path" ] || return 1
    printf '%s\n' "$tar_path"
}

# Unpack a tree tar into the SSD and report it, with the same free-space
# check everywhere.
#
#   stage_tree_to_ssd SRC DST_NAME LABEL [CACHE_DIR] [TAR] [SAY] [FAIL_SAY] [FREE_TAIL]
#
# It prints its log and WARNING lines straight to stdout and hands the staged
# path back in the global STAGED_TREE_DST (empty on failure). It must NOT be
# called in $(...): its warnings would then be captured into the variable and
# thrown away, so a job that fell back to HOME would log nothing at all about
# why -- the very thing a free-space or tar failure has to be visible for.
#
# The DELFIN venv's own block goes through here too, so it sits above that
# block. Its job log is what users and tests read ("Unpacking venv tarball
# ...", "venv loaded from local SSD.", "... running the venv from X."), so
# the wording comes from the caller: SAY is printed before the tar is read
# and FAIL_SAY -- with the error -- only when something failed. Without them
# the function logs what the MLIP trees log.
stage_tree_to_ssd() {
    local src="$1" tar_path label="$3" kb_needed cache_dir dst
    local say="${6:-}" fail_say="${7:-}" free_tail="${8:-HOME}"
    STAGED_TREE_DST=""
    cache_dir="${4:-${DELFIN_VENV_CACHE_DIR:-$HOME/.cache/delfin/venv}}"
    if [ -n "${5:-}" ]; then
        tar_path="$5"
    else
        tar_path="$(DELFIN_VENV_CACHE_DIR=$cache_dir ensure_venv_tar "$src")" || tar_path=""
    fi
    if [ -z "$tar_path" ] || [ ! -f "$tar_path" ]; then
        if [ -n "$fail_say" ]; then
            echo "WARNING: ${fail_say}"
        fi
        return 1
    fi
    # A tar of kb K unpacks to about K, and the tar itself may still be
    # written under $STAGE_BASE by a concurrent job, so the room needed is
    # twice the tar -- the 2x rule a job's local disk has to meet.
    kb_needed=$(( $(stat -c %s "$tar_path" 2>/dev/null || echo 0) / 1024 * 2 ))
    local free_kb
    free_kb="$(df -Pk "$STAGE_BASE" 2>/dev/null | awk 'NR==2 {print $4}')"
    if [ -n "$free_kb" ] && [ "$free_kb" -lt "$kb_needed" ]; then
        echo "WARNING: $STAGE_BASE has ${free_kb} KB free and ${label} needs about ${kb_needed} KB; running it from ${free_tail}."
        return 1
    fi
    # After the free-space check: a job that falls back logs the warning and
    # not the "Unpacking ..." line before it, which would contradict it.
    if [ -n "$say" ]; then
        echo "$say"
    fi
    dst="$STAGE_BASE/$2"
    mkdir -p "$dst"
    if ! tar -xf "$tar_path" --strip-components=1 -C "$dst"; then
        rm -rf "$dst"
        if [ -n "$fail_say" ]; then
            echo "WARNING: ${fail_say}"
        fi
        return 1
    fi
    STAGED_TREE_DST="$dst"
    return 0
}

use_venv() {
    local venv="$1"
    if [ -f "$venv/bin/activate" ]; then
        source "$venv/bin/activate"
    fi
    # Set outright as well: an activate script names the path the venv was
    # created at, which is not where an unpacked copy lives.
    export VIRTUAL_ENV="$venv"
    export PATH="$venv/bin${PATH:+:$PATH}"
    unset PYTHONHOME 2>/dev/null || true
}

VENV_LOCAL=""
VENV_SRC=""
if [ -n "${DELFIN_VENV:-}" ] && [ -x "${DELFIN_VENV}/bin/python" ]; then
    VENV_SRC="$DELFIN_VENV"
elif [ -n "$DELFIN_DIR" ] && [ -x "$DELFIN_DIR/.venv/bin/python" ]; then
    VENV_SRC="$DELFIN_DIR/.venv"
fi

if [ "${DELFIN_STAGE_VENV:-1}" = "1" ] && [ -n "$VENV_SRC" ] && [ -n "${STAGE_BASE:-}" ] && [ -d "${STAGE_BASE}" ]; then
    VENV_TAR="${DELFIN_VENV_TAR:-}"
    if [ -z "$VENV_TAR" ]; then
        VENV_TAR="$(ensure_venv_tar "$VENV_SRC")" || VENV_TAR=""
    fi
    # The cache dir default is stage_tree_to_ssd's own, so the tars this job
    # already knows stay valid; only the tar itself may be handed in.
    #
    # Two sentences the job log must keep, because users and tests grep them:
    # "Unpacking venv tarball ..." before the work and one of the fallbacks
    # after it. "no venv tar could be packed" and "unpacking ... failed" are
    # different situations and stay different lines; only one is ever printed.
    #
    # Not `VENV_LOCAL="$(stage_tree_to_ssd ...)"`: inside a command
    # substitution the function's WARNING lines are captured and thrown away,
    # so a job that fell back to HOME would never say why. It prints to this
    # block's own stdout and returns the path in STAGED_TREE_DST.
    VENV_LOCAL=""
    if [ -n "$VENV_TAR" ] && [ -f "$VENV_TAR" ]; then
        stage_tree_to_ssd "$VENV_SRC" "delfin_venv_${SLURM_JOB_ID:-$$}" \
            "the venv" "${DELFIN_VENV_CACHE_DIR:-$HOME/.cache/delfin/venv}" "$VENV_TAR" \
            "Unpacking venv tarball to local SSD ($STAGE_BASE/delfin_venv_${SLURM_JOB_ID:-$$}) to minimise HOME I/O..." \
            "unpacking $VENV_TAR failed; running the venv from $VENV_SRC." "$VENV_SRC" || true
        # The guard keeps a stale destination from an earlier call out of this
        # one: STAGED_TREE_DST is only meaningful on a 0 return. It must also
        # be the tree this block asked for -- not the xtb env, not a source
        # tree -- so the two are compared rather than assumed equal.
        _venv_expect="$STAGE_BASE/delfin_venv_${SLURM_JOB_ID:-$$}"
        if [ "$STAGED_TREE_DST" = "$_venv_expect" ] && [ -d "$_venv_expect" ]; then
            VENV_LOCAL="$STAGE_BASE/delfin_venv_${SLURM_JOB_ID:-$$}"
        fi
        unset _venv_expect
    else
        echo "WARNING: no venv tar could be packed; running the venv from $VENV_SRC."
    fi
    if [ -n "$VENV_LOCAL" ]; then
        sed -i "s|$VENV_SRC|$VENV_LOCAL|g" "$VENV_LOCAL/bin/activate" 2>/dev/null || true
        use_venv "$VENV_LOCAL"
        echo "venv loaded from local SSD."
    fi
fi
if [ -z "$VENV_LOCAL" ] && [ -n "$VENV_SRC" ]; then
    echo "Using venv directly: $VENV_SRC"
    use_venv "$VENV_SRC"
fi

# ======================================================================
# Section 7b: MLIP tool staging to SSD (orca-mlips venv + xtb env)
# ======================================================================
# Every ExtOpt gradient starts orca-mlips from ~/mlip-envs/orca-mlips-venv
# and its xtb from ~/.delfin/qm_tools/.mamba_env/xtb -- both on HOME -- and
# reads tens of thousands of files there for each one (~31 M opens per
# job). Unpacking both once into the job's SSD takes HOME off the path of
# every gradient. The same gate, cache and free-space logic as the DELFIN
# venv above; a job whose inputs name no ProgExt/--xtb-cmd pays nothing.

# The job directory. Section 7b's gate reads the inputs and the CONTROL file
# there, and Section 11 (below) reads it again; both need the same value, so
# it is set here, before the first reader. Nothing between this line and
# Section 11 changes the working directory (checked: no `cd`, no `$PWD`),
# so `$PWD` still is the slurm submit directory here.
ORIGIN_DIR="${SLURM_SUBMIT_DIR:-$PWD}"

# One CONTROL value, whitespace around it trimmed, or "". `key = value` with
# spaces around the `=` parses in delfin/config.py:511-514 -- the key is
# stripped (:132) and so is the value (:514) -- so it has to parse here too.
# The `I` flag is GNU sed, which `stat -c` above already assumes.
control_value() {
    local file="$1" key="$2" value
    [ -f "$file" ] || return 0
    value="$(sed -n "s/^[[:space:]]*${key}[[:space:]]*=[[:space:]]*//Ip" "$file" | head -n 1 || true)"
    value="${value%"${value##*[![:space:]]}"}"
    printf '%s' "$value"
}

# Does any INP of this job mention $2? The pre-run INP may sit in a
# subdirectory of the job dir: Section 12b copies it to
# $RUN_DIR/$PRE_INP_FILE (:1083-1085), so the job dir copy is
# $ORIGIN_DIR/$PRE_INP_FILE, not $ORIGIN_DIR/*.inp.
job_inp_mentions() {
    local src_dir="$1" pattern="$2" inp origin
    origin="${ORIGIN_DIR:-$src_dir}"
    for inp in "$origin"/*.inp "$src_dir"/*.inp ${PRE_INP_FILE:+"$origin/$PRE_INP_FILE"}; do
        [ -f "$inp" ] || continue
        if grep -q -- "$pattern" "$inp" 2>/dev/null; then
            return 0
        fi
    done
    return 1
}

# Does this CONTROL start an orca-mlips run without any ProgExt in an input?
# Two keys do, and both are read the way the running code reads them:
#
# * global_opt_method=mlip:<backend> with GOAT on. delfin/xtb_crest.py:378-382
#   sends XTB_GOAT() to _xtb_goat_mlip (:242) exactly when
#   _global_opt_mlip_choice returns a choice, which it does when
#   _as_global_opt_method(config["global_opt_method"]) is non-empty
#   (:192-193); that helper returns "mlip:<plugin>" for every mlip: value
#   (delfin/common/control_validator.py:1141-1144). GOAT is on when
#   global_optimizer=GOAT -- delfin/config.py:349 sets the XTB_GOAT compat key
#   from it -- or, without that choice, the older XTB_GOAT=yes (:355), which
#   is also what delfin/mlp_tools/goat_gpu_submit.py:59-61 accepts.
# * mlp_preopt=<a backend> starts the MLP pre-optimisation.
#   delfin/workflows/pipeline.py:1495-1497 runs it for every value except
#   empty/none/no/off/false, so `yes` and `auto` count as well.
job_has_mlip_control() {
    local control="${1:-${ORIGIN_DIR:-.}/CONTROL.txt}" method goat backend
    method="$(control_value "$control" global_opt_method)"
    case "${method,,}" in
        mlip:?*)
            goat="$(control_value "$control" global_optimizer)"
            if [ "${goat^^}" != "GOAT" ]; then
                goat="$(control_value "$control" XTB_GOAT)"
            fi
            case "${goat,,}" in
                goat|yes|true|1|on) return 0 ;;
            esac
            ;;
    esac
    backend="$(control_value "$control" mlp_preopt)"
    case "${backend,,}" in
        ""|none|no|off|false) ;;
        *) return 0 ;;
    esac
    return 1
}

# The one gate of Section 7b: which trees this job needs, one per line.
# `mlips` for the orca-mlips venv, `xtb` for the xtb environment. An input
# naming ProgExt or --xtb-cmd opts in; an MLIP CONTROL starts both (GOAT and
# the pre-opt run an xtb as well); DELFIN_XTB_ENV names an xtb env outright.
# Nothing else is staged, so a plain DFT job pays nothing.
job_mlip_staged_trees() {
    local src_dir="$1" trees=""
    if job_inp_mentions "$src_dir" 'ProgExt "'; then
        trees="mlips"
    fi
    if job_inp_mentions "$src_dir" '--xtb-cmd '; then
        trees="$trees xtb"
    fi
    if job_has_mlip_control "$ORIGIN_DIR/CONTROL.txt"; then
        trees="mlips xtb"
    fi
    if [ -n "${DELFIN_XTB_ENV:-}" ]; then
        trees="$trees xtb"
    fi
    printf '%s\n' $trees
}

# The staging decision: which of the two trees this job needs, and why.
# Sets _mlips_wanted/_xtb_wanted (read by the staging block below) and logs
# the reason, so a real run's log says what the gate saw rather than leaving
# the reader to guess.
#
# The listing is joined onto ONE line before matching. As a word list
# (" mlips xtb ") each pattern below finds its tree; one tree per line
# (" mlips<NL>xtb ") matched neither, and a job needing both was logged as
# needing nothing -- the defect a real run found (job 9403825).
mlip_staging_decision() {
    local origin="${1:-${ORIGIN_DIR:-.}}" trees inp reason word
    # One line, one space between trees. job_mlip_staged_trees prints one tree
    # per line; joined here so the patterns below see word boundaries --
    # matching the raw output let "mlips<NL>xtb" match neither.
    trees=""
    for word in $(job_mlip_staged_trees "$origin"); do
        trees="${trees:+$trees }$word"
    done
    _mlips_wanted=0
    _xtb_wanted=0
    case " $trees " in *" mlips "*) _mlips_wanted=1 ;; esac
    case " $trees " in *" xtb "*) _xtb_wanted=1 ;; esac
    if [ "$_mlips_wanted" != "1" ] && [ "$_xtb_wanted" != "1" ]; then
        echo "Job uses no MLIP tools; no MLIP staging."
        return 0
    fi
    # Why: the input that carries a marker, else the CONTROL file, else the
    # environment variable that asked for it.
    reason=""
    for inp in "$origin"/*.inp ${PRE_INP_FILE:+"$origin/$PRE_INP_FILE"}; do
        [ -f "$inp" ] || continue
        if grep -q -- 'ProgExt "\|--xtb-cmd ' "$inp" 2>/dev/null; then
            reason="inputs: $(basename "$inp")"
            break
        fi
    done
    if [ -z "$reason" ] && [ -n "${DELFIN_XTB_ENV:-}" ]; then
        reason="DELFIN_XTB_ENV"
    fi
    if [ -z "$reason" ]; then
        reason="CONTROL.txt"
    fi
    echo "MLIP staging gate: $trees ($reason)"
}

# The map entries for the xtb binary an input may name, in both spellings: as
# given, and with its parent directory realpath'd (a symlinked qm_tools/bin).
# Only a symlink needs them; the binary's own tree is covered by the env's src
# entry. Prints nothing when there is nothing to add.
xtb_binary_map_entries() {
    local bin="$1" dst="$2" realparent name
    [ -n "$bin" ] && [ -n "$dst" ] && [ -L "$bin" ] || return 0
    printf '%s=>%s/bin/xtb;' "$bin" "$dst"
    realparent="$(readlink -f "$(dirname "$bin")" 2>/dev/null || true)"
    name="$(basename "$bin")"
    if [ -n "$realparent" ] && [ "$realparent/$name" != "$bin" ]; then
        printf '%s=>%s/bin/xtb;' "$realparent/$name" "$dst"
    fi
}

# Rewrite the shebang of the staged entry points: the source venv's bin/*
# scripts start with "#!<HOME venv>/bin/python", and ORCA runs them with
# that path again, undoing the whole staging. Only lines that name the
# staged source are touched.
#
# pip writes two shapes. A short interpreter path fits on the #! line; a long
# one (an env under $HOME, which is the case here) does not fit in the 127
# bytes a kernel accepts, so pip emits the /bin/sh polyglot instead:
#
#     #!/bin/sh
#     '''exec' <HOME venv>/bin/python "$0" "$@"
#     ' '''
#
# That exec line is the path the script actually runs with, so it is the one
# that has to move -- the #! line stays /bin/sh.
rewrite_mlips_shebangs() {
    local staged_venv="$1" src_venv="$2" script src_real
    src_real="$(readlink -f "$src_venv" 2>/dev/null || echo "$src_venv")"
    for script in "$staged_venv"/bin/*; do
        [ -f "$script" ] || continue
        head -c 2 "$script" 2>/dev/null | grep -q '#!' || continue
        if head -n 1 "$script" | grep -q '^#!'"$src_venv"; then
            sed -i "1s|^#!$src_venv|#!$staged_venv|" "$script" 2>/dev/null || true
        elif head -n 1 "$script" | grep -q '^#!'"$src_real"; then
            sed -i "1s|^#!$src_real|#!$staged_venv|" "$script" 2>/dev/null || true
        elif head -n 1 "$script" | grep -qx '#!/bin/sh'; then
            # The long-shebang form: rewrite the interpreter in the exec line,
            # whichever of the two spellings it carries. sed without -i, then
            # cmp before mv, so a script naming neither stays byte-identical
            # (and keeps its mode, which a rewrite must not cost it).
            #
            # Two sed runs, one per spelling, rather than one with `\|`
            # alternation: `|` is the delimiter here, so a `\|` inside the
            # pattern closes it early and the substitution silently never
            # matches -- the script would keep running from the source tree
            # with nothing in the log to say so.
            for _spelling in "$src_venv" "$src_real"; do
                head -n 2 "$script" | tail -n 1 \
                    | grep -q "^'''exec' ${_spelling}/bin/python " || continue
                # The cause is kept, not silenced: sed failing here means this
                # script keeps running from the source tree, which is precisely
                # what the long-shebang rewrite exists to prevent. `continue`
                # stays (one unreadable script must not abort the copy), but it
                # is no longer invisible.
                sed "2s|^'''exec' ${_spelling}/bin/python |'''exec' ${staged_venv}/bin/python |" \
                    "$script" > "$script.delfin-staged" 2>/dev/null || {
                        echo "WARNING: could not rewrite the long shebang of $(basename "$script"), it still runs from $src_venv."
                        rm -f "$script.delfin-staged" 2>/dev/null || true
                        continue
                    }
                if ! cmp -s "$script" "$script.delfin-staged" 2>/dev/null; then
                    # mv would replace the inode and take the executable bit
                    # with it, and a pip console script that cannot be run is
                    # no better than one pointing at HOME. Carry the mode over.
                    _mode="$(stat -c %a "$script" 2>/dev/null || echo 755)"
                    mv -f "$script.delfin-staged" "$script" 2>/dev/null || true
                    chmod "$_mode" "$script" 2>/dev/null || true
                    unset _mode
                fi
                rm -f "$script.delfin-staged" 2>/dev/null || true
            done
            unset _spelling
        fi
    done
}

# Rewrite the ProgExt / --xtb-cmd paths of INPs already in RUN_DIR: the
# pre-run input and anything copied in with the workspace copy. Sed on the
# two line shapes only -- `ProgExt "..."` and `--xtb-cmd ...` -- so nothing
# else in the input moves. Each staged src in the map is rewritten to its
# staged dst; an input naming neither stays byte-identical.
#
# It never touches a file that IS the user's: the same file reached through
# the origin directory, or any file with RUN_DIR == ORIGIN_DIR, is left alone
# with one line in the log. An input that came back carrying this job's
# staged paths would fail on resubmit, because the next job's map knows only
# the HOME source (maintainer review, point 1).
#
# What it did rewrite is written to the sync-exclude manifest, so the scratch
# copy -- which names a tree only this job has -- is not synced back over the
# original. The manifest is created here rather than at the sync, so it exists
# before the first periodic sync can read it; whether it is empty or not.
rewrite_inp_tool_paths() {
    local run_dir="$1" reason="${2:-}" inp py rel manifest
    # ${-} throughout: the manifest is a global set in Section 15, which runs
    # after Section 7b, and under `set -u` an unset one would abort the job.
    manifest="${SYNC_EXCLUDE_MANIFEST:-}"
    [ -n "$run_dir" ] || return 0
    # Same tree: RUN_DIR == ORIGIN_DIR is a job running from HOME (or with the
    # staging off), and there the file being rewritten IS the user's input.
    if [ -n "${ORIGIN_DIR:-}" ] && [ "$(readlink -f "$run_dir" 2>/dev/null || echo "$run_dir")" \
        = "$(readlink -f "$ORIGIN_DIR" 2>/dev/null || echo "$ORIGIN_DIR")" ]; then
        echo "MLIP inputs run from HOME${reason:+ ($reason)}; no input path is rewritten."
        return 0
    fi
    [ -n "${STAGED_MAP_TEXT:-}" ] || return 0
    if [ -n "$manifest" ]; then
        : >> "$manifest" 2>/dev/null || true
    fi
    # The job's own interpreter (resolved in Section 9, before this runs at
    # :2112). A bare python3 on the node may not be the venv that has delfin
    # importable, so the import is checked rather than assumed.
    for py in ${PYTHON_BIN:+"$PYTHON_BIN"} python3; do
        command -v "$py" >/dev/null 2>&1 || continue
        "$py" -c 'import delfin' >/dev/null 2>&1 || continue
        break
    done
    if ! command -v "$py" >/dev/null 2>&1 || ! "$py" -c 'import delfin' >/dev/null 2>&1; then
        echo "WARNING: no python that imports delfin; INP paths stay unstaged."
        return 0
    fi
    # Every file under RUN_DIR is a scratch copy, so every one of them is safe
    # to rewrite: right after the stage-in it is byte-identical to the user's
    # original, and the manifest below is what keeps it from syncing back over
    # that original. An "is this still the user's own file?" test on content
    # would therefore match on every staged input and rewrite none of them,
    # and ORCA would run orca-mlips from HOME again -- the exact thing the
    # staging exists to prevent. The one case where rewriting would hit the
    # user's own input is RUN_DIR == ORIGIN_DIR, and that returned above.
    #
    # The pre-run INP may sit in a subdirectory ($RUN_DIR/$PRE_INP_FILE). It is
    # also matched by the glob when it sits at the top level, so the seen-check
    # below keeps it from being rewritten twice and listed twice in the
    # manifest -- rsync would not care, but a "does this list look right?" read
    # of the manifest would.
    _seen_inp=""
    for inp in "$run_dir"/*.inp ${PRE_INP_FILE:+"$run_dir/$PRE_INP_FILE"}; do
        [ -f "$inp" ] || continue
        rel="${inp#"$run_dir"/}"
        case "|$_seen_inp|" in
            *"|$rel|"*) continue ;;
        esac
        _seen_inp="${_seen_inp:+${_seen_inp}|}${rel}"
        # N2: the manifest records what the rewrite changed, not what it
        # walked. An input naming none of this job's staged trees passes
        # through byte-identical; listing it would exclude a result the
        # sync never should. The staged_dirs come from the same map the
        # CLI applies, so the check cannot disagree with the rewrite.
        _hit=0
        _ifs_save=$IFS
        while IFS= read -r _d; do
            [ -n "$_d" ] || continue
            if grep -qF -e "$_d" -- "$inp" 2>/dev/null; then _hit=1; break; fi
        done < <(printf '%s\n' "$STAGED_MAP_TEXT" | tr ';' '\n' | sed 's/=>.*//; /\//!d')
        IFS=$_ifs_save
        DELFIN_STAGED_PATH_MAP="$STAGED_MAP_TEXT" "$py" -m delfin.common.rewrite_inp_tool_paths "$inp" \
            || echo "WARNING: rewriting $inp failed; it runs from HOME."
        if [ -n "$manifest" ] && [ "$_hit" = "1" ]; then
            printf '%s\n' "$rel" >> "$manifest" 2>/dev/null || true
        fi
    done
    unset _seen_inp
}

# An INP under ORIGIN_DIR that names this job's staged trees, mapped back to
# the source paths it was written from. An input DELFIN itself wrote during
# the job -- the MLIP-GOAT or builder input -- records ProgExt/--xtb-cmd, and
# syncing that back with a path only this job has makes it fail on resubmit.
# The staged INP copies of rewrite_inp_tool_paths are not among these: they
# are in SYNC_EXCLUDE_MANIFEST and never sync back at all.
#
# Called after every sync, so it covers what the minimal profile copied as
# well as the full one, and it is idempotent. In place, and a no-op without a
# map. A failure is one warning in the job log and never a failed job: the
# calculation is over by the time this runs, and losing its results over a
# path rewrite would be the worse trade.
unmap_inp_tool_paths() {
    local label="${1:-sync}" inp rel skip py excl d manifest
    local origin="${ORIGIN_DIR:-}"
    manifest="${SYNC_EXCLUDE_MANIFEST:-}"
    [ -n "$origin" ] && [ -d "$origin" ] || return 0
    # Only a job that staged a tree can have written a path that needs this.
    local staged_dirs=()
    [ -n "${MLIPS_VENV_LOCAL:-}" ] && staged_dirs+=("$MLIPS_VENV_LOCAL")
    [ -n "${XTB_ENV_LOCAL:-}" ] && staged_dirs+=("$XTB_ENV_LOCAL")
    [ "${#staged_dirs[@]}" -gt 0 ] || return 0
    local files=()
    while IFS= read -r inp; do
        [ -f "$inp" ] || continue
        # Cheap filter first: only a file naming a staged tree needs the CLI.
        local hit=0
        for d in "${staged_dirs[@]}"; do
            if grep -qF -e "$d" -- "$inp" 2>/dev/null; then hit=1; break; fi
        done
        [ "$hit" = "1" ] || continue
        rel="${inp#"$origin"/}"
        skip=0
        if [ -n "$manifest" ] && [ -s "$manifest" ]; then
            while IFS= read -r excl; do
                [ -n "$excl" ] && [ "$rel" = "$excl" ] && skip=1
            done < "$manifest"
        fi
        [ "$skip" = "1" ] && continue
        files+=("$inp")
    done < <(find "$origin" -type f -name '*.inp' 2>/dev/null)
    [ "${#files[@]}" -gt 0 ] || return 0
    # The same interpreter rewrite_inp_tool_paths uses, found the same way.
    for py in ${PYTHON_BIN:+"$PYTHON_BIN"} python3; do
        command -v "$py" >/dev/null 2>&1 || continue
        "$py" -c 'import delfin' >/dev/null 2>&1 || continue
        break
    done
    if ! command -v "$py" >/dev/null 2>&1 || ! "$py" -c 'import delfin' >/dev/null 2>&1; then
        echo "WARNING: no python that imports delfin; ${#files[@]} INP file(s) keep this job's staged paths."
        return 0
    fi
    DELFIN_STAGED_PATH_MAP="$STAGED_MAP_TEXT" "$py" -m delfin.common.rewrite_inp_tool_paths \
        --unmap "${files[@]}" \
        || echo "WARNING: reverse-mapping the tool paths of ${#files[@]} INP file(s) failed (${label}); they keep this job's staged paths."
}

MLIPS_VENV_LOCAL=""
XTB_ENV_LOCAL=""
STAGED_MAP_TEXT=""

if [ "${DELFIN_STAGE_VENV:-1}" = "1" ] && [ -n "${STAGE_BASE:-}" ] && [ -d "${STAGE_BASE}" ]; then
    # The orca-mlips venv: DELFIN_ORCA_MLIPS_VENV, else the directory of the
    # ProgExt binary the job's inputs name, else -- when a staged INP uses
    # ExtOpt at all -- the default HOME location of the plugin environment.
    MLIPS_VENV_SRC="${DELFIN_ORCA_MLIPS_VENV:-}"
    if [ -z "$MLIPS_VENV_SRC" ] && [ -n "$HOME" ]; then
        for _candidate in "$HOME/mlip-envs/orca-mlips-venv" "$HOME/mlip-envs/orca_mlips_venv"; do
            [ -d "$_candidate" ] && MLIPS_VENV_SRC="$_candidate" && break
        done
    fi
    # The gate: which trees the job needs, decided before anything is unpacked.
    mlip_staging_decision "$ORIGIN_DIR"
    if [ "$_mlips_wanted" = "1" ] && [ -n "$MLIPS_VENV_SRC" ] && [ -d "$MLIPS_VENV_SRC" ]; then
        stage_tree_to_ssd "$MLIPS_VENV_SRC" "delfin_mlips_venv_${SLURM_JOB_ID:-$$}" "the orca-mlips venv" "${DELFIN_VENV_CACHE_DIR:-$HOME/.cache/delfin/venv}/orca-mlips" || true
        _mlips_dst="$STAGED_TREE_DST"
        if [ -n "$_mlips_dst" ]; then
            rewrite_mlips_shebangs "$_mlips_dst" "$MLIPS_VENV_SRC"
            MLIPS_VENV_LOCAL="$_mlips_dst"
            echo "orca-mlips venv staged to local SSD: $_mlips_dst"
            _mlips_real="$(readlink -f "$MLIPS_VENV_SRC" 2>/dev/null || echo "$MLIPS_VENV_SRC")"
            STAGED_MAP_TEXT="${MLIPS_VENV_SRC}=>${_mlips_dst};"
            if [ "$_mlips_real" != "$MLIPS_VENV_SRC" ]; then
                STAGED_MAP_TEXT="${STAGED_MAP_TEXT}${_mlips_real}=>${_mlips_dst};"
            fi
        else
            echo "WARNING: orca-mlips venv staging failed; running it from $MLIPS_VENV_SRC."
        fi
    fi

    # The xtb environment: DELFIN_XTB_ENV, else the tree of the xtb DELFIN
    # itself resolves. Its RPATH is $ORIGIN-based, so the copy is relocatable
    # as a whole; share/xtb moves with it and XTBPATH names it the way
    # runtime_setup does.
    XTB_ENV_SRC="${DELFIN_XTB_ENV:-}"
    # The binary the env was found through, whatever the route: its symlink
    # spelling is what an INP may name (`--xtb-cmd ~/.delfin/qm_tools/bin/xtb`).
    #
    # SAME ORDER AS delfin/qm_runtime.py:_iter_tool_candidates (:371-400),
    # which is what "the xtb DELFIN resolves" means. It scans the qm_tools bin
    # directories first: the chosen root (DELFIN_QM_TOOLS_ROOT/DELFIN_QM_ROOT,
    # else the user's ~/.delfin/qm_tools when it holds anything, else the
    # packaged one), then the user's, then the packaged one. Only then
    # DELFIN_XTB_BINARY (qm_runtime:384-389 -- the generic
    # DELFIN_<NAME>_BINARY key), the active env, and last the PATH. Reading
    # them in another order staged one xtb while the job's own resolver chose
    # a different one.
    _xtb_bin=""
    for _xtb_root_candidate in \
        "${DELFIN_QM_TOOLS_ROOT:-}" "${DELFIN_QM_ROOT:-}" \
        "${HOME:+$HOME/.delfin/qm_tools}" "${DELFIN_DIR:+$DELFIN_DIR/delfin/qm_tools}"; do
        [ -n "$_xtb_root_candidate" ] || continue
        if [ -x "$_xtb_root_candidate/bin/xtb" ]; then
            _xtb_bin="$_xtb_root_candidate/bin/xtb"
            break
        fi
    done
    if [ -z "$_xtb_bin" ] && [ -n "${DELFIN_XTB_BINARY:-}" ] && [ -x "${DELFIN_XTB_BINARY}" ]; then
        _xtb_bin="$DELFIN_XTB_BINARY"
    fi
    if [ -z "$_xtb_bin" ] && command -v xtb >/dev/null 2>&1; then
        _xtb_bin="$(command -v xtb)"
    fi
    unset _xtb_root_candidate
    # The tree the resolved binary lives in, and the tree XTB_ENV_SRC names.
    # Both are computed HERE, before the branches below: _xtb_root was only
    # set inside "XTB_ENV_SRC is empty", and the XTBPATH decision further down
    # read it either way -- an unbound variable under `set -u` on exactly the
    # job that set DELFIN_XTB_ENV, i.e. a job killed over an environment check.
    _xtb_root=""
    if [ -n "$_xtb_bin" ]; then
        _xtb_real="$(readlink -f "$_xtb_bin" 2>/dev/null || echo "$_xtb_bin")"
        _xtb_root="$(dirname "$(dirname "$_xtb_real")")"
    fi
    _xtb_env_real="$(readlink -f "$XTB_ENV_SRC" 2>/dev/null || echo "$XTB_ENV_SRC")"
    if [ -z "$XTB_ENV_SRC" ] && [ "${_xtb_wanted:-0}" = "1" ] && [ -n "$_xtb_root" ]; then
        if [ -d "$_xtb_root/share/xtb" ]; then
            XTB_ENV_SRC="$_xtb_root"
            _xtb_env_real="$_xtb_root"
        fi
    fi
    if [ "$_xtb_wanted" = "1" ] && [ -n "$XTB_ENV_SRC" ] && [ -d "$XTB_ENV_SRC" ]; then
        stage_tree_to_ssd "$XTB_ENV_SRC" "delfin_xtb_env_${SLURM_JOB_ID:-$$}" "the xtb env" "${DELFIN_VENV_CACHE_DIR:-$HOME/.cache/delfin/venv}/xtb" || true
        _xtb_dst="$STAGED_TREE_DST"
        if [ -n "$_xtb_dst" ]; then
            XTB_ENV_LOCAL="$_xtb_dst"
            echo "xtb env staged to local SSD: $_xtb_dst"
            STAGED_MAP_TEXT="${STAGED_MAP_TEXT:+${STAGED_MAP_TEXT}}${XTB_ENV_SRC}=>${_xtb_dst};"
            if [ "$_xtb_env_real" != "$XTB_ENV_SRC" ]; then
                STAGED_MAP_TEXT="${STAGED_MAP_TEXT}${_xtb_env_real}=>${_xtb_dst};"
            fi
            # The symlink an input may name (qm_tools/bin/xtb), in both
            # spellings, the tail under dst being the staged bin/xtb.
            STAGED_MAP_TEXT="${STAGED_MAP_TEXT}$(xtb_binary_map_entries "$_xtb_bin" "$_xtb_dst")"
            # XTBPATH/XTBHOME are job-wide, so they are only set when BOTH hold:
            #  (1) the staged tree IS the one DELFIN resolves for xtb. A
            #      command -v xtb that is a different tree from the resolver's
            #      choice would point the param files at the wrong xtb.
            #  (2) the user's own XTBPATH is unset, or points into the source
            #      tree this job staged -- then it is the same install.
            # A user's XTBPATH pointing somewhere else is theirs: it is left
            # alone and the log says so, because an XTBPATH the user set for a
            # reason (custom parameters) must not be overridden job-wide.
            if [ -d "$_xtb_dst/share/xtb" ]; then
                # _xtb_root is the tree of the xtb DELFIN resolved, already
                # computed above; an empty XTBPATH counts as "ours".
                _xtb_xtbpath_ours=0
                case "${XTBPATH:-}" in
                    "") _xtb_xtbpath_ours=1 ;;
                    "$XTB_ENV_SRC/share/xtb"|"$XTB_ENV_SRC/share/xtb/"*) _xtb_xtbpath_ours=1 ;;
                    "$_xtb_env_real/share/xtb"|"$_xtb_env_real/share/xtb/"*) _xtb_xtbpath_ours=1 ;;
                esac
                if [ -z "$_xtb_root" ] || [ "$_xtb_root" != "$_xtb_env_real" ]; then
                    echo "XTBPATH left alone: DELFIN resolves xtb from ${_xtb_root:-nowhere}, not the staged $XTB_ENV_SRC."
                elif [ "$_xtb_xtbpath_ours" = "1" ]; then
                    export XTBPATH="$_xtb_dst/share/xtb"
                    export XTBHOME="$_xtb_dst"
                else
                    echo "XTBPATH left alone: it is set to ${XTBPATH} and does not point into $XTB_ENV_SRC."
                fi
                unset _xtb_xtbpath_ours
            fi
        else
            echo "WARNING: xtb env staging failed; running it from $XTB_ENV_SRC."
        fi
    fi

    # One mechanism for every MLIP INP: the job exports the map, and
    # remap_staged applies it where ProgExt and --xtb-cmd are written.
    if [ -n "$STAGED_MAP_TEXT" ]; then
        export DELFIN_STAGED_PATH_MAP="$STAGED_MAP_TEXT"
    fi
fi

# ======================================================================
# Section 8: Runtime wheel cache (optional)
# ======================================================================
RUNTIME_CACHE_DIR="${DELFIN_RUNTIME_CACHE_DIR:-${DELFIN_DIR:+$DELFIN_DIR/.runtime_cache}}"
RUNTIME_KEY=""
RUNTIME_BUILD_MODE=""
RUNTIME_WHEEL=""

if [ "${DELFIN_RUNTIME_CACHE:-0}" = "1" ] && [ -n "$DELFIN_DIR" ]; then

compute_runtime_tree_hash() {
    # What the wheel would be built from, by name, size and modification time.
    # Reading every file would be surer and costs a walk of the whole package
    # on a network HOME at the start of every job; this notices an edit, a new
    # file and a removed one, which is what a changed checkout looks like.
    local listing=""
    listing="$( {
        find "$DELFIN_DIR/delfin" -type f -name '*.py' -printf '%P %s %T@\n' 2>/dev/null
        find "$DELFIN_DIR" -maxdepth 1 -name 'pyproject.toml' -printf '%P %s %T@\n' 2>/dev/null
    } | LC_ALL=C sort )"
    [ -n "$listing" ] || return 0
    printf '%s' "$listing" | sha256sum | awk '{print $1}'
}

compute_runtime_dirty_hash() {
    {
        git -C "$DELFIN_DIR" diff --binary HEAD -- delfin pyproject.toml README.md 2>/dev/null || true
        while IFS= read -r rel_path; do
            [ -f "$DELFIN_DIR/$rel_path" ] || continue
            printf '=== %s ===\n' "$rel_path"
            cat "$DELFIN_DIR/$rel_path"
            printf '\n'
        done < <(git -C "$DELFIN_DIR" ls-files --others --exclude-standard -- delfin pyproject.toml README.md 2>/dev/null)
    } | sha256sum | awk '{print $1}'
}

detect_runtime_key() {
    local head=""
    local tree_state=""
    local dirty_hash=""
    local tree_hash=""

    if [ -d "$DELFIN_DIR/.git" ] && command -v git >/dev/null 2>&1; then
        head="$(git -C "$DELFIN_DIR" rev-parse --verify HEAD 2>/dev/null || true)"
        if [ -n "$head" ]; then
            tree_state="$(git -C "$DELFIN_DIR" status --porcelain=v1 --untracked-files=normal -- delfin pyproject.toml README.md 2>/dev/null || true)"
            if [ -z "$tree_state" ]; then
                RUNTIME_KEY="git-${head}"
                RUNTIME_BUILD_MODE="git-archive"
                return 0
            fi
            dirty_hash="$(compute_runtime_dirty_hash)"
            if [ -n "$dirty_hash" ]; then
                RUNTIME_KEY="worktree-${head}-${dirty_hash}"
                RUNTIME_BUILD_MODE="live-repo"
                return 0
            fi
        fi
    fi

    # No git here -- not installed, or not on the compute node.  The key still
    # has to follow the code: it names the cached wheel, and a key that stays
    # the same while DELFIN changes means every job keeps starting the version
    # that happened to be built first.
    tree_hash="$(compute_runtime_tree_hash)"
    if [ -n "$tree_hash" ]; then
        RUNTIME_KEY="tree-${tree_hash}"
    else
        RUNTIME_KEY="tree-default"
    fi
    RUNTIME_BUILD_MODE="live-repo"
}

build_runtime_context() {
    local build_dir="$1"
    mkdir -p "$build_dir"

    if [ "$RUNTIME_BUILD_MODE" = "git-archive" ]; then
        git -C "$DELFIN_DIR" archive --format=tar HEAD delfin pyproject.toml README.md | tar -xf - -C "$build_dir"
        return 0
    fi

    mkdir -p "$build_dir/delfin"
    cp -a "$DELFIN_DIR/delfin/." "$build_dir/delfin/"
    cp -a "$DELFIN_DIR/pyproject.toml" "$build_dir/"
    [ -f "$DELFIN_DIR/README.md" ] && cp -a "$DELFIN_DIR/README.md" "$build_dir/"
}

venv_can_build_a_wheel() {
    # The wheel is built with the job's own venv and without build isolation:
    # a compute node has no dependable way to a package index, so pip cannot
    # fetch what pyproject.toml asks for and uses what the venv has.  A venv
    # made with "python -m venv" has setuptools 65 and no "wheel" -- and
    # setuptools runs bdist_wheel by itself only from 70.1 on.  Without either,
    # the build ends in "error: invalid command 'bdist_wheel'".
    python - >/dev/null 2>&1 <<'PY'
import sys
from importlib.util import find_spec
try:
    from importlib.metadata import version
    have = tuple(int(part) for part in version("setuptools").split(".")[:2])
except Exception:
    have = (0, 0)
sys.exit(0 if find_spec("wheel") or have >= (70, 1) else 1)
PY
}

build_runtime_wheel_into() {
    local wheel_dir="$1"
    local build_dir="$2"

    if ! venv_can_build_a_wheel; then
        echo "This venv cannot build a wheel yet; adding the build tools..."
        python -m pip install --quiet --disable-pip-version-check \
            "setuptools>=77" wheel || true
    fi
    venv_can_build_a_wheel || return 1

    build_runtime_context "$build_dir"
    python -m pip wheel \
        --quiet \
        --no-build-isolation \
        --no-deps \
        --wheel-dir "$wheel_dir" \
        "$build_dir"
}

ensure_runtime_wheel() {
    local runtime_root=""
    local lock_fd_opened=0
    local stage_root=""
    local tmp_build_dir=""
    local tmp_wheel_dir=""
    local built_wheel=""

    if [ -n "$RUNTIME_WHEEL" ] && [ -f "$RUNTIME_WHEEL" ]; then
        return 0
    fi

    detect_runtime_key
    runtime_root="$RUNTIME_CACHE_DIR/$RUNTIME_KEY"
    mkdir -p "$runtime_root"

    if command -v flock >/dev/null 2>&1; then
        exec 9>"$runtime_root/.lock"
        flock 9
        lock_fd_opened=1
    fi

    RUNTIME_WHEEL="$(find "$runtime_root" -maxdepth 1 -type f -name 'delfin_complat-*.whl' | sort | tail -n 1)"
    if [ -n "$RUNTIME_WHEEL" ] && [ -f "$RUNTIME_WHEEL" ]; then
        [ "$lock_fd_opened" -eq 1 ] && { flock -u 9; exec 9>&-; }
        return 0
    fi

    echo "Building DELFIN runtime wheel cache for $RUNTIME_KEY..."
    stage_root="${STAGE_BASE:-$runtime_root}"
    tmp_build_dir="$stage_root/delfin_runtime_build_${SLURM_JOB_ID}_$$"
    tmp_wheel_dir="$stage_root/delfin_runtime_dist_${SLURM_JOB_ID}_$$"
    rm -rf "$tmp_build_dir" "$tmp_wheel_dir"
    mkdir -p "$tmp_build_dir" "$tmp_wheel_dir"

    built_wheel=""
    if build_runtime_wheel_into "$tmp_wheel_dir" "$tmp_build_dir"; then
        built_wheel="$(find "$tmp_wheel_dir" -maxdepth 1 -type f -name 'delfin_complat-*.whl' | sort | tail -n 1)"
    fi
    if [ -z "$built_wheel" ] || [ ! -f "$built_wheel" ]; then
        # The cache only saves start-up time.  A calculation must not be lost
        # over it, so the job runs from $DELFIN_DIR as it did before the cache.
        echo "WARNING: no runtime wheel could be built for $RUNTIME_KEY; running from $DELFIN_DIR instead."
        rm -rf "$tmp_build_dir" "$tmp_wheel_dir"
        [ "$lock_fd_opened" -eq 1 ] && { flock -u 9; exec 9>&-; }
        RUNTIME_WHEEL=""
        return 1
    fi

    mv "$built_wheel" "$runtime_root/"
    printf 'runtime_key=%s\nbuild_mode=%s\ncreated=%s\n' \
        "$RUNTIME_KEY" "$RUNTIME_BUILD_MODE" "$(date -Is)" > "$runtime_root/runtime.meta"
    rm -rf "$tmp_build_dir" "$tmp_wheel_dir"

    RUNTIME_WHEEL="$(find "$runtime_root" -maxdepth 1 -type f -name 'delfin_complat-*.whl' | sort | tail -n 1)"
    [ "$lock_fd_opened" -eq 1 ] && { flock -u 9; exec 9>&-; }
}

install_cached_runtime_wheel() {
    if [ -z "${VENV_LOCAL:-}" ] || [ ! -x "$VENV_LOCAL/bin/python" ]; then
        export DELFIN_RUNTIME_KEY="editable-home-fallback"
        echo "WARNING: Skipping runtime wheel overlay because no local venv is staged."
        return 0
    fi

    if ! ensure_runtime_wheel; then
        export DELFIN_RUNTIME_KEY="editable-home-fallback"
        return 0
    fi
    echo "Installing cached runtime wheel into local venv ($RUNTIME_KEY)..."
    "$VENV_LOCAL/bin/python" -m pip install \
        --quiet \
        --disable-pip-version-check \
        --no-deps \
        --force-reinstall \
        "$RUNTIME_WHEEL"
    export DELFIN_RUNTIME_KEY="$RUNTIME_KEY"
    echo "Using DELFIN runtime cache: $DELFIN_RUNTIME_KEY"
}

install_cached_runtime_wheel

fi  # end DELFIN_RUNTIME_CACHE block

# ======================================================================
# Section 9: Environment variables
# ======================================================================
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export DELFIN_ORCA_PROGRESS=0
export MPLBACKEND=Agg
export PYTHONDONTWRITEBYTECODE=1
export PYTHONNOUSERSITE=1
export PIP_DISABLE_PIP_VERSION_CHECK=1
export PIP_NO_INPUT=1

# Capture DELFIN git commit on the login/source side and pass it through
# so compute nodes (where the package is often installed without a .git
# tree, or git is missing from PATH) still log a meaningful commit hash
# instead of "unknown". User can override by exporting before sbatch.
if [ -z "${DELFIN_GIT_COMMIT:-}" ] && [ -n "${DELFIN_DIR:-}" ] && [ -d "$DELFIN_DIR/.git" ] && command -v git >/dev/null 2>&1; then
    _delfin_commit="$(git -C "$DELFIN_DIR" rev-parse --short HEAD 2>/dev/null || true)"
    if [ -n "$_delfin_commit" ]; then
        if ! git -C "$DELFIN_DIR" diff-index --quiet HEAD -- 2>/dev/null; then
            _delfin_commit="${_delfin_commit}-dirty"
        fi
        export DELFIN_GIT_COMMIT="$_delfin_commit"
    fi
    unset _delfin_commit
fi

# Redirect cache directories to SSD when available
if [ -n "${STAGE_BASE:-}" ] && [ -d "${STAGE_BASE}" ]; then
    export XDG_CACHE_HOME="${XDG_CACHE_HOME:-$STAGE_BASE/.cache_${SLURM_JOB_ID:-0}}"
    export MPLCONFIGDIR="${MPLCONFIGDIR:-$STAGE_BASE/.mplconfig_${SLURM_JOB_ID:-0}}"
    export PIP_CACHE_DIR="${PIP_CACHE_DIR:-$STAGE_BASE/.pip_${SLURM_JOB_ID:-0}}"
    mkdir -p "$XDG_CACHE_HOME" "$MPLCONFIGDIR" "$PIP_CACHE_DIR"
fi

# ======================================================================
# Section 10: Python binary detection
# ======================================================================
PYTHON_BIN="${DELFIN_PYTHON_BIN:-}"
# The staged copy first. An entry-point shebang still names the venv on HOME
# unless the runtime wheel overlay happened to rewrite it.
if [ -z "$PYTHON_BIN" ] && [ -n "${VENV_LOCAL:-}" ] && [ -x "$VENV_LOCAL/bin/python" ]; then
    PYTHON_BIN="$VENV_LOCAL/bin/python"
fi
if [ -z "$PYTHON_BIN" ]; then
    # Try the delfin entry-point shebang first
    _delfin_bin="$(command -v delfin 2>/dev/null || true)"
    if [ -n "$_delfin_bin" ] && [ -x "$_delfin_bin" ]; then
        _shebang="$(head -1 "$_delfin_bin" 2>/dev/null || true)"
        if [ "${_shebang#\#!}" != "$_shebang" ]; then
            _candidate="${_shebang#\#!}"
            _candidate="${_candidate%% *}"
            if [ "$_candidate" = "/usr/bin/env" ]; then
                _env_py="$(printf '%s\n' "${_shebang#\#!}" | awk '{print $2}')"
                [ -n "$_env_py" ] && _candidate="$(command -v "$_env_py" 2>/dev/null || true)"
            fi
            [ -n "$_candidate" ] && [ -x "$_candidate" ] && PYTHON_BIN="$_candidate"
        fi
    fi
fi
if [ -z "$PYTHON_BIN" ]; then
    if command -v python >/dev/null 2>&1; then
        PYTHON_BIN="$(command -v python)"
    elif command -v python3 >/dev/null 2>&1; then
        PYTHON_BIN="$(command -v python3)"
    else
        echo "ERROR: python/python3 not found in PATH." >&2
        exit 1
    fi
fi

# ======================================================================
# Section 11: Scratch directory setup
# ======================================================================
# Section 7b already set it (its gate reads the inputs there); re-asserted so
# Section 11 does not depend on that section having run.
ORIGIN_DIR="${ORIGIN_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"

if [ -n "${BEEOND_MOUNTPOINT:-}" ]; then
    export DELFIN_SCRATCH="$BEEOND_MOUNTPOINT/delfin_${SLURM_JOB_ID:-0}"
    export ORCA_TMPDIR="$BEEOND_MOUNTPOINT/orca_${SLURM_JOB_ID:-0}"
    echo "Using BeeOND (parallel SSD): $BEEOND_MOUNTPOINT (job-isolated: ${SLURM_JOB_ID:-0})"
elif [ -n "${TMPDIR:-}" ] && [ -d "${TMPDIR}" ]; then
    export DELFIN_SCRATCH="$TMPDIR/delfin_${SLURM_JOB_ID:-0}"
    export ORCA_TMPDIR="$TMPDIR/orca_${SLURM_JOB_ID:-0}"
    echo "Using local SSD (TMPDIR): $TMPDIR (job-isolated: ${SLURM_JOB_ID:-0})"
else
    export DELFIN_SCRATCH="/scratch/${USER:-$LOGNAME}/delfin_${SLURM_JOB_ID:-0}"
    export ORCA_TMPDIR="/scratch/${USER:-$LOGNAME}/orca_${SLURM_JOB_ID:-0}"
    echo "WARNING: Using /scratch (network filesystem) - consider using TMPDIR for better I/O"
fi

export ORCA_SCRDIR="$ORCA_TMPDIR"
export DELFIN_RUN_TOKEN="slurm_${SLURM_JOB_ID:-0}"

RUN_DIR="$DELFIN_SCRATCH/run"
mkdir -p "$RUN_DIR" "$ORCA_TMPDIR"

# ======================================================================
# Section 12: SLURM diagnostics
# ======================================================================
write_slurm_reason() {
    local out_file="$RUN_DIR/slurm_reason.txt"
    {
        echo "Timestamp: $(date)"
        echo "Job ID: ${SLURM_JOB_ID:-unknown}"
        echo "Node: ${SLURM_JOB_NODELIST:-unknown}"
        if command -v scontrol >/dev/null 2>&1 && [ -n "${SLURM_JOB_ID:-}" ]; then
            scontrol show job "$SLURM_JOB_ID" 2>/dev/null | tr ' ' '\n' | grep -E 'JobId=|JobName=|State=|Reason=|TimeLimit=|RunTime=|TimeMin=|StartTime=|EndTime=' || true
        fi
        if command -v sacct >/dev/null 2>&1 && [ -n "${SLURM_JOB_ID:-}" ]; then
            sacct -j "$SLURM_JOB_ID" --format=JobID,JobName%30,State,ExitCode,Elapsed,Timelimit,ReqMem,MaxRSS,NodeList,Reason -P 2>/dev/null || true
        fi
    } > "$out_file" 2>/dev/null || true
}

write_slurm_reason

# ======================================================================
# Section 13: Auto-detect mode
# ======================================================================
if [ "$MODE" = "auto" ]; then
    if [ -f "$ORIGIN_DIR/CONTROL.txt" ] && [ -f "$ORIGIN_DIR/input.txt" ]; then
        MODE="delfin"
        echo "Auto-detected mode: DELFIN (CONTROL.txt + input.txt found)"
    elif ls "$ORIGIN_DIR"/*.inp 1>/dev/null 2>&1; then
        MODE="orca"
        echo "Auto-detected mode: ORCA (*.inp files found)"
    else
        echo "ERROR: No valid input files found in $ORIGIN_DIR"
        echo "       Expected: CONTROL.txt + input.txt (DELFIN) or *.inp (ORCA)"
        exit 1
    fi
fi
export DELFIN_MODE="$MODE"
export DELFIN_INP_FILE="$INP_FILE"
# The wrapper runs the pre-input itself (Section 19b), from the shell
# variable PRE_INP_FILE.  local_runner must NOT see it: it would run the
# pre-input a second time before the main input.
unset DELFIN_PRE_INP_FILE
export DELFIN_OVERRIDE="${OVERRIDE}"
export DELFIN_XYZ_FILE="${DELFIN_XYZ_FILE:-}"

# ======================================================================
# Section 14: Workspace copy to scratch
# ======================================================================
copy_workspace_to_scratch() {
    local copy_profile="${1:-full}"
    local manifest_file="$DELFIN_SCRATCH/.fresh_inputs.txt"
    local staged_count=0
    echo "Copying files to scratch (profile: ${copy_profile})..."

    if [ "$copy_profile" = "fresh" ]; then
        : > "$manifest_file"
        if [ -f "$ORIGIN_DIR/CONTROL.txt" ]; then
            printf '%s\n' "CONTROL.txt" >> "$manifest_file"
            input_entry="$(awk -F= '
                /^[[:space:]]*input_file[[:space:]]*=/ {
                    gsub(/^[[:space:]]+|[[:space:]]+$/, "", $2)
                    print $2
                    exit
                }
            ' "$ORIGIN_DIR/CONTROL.txt")"
            input_entry="${input_entry:-input.txt}"
            if [[ "$input_entry" = /* ]]; then
                echo "Fresh staging fallback: CONTROL.txt references absolute input_file '$input_entry'."
                staged_count=0
            else
                printf '%s\n' "$input_entry" >> "$manifest_file"
            fi
        fi
        for optional_file in input.txt input.xyz start.txt co2.xyz; do
            [ -e "$ORIGIN_DIR/$optional_file" ] && printf '%s\n' "$optional_file" >> "$manifest_file"
        done
        # The MLIP pre-optimisation input and the files its `* xyzfile` names.
        # A missing geometry file is NOT an error: the main input reads
        # <base>_mlip.xyz, which the pre-run writes and nothing has written
        # yet, so testing for it would refuse to stage a job that is fine.
        # Control.txt's own input_file is already in the manifest above, so a
        # fresh ORCA job keeps staging what it staged before.
        if [ -n "${PRE_INP_FILE:-}" ]; then
            printf '%s\n' "$PRE_INP_FILE" >> "$manifest_file"
            while IFS= read -r _dep; do
                [ -n "$_dep" ] || continue
                case "$_dep" in
                    /*) continue ;;
                esac
                [ -e "$ORIGIN_DIR/$_dep" ] && printf '%s\n' "$_dep" >> "$manifest_file"
            done < <(awk '
                tolower($1) == "*" && tolower($2) == "xyzfile" { print $5 }
            ' "$ORIGIN_DIR/$PRE_INP_FILE" 2>/dev/null || true)
            unset _dep
        fi
        awk 'NF && !seen[$0]++' "$manifest_file" > "${manifest_file}.tmp" && mv "${manifest_file}.tmp" "$manifest_file"

        if [ -s "$manifest_file" ]; then
            while IFS= read -r rel_path; do
                [ -e "$ORIGIN_DIR/$rel_path" ] || continue
                mkdir -p "$RUN_DIR/$(dirname "$rel_path")"
                cp -a "$ORIGIN_DIR/$rel_path" "$RUN_DIR/$rel_path"
                staged_count=$((staged_count + 1))
            done < "$manifest_file"
        fi

        if [ -n "${DELFIN_XYZ_FILE:-}" ] && [ -f "$DELFIN_XYZ_FILE" ]; then
            cp -a "$DELFIN_XYZ_FILE" "$RUN_DIR/$(basename "$DELFIN_XYZ_FILE")"
        fi

        if [ "$staged_count" -gt 0 ]; then
            echo "Staged ${staged_count} explicit input paths to scratch."
        else
            echo "Falling back to rsync fresh profile because no safe explicit input set was found."
            rsync -a \
                --exclude='.git/' --exclude='.venv/' --exclude='__pycache__/' \
                --exclude='.ipynb_checkpoints/' --exclude='.orca_iso*' \
                --exclude='delfin_*.out' --exclude='delfin_*.err' \
                --exclude='*.out' --exclude='*.gbw' --exclude='*.hess' \
                --exclude='*.cube' --exclude='*.densitiesinfo' \
                --exclude='*.property.txt' --exclude='*.png' --exclude='*.svg' \
                --exclude='*.pdf' --exclude='*.docx' --exclude='*.json' \
                --exclude='*.fprint' --exclude='*.tmp' \
                --exclude='*_OCCUPIER/' --exclude='ESD/' --exclude='builder/' \
                "$ORIGIN_DIR"/ "$RUN_DIR"/ 2>/dev/null || true
        fi
    else
        rsync -a \
            --exclude='.git/' --exclude='.venv/' --exclude='__pycache__/' \
            --exclude='.ipynb_checkpoints/' --exclude='.orca_iso*' \
            "$ORIGIN_DIR"/ "$RUN_DIR"/ 2>/dev/null || true
    fi

    # The full profile's rsync keeps everything, but the pre-input's own
    # geometry file may legitimately not exist yet (the pre-run writes it),
    # so it is copied only when there is something to copy.
    if [ -n "${PRE_INP_FILE:-}" ] && [ -f "$ORIGIN_DIR/$PRE_INP_FILE" ]; then
        mkdir -p "$RUN_DIR/$(dirname "$PRE_INP_FILE")"
        cp -a "$ORIGIN_DIR/$PRE_INP_FILE" "$RUN_DIR/$PRE_INP_FILE"
    fi
}

# Fresh DELFIN/BUILD/CO2 runs only need current inputs; recalc and raw ORCA
# runs keep the full workspace copy because they may depend on existing outputs.
COPY_PROFILE="full"
case "$MODE" in
    delfin|build|hyperpol_xtb|tadf_xtb|censo_anmr|delfin-co2-chain)
        COPY_PROFILE="fresh"
        ;;
esac
# The CPU job after an MLIP GOAT's GPU job (delfin/workflows/gpu_stage.py)
# starts from what that job left: start.txt, its marker and the GOAT folder.
if [ "${DELFIN_WORKFLOW_STAGE:-}" = "after-global-opt" ]; then
    COPY_PROFILE="full"
fi

if [ "$STAGE_IO" = "1" ] && [ -d "$RUN_DIR" ]; then
    copy_workspace_to_scratch "$COPY_PROFILE"
    rm -f "$RUN_DIR"/delfin_*.out "$RUN_DIR"/delfin_*.err 2>/dev/null || true
else
    # No staging — run directly in origin dir
    RUN_DIR="$ORIGIN_DIR"
fi

cd "$RUN_DIR"

# ======================================================================
# Section 15: Result sync helpers
# ======================================================================
rescue_iso_files() {
    [ -d "$RUN_DIR" ] || return 0
    while IFS= read -r -d '' iso_dir; do
        parent_dir="$(dirname "$iso_dir")"
        find "$iso_dir" -maxdepth 1 -type f | while IFS= read -r f; do
            fname="$(basename "$f")"
            if [[ "$fname" == *.inp ]]; then
                cp -n "$f" "$parent_dir/" 2>/dev/null || true
            else
                cp -f "$f" "$parent_dir/" 2>/dev/null || true
            fi
        done
    done < <(find "$RUN_DIR" -name '.orca_iso*' -type d -print0 2>/dev/null)
}

purge_xtb_goat_out_files() {
    [ -d "$RUN_DIR" ] || return 0
    find "$RUN_DIR" -type f -name 'XTB_GOAT.goat.*.out' -delete 2>/dev/null || true
}

SYNC_STAMP_MINIMAL="$DELFIN_SCRATCH/.last_result_sync.minimal"
# RUN_DIR-relative names that must never be synced back: the INP copies
# rewrite_inp_tool_paths staged for ORCA. They name a tree that exists only
# for this job, so the user's original would come back unusable (review,
# point 1). Written by that function, read by every sync profile -- minimal
# and full -- so the order relative to SYNC_STAMP_MINIMAL cannot matter.
SYNC_EXCLUDE_MANIFEST="$DELFIN_SCRATCH/.sync_exclude.txt"

# The manifest as rsync options: one --exclude per name, printed one argument
# per line so the caller reads it into an array and a name holding a space
# survives. --exclude is anchored at the transfer root, so "pre/mlip.inp" and
# "mlip.inp" are different patterns; a directory name keeps its subtree out
# as well. Prints nothing when nothing is excluded.
#
# ${VAR:-} rather than $VAR: this function is also reached from a shell slice
# that carries it without the Section 15 assignment above, and the template
# runs under `set -u`.
sync_exclude_rsync_args() {
    local excl manifest="${SYNC_EXCLUDE_MANIFEST:-}"
    [ -n "$manifest" ] && [ -s "$manifest" ] || return 0
    while IFS= read -r excl; do
        [ -n "$excl" ] || continue
        printf '%s\n' "--exclude=/${excl}"
    done < "$manifest"
}

collect_sync_results() {
    local list_file="$1"
    local profile="${2:-full}"
    local stamp_path=""

    # Disable pipefail inside this function: find may encounter vanishing
    # files (ORCA MPI cleanup) and return non-zero, which with set -eo
    # pipefail would abort the entire script before the final sync runs.
    set +o pipefail 2>/dev/null || true

    case "$profile" in
        minimal)
            stamp_path="$SYNC_STAMP_MINIMAL"
            # .hess/.opt/.engrad are small but are what lets a killed job be
            # resumed instead of restarted: ORCA reads them back for numerical
            # Hessian and geometry-optimisation restarts. They therefore belong
            # in the periodic profile, not only in the final backup.
            #
            # GOAT's per-worker intermediates (XTB_GOAT.goat.<iter>.<worker>.*)
            # are created and deleted continuously while GOAT runs, so listing
            # them here means rsync is regularly handed files that no longer
            # exist by the time it reaches them. They stay in the full profile,
            # so the finished run still contains them.
            local find_filter=(
                \( -type f -o -type l \)
                ! -path '*/.orca_iso*/*'
                ! -path '*/__pycache__/*'
                ! -path '*/.ipynb_checkpoints/*'
                ! -name '*.tmp' ! -name '*.pyc' ! -name '*.pyo'
                ! -name 'XTB_GOAT.goat.*'
                \( -name '*.out' -o -name '*.err' -o -name '*.log' -o -name '*.json'
                   -o -name '*.txt' -o -name '*.xyz' -o -name '*.inp' -o -name '*.png'
                   -o -name '*.svg' -o -name '*.pdf' -o -name '*.docx' -o -name '*.csv'
                   -o -name '*.dat' -o -name '*.hess' -o -name '*.opt'
                   -o -name '*.engrad' \)
            )
            if [ -f "$stamp_path" ]; then
                find "$RUN_DIR" "${find_filter[@]}" -newer "$stamp_path" -printf '%P\n' 2>/dev/null | sort -u > "$list_file" || true
            else
                find "$RUN_DIR" "${find_filter[@]}" -printf '%P\n' 2>/dev/null | sort -u > "$list_file" || true
            fi
            ;;
        *)
            find "$RUN_DIR" \
                \( -type f -o -type l \) \
                ! -path '*/.orca_iso*/*' \
                ! -path '*/__pycache__/*' \
                ! -path '*/.ipynb_checkpoints/*' \
                ! -name '*.tmp' ! -name '*.pyc' ! -name '*.pyo' \
                ! -name 'XTB_GOAT.goat.*.out' \
                -printf '%P\n' 2>/dev/null | sort -u > "$list_file" || true
            ;;
    esac

    set -o pipefail 2>/dev/null || true
}

# A 60 h run syncs every 15 min, so an unconditional line per sync buries the
# job log under hundreds of identical "Copied N result files" entries and any
# real message with it. Collapse consecutive identical lines into a count and
# flush that count as soon as something different needs saying.
_SAY_LAST=""
_SAY_REPEATS=0

flush_repeats() {
    if [ "$_SAY_REPEATS" -gt 0 ]; then
        echo "  (previous line repeated ${_SAY_REPEATS}x)"
        _SAY_REPEATS=0
    fi
}

say_once() {
    local msg="$1"
    if [ "$msg" = "$_SAY_LAST" ]; then
        _SAY_REPEATS=$((_SAY_REPEATS + 1))
        return 0
    fi
    flush_repeats
    echo "$msg"
    _SAY_LAST="$msg"
}

sync_results_back() {
    local sync_label="${1:-sync}"
    local sync_profile="${2:-full}"
    local list_file="$DELFIN_SCRATCH/.sync_files.txt"
    local file_count

    if [ "$RUN_DIR" = "$ORIGIN_DIR" ]; then
        # A job that runs from HOME (DELFIN_STAGE_IO=0) has nothing to copy --
        # but it can still have written inputs that carry this job's staged
        # paths: Section 7b stages the tools whenever STAGE_VENV=1 and exports
        # DELFIN_STAGED_PATH_MAP regardless of STAGE_IO, so XTB_GOAT.inp and
        # the builder inputs in ORIGIN_DIR name delfin_*_<jobid> trees. The
        # unmap below the rsync is never reached from here; it runs at the
        # job-ending syncs only, so the periodic ones never walk ORIGIN_DIR
        # (point 3), and at the end of the job every input is mapped back.
        case "$sync_label" in
            job-end|final-backup|pre-input-failed|preemptive-walltime|signal-*)
                unmap_inp_tool_paths "$sync_label" ;;
            *) return 0 ;;
        esac
        return 0
    fi
    if [ ! -d "$RUN_DIR" ]; then
        echo "WARNING: RUN_DIR not found, nothing to copy."
        return 0
    fi

    purge_xtb_goat_out_files
    [ "$sync_profile" = "full" ] && rescue_iso_files
    collect_sync_results "$list_file" "$sync_profile"

    # The staged INP copies stay here: they name a tree only this job has, and
    # syncing one over the user's input would hand back a file that fails on
    # resubmit. Applied to EVERY profile, so it cannot depend on whether the
    # minimal stamp exists yet.
    local exclude_args=()
    while IFS= read -r _excl_arg; do
        [ -n "$_excl_arg" ] && exclude_args+=("$_excl_arg")
    done < <(sync_exclude_rsync_args)

    if [ ! -s "$list_file" ]; then
        say_once "No updated result files to copy (${sync_label})."
        [ "$sync_profile" = "minimal" ] && touch "$SYNC_STAMP_MINIMAL" 2>/dev/null || true
        return 0
    fi

    file_count="$(wc -l < "$list_file" 2>/dev/null || echo 0)"

    # Capture rsync exit code + stderr so silent failures (e.g. disk full
    # on $HOME, NFS hiccup, permission error) are visible in delfin_*.out
    # instead of pretending the sync succeeded.
    local rsync_err
    rsync_err="$(mktemp 2>/dev/null || echo /tmp/delfin_rsync_err.$$)"
    local rsync_rc=0
    rsync -a "${exclude_args[@]}" --files-from="$list_file" "$RUN_DIR"/ "$ORIGIN_DIR"/ 2>"$rsync_err" \
        || rsync_rc=$?

    [ "$sync_profile" = "minimal" ] && touch "$SYNC_STAMP_MINIMAL" 2>/dev/null || true

    # Exit code 24 means "some source files vanished before they could be
    # transferred". Running ORCA/GOAT/xTB workers delete their own scratch
    # files constantly, so a file listed a moment earlier being gone by the
    # time rsync reaches it is expected, not a failure — the next sync picks
    # up whatever replaced it. Reporting it as a warning trained the eye to
    # ignore sync warnings, which is exactly the wrong reflex for code 23.
    if [ "$rsync_rc" -eq 24 ]; then
        rsync_rc=0
    fi

    if [ "$rsync_rc" -eq 0 ]; then
        say_once "Copied ${file_count} result files (${sync_label}, profile=${sync_profile})."
    else
        flush_repeats
        echo "WARNING: rsync exited with code ${rsync_rc} during ${sync_label} sync."
        echo "WARNING: ${file_count} files were scheduled; some may be missing in ${ORIGIN_DIR}."
        if [ -s "$rsync_err" ]; then
            echo "rsync stderr (first 5 lines):"
            head -n 5 "$rsync_err" | sed 's/^/  | /'
        fi
        # Quick sanity check: report free space on destination so the
        # user immediately sees if the home filesystem filled up.
        local free_gb
        free_gb="$(df -BG "$ORIGIN_DIR" 2>/dev/null | awk 'NR==2 {print $4}')"
        [ -n "$free_gb" ] && echo "  | Free on $ORIGIN_DIR: ${free_gb}"
    fi
    rm -f "$rsync_err" 2>/dev/null || true

    # After the copy, never before it: it looks at what is now in ORIGIN_DIR.
    # The files just synced that name this job's staged trees (the MLIP-GOAT
    # or builder input) are mapped back to their source paths here, so what
    # the user keeps names a path that still exists in the next job. The
    # job-ending syncs only (point 3): a periodic sync runs every few
    # minutes, and a full walk over ORIGIN_DIR per sync costs the job more
    # than it buys -- the inputs it would map back are not final until the
    # job ends, so the map-back waits for the same labels the HOME path
    # already returns early for.
    case "$sync_label" in
        job-end|final-backup|pre-input-failed|preemptive-walltime|signal-*)
            unmap_inp_tool_paths "$sync_label" ;;
        *) ;;
    esac
}

# ======================================================================
# Section 16: Periodic sync + signal handling
# ======================================================================
_DELFIN_PID=""
PERIODIC_COPY_PID=""
FINAL_BACKUP_PID=""

_slurm_field() {
    scontrol show job "${SLURM_JOB_ID:-0}" 2>/dev/null \
        | grep -oP "\\b$1=\\K\\S+" | head -1 || echo ""
}

_hms_to_seconds() {
    awk -F'[-:]' '{
        if (NF==4) print $1*86400 + $2*3600 + $3*60 + $4
        else if (NF==3) print $1*3600 + $2*60 + $3
        else if (NF==2) print $1*60 + $2
        else print 0
    }' <<< "$1"
}

# Seconds left before SLURM kills us, or empty when that cannot be determined
# (no scontrol, unlimited walltime, local run).
get_remaining_seconds() {
    local limit runtime
    limit="$(_slurm_field TimeLimit)"
    runtime="$(_slurm_field RunTime)"
    if [ -z "$limit" ] || [ "$limit" = "UNLIMITED" ] || [ -z "$runtime" ]; then
        echo ""
        return
    fi
    local limit_s runtime_s
    limit_s="$(_hms_to_seconds "$limit")"
    runtime_s="$(_hms_to_seconds "$runtime")"
    if [ "$limit_s" -le 0 ]; then echo ""; return; fi
    echo $(( limit_s - runtime_s ))
}

# Hand the deadline to DELFIN as an absolute epoch. The scheduler needs to know
# how much time is left before it commits to a job that cannot finish in it, and
# an absolute stamp stays correct however long the process has been running. It
# is a fallback only: DELFIN asks SLURM directly first, and this covers the case
# where scontrol/squeue are not reachable from the compute node.
_DELFIN_REMAINING_AT_START="$(get_remaining_seconds)"
if [ -n "$_DELFIN_REMAINING_AT_START" ]; then
    export DELFIN_JOB_END_EPOCH=$(( $(date +%s) + _DELFIN_REMAINING_AT_START ))
fi

# One compact line per ORCA output that moved since the last heartbeat, so the
# job log shows what the run is actually doing. Without this the only evidence
# of 60 h of work was a repeated "Copied N result files", which cannot
# distinguish a converging optimisation from one that has been stuck on the
# same gradient for a hundred cycles.
progress_heartbeat() {
    [ -d "$RUN_DIR" ] || return 0
    local remaining_s remaining_txt="unknown"
    remaining_s="$(get_remaining_seconds)"
    if [ -n "$remaining_s" ]; then
        remaining_txt="$((remaining_s / 3600))h $((remaining_s % 3600 / 60))m"
    fi

    local state_file="${DELFIN_SCRATCH:-/tmp}/.delfin_progress_state"
    local new_state="${state_file}.new"
    : > "$new_state"

    local reported=0 out rel line kind counter grad total
    while IFS= read -r out; do
        rel="${out#$RUN_DIR/}"
        line="$(tail -c 200000 "$out" 2>/dev/null | awk '
            match($0, /GEOMETRY OPTIMIZATION CYCLE +[0-9]+/) {
                s = substr($0, RSTART, RLENGTH); sub(/.* /, "", s); cycle = s
            }
            match($0, /MAX gradient +[0-9.eE+-]+/) {
                s = substr($0, RSTART, RLENGTH); sub(/.* /, "", s); grad = s
            }
            match($0, /displaced geometry +[0-9]+ +\(of +[0-9]+\)/) {
                s = substr($0, RSTART, RLENGTH)
                gsub(/[^0-9 ]/, " ", s); n = split(s, p, " ")
                disp = p[1]; tot = p[n]
            }
            match($0, /SCF CONVERGED AFTER +[0-9]+ +CYCLES/) {
                s = substr($0, RSTART, RLENGTH); gsub(/[^0-9]/, "", s); scf = s
            }
            END {
                # kind|counter|gradient|total — parsed by the caller below.
                if (disp != "")       printf "hessian|%s|-|%s", disp, tot
                else if (cycle != "") printf "opt|%s|%s|-", cycle, (grad == "" ? "-" : grad)
                else if (scf != "")   printf "scf|%s|-|-", scf
            }')"
        [ -z "$line" ] && continue

        IFS='|' read -r kind counter grad total <<< "$line"

        local prev prev_counter="" prev_grad="" prev_stall=0 prev_time=""
        prev="$(grep -F -m1 "$(printf '%s\t' "$rel")" "$state_file" 2>/dev/null || true)"
        if [ -n "$prev" ]; then
            IFS=$'\t' read -r _ _ prev_counter prev_grad prev_stall prev_time <<< "$prev"
        fi
        [ -z "$prev_stall" ] && prev_stall=0

        local human note="" stall="$prev_stall"
        case "$kind" in
            hessian) human="Hessian ${counter}/${total}" ;;
            opt)     human="opt cycle ${counter}, MAX grad ${grad}" ;;
            scf)     human="SCF converged (${counter} cycles)" ;;
        esac

        # An optimisation whose gradient no longer moves while the cycle count
        # keeps climbing is not converging slowly, it is stuck: one archived
        # job spent ~100 cycles on an unchanged MAX gradient of 0.0250 against
        # a 0.0003 tolerance and would never have finished at any walltime.
        if [ "$kind" = "opt" ] && [ -n "$prev_counter" ] \
           && [ "$counter" -gt "$prev_counter" ] 2>/dev/null \
           && [ "$grad" = "$prev_grad" ] && [ "$grad" != "-" ]; then
            stall=$((prev_stall + 1))
            if [ "$stall" -ge 2 ]; then
                note="  <-- STALLED: gradient unchanged over $((counter - prev_counter)) more cycles"
            fi
        elif [ "$kind" = "opt" ]; then
            stall=0
        fi

        # For a numerical Hessian the total is known from the first line, so
        # once two heartbeats are in the rate is measurable and the finish can
        # be projected against the walltime that is actually left.
        if [ "$kind" = "hessian" ] && [ -n "$prev_counter" ] && [ -n "$remaining_s" ] \
           && [ "$counter" -gt "$prev_counter" ] 2>/dev/null && [ -n "$prev_time" ]; then
            local now elapsed done_now eta
            now="$(date +%s)"
            elapsed=$((now - prev_time))
            done_now=$((counter - prev_counter))
            if [ "$elapsed" -gt 0 ] && [ "$done_now" -gt 0 ]; then
                eta=$(( (total - counter) * elapsed / done_now ))
                human="${human}, ~$((eta / 3600))h left at current rate"
                if [ "$eta" -gt "$remaining_s" ]; then
                    note="  <-- WILL NOT FINISH: needs ~$((eta / 3600))h, walltime has ${remaining_txt}"
                fi
            fi
        fi

        printf '%s\t%s\t%s\t%s\t%s\t%s\n' \
            "$rel" "$kind" "$counter" "$grad" "$stall" "$(date +%s)" >> "$new_state"

        if [ "$reported" -eq 0 ]; then
            flush_repeats
            echo "[progress] $(date '+%F %T')  walltime left: ${remaining_txt}"
            reported=1
        fi
        echo "[progress]   ${rel}: ${human}${note}"
    done < <(find "$RUN_DIR" -type f -name '*.out' \
                 ! -name 'delfin_*.out' ! -name 'XTB_GOAT.goat.*' \
                 -newermt "-$((SYNC_INTERVAL + 60)) seconds" 2>/dev/null | sort)

    mv -f "$new_state" "$state_file" 2>/dev/null || true
    [ "$reported" -eq 1 ] && _SAY_LAST=""
    return 0
}

# A node that removes a running job's scratch. Seen 2026-12-06 on several
# compute nodes: the job's node-local scratch vanished minutes into the run,
# and the run then failed with errors that point at DELFIN or ORCA ("No
# module named delfin", a missing library, getcwd failing). The job script
# removes its scratch only after the run's end, so a run directory missing
# before that was removed by something else. Says so once per shell.
_SCRATCH_LOST_SAID=0
report_lost_scratch() {
    [ "$RUN_DIR" = "$ORIGIN_DIR" ] && return 0
    [ -d "$RUN_DIR" ] && return 0
    [ "$_SCRATCH_LOST_SAID" = 1 ] && return 0
    _SCRATCH_LOST_SAID=1
    echo "[wrapper] $(date '+%Y-%m-%d %H:%M:%S') The job's scratch directory is gone: $RUN_DIR"
    echo "[wrapper] Node ${SLURMD_NODENAME:-${SLURM_JOB_NODELIST:-unknown}} removed it while the job ran; the job did not."
    echo "[wrapper] Errors from here on follow from the missing files, not from the input."
    echo "[wrapper] Resubmit; if it happens again, report the node to the cluster support."
    return 0
}

periodic_copy() {
    sleep 60
    # Rescue ORCA isolated-dir files first so the .out header (and any
    # partial SCF iterations) is visible in /calc/ even before ORCA finishes.
    # Without this, S0.out only appears at preemptive-walltime sync or job
    # end — invisible during the run, lost entirely if ORCA crashes early.
    [ -d "$RUN_DIR" ] && rescue_iso_files
    [ -d "$RUN_DIR" ] && sync_results_back "initial-60s" "minimal"
    while true; do
        sleep "${SYNC_INTERVAL}"
        [ -d "$RUN_DIR" ] && rescue_iso_files
        [ -d "$RUN_DIR" ] && sync_results_back "periodic" "minimal"
        report_lost_scratch
        progress_heartbeat
    done
}

periodic_copy &
PERIODIC_COPY_PID=$!

get_walltime_seconds() {
    local timelimit
    timelimit=$(scontrol show job "${SLURM_JOB_ID:-0}" 2>/dev/null | grep -oP '\bTimeLimit=\K\S+' | head -1 || echo "")
    if [ -z "$timelimit" ] || [ "$timelimit" = "UNLIMITED" ]; then
        echo "0"
        return
    fi
    echo "$timelimit" | awk -F'[-:]' '{
        if (NF==4) print $1*86400 + $2*3600 + $3*60 + $4
        else if (NF==3) print $1*3600 + $2*60 + $3
        else if (NF==2) print $1*60 + $2
        else print 0
    }'
}

SAFETY_MARGIN=600
schedule_final_backup() {
    local walltime_sec
    walltime_sec=$(get_walltime_seconds)
    if [ "$walltime_sec" -le "$SAFETY_MARGIN" ]; then
        return
    fi
    local wait_time=$((walltime_sec - SAFETY_MARGIN))
    echo "Scheduled final backup in $((wait_time / 3600))h $((wait_time % 3600 / 60))m (10 min before timeout)"
    sleep "$wait_time"
    echo ""
    echo "========================================"
    echo "Final backup before timeout: $(date)"
    echo "========================================"
    [ -d "$RUN_DIR" ] && sync_results_back "final-backup" "full"
    echo "Final backup completed."
}

schedule_final_backup &
FINAL_BACKUP_PID=$!

stop_background_tasks() {
    [ -n "${PERIODIC_COPY_PID:-}" ] && kill "$PERIODIC_COPY_PID" 2>/dev/null || true
    [ -n "${FINAL_BACKUP_PID:-}" ] && kill "$FINAL_BACKUP_PID" 2>/dev/null || true
}

# The GPU job of a run sent as a GPU job and a CPU job
# (delfin/workflows/gpu_stage.py) ends at its time limit before GOAT
# finished: no GLOBAL_OPT_STAGE.json, and the workflow job after it never
# starts. Say why and what to change.
report_unfinished_global_opt() {
    [ "${DELFIN_WORKFLOW_STAGE:-}" = "global-opt" ] || return 0
    [ -f "$RUN_DIR/GLOBAL_OPT_STAGE.json" ] && return 0
    local limit
    limit="$(scontrol show job "${SLURM_JOB_ID:-0}" 2>/dev/null | grep -oP '\bTimeLimit=\K\S+' | head -1)"
    echo ""
    echo "GOAT did not finish in this GPU job (time limit ${limit:-unknown}); the workflow job after it will not start."
    echo "Set global_opt_time_limit in CONTROL.txt to a longer limit (for example 02:00:00) and submit again."
    echo "Longer limits leave out the short GPU partitions and may wait longer for a GPU."
    return 0
}

cleanup() {
    set +e
    local signal_name="${1:-UNKNOWN}"
    echo ""
    echo "========================================"
    echo "Caught $signal_name signal, running cleanup..."
    echo "========================================"

    # Stop DELFIN process if running
    if [ -n "$_DELFIN_PID" ]; then
        kill -TERM -- -"$_DELFIN_PID" 2>/dev/null || kill -TERM "$_DELFIN_PID" 2>/dev/null || true
        wait "$_DELFIN_PID" 2>/dev/null || true
    fi

    cd "$RUN_DIR" 2>/dev/null && delfin --cleanup 2>/dev/null || true
    write_slurm_reason
    report_unfinished_global_opt

    echo "Copying results back to $ORIGIN_DIR..."
    sync_results_back "signal-${signal_name}" "full"

    rm -rf "$DELFIN_SCRATCH" "$ORCA_TMPDIR" "${VENV_LOCAL:-}" "${ORCA_LOCAL:-}" "${OMPI_LOCAL:-}" "${MLIPS_VENV_LOCAL:-}" "${XTB_ENV_LOCAL:-}" 2>/dev/null || true
    echo "Cleanup completed at $(date)"
    exit 1
}

handle_early_warning() {
    set +e
    _WAIT_INTERRUPTED=1
    echo ""
    echo "[warning] Approaching walltime -- performing preemptive sync..."
    [ -d "$RUN_DIR" ] && sync_results_back "preemptive-walltime" "full"
    echo "[warning] Preemptive sync done."
}

trap 'stop_background_tasks' EXIT
trap 'cleanup SIGTERM' SIGTERM
trap 'cleanup SIGINT' SIGINT
trap 'cleanup SIGHUP' SIGHUP
trap 'handle_early_warning' SIGUSR1

# ======================================================================
# Section 17: xtb4stda home configuration (optional)
# ======================================================================
configure_local_xtb4stda_home() {
    local stage_base="${STAGE_BASE:-}"
    if [ -z "$stage_base" ] || [ ! -d "$stage_base" ]; then return 0; fi
    local short_link="$stage_base/xtb4stda_${SLURM_JOB_ID:-0}"
    local target=""
    target="$("$PYTHON_BIN" - <<'PY' 2>/dev/null
from pathlib import Path
from delfin.qm_runtime import get_qm_tools_root
root = Path(get_qm_tools_root())
target = root / "share" / "xtb4stda"
print(target.resolve() if target.exists() else "")
PY
)"
    if [ -n "$target" ] && [ -d "$target" ]; then
        rm -f "$short_link"
        ln -s "$target" "$short_link" 2>/dev/null || true
        if [ -L "$short_link" ] || [ -d "$short_link" ]; then
            export XTB4STDAHOME="$short_link"
        fi
    fi
}

configure_local_xtb4stda_home

# ======================================================================
# Section 18: NMR post-processing fallback
# ======================================================================
_postprocess_nmr_if_needed() {
    # Must always return 0 — called after ORCA, set -e would otherwise
    # propagate any non-zero exit (e.g. from grep) and kill the wrapper
    # before the final sync and completion marker.
    if [ "${DELFIN_MODE:-}" != "orca" ]; then return 0; fi
    local inp_file="${DELFIN_INP_FILE:-}"
    if [ -z "$inp_file" ]; then
        inp_file="$(find . -maxdepth 1 -type f -name '*.inp' | sort | head -n 1)"
        inp_file="${inp_file#./}"
    fi
    if [ -z "$inp_file" ] || [ ! -f "$inp_file" ]; then return 0; fi
    if ! grep -qi 'EPRNMR' "$inp_file"; then return 0; fi

    local stem="${inp_file%.inp}"
    local out_file="${stem}.out"
    local png_file="NMR_${stem}.png"
    if [ ! -f "$out_file" ]; then return 0; fi
    if [ -f "$png_file" ]; then return 0; fi

    echo "[nmr] Missing ${png_file}; running fallback NMR report generation"
    "$PYTHON_BIN" -m delfin.cli_nmr_report "$out_file" --table || \
        echo "[nmr] WARNING: fallback NMR report generation failed"
    return 0
}

# ======================================================================
# Section 18b: the run that goes before the main one (MLIP pre-opt)
# ======================================================================
# ORCA mode only, and only when DELFIN_PRE_INP_FILE names something.  The
# pre-input runs exactly as the main input does: same binary, same MPI
# environment (this process's), same output naming <pre stem>.out, same
# working directory.  Its geometry is the whole reason the main input exists,
# so a failed pre-run stops the job before the main input is started.
#
# Judged the way the main run is judged by local_runner: a non-zero exit, or
# no 'ORCA TERMINATED NORMALLY' in the last part of the .out.  A killed ORCA
# can exit 0 without having finished, so the marker is the real check.
_run_pre_input_if_any() {
    if [ "${DELFIN_MODE:-}" != "orca" ]; then return 0; fi
    if [ -z "${PRE_INP_FILE:-}" ]; then return 0; fi

    local pre_inp="$PRE_INP_FILE"
    if [ ! -f "$pre_inp" ]; then
        echo "[pre] ERROR: DELFIN_PRE_INP_FILE names '$pre_inp', which does not exist."
        return 1
    fi
    local stem="${pre_inp%.inp}"
    local pre_out="${stem}.out"
    local orca_bin
    orca_bin="$(command -v orca || true)"
    if [ -z "$orca_bin" ]; then
        echo "[pre] ERROR: ORCA executable not found, so '$pre_inp' cannot be started."
        return 1
    fi

    echo "========================================"
    echo "[pre] MLIP pre-optimisation: $pre_inp -> $pre_out"
    echo "[pre] The main input ($INP_FILE) starts only if this run succeeds."
    echo "========================================"

    # The Hessian an OptTS pre-input reads.  ORCA makes none for an external
    # gradient, and asking it for a numerical one is 3N displacement gradients
    # -- and one model server per displacement under %pal (SLURM 9409533).
    # So the model computes it here, once, before ORCA starts.  The module
    # still decides from the input whether there is anything to do; this grep
    # only keeps a plain Opt from starting Python for nothing.  It follows the
    # module's own reading of the keyword ('inhess' then 'read', either case,
    # '=' or spaces between) rather than anchoring the line, because the block
    # is also written as one line: '%geom inhess read InHessName "x" end'.
    local reads_hessian=0
    if grep -qiE 'inhess[[:space:]=]+read' "$pre_inp"; then
        reads_hessian=1
    fi
    if [ "$reads_hessian" -eq 1 ]; then
        local hess_rc=0
        "$PYTHON_BIN" -m delfin.mlp_tools.mlip_hessian before "$pre_inp" || hess_rc=$?
        if [ "$hess_rc" -ne 0 ]; then
            echo "[pre] ERROR: the initial Hessian for '$pre_inp' could not be made"
            echo "[pre]        (exit $hess_rc). ORCA needs it as input and would abort."
            echo "[pre] The main input $INP_FILE was NOT started."
            return 1
        fi
    fi

    local pre_rc=0
    "$orca_bin" "$pre_inp" > "$pre_out" 2>&1 || pre_rc=$?

    local terminated=0
    if [ -f "$pre_out" ] && tail -c 8192 "$pre_out" 2>/dev/null \
            | grep -q 'ORCA TERMINATED NORMALLY'; then
        terminated=1
    fi
    if [ "$pre_rc" -ne 0 ] || [ "$terminated" -ne 1 ]; then
        echo "[pre] ERROR: the MLIP pre-optimisation FAILED (exit $pre_rc,"
        echo "[pre]        'ORCA TERMINATED NORMALLY' $( [ "$terminated" -eq 1 ] && echo found || echo missing ) in $pre_out)."
        echo "[pre] The main input $INP_FILE was NOT started: it reads the"
        echo "[pre] geometry this run was to produce."
        return 1
    fi
    echo "[pre] MLIP pre-optimisation finished; starting the main input."

    # The Hessian the main input reads, at the geometry the MLIP run just
    # wrote.  After the marker check, never before: a failed pre-run wrote no
    # .xyz, so there is nothing to differentiate and this must not be reached.
    # Same condition as above: without 'inhess read' there is no second file.
    if [ "$reads_hessian" -eq 1 ]; then
        local after_rc=0
        "$PYTHON_BIN" -m delfin.mlp_tools.mlip_hessian after "$pre_inp" || after_rc=$?
        if [ "$after_rc" -ne 0 ]; then
            echo "[pre] ERROR: the Hessian at the MLIP geometry could not be made"
            echo "[pre]        (exit $after_rc). The main input $INP_FILE reads it and"
            echo "[pre]        would abort, so it was NOT started."
            return 1
        fi
    fi
    return 0
}

# ======================================================================
# Section 19: Job banner
# ======================================================================
echo "========================================"
echo "DELFIN Job - $DISPLAY_JOB_NAME"
echo "Mode: $MODE"
echo "========================================"
echo "Job ID:      ${SLURM_JOB_ID:-$DELFIN_JOB_ID}"
echo "Node:        ${SLURM_JOB_NODELIST:-$(hostname)}"
echo "CPUs:        ${SLURM_CPUS_PER_TASK:-$(nproc)}"
echo "Memory:      ${SLURM_MEM_PER_NODE:-unknown} MB"
TIME_LIMIT="${SLURM_TIMELIMIT:-}"
if [ -z "$TIME_LIMIT" ] && [ -n "${SLURM_JOB_ID:-}" ] && command -v scontrol >/dev/null 2>&1; then
    TIME_LIMIT="$(scontrol show job "$SLURM_JOB_ID" 2>/dev/null | grep -oP '\bTimeLimit=\K\S+' | head -1 || echo "")"
fi
echo "Time Limit:  ${TIME_LIMIT:-unknown}"
echo "Submit Dir:  $ORIGIN_DIR"
echo "Scratch:     $DELFIN_SCRATCH"
echo "Started:     $(date)"
[ -n "$INP_FILE" ] && echo "Input File:  $INP_FILE"
echo "========================================"
echo ""

if command -v mpirun >/dev/null 2>&1; then
    echo "OpenMPI: $(which mpirun)"
    mpirun --version 2>&1 | head -1 || echo "MPI check failed"
    echo ""
fi

orca_path=$(command -v orca || true)
echo "ORCA: ${orca_path:-not found}"
[ -n "$orca_path" ] && { orca --version 2>&1 | head -5 || true; }
echo ""

_DELFIN_VER="$(delfin --version 2>&1 || echo 'unknown')"
[ -n "${DELFIN_RUNTIME_KEY:-}" ] && _DELFIN_VER="$_DELFIN_VER ($DELFIN_RUNTIME_KEY)"
echo "DELFIN Version: $_DELFIN_VER"
echo ""

purge_xtb_goat_out_files
touch "$SYNC_STAMP_MINIMAL" 2>/dev/null || true

# ======================================================================
# Section 19b: the pre-run, if the job has one
# ======================================================================
# `set -e` is ON here, so the call is guarded: _run_pre_input_if_any returns
# non-zero for a failed pre-run and that must not kill the wrapper before the
# results are synced back and the completion marker is written -- the same
# reason the main run's exit code is handled below rather than left to `set -e`.
# The pre-run input names the HOME ProgExt/--xtb-cmd as written; the staged
# copies are what keep ORCA's ExtOpt off HOME, so the rewrite runs before it.
# A job that runs from HOME (DELFIN_STAGE_IO=0) has no staging and nothing to
# rewrite.
if [ "${STAGE_IO:-1}" = "1" ]; then
    rewrite_inp_tool_paths "$RUN_DIR"
else
    rewrite_inp_tool_paths "$RUN_DIR" "DELFIN_STAGE_IO=0"
fi
if _run_pre_input_if_any; then
    :
else
    _PRE_RC=$?
    echo ""
    echo "========================================"
    echo "MLIP pre-optimisation FAILED (exit $_PRE_RC) -- the main input was not started."
    echo "Job finished: $(date)"
    echo "========================================"
    # Results come back the way they do after a failed main run: the pre-run's
    # own .out/.xyz/.hess are what explains the failure, so they have to reach
    # the job directory.  Everything here is best-effort, as in the failure
    # paths above.
    sync_results_back "pre-input-failed" "full" || true
    rm -rf "$DELFIN_SCRATCH" "$ORCA_TMPDIR" "${VENV_LOCAL:-}" "${ORCA_LOCAL:-}" "${OMPI_LOCAL:-}" "${MLIPS_VENV_LOCAL:-}" "${XTB_ENV_LOCAL:-}" 2>/dev/null || true
    echo "DELFIN WRAPPER COMPLETED (exit $_PRE_RC)"
    exit "$_PRE_RC"
fi

# ======================================================================
# Section 20: Run DELFIN (always via local_runner.py)
# ======================================================================
_JOB_START_EPOCH=$(date +%s)

# Ensure Python stdout/stderr are line-buffered so output is visible
# immediately in delfin_*.out even when stdout is not a TTY (SLURM).
export PYTHONUNBUFFERED=1

echo "[wrapper] Starting local_runner (PID will follow)..."
"$PYTHON_BIN" -m delfin.dashboard.local_runner &
_DELFIN_PID=$!
echo "[wrapper] local_runner PID: $_DELFIN_PID"

# Disable set -e for the wait + post-job cleanup: a failed ORCA run
# must NOT cause the wrapper itself to exit before the final sync and
# completion marker. Any non-zero EXIT_CODE is propagated via exit at
# the very end of the script.
set +e
# A trapped signal ends `wait` at once with 128+signal, whether or not
# local_runner still runs: the walltime warning (USR1, handle_early_warning)
# did, and the wrapper then cleaned up the scratch under a running ORCA -- it
# failed minutes before its time limit with exit 138. The handler marks the
# interruption; `wait` is asked again, and returns local_runner's own exit
# status, also when it ended while the handler ran.
while true; do
    _WAIT_INTERRUPTED=0
    wait "$_DELFIN_PID"
    EXIT_CODE=$?
    [ "$_WAIT_INTERRUPTED" = 1 ] || break
done
if [ "$EXIT_CODE" -ne 0 ]; then
    echo "[wrapper] local_runner exited with code $EXIT_CODE"
fi

_JOB_END_EPOCH=$(date +%s)
_JOB_ELAPSED=$(( _JOB_END_EPOCH - _JOB_START_EPOCH ))

echo ""
echo "========================================"
echo "Job finished: $(date)"
echo "Exit Code:   $EXIT_CODE"
echo "Elapsed:     $(printf '%02d:%02d:%02d' $((_JOB_ELAPSED/3600)) $(((_JOB_ELAPSED%3600)/60)) $((_JOB_ELAPSED%60)))"
echo "========================================"

if [ "$EXIT_CODE" -eq 0 ]; then
    _postprocess_nmr_if_needed
fi

report_lost_scratch

# Final result sync
sync_results_back "job-end" "full"

# Cleanup scratch and staged binaries
rm -rf "$DELFIN_SCRATCH" "$ORCA_TMPDIR" "${VENV_LOCAL:-}" "${ORCA_LOCAL:-}" "${OMPI_LOCAL:-}" "${MLIPS_VENV_LOCAL:-}" "${XTB_ENV_LOCAL:-}" 2>/dev/null || true

# Completion marker — if this line is missing in delfin_*.out, the
# wrapper script itself crashed (DELFIN bug, not an ORCA problem).
echo "DELFIN WRAPPER COMPLETED (exit $EXIT_CODE)"

exit $EXIT_CODE
