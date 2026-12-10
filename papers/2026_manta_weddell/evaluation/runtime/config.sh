# config.sh -- settings of the fair runtime measurement (LAUFZEIT_MESSUNG, prepared 15.11.2026; 16.11.2026 switched to
# the paper forms of Nachtrag 4/5: rx_one_v3b.py, mas_one_v3.py, mc_one_v3b.py, 144 calib systems with TMC211295).
# Sourced by slurm/laufzeit.sbatch, prep/*.sh and smoke/smoke.sh.  Every value that decides WHAT is measured
# lives here; the job prints this file into its log and copies it into the results.
# shellcheck shell=bash disable=SC2034

# ---- cluster (bwUniCluster 3.0, KIT) -----------------------------------------------------------------
WS="/pfs/work9/workspace/scratch/ka_user-delfin_batch"     # workspace of RUN_2026_10 / RUN_2026_10_manta
LZ_ROOT="$WS/laufzeit_messung"                                 # package, env tars, results (new folder)
LZ_PARTITION="cpu"            # uc3n*: 2 x AMD EPYC 9454 (Zen 4), 96 physical cores, SMT 2 = 192 Slurm CPUs
LZ_CPUS_PER_NODE=192          # --cpus-per-task with --exclusive (whole node)
LZ_TIME="40:00:00"            # job wall limit: ~1.6 x the unfavourable estimate of prep/lz_kosten.out (v3 forms); <= 72 h

# ---- what is measured --------------------------------------------------------------------------------
LZ_IDS="inputs/calib144.ids"  # all 144 calib systems (TMC211295 included since 16.11.; every v3 paper run has 144 lines)
LZ_SLOTS=48                   # systems at a time = one per physical core (24 per socket), all tools alike
LZ_PIN=1                      # 1: each slot pinned to ONE logical CPU of its own physical core (sched_setaffinity)
LZ_TIMEOUT_S=21600            # per-system limit of every comparison tool (Nachtrag 5.1; = paper runs); the v3 wrappers get
                              # the same value (RX_WALL_S/MAS_WALL_S/MC_WALL_S) and share it between their geometries
LZ_TIMEOUT_MANTA=7200         # MANTA: its freeze limit (Nachtrag 5.1d, stricter); timeouts enter as lower bounds
LZ_REPS=2                     # full repetitions; rep 2 runs the tools in reverse order
LZ_SEED=20261115              # entry order per rep: random.Random(LZ_SEED + rep).shuffle(sorted ids), same for all tools
LZ_NOOP_N=5                   # no-op import runs per tool before each block (warm-up + import cost)
# tool order of rep 1 (rep 2 = reversed)
LZ_TOOLS="manta architector molsimplify mace molassembler rxembed mecobi_xtb mecobi_norelax"

# ---- inputs (per tool, the form of the paper run; swap here if the input-form audit changes a tool) ----
# Files are made by inputs/lz_make_inputs.py and listed with sha256 in inputs/SHA256SUMS.
LZ_IN_MANTA="inputs/manta/pool144.txt"               # RID|SMILES, Batch_v2 = freeze2 pools
LZ_IN_SPECS="inputs/bench/specs_calib.jsonl"        # Architector, molSimplify, MACE: specs_calib.jsonl (sha 0e47c273...)
LZ_IN_RXEMBED="inputs/rxembed/input_v3.tsv"          # rx_input_v3.py: rid, source, note, geometries, dative SMILES (= rxembed_calib_v3b)
LZ_IN_MOLASSEMBLER="inputs/molassembler/input_v3.tsv"  # RID<TAB>SMILES, Batch_v2 (= molassembler_calib_v3, shapes all)
LZ_IN_MECOBI="inputs/mecobi/input.jsonl"             # mc_convert_v3.py gives the same bytes on calib (= *_calib_v3, *_v3b)

# ---- MANTA: freeze2 code, env and tables exactly as freeze2_cluster ------------------------------------
MANTA_COMMIT="c3189ce425ef3883fbf67303941100458998f852"
MANTA_CODE_TAR="$WS/manta_code/delfin_c3189ce425ef.tar"
MANTA_CODE_SHA="65a474b04a6fd4ce084e66ef20e1ba885ad7496f40a2d2ccec4488faf53bca1c"
MANTA_CODE_SIG="ddd5fa2c6015f8c3ba6011a3e760bfe5a4dbc310855b30803d444f7ce141ac60"
MANTA_ENV_TAR="$WS/manta_env.tar"
MANTA_ENV_SHA="b77995a4206b1de1d29ec4256349028ba5a1f6f8a6cfdef5016d0c4f45efb8e9"
MANTA_CONFIG="champion"
MANTA_TABLE_ML="$WS/tables_ccdc_/ml_targets_freeze_ccdc_.tsv"
MANTA_TABLE_ML_SHA="020b6cfea93eb184f3c6fd6ccc3da4f692960b57f61f4b7189170b57c8af867a"
MANTA_TABLE_REAL="$WS/tables_ccdc_/realism_table_ccdc_.json"
MANTA_TABLE_REAL_SHA="7a3222dafcbaa7105fb431c8a6177d30c07abddf433788f5de0b963bb24d8f23"
MANTA_THREADS=1               # LOOP_THREADS_PER_BUILD (freeze2 ran 2; here 1 like every other tool)

# ---- competitor envs as ONE tar each (sha256 in envs/SHA256SUMS; cluster tars: envs/SHA256SUMS_cluster) --
# server-only tools: packed on the server by prep/lz_pack_server_envs.sh, copied with the package
# cluster tools: packed on the login node by prep/lz_pack_cluster_envs.sh from the envs of the paper runs
LZ_ENV_TARS="manta_env:$MANTA_ENV_TAR bench_env:$LZ_ROOT/envs/bench_env.tar mace_env:$LZ_ROOT/envs/mace_env.tar rxembed_env:$LZ_ROOT/envs/rxembed_env.tar molassembler_env:$LZ_ROOT/envs/molassembler_env.tar mecobi_env:$LZ_ROOT/envs/mecobi_env.tar"

# 27.11.2026: rxembed on ONE thread like every other tool (its own default threads=0 starts one thread per hardware
# thread of the machine on the one pinned CPU). tools/workers/rx_one_v3b_t1.py runs the unchanged paper worker with
# that default set to 1; tools/rx_t1_check.sh: frames byte-identical to the threads=0 run on 5 of 5 systems.
export LZ_RX_WORKER=rx_one_v3b_t1.py
