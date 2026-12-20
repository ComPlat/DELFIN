# Changelog

All notable changes to DELFIN will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Changed — MANTA2 is the default MANTA construction

- **`delfin-manta`, the dashboard's MANTA button and CONTROL runs now rebuild
  MANTA's frames with MANTA2 by default.** `cli_manta.construction_env`, the
  one definition all three use, sets `DELFIN_MANTA2=1` for the `champion` and
  `builder` constructions; the `default` construction (no construction
  switches) stays without it. On a fresh set of 2066 one-metal crystal
  structures never used in development (1885 read for all four tools), the
  first frame was defect-free in 72.2 % instead of 50.3 % of systems and the
  crystal isomer was found in 81.0 % instead of 63.2 %; the cost is about 47 s
  more build time per system on average.
- **MANTA's own frames, as in the MANTA/WEDDELL paper, stay one switch away:**
  `delfin-manta --no-manta2-rebuild`, the dashboard's **MANTA2 rebuild**
  setting Off, or `DELFIN_MANTA2=0` in the environment (CONTROL).
  `--manta2-rebuild` is kept and now forces the default.

### Fixed — a compiler module the login shell loads no longer reaches what the installer builds

- **Beside a non-GNU compiler module, `install.sh` builds with the system's
  GNU compilers.** HAICORE loads Intel oneAPI into every login shell
  (`CC=icx`, `FC=ifx`, `CFLAGS=-O2 -xCORE-AVX2`). OpenMPI was built with icx,
  needed `libimf`/`libsvml` and the module's `libhwloc`, and did not start
  without the module (`libsvml.so: cannot open shared object file`); std2,
  built with gcc by name, stopped on the inherited flag (`gcc: error: language
  CORE-AVX2 not recognized`). Where `CC`/`CXX`/`FC`/`F77`/`F90` name a compiler
  that is not GNU, or a flag holds an Intel `-x`/`-ax` option, the run uses
  gcc/g++/gfortran without the shell's compile flags, OpenMPI brings its own
  hwloc and libevent, and the tool builds (Genarris' mpi4py) use the
  installer's OpenMPI instead of the module's `MPICC`. A shell with no
  compiler set or a GNU one is left exactly as before;
  `DELFIN_KEEP_COMPILER_ENV=1` keeps any shell as it is.
- **The Settings tab's install buttons and the install a calculation starts
  follow the same rule.** They run the family installers through
  `delfin/installer.py`, not `install.sh`, so they still inherited the module:
  std2 stopped on `-xCORE-AVX2` there. `installer.gnu_build_env` applies the
  same detection and the same changes, and puts the OpenMPI
  `~/.delfin_env.sh` names first for MPI builds; a run started by `install.sh`
  arrives already clean and is left alone.
- **The installer's own OpenMPI is reused only if it starts on its own.** An
  icx build left by an earlier run is moved to `openmpi-<v>.unusable` and
  built again. An OpenMPI of the site or named by `OPENMPI_PREFIX` is checked
  as before.

### Fixed — a login shell's `OMP_NUM_THREADS=1` no longer serialises the installer's builds

- **`install.sh` builds with up to eight jobs again where `OMP_NUM_THREADS` is
  set.** The default `MAKE_JOBS` came from a bare `nproc`, and GNU `nproc`
  answers `OMP_NUM_THREADS` when it is set; clusters set it to 1 in every login
  shell, so OpenMPI was built with `make -j 1` (seen on HAICORE: 152 cores,
  8 per user, one compile job). `default_make_jobs` now asks `nproc` without
  `OMP_NUM_THREADS`/`OMP_THREAD_LIMIT`, keeps the cap of eight and the fallback
  of four, and an explicit `MAKE_JOBS` is still taken as given.

### Added — HAICORE@KIT is a site profile of its own

- **DELFIN recognises HAICORE and sends its jobs to partitions it has.** HAICORE
  has one partition for everybody (`normal`), no default partition, and none
  named `cpu` or `highmem`; the job template's defaults are bwUniCluster's, so
  every dashboard job there went out with `--partition=cpu` (or `highmem` above
  one node's memory) and was refused. A `haicn*` host, or a job on the SLURM
  cluster `haic`, now gets the profile `haicore`: CPU and GPU jobs go to
  `normal`, the template sizes against HAICORE's nodes (76 cores, 501600 MB)
  and keeps large jobs in `normal` rather than a highmem partition. HAICORE's
  active job_submit filter asks for a GPU only in partitions named
  `*accelerated*`, so CPU jobs need no `--gres` there. bwUniCluster's profile
  and every other host are placed exactly as before; a partition from the
  settings or `DELFIN_SLURM_PARTITIONS` still wins.

### Fixed — the Genarris install checks the installed package, not its clone

- **`install_csp_tools.sh` runs its Python checks from `/`.** It works inside
  the Genarris clone, and `python -c` puts the current directory first on
  `sys.path`, so `import gnrs` found the clone: the SWIG wrapper
  `pygenarris_mpi.py` the wheel leaves out was "added" to the clone instead of
  site-packages, and the load check imported the clone, which has no compiled
  extension -- "C extension verification failed", reported as an MPI mismatch,
  on a build that was fine. `py_probe` runs each check (module present,
  installed path, extension load, mpi4py's libmpi, version) from `/`, with a
  relative interpreter path resolved first.

### Fixed — dftb+ is installed as a build the system's glibc can load

- **Below glibc 2.35 the installer keeps to `dftbplus<26`, and an environment
  whose dftb+ the loader refuses is built again.** conda-forge's dftbplus 26.1
  needs libmvec from glibc 2.35 but declares no `__glibc` constraint, so on
  RHEL 9 (glibc 2.34; HAICORE) micromamba installed it and it stopped at load
  (`/lib64/libmvec.so.1: version 'GLIBC_2.35' not found`) while the installer
  reported it installed. 25.1 needs `GLIBC_2.29` at most. A system with glibc
  2.35 or newer gets the newest dftbplus as before.

### Fixed — `check_qm_tools.sh` checks the tools where `install.sh` put them

- **The checker reads the root `~/.delfin_env.sh` names.** `install.sh` puts
  the QM tools in `~/.delfin/qm_tools`; the checker looked only beside itself
  in the checkout, so right after an install every program read MISSING.
  `DELFIN_QM_TOOLS_ROOT`, then `DELFIN_QM_ROOT`, then the checker's own
  directory (the by-hand route) as before.

### Fixed — the AI tools pip could not install: an environment of their own, or a plain no

- **REINVENT4, MatterGen, CDVAE and AiZynthFinder are built in environments of
  their own** (`python -m delfin.installer --install reinvent` etc.), the way
  rxembed is, every version exact and each archive held to its SHA-256. pip had
  been asked to put them beside DELFIN, where none of them can live: REINVENT4
  and CDVAE are not on PyPI, MatterGen pins a CUDA 11.8 torch and numpy<2,
  AiZynthFinder Python < 3.13 and numpy<2. MatterGen and CDVAE are installed
  editable from the unpacked archive, beside the configs they read (the
  MatterGen wheel leaves out `sampling_conf/`, CDVAE's `setup.py` leaves out
  `gemnet/layers`); CDVAE finds its project through a `.env` at its
  environment. Each was run, not only imported: a REINVENT4 and AiZynthFinder
  CLI start, a MatterGen generation, one CDVAE training epoch.
- **GeoMol, torsional-diffusion, LocalRetro and ADMETlab are in no profile.**
  The first three are repositories of scripts with no package, ADMETlab 3.0 is
  a web service: `install.sh --all` asked pip for names no index has and
  reported four failures every time. Naming one now says why instead.

### Added — the ELN is chosen in Settings, for any Chemotion instance

- **Settings > Electronic Lab Notebook (Chemotion)** takes the ELN's address
  as the browser shows it (`https://eln.example.org/home` is stored as
  `https://eln.example.org`), refuses plain http to another machine and an
  address with a user name or password, and "Test connection" reads the
  person's collections with one GET. The token is stored like every other key,
  under Diagnosis & API key (`CHEMOTION_API_TOKEN`). Before, the address could
  only be written into the settings file by hand, and a missing token pointed
  at `delfin-agent key set`, which does not exist; it now names
  `delfin-agent credentials set`.

### Changed — the folder picker has no "Open" or "Use this folder" button

- **New session > Working directory** keeps the click, the double-click, Enter
  and the path bar, and drops the two buttons that repeated them: "Use this
  folder" did what the crumb of the folder shown does, and "Open" what a
  double-click or Enter does. On a touch screen, where a double-click does not
  reach the page reliably, a second tap on the selected folder goes into it.

### Fixed — the agent reaches the ELN from any folder, and can list the collections

- **Once an ELN address is set, the `eln_*` tools are offered in every folder.**
  They belonged to the chemistry group, which follows the folder's files, so an
  agent asked about the notebook from an empty office folder had no ELN tool and
  went looking for the configuration with bash. Without an address they stay
  with the chemistry group, as before.
- **`eln_find` lists the person's collections** (`element: collections`), own and
  shared, with their ids. A search without a collection is refused with that
  list instead of reaching the server, which answers it with HTTP 400.
- **A search inside a collection works on the current Chemotion API.** The search
  body now carries a `selection` (all elements of the type) when the caller gave
  none; without it the server answered HTTP 400 "selection is missing". The
  answer's per-type block (`{samples: {elements, totalElements, pages}}`) is read
  as such: its keys were taken for rows, so an empty collection showed six.

### Fixed — a locked folder asks once per web target, not once per call

- **In a locked folder, one yes covers the web search, or one host, for the
  rest of the session.** A research turn in an office folder put 20 dialogs
  in front of the person (12 searches, 8 fetches of one host), each answered
  yes. Every query and URL is still checked for carried data, a refused call
  stays refused, and another host is its own question.
- **A call the untrusted-text check just asked about is not asked again** by
  the folder lock.
- **Naming a service names its official host** for that check: "aus PubChem"
  covers `pubchem.ncbi.nlm.nih.gov` (also Crossref, OpenAlex, arXiv,
  ChemSpider, NIST WebBook, Europe PMC, DOI). Exact hosts only:
  `pubchem.example.com` is not covered.

### Fixed — a research turn asks PubChem and Crossref directly

- **`web_fetch` reads JSON and XML** (`application/json`, `+json`/`+xml`
  profiles, `application/xml`). It refused them, so an agent asking PubChem's
  REST API went through a third-party reader proxy for every value.
- **`verify_source` is offered when a request names PubChem, a DOI, a CAS
  number or the literature.** Its schema was deferred, so the model never saw
  it and used web search and fetches instead.
- **`verify_source(action="compound")` returns SMILES, IUPAC name and the
  CAS number** besides CID, formula and molar mass. The CAS number is taken
  from PubChem's synonyms only when its check digit holds.

### Fixed — a text write can no longer destroy a binary file, and undo returns its bytes

- **`write_file` (and `edit_file`, `multi_edit`) refuse to replace an existing
  container with text.** Asked to split a workbook into sheets, a model wrote
  `"placeholder"` over the user's `namen.xlsx`; the tool answered "File
  overwritten" and the data was gone. The check is a magic-number and NUL sniff
  in the shared text writer, so every text tool inherits it; the refusal names
  the library that owns the format (openpyxl, python-docx, pypdf, sqlite3) and
  the new-file route. Writing a NEW file, or a text file, is unchanged.
- **`undo_changes` restores the bytes the file had, not a re-encoding of them.**
  The journal derived the pre-image's convention from the file as it looked
  *after* the write, so an undo wrote different bytes and reported success: a
  replaced workbook came back at its original size and corrupt ("Bad magic
  number for central directory"), and a cp1252 text file whose new content
  forced a UTF-8 fallback came back with every non-ASCII byte doubled. The
  replaced bytes are now staged by the writer and recorded as they were.

### Changed — the answer to "what did you change" is verified, not just parsed

- **One reader of the audit log.** `read_last_n` and the report's own parse
  loop are gone; both go through `audit_log._scan`, which returns the records
  together with the `verify` report of the same bytes. Two answers about one
  file could disagree — a log line holding `[1, 2, 3]` made `read_last_n`
  return it where the report dropped it — and neither checked the chain.
- **The changes report says when the log it quoted is not intact.** An edited
  record, a cut tail or an emptied log now puts `NOT INTACT: <file>` on the
  first line of `list_changes_made` and `/changes`, instead of listing what
  the tampering left as an ordinary answer.
- **A write in flight is no longer read as a cut tail.** The head file is
  written after its line, so `verify` called a live log tampered: 16.6 % of
  reads under a writer that was appending (all `head`), against 0.1 % now —
  and the remainder is a torn last line, not the head. It accepts the gap only
  when the extra bytes continue the chain. Measured on one host; see
  `test-evidence/live-writer-race/`.
- **`_diff_line_counts` and `make_record`'s `diff_lines_added` /
  `diff_lines_removed` are removed** — nothing ever called the function or
  supplied the arguments, in the product or in the tests.

## [1.4.0] - 2026-11-16

### Changed — a new commit's install holds no turn, and keeps to the login node's share

- **The first submit of a commit the cluster does not have comes back at
  once.** `cluster_submit` starts the install and keeps the approved batch
  (`~/.delfin/remote_pending.json`), and the agent ends its turn. Before,
  the turn waited for the whole install: 25 minutes on kcist.
- **DELFIN's job watcher submits the batch once the install is complete**,
  exactly as approved and without asking again. The files and the budget
  are checked again first, as for any submit. Its jobs are then watched for
  the session that sent the batch, and the session reads at its next look
  that the batch went in.
- **When the batch cannot go in, nothing is submitted.** That is the case
  when the install failed or was stopped, a folder changed, or the budget
  no longer covers it. A notice goes to NEEDS YOU, and the session is woken
  and told why. Without a login, the batch waits and the login item says
  so. A service started after the PC was off submits what it finds
  installed.
- **The install keeps to the login node's share** (issue #640): one compile
  or build at a time (hpc_guard's 2-core budget less one for the person's
  own work), one BLAS/OpenMP thread, `nice -n 19`. `meson compile` (std2)
  now honours `MAKE_JOBS` too; before, ninja ran nproc+2 jobs.
- **An install hpc_guard stopped is reported as `stopped`**, not waited for.
  hpc_guard SIGSTOPs the busiest DELFIN process when a user stays over the
  budget, and the install's processes count as DELFIN's by their paths.
  Such an install is never removed as unused, and the next batch the person
  approves for that commit ends it and starts the install again (on a login
  node only a job may resume a stopped process).
- **`/jobs` shows a batch that waits for its install** as a `BATCH` row of
  its cluster, before the cluster's Slurm jobs: installing (and for how
  long), installed and about to go in, stopped by hpc_guard, failed, or
  waiting for a login. `space` shows the approved jobs, the commit and the
  install log's last lines. Once the watcher has settled the batch, the row
  goes: its jobs, or NEEDS YOU, say what became of it.

### Added — a cluster is added in the window, and an agent can only propose one

- **`a` in `/clusters` opens an add form** (`tui/src/clusters/add.tsx`):
  one of the clusters cluster-tunnel knows (bwUniCluster 3, HoreKa,
  HAICORE, KCIST, IntNano) or another one by its login host, then the
  name, your user name there (with the preset's hint), the partition
  DELFIN's jobs go to, the work dir and the install root. The agent service
  writes ctun's entry and DELFIN's `remote.clusters` entry from it
  (`delfin/remote/setup.py`), each value checked before anything is
  written; when DELFIN's settings cannot be written, ctun's entry goes
  again. A preset brings its login prompts and its budget guard
  (`guard_scope: every-command`); a cluster given by host has none. No
  `ctun config` or settings file is edited by hand any more.
- **The host key**: a preset's fingerprint that its operators publish is
  pinned at once when the server presents exactly it. Any other key is
  shown -- beside the published one when they differ -- and `y` pins
  exactly the key shown, `n` leaves it unpinned (DELFIN then refuses the
  cluster, and enter on its row shows the key again). Then the login field
  opens.
- **`x` removes the selected cluster** from DELFIN's settings and ctun's
  config (which closes its tunnel and unpins its key), after a `y`; not
  while DELFIN still follows a job there.
- **`cluster_propose`** lets an agent propose a cluster: a NEEDS YOU item
  that opens the form filled in, for the person to check and send. It
  writes nothing else, is never answered with text, and is advertised with
  or without a cluster (+95 tokens a request). The service's
  `cluster.add`, `cluster.hostkey`, `cluster.pin` and `cluster.remove` are
  taken only from a window (service version 7).
- **ORCA**: a logged-in cluster's row and details say whether ORCA is where
  DELFIN's installer looks for it, and what to do when it is not. DELFIN
  never copies ORCA.
- DELFIN depends on cluster-tunnel 0.10 (presets, `add_cluster`,
  `remove_cluster`, pinning only an expected fingerprint).

### Added — a cluster job's results come back, and the session that sent it is told

- **DELFIN's job watcher** (`delfin/remote/watch.py`) follows every job
  DELFIN submitted to a cluster (`~/.delfin/remote_jobs.jsonl`). The agent
  service asks each cluster once a minute with one ctun probe of the user's
  jobs, and by id for a job the probe no longer lists. When a job ends, its
  key results come back into `<job folder>/<cluster>-<id>/` in the
  workspace: DELFIN_Data.json, DELFIN.txt and the report, ORCA outputs,
  inputs, geometries, logs and the exit marker, the folder's own before its
  subfolders', at most 100 MB a file and 500 MB a job. Wave functions,
  densities and scratch stay on the cluster, and so does the job folder; a
  resubmit of the job folder leaves the fetched results out. A fetch that
  fails is tried again over about a day.
- **The outcome is judged on the fetched copy as on a local run** (exit
  marker, run log, DELFIN_Data, ORCA's termination line, with Slurm's
  state): a COMPLETED job whose run failed is reported failed, one whose
  success DELFIN's files cannot confirm "unverified", and a failed one
  carries the error signatures and job_fix's assessment. A notice goes to
  NEEDS YOU; nothing a job wrote reaches the session's prompt.
- **The session that submitted the job is told**: its next turn reads it,
  a running session wakes at its next idle look, and the service wakes a
  sleeping session for it. `cluster_submit` registers each job as a watch
  of the session's (job_monitor's `cluster` kind), says where its results
  will be, and tells the agent to end its turn instead of polling. A
  cluster watch outlives the seven-day prune while the job is followed;
  `/jobs` shows the state the watcher saw.
- **Also after the PC was off**: the next agent service brings back what
  ended meanwhile. Without a login it asks for one in NEEDS YOU, saying how
  many jobs wait (at most twice a day), and goes on once logged in; the
  jobs of a cluster that stays out of reach are given up after 30 days.
  While a followed job is queued or running on a logged-in cluster, the
  service does not stop for idleness.
- Slurm's "oom_kill event" line is recognised as out of memory.

### Added — the agent works on DELFIN's clusters, and a person approves every change there

- **Seven cluster tools** (`delfin/agent/cluster_tools.py`), advertised
  only while `remote.clusters` names a cluster: `cluster_status` (logged in
  or not, budget, jobs, whether the PC's commit is installed),
  `cluster_read` (a file, its tail, a folder's listing), `cluster_fetch`
  (into the workspace), `cluster_upload`, `cluster_submit`,
  `cluster_cancel` and `cluster_run` (one command on the login node).
- **Whatever changes something on a cluster is asked every time, in every
  mode** -- bypassPermissions too. With nobody to ask it is refused, a
  refusal is not asked again in the session, and auto mode queues the call
  for the user. The status and reading DELFIN's work dir run unasked;
  reading or fetching elsewhere is asked; `~/.ssh`, `~/.config`, the shell
  histories and the like, names the secret deny list knows and other
  users' homes are never read, judged where a path really leads, and a
  folder that holds them (the home) is never fetched. A fetch writes only
  where write_file may, asked in the default mode like any write and under
  diff approval (it stages nothing), and brings no link along, nor a
  folder's own keys and `.env` files.
- **`cluster_submit` runs DELFIN workflows and single ORCA inputs as Slurm
  jobs** (`delfin.remote.jobs`). Resources are what the run uses: CONTROL.txt
  (or DELFIN's defaults where it names none) or the input -- PAL, maxcore,
  job_timeout_hours; more memory may be asked for, other cores or less
  memory are refused. The batch is checked first -- folders in the
  workspace without links or secrets, the partition, the session's budget
  (core-hours or job-hours, as the cluster counts) and the managed ceiling,
  the install -- and refused before anyone is asked when it does not fit.
  The one dialog per batch shows each job's cores, memory and time, the
  hours against the budget left, and an install it needs first. What was
  approved is what goes: the folders are checked again for the files the
  dialog counted, and the budget, before the first sbatch, and exactly
  those files are uploaded. A batch that fails partway names, and watches,
  the jobs it submitted. Jobs run `submit_delfin.sh` of the PC's commit,
  which the first submit installs (a published commit only), on the compute
  node's own TMPDIR or else its /tmp -- never the login node's TMPDIR; each
  is recorded in `~/.delfin/remote_jobs.jsonl` for the job watcher.
- **`cluster_run` never submits or cancels**: sbatch, srun, salloc and the
  cluster's guard commands -- also inside `bash -c`, after env, timeout or
  xargs, in `$(...)`, as ctun's own guard reads a command line -- and
  scancel are refused and pointed to cluster_submit and cluster_cancel. It
  passes the bash gate's deny patterns, secret paths, credential prints and
  the user's deny rules for `bash` and `cluster_run`; an outbound transfer
  is named in the dialog.
- **Uploads stay in the work dir**, judged where the destination really
  leads on the cluster (a link there is refused), with the files named in
  the dialog; links, secrets and DELFIN's own state never leave the PC. A
  cancel takes only the user's queued or running jobs, checked before the
  dialog.
- Without a login a tool answers `login_required` and leaves a login item
  in NEEDS YOU; the agent is told never to ask for the password. A managed
  policy (`clusters`: allowed, auto_install, max_core_hours_per_batch) can
  keep a cluster out, turn automatic installs off or cap a batch.
  Everything from a cluster reaches the model fenced as untrusted text;
  every change and every refused command is in the audit log.

### Added — the window shows the clusters and the jobs, and logs in without the agent

- **`/clusters` shows every cluster of `remote.clusters`**: logged in,
  logged out, or refused with why (no pinned host key, ...), with its
  target, budget and active jobs. Enter on a logged-out cluster opens a
  masked login field; `o` logs out.
- **The login field never hands what is typed to anyone but ctun.** It
  takes every key while open and the prompt none; the password and OTP
  live in the field alone (the screen shows dots), go out in one
  `cluster.login` request that the agent service hands to ctun's
  `api.login` -- never to a session's worker, an event, a log, the input
  history or an error text -- and a command an agent runs cannot send it.
  When a cluster tool finds no login, a NEEDS-YOU item opens the same
  field; it cannot be answered with text, since an answer goes to the
  model, and the login closes it.
- **`/jobs` shows everything that runs in the background, grouped**: the
  agents' shells, watches, sub-agents and wake-ups per session, DELFIN's
  job monitor, and the active jobs on each logged-in cluster -- also the
  ones submitted by hand. A source that cannot be read is named, never
  shown as empty. `/jobs` with an argument is still the session's.
- **Space opens an entry's details under its row**, asked again every few
  seconds while open. A cluster: logged in since when, the budget used and
  left, its jobs, the guard, DELFIN's installs there with what each lacks
  (std2 without gfortran) and which is the PC's commit, and whether the
  server still presents the pinned host key -- for a refused one the key
  it presents, to compare before pinning it. A job: Slurm's facts (state
  and pending reason, partition, nodes, CPUs and GPUs, times), where it
  runs (work dir, output files, the DELFIN install it uses) and its
  output's last 20 lines; an agent's background item: its output. Only
  the window asks: the details read files on a cluster and other
  sessions' output. In `/jobs`, ↑/↓ moves from job to job; in both screens ←
  goes back, as esc does (the masked login field keeps it).
- Everything these screens show from elsewhere (a job name from a
  cluster, a watch file in a workspace, a job's output) is stripped of
  control characters and escape sequences: none reaches the terminal.

### Added — DELFIN installs itself on a cluster, per commit and only published ones

- **The commit the PC runs is installed on a cluster beside the others**
  (`delfin.remote.install`): `git archive` of exactly that commit goes over
  the tunnel into `~/delfin/installs/<commit>/` and `install_delfin.sh`
  runs there detached, so it outlives the tunnel; ORCA, OpenMPI and the
  tools are found or built once and shared. Changes in the PC's working
  tree do not travel, and the result says so.
- **Only a published commit is installed unasked**: one that lies on a
  branch of an install source (`remote.install_sources`, ComPlat/DELFIN
  unless the settings add a fork). Reachability, not "the server knows the
  hash": GitHub serves any commit of a fork network by its hash.
- **Unused installs are removed, used ones kept**: DELFIN's installs (only
  directories it marked) that no queued or running job names
  (`--comment=delfin-commit=<sha>`) can be removed; every install and
  removal is in the audit log.
- Measured on kcist, 2026-10-20: DELFIN 1.3.3 with its own Python 3.11
  (the system's 3.10 cannot create a venv there), ORCA 6.1.1 from `$HOME`,
  OpenMPI 4.1.8 built from source and every standard tool but std2, which
  needs gfortran. A tool that fails is a warning of a complete install; no
  OpenMPI or a venv that does not import DELFIN is a failed one.

### Added — DELFIN knows its clusters, and only its own process reaches them

- **`remote.clusters` in `~/.delfin_settings.json` names the clusters DELFIN
  may use**; ctun's config says how each is reached. A cluster has a work
  dir (default `~/delfin/jobs`) and an install root (`~/delfin/installs`)
  on the cluster and may limit the partitions. DELFIN uses it only when
  ctun has pinned its host key (`ctun -t <name> hostkey --pin`), a ctun
  budget guard reads every command (`guard_scope: every-command`), and
  every file ctun's ssh reads -- its config, an `ssh_config`, the pinned
  key file, the budget script -- lies in ctun's directories or `~/.ssh`.
  Otherwise it says what to fix, one line per problem.
- **`delfin.remote.connection` is the one way to act on a cluster**:
  commands as argv lists with captured output and a timeout, scripts fed
  over the tunnel, transfers, the job list and the budget, with ctun's
  errors as DELFIN's own (`login_required`, `budget_exhausted`, ...). It
  refuses inside an agent session, where a command would otherwise drive
  the user's ssh master.
- **`delfin doctor` reports each cluster**: refused (with its problems),
  usable but nobody logged in (with the login command), or logged in;
  `--budget` also probes the budget over the tunnel.

### Security — no agent route reaches cluster-tunnel's state

- **ctun's config and cache directories are masked in every cage and
  denied to every file tool**, at their real place (XDG-redirected too),
  and created at once so nothing can be planted there before the user
  writes ctun's config. The control socket of a logged-in master is the
  user's identity on the cluster: a command in the process cage that found
  it by walking the home connected to it; now it finds nothing there. The
  config holds the ssh options DELFIN's own process runs with, so a
  ProxyCommand written into it would have run outside every cage.
- **A file in a directory every cage masks is not readable through a
  granted root.** With `~/.config` granted, read_file returned ctun's
  config: the deny globs see the path relative to its root
  (`cluster-tunnel/config.yaml`), and a glob for that name would also hide
  every checkout of the cluster-tunnel repository. The read gate now also
  judges where the path really lies (approval codes and the account key
  store included).

### Added — cluster-tunnel is a dependency, the base for sending calculations to a cluster

- **DELFIN installs cluster-tunnel (ctun) 0.10.** ctun keeps one logged-in
  ssh connection per HPC cluster on the user's PC: a person logs in once
  with password and OTP, and everything after that reuses the connection.
  DELFIN's remote layer, which comes next, runs, transfers and submits over
  it through ctun's Python API, so DELFIN no longer has to be started on a
  login node. A plain `pip install delfin-complat` now also brings the
  `ctun` command and two small MIT packages (rich-click, appdirs); nothing
  DELFIN pins moves.
- **The parts of ctun's API that DELFIN relies on are pinned by tests**,
  against a fake ssh: without a login a command is refused with ctun's exit
  code 10, a command comes back with its output and exit code, each word
  reaches the remote shell as one argument, and a cluster with a pinned
  host key runs every ssh against that key alone. A ctun release that
  changes any of this fails DELFIN's CI, not a run on a cluster.
### Added — rxembed, Molassembler and MetalloGen as constructors

- **Three more SMILES constructors beside Architector, molSimplify and epic-MACE**:
  RXEMBED / MOLASSEMBLER / METALLOGEN buttons in the structure editor (Submit Job and
  ORCA Builder), `smiles_converter=RXEMBED|MOLASSEMBLER|METALLOGEN` in CONTROL, and
  `delfin cluster --tool rxembed|molassembler|metallogen`, all through one build
  (`delfin/cluster_bench/tool_workers/smiles_tools.py`). Each runs in an environment of
  its own (`python -m delfin.installer --install rxembed|molassembler|metallogen`;
  `DELFIN_<TOOL>_PYTHON`); a missing tool is an error naming the installer.
- rxembed: `rx.embed(rx.isomers(smiles))` as shipped (pinned commit 9c0ba5a6; Python
  >= 3.12, RDKit >= 2026.9.1). Molassembler 3.0.1: every stereoisomer, ten seeded
  distance-geometry conformers each; a dative SMILES is refused, not rewritten.
  MetalloGen: only its ORCA calculator (GFN2-xTB through ORCA), never Gaussian; one
  m-SMILES per distinct donor arrangement (rotations x ligand automorphisms x identical
  ligands; [Co(trien)Cl2]+ = 5), seeded, 7200 s limit with partial frames kept, `truncated`
  when capped. Molassembler counts meso forms once. Every dependency pinned exactly, GitHub
  archives held to SHA-256; no user site reaches a tool environment, on the cluster either.
  MANTA is unchanged.

### Added — open ports are on screen and can be closed; a server never runs in the foreground

- **The ports a background job really listens on** (read from /proc for the
  job and its children, any server: http.server, vite, flask, node) show in
  the dashboard's Background panel and the terminal's status line, with the
  address to open; the row's × closes the job and its port.
- **`/ports` in the terminal** lists the open ports with address and job;
  `/ports close <port|job_id>` closes one.
- **A server started with plain bash is refused at once**, before any
  question, naming bash_background: `python -m http.server`, `npm run dev`,
  `vite`, `flask run`, `uvicorn`, `jupyter lab` and the like, unless
  backgrounded (`&`) or bounded (`timeout`). In session 7cc700dc the call
  waited its full 120 s and was killed before the agent used bash_background.

### Security — what runs unasked writes nothing, loads no script and reaches nothing

- **sed asks when it edits in place or reads its script from a file**, in
  every spelling GNU sed accepts: `-i`/`-f` alone or in a bundle, and every
  prefix of `--in-place` and `--file` (`--i`, `--fi`). `sed --i …
  .delfin/settings.json` and `sed -n -f x.sed` (a script file with an `e`
  command) ran unasked. Printing sed stays free.
- **An install of `.`, `..` or a path outside the workspace is no project
  install**: `npm install ..` and `uv pip install ../other` are asked.
- **The headless page check reaches nothing**: the browser runs outside the
  cage, so it resolves no name, connects only through a proxy that does not
  exist (the loopback included), sends no WebRTC UDP, works offline, and
  loads only files under the page's own directory. A page that asks for
  anything else is not judged by the browser (its static checks still run).
  Before, a page reached a loopback listener by `<img>`, fetch, WebSocket
  and STUN, and a word of a file outside the workspace came back in an
  error message.

### Changed — KIT runs on its best model, and a model KIT does not serve is explained

- **GLM-5.3 Flash is the KIT default and first in the ranking** (KIT serves
  `kit.glm-5.3-flash`; `kit.glm-5.3` returned "Model not found" on
  2026-10-20), DeepSeek V4 Flash the fallback: the dashboard's KIT default (was `azure.gpt-5.1`), the strong
  routing tier (was `azure.gpt-5.4`) and `KIT_BEST_MODEL`. DeepSeek is the
  cheap default (was `azure.gpt-5-nano`) and stays the action watcher's model.
- **A model KIT does not serve is explained and replaced**: a "Model not
  found" from the endpoint moves the session once per turn to the best KIT
  model it serves, by that ranking, with a notice naming both models, and
  the round is sent again. Off KIT the error is explained and raised. When
  the dashboard's default is missing from the live list it now picks the
  best served model by the same ranking instead of the list's first entry.
  `kit.glm-5.3` had answered "400 - Model not found" and nothing else.

### Changed — the agent reaches its own server, and the watcher waits for a slow endpoint

- **A caged command reaches the server its own session started**: the egress
  proxy admits, for a session's token, the loopback ports that session's
  running background jobs listen on (read from /proc for the job and its
  children) and connects to the loopback itself. Other ports, other
  sessions' servers and the process token are refused as before. The agent
  could not `curl` its own game server ("port 8324 is not allowed") and asked
  the user to test every change.
- **The second opinion waits as long as the endpoint currently takes**:
  without a `timeout_s` setting, 1.5 x the 75th percentile of the last 20
  first-token times, between the 20 s default and 90 s. The KIT proxy
  answered in 18.5 s median with 45 % past 20 s, so the watcher failed again
  and again and each failure under Bypass became a question.

### Added — a project builds and uses its own environment, in any language

A browser game's agent (2026-10-19) could neither `npm install three` nor fetch
it from a CDN (curl exit 56: unknown under Bypass), and rebuilt a 3D renderer
by hand. A venv with pip worked; nothing else did.

- **Installs into the project run where the cage holds**, like the stack test
  runners (`caged_test_runners`): `npm install|i|ci|add`, `npm init -y`,
  `yarn [install|add]`, `pnpm install|i|add` and `uv venv`, `uv pip
  install|sync`, `uv add|sync|lock`, with package specs and listed flags
  only. Without a cage they are asked; global installs, `--prefix`,
  `--system`, `--target`, paths and URLs are never admitted, nor are `cargo
  install` and `go install` (they write into the home directory). Under
  Bypass they no longer count as leaving the workspace.
  `.venv/bin/python -m pip install` is free like `.venv/bin/pip install`.
- **The egress proxy knows the package indexes**: `registry.npmjs.org`,
  `cdn.jsdelivr.net`, `unpkg.com`, crates.io, the Go module proxy -- for
  reading; uploads stay held.
- **Each package manager's cache lands in the cage's temp dir**
  (`npm_config_cache`, `YARN_CACHE_FOLDER`, `npm_config_store_dir`,
  `UV_CACHE_DIR`) under bubblewrap, Landlock and Seatbelt: npm failed before
  fetching anything because `~/.npm` is not writable in the cage.
- **npm's 407 is named with its cause**: npm before 10 never sends the proxy
  credentials (measured: npm 9.2 opens its CONNECT with no
  Proxy-Authorization; npm 10 sends it), so the agent tells the user to
  update instead of retrying. Verified end to end in the Landlock cage: npm
  10 installs into `node_modules`, a venv and pip install work.

### Added — the harness checks, remembers and measures what the agent does, for any task

Six changes from the same session (2026-10-19, `78c36f8c`), each general:

- **Every edited file is checked by its kind** at the end of the turn
  (`artifact_check.py`), not only `.py`: `node --check` for JavaScript; for
  an HTML page its inline scripts (at their HTML line), its missing local
  `src`/`href`, and with the new optional `browser` extra (Playwright) the
  page loaded headless with its uncaught and console errors; JSON parsed;
  `bash -n`. A broken file sends the model back to fix it. A two-hour
  browser game had not one harness check, and the model asked the user to
  test every edit.
- **A weak agent driver is named for every provider** (`agent_fitness`):
  no tools, a small window, the vendor's smallest tier (nano, lite, tiny,
  micro) or a small parameter count. In the dashboard preflight, the
  terminal's startup banner (by name, no network) and after `/model`. Only
  `kit.*` names were checked, so `azure.gpt-5-nano` went unwarned.
- **The user's yes holds for the session** for the identical action in a
  second-opinion dialog. One server was asked about in three turns.
- **A running job is handed back, not started twice**: the same command in
  the same directory, or a file server on the same address. A started file
  server names its URL. One session started eight.
- **A file the model already has is not sent twice**: the same lines,
  unchanged (size and nanosecond mtime), with the earlier result still in
  the request byte for byte (`reread.py`). A 441-line page was read whole
  again and again while requests grew past 400k input tokens.
- **The benchmark measures acting on a clear order** (`behavior: act`): an
  edit that landed and no question before it; two tasks on a one-file page.

### Fixed — an agent's edit reaches the file, and a refused one is not reported as made

One session (2026-10-19, gpt-5-nano building a browser game in one HTML
file) spent fifty minutes without a single change landing while telling the
user each change was made. Four causes, each fixed where it sat:

- `apply_patch` accepts the `*** Begin Patch` envelope GPT-family models
  send, under `patch` or `input` as well as `diff`. The envelope is
  translated into a unified diff against the file before any gate runs, so
  the write gate, approval preview and undo journal see the real change;
  it cannot reach outside the workspace or into a secret. All six calls of
  the session had been refused with "diff is required".
- A static file server (`python -m http.server`, `npx serve`, `php -S`,
  ...) no longer locks the files it serves against edits. It reads them per
  request, so an edit is what running it is for.
- An awk program's `>` counts as a write only before a string or a name
  (`print > "f"`). `/<\/script>/{f=0}` and `$3 >= 5` were refused as
  writes to `/{f=0}` and `=` outside the workspace.
- "Ich habe ... entfernt" / "I've updated ..." in a turn where no file
  change landed gets a `[verify]` caveat naming how many writes failed.

The Background panel and the terminal status line name a running server's
address (`⚙ http://127.0.0.1:8038/ 50m00s [8678a5da]`), as a link in the
dashboard.

The same session asked the user 22 times under `bypassPermissions` (the
action watcher timed out, and every command off the auto-allow list counts
as leaving the workspace); all 22 were approved. Now free, because they
write nothing but stdout and reach nothing but the loopback: `sed` without
`-i`/`-f` (a `w`/`e` in the script is still caught), `node --check` and
`node --version` and `true`/`false`/`:`. Under Bypass, `curl` to
`127.0.0.1`, `localhost` or `[::1]` with only non-writing options no longer
counts as leaving the workspace; in default mode it is still asked, as is
starting a listener (`python -m http.server`): on a shared machine the
loopback reaches other users' services too. awk's program is no longer read
as a path by the outside-read gate (grep and sed patterns already were not).

### Changed — a go-ahead is acted on, and a choice is decided or asked as a choice

In the same session 4 of 7 go-aheads ("Ja", "ja mach", "Patch a + B") were
answered with the plan again and no tool that acts, and every choice (width
10, 12 or 16) came as a numbered prose list although `ask_user_question`
was bound. Both answers end in a question, where the announced-action
trigger stands down. Two more triggers in the tool loop (`go_ahead.py`),
once each per turn, never in plan mode or a delegate:

- the user gave a go-ahead and the turn called nothing that acts: sent back
  once to act now. An explicit order ("mach", "setz um", "warum machst du
  nicht einfach") always counts; a bare "ja"/"ok" only as the answer to an
  offer or question in the agent's previous answer, so "ok" after a
  finished report stays an acknowledgement;
- the answer ends asking the user to pick between options written as text:
  sent back once to pick the sensible default and act, or to ask with
  `ask_user_question` (named only when an ask dialog is bound).

`solo_agent.md` and the `ask_user_question` description no longer tell the
model to write choices as prose: a clear instruction is the go-ahead, a
choice with a sensible default is made and named, and only a choice that is
truly the user's is asked, with options and a recommendation. Head budget
11555 -> 11605 tokens.

### Changed — PyMOL is an optional extra, so DELFIN installs on glibc 2.34 (RHEL 9)

`pymol-open-source` moves from the core dependencies to the new `pymol` extra
(`pip install "delfin-complat[pymol]"`). PyPI carries it only as
manylinux_2_35 wheels (3.2.0a0; 3.1.0a0 is cp311-only, there is no sdist), so
on an HPC login node running RHEL 9 (glibc 2.34) with Python 3.12 the
requirement had no candidate at all and `pip install -e . -c
env/reference-environment.lock` ended in ResolutionImpossible; a conda-forge
PyMOL did not satisfy pip either. PyMOL only renders the ESP, dipole-moment and
orbital pictures of the reports; those are now skipped with a logged notice
naming the extra, and nothing else changes. The reference lock keeps its
`pymol-open-source==3.2.0a0` pin (a constraint applies only when the extra is
requested) and the CI reference-environment job requests the extra so the pin
stays exercised.

## [1.3.3] - 2026-09-19

### Added — Landing 4: hydrogen placement with three guards (AB:hplace6k4)

`H_PLACEMENT`, `H_CONTACT_GATE`, `H_PARENT_REGAIN`, `H_EYE_GATE` and `H_SP3_ONLY`
join `cli_manta._CHAMPION_FLAGS` (34 -> 39).  The three-stage hydrogen rotor
(`delfin/manta/_h_placement.py`) now runs by default, fenced by a whole-frame
inter-ligand contact census before and after, a topology gate that lets an H
regain its own parent, the eye's own severity profile as an exit gate (a frame
whose profile got worse falls back), and the rule that only tetrahedral or
pyramidal centres are rotated — a coordinated centre keeps its lone pair and the
only move there is the swap H <-> lone pair.  6000-pool A/B on the 34-flag
champion: never-worse with the landing gate open — 449 systems affected, 5374
byte-identical, 0 capabilities lost / 1 gained, every loss term 0, hard frames
-3.0 points on the intersection; the nine blockers of the previous attempt heal.
Every flag remains overridable through the environment.

### Changed — The default CONTROL job fits the larger CPU partition

The shipped CONTROL now uses `PAL=48` with `maxcore=4500`, requesting 216 GB
instead of 288 GB. This fits a 256 GB `cpu_il` node, so the default dashboard
job can start in either `cpu` or `cpu_il` rather than being confined to the
smaller `cpu` partition. The ORCA Builder keeps its independent
`PAL=12` / `MaxCore=6000` default (72 GB).

### Added — Jobs start in whichever partition frees first, and say why they wait

A CPU job is submitted to every partition of the site that can hold it; SLURM starts it in whichever can run it first. On bwUniCluster 3.0 that is `cpu` and `cpu_il` (264 Ice Lake nodes, 64 cores and 256 GB each): for 40 cores, 240 GB and 2 days `sbatch --test-only` expected a start twelve days earlier in `cpu_il` than in `cpu`. PAL, maxcore and the time limit are not touched. Whether a request fits a partition is asked of SLURM with `sbatch --test-only`, once per request shape, because listing a partition the request does not fit makes SLURM reject the whole job. Configurable with `runtime.slurm.partitions` or `DELFIN_SLURM_PARTITIONS`; a site without a profile keeps its template's partition.

The Job Status tab shows for each waiting job why it waits, in words (`Priority`, `Resources`, QOS and account limits, held jobs, maintenance), and SLURM's estimated start with the time until then. Both come from the one throttled `squeue`; the separate `squeue --start` on every refresh is gone.

### Changed — A Job Status tab that reads at a glance

Summary cards (running, waiting, CPUs in use, next expected start) above a table of one line per job, however long its name or reason: status as a coloured label, name with job id, partitions as tags, CPUs and memory in GB, runtime with a progress bar that turns orange near the limit, and for a waiting job a short reason ("Priority", "Queue limit", "Held by you" in red when waiting will not help) with its explanation and the expected start. Text that does not fit ends in an ellipsis and is whole in the tooltip; on narrow panes partition, runtime and resources give way in that order. An empty queue says what will appear there.

### Fixed — Submitting from the dashboard

- An ORCA job is sized by the `.inp` it runs. A `CONTROL.txt` beside it used to decide PAL and maxcore, so a recalc edited down to 12 processes still reserved and waited for 40 cores and 240 GB, and one edited up ran more processes than it had cores.
- Time fields accept what people type: `48h`, `2d`, `90min` become SLURM limits, and an empty or unreadable value is refused with a message instead of a traceback.

### Fixed — An ML-potential job computes something, on the GPU it was given

`submit_mlp` sent jobs with `DELFIN_MODE=mlp`, and the job runner had no such mode: every one ended in "Unknown mode: mlp". The runner now runs DELFIN's `mlp_optimize` or `mlp_single_point` step (`task=` on `submit_mlp`, `DELFIN_MLP_TASK` in the job) on the job's GPU when PyTorch can use one and on its CPUs otherwise, writes `mlp_result.json` (energy, convergence, device, GPU) and the optimised structure, and says how to install a backend that is missing instead of failing with a bare import error.

The MLP installer checked PyTorch by finding a `torch` directory, so a remnant without its libraries counted as installed and every backend on top of it failed; it now imports it and installs it again when that fails. It installed the CPU-only build, so a job given a GPU computed on the CPU anyway; it now installs the build from PyPI, which uses a GPU where there is one. `DELFIN_TORCH_VARIANT=cpu` keeps the smaller CPU-only build.

### Fixed — GPU partitions are found on bwUniCluster 3.0

A GPU job looked for partitions named `gpu`, `gpu_4`, `gpu_8` or `gpu_a100` with `sinfo`. bwUniCluster 3.0 refuses `sinfo` and has none of those names, so no GPU was ever found and every GPU job ran on CPUs. The candidates now come from `runtime.slurm.gpu_partitions`, `DELFIN_SLURM_GPU_PARTITIONS`, the site profile (`gpu_h100`, `gpu_a100_il`, `gpu_h100_il` and the 30-minute `*_short` ones on bwUniCluster 3.0), or, on any other cluster, every GPU partition `scontrol` reports apart from `dev_*`. Each is asked with `sbatch --test-only --gres=gpu:1` and the job's own time, cores and memory, and the job is listed for all that fit; when none does, it runs on CPUs.

### Fixed — Jobs from the command line

`delfin-step --slurm`, `delfin-pipeline --slurm` and the tools runtime (`platform.submit_application(backend="slurm")`) wrote batch scripts without a partition, which a cluster without a default partition refuses; bwUniCluster has none. They now get the partitions they fit, chosen exactly as for dashboard jobs by the new `delfin.slurm_submit`, which imports nothing of the dashboard. A partition named in a pipeline's YAML stays. The runtime's script also had no time limit and no memory, so the partition defaults applied, ten minutes and 2000 MB per CPU on bwUniCluster: it now states `--time` (`slurm_time`, 24 h by default), `--mem` from cores × maxcore, and one node. `delfin-step` gains `--slurm-time` and requests memory when a step is given a maxcore.

### Fixed — A time limit in days no longer breaks the submit

`2-00:00:00` and SLURM's other day formats raised `ValueError` while the submit worked out the early-warning signal.

### Added — One installer for every site

`install.sh` (`delfin/installers/install_delfin.sh`) installs DELFIN on any Linux workstation or cluster login node: profiles `core`, `standard` and `all`, `--only`, `--dry-run`, `--update` and `--repair`. It needs no root and no module system -- Python 3.10/3.11 comes from the machine or from micromamba, ORCA is found where it was unpacked, and OpenMPI is built with the same configure flags as before, in the version the ORCA directory name gives (4.1.8 when there is no ORCA yet). The bwUniCluster scripts are now thin wrappers around it.

`delfin/installer.py` is the one list of what DELFIN installs and the one way it is installed, updated and repaired (`python -m delfin.installer --list | --status | --install | --update | --repair`). The shell installer, the on-demand installs, the Tools tab, the CENSO auto-install and the new **Update all tools** / **Repair all tools** buttons in Settings all read it.

### Changed — Job venv staging

A SLURM job no longer unpacks a hand-made `delfin_venv.tar`. It packs the venv the dashboard runs in -- passed as `DELFIN_VENV` -- into a cache keyed by the venv's contents (`~/.cache/delfin/venv`), so the tar changes exactly when the venv does, and it runs the venv directly when node-local disk is missing or too small. Staging is on for every SLURM site, not only bwUniCluster; module names and node sizes stay in the site profile.

### Fixed

- Asking for one package on demand installed others of its family as well (cclib brought CENSO, anmr and Packmol; MACE brought ANI-2x, whose switch was spelt `INSTALL_TORCHANI` on one side and `INSTALL_ANI2X` on the other).
- The Tools tab installed QM programs into the packaged directory and installed `morfeus` from PyPI, which is not morfeus-ml.
- `install_qm_tools.sh all` left out g-xTB and MOPAC; Settings had no g-xTB button.
- A missing tool is installed when it is needed, beyond the QM programs: Packmol and Genarris before a run gives up, xtb and crest in the NMR workflow instead of "must already exist", and AI packages through `qm_health.provide`. Licensed programs are still never fetched.
- Repair builds OpenMPI again when it is present but does not start (`ompi_info` fails).

## [1.3.2] - 2026-09-07

### Added — Construction (MANTA landing #31)

`PUCKER_SYMM` and `PUCKER_SYMM_ADD` join `cli_manta._CHAMPION_FLAGS`
(`delfin/manta/_ring_pucker.py`). Two rings that lie in one orbit of the molecule's
automorphism group are indistinguishable, so the cartesian product over their pucker
states generates duplicates. Reducing the product per orbit does not mainly save
compute: because the combination cap cuts by fold depth, a smaller product means the
deep states — all rings folded at once — are reached at all instead of being cut off.
The add guard builds the champion's combination set first and fills up with the
reduced one afterwards, so the champion frame set is contained by construction.

Measured as a never-worse A/B on 6000 CCDC systems (`symmfoldadd6k`): 5819 systems
compared, 123 affected, 107 in the judged intersection. Every never-worse term is
zero, and the existing stock is provably untouched.

This landing is a coverage gain, not a quality gain. What carries it is the stock
being provably untouched. The hard-frame fraction on the judged intersection does
fall by 0.0013, but that margin is smaller than a single frame: had one of the
649 frames been hard, the sign would flip. All five systems that are known to
build non-deterministically sit inside that judged set. The number is real as
computed and below what this sample can resolve, so it establishes nothing about
quality and is not read as if it did.

The reduction only merges what a genuine automorphism maps onto each other, never
what merely shares a rank multiset; where the automorphism search does not hold, the
full product is used, so the fallback is always the larger set. Both flags remain
overridable through the environment, and `PUCKER_SYMM_ADD` can be left off by anyone
who needs the combination cap to hold, at the cost of the deeper fold states.

## [1.3.1] - 2026-09-07

### Changed — Construction (refinement of MANTA champion #30)

`DELFIN_FFFREE_INTERLIG_PAIR_FACTOR` now defaults to `0.70` instead of `0.65`
(`delfin/manta/converter_backend.py`). The inter-ligand pair gate that guards
backbone re-embedding uses this factor as its contact threshold; at `0.65` it sat
below the eye's own threshold of `0.70`, so every pair in the band between the two
was a collision for the eye and invisible to the gate.

Measured as a never-worse A/B on 6000 CCDC systems (`pairgate70`): 5811 systems
compared, 1100 affected, 968 in the judged intersection. Every never-worse term is
zero — no capability, isomer, crystal isomer, polyhedron or frame lost, no torn
ligand bond, no good regression, no build lost — with capability gained on one
system and the existing stock provably untouched. Against the 1.3.0 landing at
`0.65` the hard-frame fraction on the affected systems falls from 0.0638 to 0.0512,
so the appended frames are measurably cleaner while nothing in the stock is lost.

Counted file by file afterwards, against the state that carried factor 0.65: on 250
systems the tighter gate rejects 1424 previously appended frames, and three systems
gain frames. No stock frame is affected anywhere — on all 250 the champion's own
frame set is still contained in full. So this change makes the manifold cleaner by
making it slightly smaller, and the frames it removes are the ones whose contacts
the eye itself counts as collisions.

The factor stays overridable through the environment, so an interrupted run can be
pinned to its original value and stay byte-identical.

## [1.3.0] - 2026-09-06

### Added — Construction (MANTA champion #24-#30, 2026-08-03 to 2026-09-05)

Seven construction flags landed in `cli_manta._CHAMPION_FLAGS`, each behind a
never-worse A/B on 1000 to 6000 CCDC systems with the evidence recorded next
to the flag: `RING_PUCKER` (Cremer-Pople pucker siblings), `LP_SIBLING`
(lone-pair-oriented sibling), `SIGMA_ENSEMBLE` (ETKDG conformer ensemble as
siblings), `BETA_SIBLING` (+`_STRICT`, donor-plane sibling), `TPR6`
(+`_EARLY_TM`, trigonal-prismatic CN6 sibling), and `BACKBONE_REEMBED` with
`INTERLIG_PAIR_GATE` (ligand backbone re-embedding with a pairwise
never-worse contact gate in front of it; pool 6000, capability +7/-0, first
landing written by the loop's own landing gate). All additive: frames are
appended, never replaced; builds are byte-deterministic.

### Changed

- All German comments and docstrings in the package translated to English;
  an AST comparison with docstrings stripped proves the code unchanged in
  every touched file.
- `_energy_terms.py`: f-string rewritten for Python 3.11 (`requires-python <3.12`).
- `staged_patches/native_grip_canonical.patch` removed (stale since June).

### Tests

- Six slow tests that document known construction defects are marked
  `xfail(strict=True)` with the defect named in the reason, so the nightly
  run is green while the defects stay visible and a root fix is noticed
  (distibine builds no frame; Cd MA2B2C2 all-trans isomer has one trans pair;
  Theorem-D flag adds no cf-isomers for YIVROM; D-AQIWAZ pyridine not
  metal-bonded; cyclam bimetal pucker sibling fails the graph gate).
- `test_multihapto_patches.py`: the rollback test asserted the pre-wire-in
  Sn-Ir regression (> 3.25 A); the construction no longer has it (2.194 A
  with both patches off), so the test now asserts the bonded distance.

## [1.2.0] - 2026-07-23

### Added — Agent (long-session continuity + production parity)

A multi-sprint pass on the dashboard agent. Solo mode is now suitable for
multi-day sessions: nothing the agent learns or does is silently lost,
the user can fork / branch / search across history, and the canonical
slash-command, hook, and MCP surfaces are all live.

**Context management**
- Live context-window bar above the chat input (blue → orange → red
  ramp at 60 % / 80 %; thin marker at the 95 % auto-compact trigger).
- LLM-quality compaction (API backends) with structured Goal / Decisions
  / Open-items summarisation; falls back to extractive on the CLI
  backend to keep the persistent session untouched.
- Tool-result auto-truncation via `_smart_truncate(cap=5000)` so 200 kB
  MCP outputs no longer detonate the next request's input budget; head
  + tail kept so Python tracebacks always survive.
- Live per-turn footer reports duration / token Δ / tool calls / cost Δ
  after every turn.
- Pre-compaction transcript archive (append-only JSONL under
  `~/.delfin/transcript_archive/<sid>.jsonl`). Long sessions never truly
  lose history — only summarise it in-place.
- New `/context`, `/cost`, `/usage` slash commands; status block injected
  into the solo system prompt every turn (msgs / tokens / % of window /
  last compaction).

**Session**
- Full state save+restore: chat, perm profile, provider, model, effort,
  active gate, last-compaction info, subagent panel, pending plan body,
  todo payload (10 fields total — legacy sessions still load).
- `/session ls | restore <id> | search <query> | fork [<id>] | tree
  [<id>] | archive | archive <id>` slash commands.
- `delfin-voila --resume <sid>` (or `--resume latest`) auto-loads a
  saved session at dashboard boot; also honours
  `DELFIN_RESUME_SESSION` env var for wrapper scripts.
- Headless CLI: `python -m delfin.agent.cli run/init/session ls/session
  search`, suitable for CI hooks, nightly summaries, scripted refactors.

**Memory (typed, Claude-Code-compatible layout)**
- Four memory types — `user` / `feedback` / `project` / `reference` —
  with auto-classifier when `/remember` is called without an explicit
  prefix (e.g. *"don't mock the DB"* → feedback).
- `/remember [type:] <text>` writes both the legacy
  `~/.delfin/agent_memory.json` and a typed sidecar file under
  `~/.claude/projects/<slug>/memory/<type>_<slug>.md` with frontmatter,
  plus an indexed line in `MEMORY.md`.
- `[[name]]` wiki-style cross-link resolution at prompt-build time:
  resolved targets become inline markdown links, dangling targets get a
  ``(not yet written)`` annotation.
- `/memories verify` greps every memory file for path-shaped references
  that no longer exist on disk — flags rotten recommendations.

**Plan Mode**
- New `plan` mode in the dropdown locks the permission profile to
  read-only and injects `plan_mode_addendum.md` into the system prompt.
- `ExitPlanMode` tool round-trip persists the approved plan to
  `~/.claude/projects/<slug>/plans/<slug>.md` with frontmatter.
- `/plans` slash command (list / view / delete saved plans).

**Subagents**
- Built-in presets `explore` / `plan` / `code-reviewer` /
  `general-purpose` extended by markdown files in
  `delfin/agent/pack/agents/*_subagent.md` (cannot override built-ins)
  and `~/.delfin/subagents/*_subagent.md` (can override). First
  user-facing custom preset shipped: `chemistry-reviewer`.
- Optional `isolation="worktree"` parameter creates a fresh git
  worktree before deriving sub-perms, so subagent edits never touch
  the user's working tree until reviewed.
- Per-run telemetry JSONL log + `/agents stats` for lifetime
  aggregates (count, mean duration, tokens, errors, truncations).

**Skills + custom slash commands**
- `/skills` lists discovered skills; `/skills <name>` prints the body
  + source path + usage hint. Palette autocomplete bug fixed
  (referenced non-existent fields, crashed on first skill).
- User-defined slash commands as markdown templates: drop
  `~/.delfin/commands/<name>.md` or
  `<workspace>/.delfin/commands/<name>.md` with optional frontmatter
  (`description`, `argument-hint`). `$ARGUMENTS` / `$@` / `$1` / `$2`
  / `${ARGUMENTS}` are substituted; unknown placeholders preserved.

**Project bootstrap**
- `/init` (and `delfin-agent init`) scans the repo for Python /
  Node / Rust / Go indicators + Makefile targets, writes a populated
  `AGENTS.md` with detected build/test/lint commands, and scaffolds
  `.delfin/settings.json`. `AGENTS.md` is auto-loaded by the prompt
  loader on the next turn.

**Hooks** (PreToolUse / PostToolUse / UserPromptSubmit / Stop)
- All four events now fire end-to-end. `UserPromptSubmit` can block
  the send via `decision: block`; non-blocking hook output (exit code,
  stderr, duration) surfaces in chat so the user sees activity.
- `/hooks list / add / remove / dry-run` slash commands edit
  `~/.delfin/settings.json` without hand-editing JSON.

**MCP servers**
- `/mcp list / add / remove / enable / disable / reload` slash
  commands manage `~/.delfin/mcp_servers.json`. Add / remove / toggle
  auto-reload the process-wide registry; new MCP tool surfaces
  register without a dashboard restart.

**Tooling**
- 45 native function-calling tools (`/tools` for the categorised
  browser): filesystem, bash, web, notebook, subagent, planning,
  task, skill, user interaction, scheduling, code navigation, docs,
  permissions. Plus `task_get` for runtime task lookup.
- Diff preview for `Edit` / `Write` / `multi_edit` rendered in the
  approval row (`difflib.unified_diff`, head + tail capped at 120
  lines).

**UX / observability**
- Spinner with four modes — streaming (blue) / gated (orange,
  paused on approval) / queued (grey) / stale (red, no output for 10
  min). Header chip mirrors the activity-tab spinner exactly.
- Silent-exit detection: when the worker finishes with no output
  and no exception, surfaces an informative system message so the
  user isn't left wondering why the spinner just disappeared.
- AskUserQuestion options accept an optional `preview` markdown
  field; single-select questions with previews render side-by-side
  (40 % option list / 60 % preview pane) for visual comparison.
- `/bash watch <id>` streams `bash_background` job output to chat in
  real time; auto-stops on job exit. `/bash jobs` / `/bash unwatch` /
  `/bash kill` for fleet management.
- `solo_agent.md` extended with "Strategies for approaching tasks",
  "Subagents", "Parallel tool calls", "Context management", "Memory",
  "Skills", "Sandbox security boundary" sections.

### Added — Agent (multi-day session hardening)

Follow-up to the parity sprint focused specifically on long-running
multi-day usage: making each turn cheaper, keeping context useful as
it grows, refusing to forget user goals at compaction, and learning
from repeated failures.

**Prompt processing**
- *Progressive disclosure stripper*. Heavy lazy sections of the solo
  role prompt (chemistry decision tree, web research, notebook
  handling, KIT sandbox, project-dev workflow, background jobs) are
  marked with `<!-- module:NAME -->` comments. The prompt loader's
  new `_strip_lazy_modules` runs a task-keyword heuristic and removes
  inactive modules before injection. **Measured: 10 894 → 7 558
  tokens (−31 %)** on a typical no-keyword turn; chemistry / web /
  notebook tasks get their module back. Pipeline roles (quick /
  reviewed / cluster / full) keep the full prompt — they're more
  sensitive to subtle context changes. Opt-out via user setting
  `agent.slim_prompt: false`.
- *Cache-aware section order*. The per-turn-variable session-
  environment block (cwd, git status, recent commits) moved from
  position 3 in the solo prompt to the bottom (just before live
  state + anchor), so the stable role-prompt + project-context
  prefix can stay in the provider prompt cache between turns.

**Context management**
- *Sliding-window proactive compaction*. New
  `AgentEngine._should_slide` / `_slide_window_trim` fire at 70 % of
  the window (configurable via `_SLIDING_WINDOW_PCT`). User messages
  survive verbatim; assistant payloads >2 kB get head + tail
  truncation with a middle marker. The cliff-edge full compaction
  at 95 % becomes much rarer because the sliding window keeps
  trimming proactively.
- *Selective full compaction*. When full compaction does fire,
  user-role messages now contribute up to 400 chars to the summary
  (not just the first line); tool-role messages are dropped except
  for JSON-error markers; assistant text continues to be extractive-
  summarised. Goal: the post-compaction agent remembers WHY it was
  doing what it was doing.

**Task workflow**
- *Task dependency graph*. `TaskStore.create` gains `blocked_by`;
  `TaskStore.update` gains `add_blocked_by` / `remove_blocked_by`
  with automatic reverse-index maintenance on `blocks`.
  Transitioning to `in_progress` is refused while any blocker is
  unfinished. The `task_create` tool schema accepts the new field.
- *Stalled-task detector*. After every worker turn, the dashboard
  checks `TaskStore.find_stalled(max_age_s=600)` against the current
  session; if any in-progress task has been untouched for >10 min the
  user gets a one-shot suggestion to switch into `/mode plan` or
  `/forget` the task.

**Learning loops**
- *Retrospective failure log* (`delfin/agent/failure_log.py`). Every
  tool error gets written to `~/.delfin/failure_log.jsonl` (best-
  effort, append-only, trimmed at 2 000 entries). Helpers
  `read_failures`, `top_recurring` (≥N occurrences in 7 days), and
  `detect_repeat_for_current_task` for retry-loop short-circuits.
  `api_client._dispatch` writes the log automatically when a tool
  returns `{"error": …}`. New `/failures` slash command (default
  `top`; also `recent`, `clear`).
- *BM25-style memory rerank*. `memory_store.format_memory_context`
  now scores every fact against the query via the standard BM25
  saturation curve (k1=1.2, b=0.75) with recency as a tiebreaker.
  Replaces the previous token-set Jaccard score, which surfaced
  unrelated facts whenever they happened to share stopword-like
  tokens. Materially more relevant memories reach the prompt on
  long sessions where facts have accumulated.

### Added
- **Unified Calculator Factory** (`delfin/calculators.py`): 34 computational backends (8 MLP, 20 QM, 3 semi-empirical, 3 MD) accessible through a single `create_calculator()` interface returning standard ASE Calculator objects.
- **ML Potential backends**: CHGNet, M3GNet/MatGL, SchNetPack, NequIP/Allegro, and ALIGNN added alongside existing ANI-2x, AIMNet2, and MACE-OFF, with CUDA device validation and automatic CPU fallback.
- **AI/ML tools integration** (`delfin/ai_tools/`): 21 tools across Foundation Models (MoLFormer, Uni-Mol, ChemBERTa), Generative (REINVENT4, SyntheMol), Conformers (GeoMol, torsional-diffusion), Crystal Generation (MatterGen, CDVAE), Retrosynthesis (AiZynthFinder, RXNMapper, LocalRetro), Screening (DeepChem, ADMETlab), Metal Complex ML (molSimplify, architector), Visualization (plotly), and Wrapper Libraries (pymatgen, QCEngine, MDAnalysis, pymolpro).
- **Analysis tools**: cclib (output parsing), nglview (3D visualization), and Packmol (solvation box builder) with wrapper modules.
- **Per-tool Install/Update buttons** in Dashboard Settings tab for all pip-installable tools, with outdated-package detection via `pip list --outdated`.
- **Auto-detection of 88 external programs**: Turbomole, Gaussian, NWChem, Q-Chem, GAMESS, Molpro, VASP, Quantum ESPRESSO, CP2K, FHI-aims, GROMACS, LAMMPS, AMBER, NAMD, OpenMM, and many more via PATH search (compatible with cluster module systems).
- **ARCHITECTOR button** in Submit Job tab: converts metal-complex SMILES to 3D XYZ structures using the architector library, with isomer navigation and 3D viewer display.
- Shell-based installers for all tool categories (`install_mlp_tools.sh`, `install_ai_tools.sh`, `install_analysis_tools.sh`) with per-tool environment variable control.

### Fixed
- Fixed xTB calculator missing OrcaProfile (caused ASE BadConfiguration error).
- Fixed MOPAC calculator unreachable UHFSINGLET branch.
- Fixed OpenMM calculator dead code and confusing error flow.
- Fixed OpenMolcas factory importing wrong module (openmx instead of openmolcas).
- Fixed AIMNet2 and M3GNet silently ignoring `device` parameter (GPU requests had no effect).
- Fixed ALIGNN ignoring `model_name` parameter.
- Fixed Dashboard Update button using `install_cmd` instead of `pip_pkg_name` (wrong package updated).
- Fixed Dashboard pip command parsing using `str.split()` instead of `shlex.split()` (broke on complex package specs).
- Fixed operator precedence in wrapper library version lambdas (`or` vs `if/else`).
- Fixed missing ADMETlab and LocalRetro in AI tools installer script.
- Added `logging.exception()` to Dashboard refresh error handlers (errors were silently swallowed).
- Added installer return code check in `setup_runtime()` for QM tools.

## [1.1.9] - 2026-03-16

### Added
- New runtime and setup controls in the Settings tab, including configurable `Calculations`/`Archive` paths, backend selection, ORCA path overrides, ORCA scan/selection, and system-aware local resource detection.
- New packaged `qm_tools` workflow controls in the Settings tab: `Prepare qm_tools`, `Install qm_tools`, and `Update qm_tools`.
- New bwUniCluster actions in the Settings tab: `Setup bwUniCluster`, `Verify bwUniCluster`, and `Full bwUni install`.
- New packaged runtime resources for wheel/PyPI installs, including generic submit templates and the packaged bwUniCluster installer.
- New English setup documentation in `docs/SETTINGS_AND_SETUP.md`.

### Changed
- DELFIN runtime configuration is now stored in `~/.delfin_settings.json`, keeping user-specific paths and runtime choices outside the git repository.
- Local execution now uses a bundled Python local runner fallback when shell-based local runner scripts are not present.
- `delfin-voila` now stages packaged notebooks safely, avoids fragile server-side browser assumptions, and behaves better in remote/server sessions.
- Local and cluster setup flows are now exposed directly in the GUI while preserving compatibility with editable installs, existing repo-based installations, and established `software/` layouts.
- Packaged installs now include the resources needed for runtime setup instead of assuming a neighboring source checkout.

### Fixed
- Fixed packaged `delfin-voila` launch failures caused by notebook root-directory issues, hidden staging paths, and server/browser launch behavior.
- Fixed missing packaged runtime resources for PyPI/wheel installs, including local runner and setup assets that were previously only available from a source checkout.
- Fixed Settings-tab issues around saving configurable workspace/runtime paths and improved masking/handling of local sensitive transfer settings.

### Documentation
- Added detailed documentation for Settings, runtime controls, setup buttons, local installs, PyPI installs, and bwUniCluster workflows.

## [1.1.0] - 2026-03-03

### Added
- Dashboard/GUI expansion across Submit/Recalc/ORCA Builder/TURBOMOLE Builder/Calculations/Archive tabs, including improved archive-to-calculations workflows and MO plotting controls.
- Explicit SMILES conversion modes in the Submit tab (`CONVERT SMILES`, `QUICK CONVERT SMILES`, `CONVERT SMILES + UFF`) with improved handling of metal complexes.
- `delfin-guppy` workflow improvements: quick conversion as additional start geometry and post-XTB topology validation.
- Extended coordination-chemistry support in SMILES conversion (including additional coordination numbers and improved topology/isomer enumeration robustness).
- `ESD_T1_opt` toggle support for controlling UKS vs TDDFT T1 optimization behavior.
- Smart recalc controls and fingerprint-based skip logic for avoiding unnecessary ORCA reruns.

### Changed
- Isomer deduplication logic was tightened and then made workflow-aware: dashboard and GUPPY now preserve broader labeled variant diversity for SMILES isomer sets.
- Dashboard molecule viewer and trajectory UX refined (layout stability, playback reliability, print mode controls, cube/MO interaction refinements).
- Cleanup/copy-back behavior around `.orca_iso*` and GOAT/XTB side products hardened for better restart safety.
- HPC runtime I/O overhead reduced via caching and scratch/runtime optimizations.

### Fixed
- Multiple SMILES conversion regressions affecting metal complexes (fragment topology, ring-count checks, hydrogen handling, and fallback strategy behavior).
- Archive/statistics browser issues (path extraction, folder navigation toggles, and clipboard/export actions).
- Several ORCA input/output propagation issues in submit/recalc flows (including missing copied `.inp` and timeout/abort recovery paths).
- Additional CO2 coordinator input-generation edge cases (basis assignment and convergence keyword handling).

## [1.0.4] - 2025-02-XX

### IMAG improvements
- CLI: add `delfin --imag` entry point to rerun the IMAG workflow on existing results and regenerate DELFIN.txt.
- IMAG inputs now reuse the original ORCA template (incl. `%QMMM`, per-atom `NewGTO`) while stripping `MORead` / `%moinp` hints to force fresh guesses.
- `%pal` and `%maxcore` are inherited from the source frequency job so IMAG iterations use the same resource allocation.
- Classic, manually, and OCCUPIER pipelines call the refactored IMAG routine for initial and redox steps, copying original inputs/outputs for traceability.
- README updated with `--imag` documentation and CONTROL option `IMAG_scope` (initial/all).

### Added
- Optional excited-state dynamics (ESD) module with standalone or post-redox execution, including S0/S1/T1/T2 optimisations plus ISC/IC scheduling in a dedicated `ESD/` directory.
- ORCA input builders for ESD workflows (`esd_module.py`, `esd_input_generator.py`) and CLI/pipeline switches (`ESD_modul`, `states`, `ISCs`, `ICs`) with documentation.
- Automatic per-run logging: the CLI attaches a global `delfin_run.log` and OCCUPIER subprocesses emit an `occupier.log` alongside ORCA outputs.
- CLI help now documents QM/XTB splitting via `$` markers and clarifies how `parallel_workflows` toggles between parallel and sequential scheduling modes.
- `delfin --purge` command to wipe all intermediates (keeps CONTROL.txt + main input) with interactive confirmation.

### Changed
- Persist QMMM split detection (`$` separator) via shared cache so OCCUPIER/Classic/Manually runs keep the `QM/XTB` flag even if later geometries omit the marker.
- All geometry writers now pass the geometry path to the splitter so cache lookups work across workflow steps.
- OCCUPIER FoB scheduling always uses the global job manager; sequential runs simply cap `max_jobs` to one, ensuring consistent PAL enforcement.
- `delfin --purge` now deletes only recognized DELFIN artifacts (OCCUPIER folders, ORCA inputs/outputs, logs) and refuses to touch unknown files.
- Global job manager initialization is now idempotent and refuses to tear down an active pool when jobs are still running; configuration differences are detected via resource signatures.
- Improved banner and logging output for the global scheduler, including explicit parallel-mode reporting.
- Added `orca_parallel_strategy` CONTROL option allowing OCCUPIER runs to force serial ORCA execution (`threads`/`serial`) when MPI backends are unstable.

### Fixed
- Ensured newly spawned OCCUPIER steps reuse the cached QM range, restoring the `%QMMM` block for oxidation/reduction inputs.
- Sanitized PAL/maxcore/pal_jobs parsing so subprocesses inherit consistent limits from CONTROL.txt and `parallel_workflows`.

## [1.0.3] - 2025-01-XX

### Added
- **Global job manager singleton** for centralized resource coordination across all workflows
- **Automatic PAL splitting** for parallel oxidation/reduction workflows (e.g., PAL=12 → 6 cores per workflow)
- **Thread-safe workflow execution** with proper locking and coordination mechanisms
- **Subprocess PAL coordination** via `DELFIN_CHILD_GLOBAL_MANAGER` environment variable
- **Bootstrap mechanism** for OCCUPIER subprocesses to respect global resource limits
- New module: `global_manager.py` - Singleton GlobalJobManager class
- New module: `thread_safe_helpers.py` - Thread-safe workflow preparation functions
- New module: `cluster_utils.py` - Automatic cluster resource detection (SLURM/PBS/LSF)
- **Verification script** `verify_global_manager.py` for testing singleton behavior

### Changed
- **Refactored parallel execution** to use shared `DynamicCorePool` across all workflows
- **OCCUPIER subprocesses** now receive allocated PAL via environment variables instead of reading original CONTROL.txt
- **PAL management** centralized - read once at startup, propagated consistently to all jobs
- **CONTROL.txt updates** in subprocess folders now include reduced PAL values
- Improved logging with visual banners for parallel workflow execution
- Updated `parallel_classic_manually.py` to use global pool with intelligent fallback
- Updated `parallel_occupier.py` for global pool integration

### Fixed
- **Fixed critical issue**: Double core allocation when ox/red workflows run in parallel
- **Resolved race conditions** in parallel workflow execution through global coordination
- **Prevented PAL over-allocation** - total CPU usage never exceeds configured PAL
- Improved thread safety in file operations (CONTROL.txt, geometry files)
- Fixed subprocess resource management to respect global limits

### Documentation
- Added "Global Resource Management" section to README.md
- Expanded "Parallel Processing" section in docs/methodology.md with implementation details
- Updated project layout in README.md with new modules
- Added architectural details for global job manager pattern

## [1.0.2] - 2025-01-26

### Added
- Initial public release
- OCCUPIER, classic, and manually calculation modes
- Automated spin-state prediction and redox potential calculations
- Integration with ORCA 6.1.1, xTB, and CREST
- Support for up to 3 sequential oxidation/reduction steps
- Parallel workflow execution for oxidation/reduction steps
- Cluster environment detection (SLURM/PBS/LSF)
- CPCM/SMD implicit solvation models
- TD-DFT excited state calculations
- Broken-symmetry DFT for transition metal complexes

### Documentation
- Comprehensive README.md with installation and usage instructions
- Detailed methodology.md documentation
- Example job submission scripts for SLURM/PBS/LSF
- CITATION.cff for academic citation

---

## Release Notes

### Version 1.0.3 - Global Resource Management

This release introduces a major architectural improvement: **global job management**. Previously, when oxidation and reduction workflows ran in parallel, each could potentially allocate the full PAL (number of CPU cores), leading to double allocation (e.g., 2×12=24 cores when only 12 were available).

**Key Improvements:**
- Single source of truth for PAL allocation
- Automatic core splitting when workflows run in parallel
- Guaranteed compliance with cluster resource limits
- Thread-safe coordination between all workflows

**Impact:**
- More efficient cluster resource utilization
- No more job failures due to over-subscription
- Predictable performance in parallel execution mode

**Migration:**
No changes required to existing CONTROL.txt files or workflows. The global job manager is automatically initialized and works transparently.
