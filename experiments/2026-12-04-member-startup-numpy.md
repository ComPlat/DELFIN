# Member start-up: what `import numpy` costs, and what pins it

Measured 2026-12-04 (arm g2-a2) on the host the defect was reported from: **384
cores**, load average 19-24 during the runs, CPython 3.11.16, numpy 1.26.4 with
OpenBLAS (`numpy.__config__`: `USE_OPENMP=`, `MAX_THREADS=2`, `NO_AFFINITY=1`).
`delfin` in every run was this worktree's
(`PYTHONPATH=. python3 …` prints `delfin.__file__` = the worktree).

Driver: `experiments/member-startup-numpy.py`. Population: this host only; the
numbers do not transfer to a different core count, BLAS build or load.

## Prediction (written first — `scratch/PREDICTION.md`)

> outside the cage, no pin: 60-90 ms; cage, no pin: 100-400 ms; cage, pinned to
> 2: 80-150 ms — and the code fact under test: **a member's environment carries
> no pin at all** on `origin/main`, because `wave._launch` copies `os.environ`
> and adds nothing.

## What was measured

Median of 9 runs per case, wall time of one interpreter start, `-X importtime`.

### `python -X importtime -c 'import numpy'`

| case | median (ms) | vs unpinned |
|---|---|---|
| unpinned | **302.7** | 1.0x |
| `OPENBLAS/OMP/MKL_NUM_THREADS=1` | 82.6 | 3.7x faster |
| `…=2` | 83.2 | 3.6x faster |
| `…=4` | 114.4 | 2.6x faster |
| the member cage's own env (`branch_cage.scrub_env`) | 117.2 | 2.6x faster |

(The cage env row is faster than unpinned only because *this measurement
shell* already exports `…=4`, and the cage's allow-list passes those names
through — see the next section. A tick started by a systemd user unit exports
none of them; there the member inherits nothing.)

An earlier run of the same script with the shell's pins still in place gave
4.85 ms pinned at 1 and 31.2 ms "unpinned" — that first "unpinned" row was the
inherited 4, not zero. It is quoted here only because the mistake is the point:
a member's start inherits whatever the tick had, which is why the fix has to
set the number rather than hope for one.

### The whole start of the agent a member runs

`from delfin.agent import cli` + `cli.main(['chat','-p',…,'--isolate',
'--unattended'])` — the product entry point, not a helper. Median of 5-7.

| case | median (ms) | vs unpinned |
|---|---|---|
| unpinned | **498** | — |
| `…_NUM_THREADS=4` (the cap `calc_policy.default_threads` returns here) | 343 | 1.45x faster |
| `…=1` / `…=2` | 282 / 283 | 1.76x faster |

**numpy enters that path at all**, which the brief's stack (`numpy.core.
_multiarray_umath`, `importlib._bootstrap._find_and_load`) required but did not
establish: traced with an `__import__` spy, the first numpy import of a member's
`chat` start comes from `delfin/tools/geometry_edit.py:42`, through
`<frozen importlib._bootstrap>:_find_and_load` →
`_find_and_load_unlocked` → `_load_unlocked` → `exec_module`. The frame the
defect reports is this one.

## What this establishes, and what it does not

Established (measured, on this host):

1. numpy's import cost on this build is **set by the thread count**, 302.7 ms
   unpinned against 82.6 ms at 1 — a factor of 3.7, on 384 cores.
2. A member's start pays it: the same factor appears in the member's own entry
   point (498 → 282 ms). numpy is imported on that path (verified importers:
   `delfin/tools/geometry_edit.py:42`, `delfin/agent/campaign.py:38`); the
   INTEGRATOR CAVEAT is that which importer actually carried numpy into the
   defect's start was NOT established — treat the chain as unverified, and the
   pin's value does not depend on it.
3. The environment a member's start gets is the tick's own, filtered: the cage's
   `_KEEP_ENV` passes `OMP/MKL/OPENBLAS/NUMEXPR_NUM_THREADS` through **if they
   are already set** and `wave._launch` sets none, so a tick started as a
   systemd user unit hands the member no pin.

**Not** established, and not claimed: that these milliseconds are the 8 hangs of
2026-12-04. A hang is not a slow import, and the log's `KeyboardInterrupt` needs
a signal this arm could not reproduce (see the next section). What the numbers
do say is that on this host the unpinned start is the slow one, by a factor a
member pays on every start, and that nothing in the product pins it.

## Where the SIGINT comes from

Searched, not guessed: no timer inside `delfin/agent/swarm/*` sends a signal to a
member. `wave.stop` sends SIGTERM then SIGKILL (`wave.py:1360`), never SIGINT;
`guard.emergency_stop` calls `wave.stop` and stops the slice; `find_stalls` only
reports. The SIGINT therefore arrives from outside the swarm's own timers — a
`kill -INT`/`delfin stop` (which sends SIGINT by default, `cli.py:1270`), or
whatever the operator ran. That is why item 2 is fixed on the **classification**
side, where the defect is measurable inside the product: a start that never
reached its first turn was being counted as the member's own failure.

## The cage on this host

`branch_cage.argv`'s bwrap refuses here: `bwrap: loopback: Failed RTM_NEWADDR:
Permission denied` — so no number in this file was measured *inside* bwrap. The
cage's environment (`scrub_env`) and its argv were both exercised; the sandbox
itself was not. `systemd-run --user --scope` also refuses (`Failed to connect to
bus: Permission denied`), so the member's cgroup was modelled as
`taskset -c 0,1` (two cores = `CPUQuota=200%`), not measured under a real
cgroup.
