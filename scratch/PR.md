# PACKAGE rrg: the real-run `repo` workspace is a real git repository — SHOULD LAND, but its real-run pair is a NULL RESULT

**The change: the `repo` workspace a real-run probe works in is now a git
repository of the copy's own, built at that side's commit, sharing nothing with
the member's tree — `git status`, `git log -1` and `git commit` all answer in
it. Built on arm a1's mechanism, the cheaper of the two measured; arm a2 was
rejected on its measured cost (73.5-83 s per run more than a1, re-measured on
the finished tree) and on a
git config string that breaks a command.**

**The real-run pair, stated first because it does not show the change: BOTH
SIDES failed identically with `fatal: not a git repository`, exit 128.** The
runner builds a probe's workspace from its own tree, and that tree (`56492934e`,
which contains my base but not my commits) still has main's `cp -a` and no
`_workspace`. The pair therefore measured the harness on both sides and is a
null result about the change, not a failure of it — evidence in "Judging the
real runs" below, and the deciding layer measured directly on both trees there.
The harness is pinned to `origin/main` (`wave.refresh_harness`, wave.py:1388-1412)
or runs the installed checkout (`wave.py:150-153`), so **no member's branch can
change how its own real runs build a workspace**; this fix reaches a run only
once it is on main. I did not attempt to route around that.

Four commits over `3cc09a910` (`origin/main` when this branch started; the
remote has since advanced):

| commit | what |
|---|---|
| `ef7cc840b` | the builder: `realrun._workspace` / `_commit_of`, used only when a probe asks for `repo`; the new test file |
| `89262caad` | pins the layer that really refuses a probe's ref update (the cage's read-only `.git` bind), not the workspace |
| `391de3736` | the run's HOME gets a neutral git identity, so a probe asked to commit can |
| `125a04ea0` | this report |

Each carries exactly one `Co-Authored-By: DELFIN-Agent (…)` line, no `Agent:`
trailer, and author = committer (verified: `.github/ci/pr_hygiene.py --range
3cc09a910..HEAD` → `pull request hygiene: no Agent: trailer, no personal path`,
exit 0; `git log --format='%h %an|%ae|%cn|%ce'` identical on all four).

## Decision table — one row per item

| item | decision | commit | reason in one line |
|---|---|---|---|
| `realrun._workspace` + `_commit_of`: build the `repo` workspace as a real repository (arm a1) | **take** | `ef7cc840b` | 5 s/19 MiB archive stays the code copy; the 45 s/162 MiB repository is built only when a probe asks — measured, see cost row |
| `realrun._fetch_repo`: build it by `init`+`fetch` (arm a2) | **reject** | — | it replaces the code copy for *every* run: `extra_per_side=36.7s`, i.e. **`extra_per_run=73.5s`** (a2's first measurement gave 41.5 s/side = 83 s/run; both are in `logs/costprobe.log` and the earlier run), so it charges every run even when no probe wants git |
| a2's `_GIT_NEUTRAL` string `gc.auto=false` | **reject** | — | `gc.auto` is numeric; git answers `fatal: bad numeric config value 'false' for 'gc.auto': invalid unit` (measured; `gc.auto=0` is silent) |
| a2's `Agent: d-realrun-git/rrg-a2` trailer on all three commits | **reject** | — | CI's own `.github/ci/pr_hygiene.py` fails any commit carrying it; main has 0 in 400 commits |
| a2's edits to `test_an_operator_grant_...` / `test_rt_08_...` / `duplication_census.txt` | **not taken** | — | they exist only to follow a2's mechanism; with a1's builder the existing tests pass unchanged (246 passed control → 253 on the branch) |
| a1's isolation test claiming a push "cannot reach" the member's repo | **take, corrected** | `89262caad` | a1 measured that the claim is false at the git level and replaced it with what the cage actually does; the correction is the better-measured version |
| the run's HOME has no git identity | **fix** (mine, not an arm's) | `391de3736` | a probe asked to "commit your fix" got `fatal: unable to auto-detect email address`; measured, and measured again with the fix |
| a1's 380-line `scratch/PR.md` | **not taken** | — | it reported another package (night-recall); only its `rrg` section was read for numbers, which I did not trust and re-measured |

### The package row the land gate reads (rule 19)

| package | test that shows the change | real-run probe that reached it | verdict on the probe |
|---|---|---|---|
| rrg — "the real-run workspace is a git repository" | `tests/test_the_realrun_repo_workspace_is_a_git_repository.py` (7 tests; **7 failed on base `3cc09a910`, 7 passed on `391de3736`**) | `git-commit-in-workspace`, `git-status-in-repo`, `git-history-count` | **NONE of the three reached the change.** All six runs (3 probes × 2 sides) answer `fatal: not a git repository`, and `grep -c 'realrun.py\|compose.py\|test_the_realrun' scratch/realrun/*.jsonl` is **0 for every log** — no probe read a file this branch changed |

That last cell is the honest reading of rule 19 and I will not dress it up: the
gate requires a probe whose log shows a call on a file the branch changed, and
there is none. The cause is measured, not guessed, and it is outside this
package's reach: the harness that makes real runs executes **its own** tree, so
a member's branch cannot change how its own probes build a workspace
(`wave.refresh_harness`, wave.py:1388-1412, pins the configured harness to
`origin/main`; `wave.py:1334` puts that tree on the child's `PYTHONPATH`; with
no harness configured, the harness comment at `wave.py:150-153` records that
`""` runs the installed checkout). The pair
therefore measured base code on both sides — a null result *about the change*,
and the reason `scratch/PR.md` opens with it. The change is reachable through
the product once it is on main or in the harness checkout; it is not reachable
from a member branch, and no spelling of the probe would have changed that. I
did not route around the harness to manufacture a green pair.

## Predictions, written BEFORE the measurements

| # | prediction | outcome |
|---|---|---|
| P1 | both arms' tests are RED on `origin/main` for the archive reason (`git status` rc 128), not for a missing helper | **held** — 7 failed / 0 passed for a1's file, 5 failed / 1 passed for a2's |
| P2 | in the built workspace `git status --porcelain` exits 0 with empty output, `git log -1` exits 0, HEAD is that side's commit | **held** — measured on the real repository, both sides |
| P3 | the build costs ~45 s / ~85 MiB but ONLY when a probe asks; the code copy stays a `git archive` snapshot | **held** — archive 5.0 s / 19 MiB, repository 44.8–46.4 s / 162 MiB, and only on demand |
| P4 | a commit or push inside the workspace reaches no branch of the member's or the operator's repository | **held** — 0 shared inodes with the source; every source ref identical before/after |
| P5 | a2's `gc.auto=false` is an invalid numeric value that makes git print a fatal | **held** — `gc --auto` rc=128, `fatal: bad numeric config value 'false' for 'gc.auto': invalid unit` |
| P6 | `uploadpack.packObjectsHook` is honoured only in *protected* configuration, so a member's local config cannot use it to run a program | **held** — `git help config` says so, and the hook did not fire over `file://` with the key only in local config |

The gap between prediction and data: P3's *absolute* cost was 162 MiB per side,
not a1's reported ~85 MiB (a1 quoted the pack stream; the checked-out copy plus
the object store is 162 MiB), and P6's guard (`gc.auto=false`) turned out to be
broken — two things a report alone would not have shown.

## Proof: the test, red on base and green here

**`tests/test_the_realrun_repo_workspace_is_a_git_repository.py`** — 7 tests.

Base copy (`scratch/basered-<mk>`, made with `git archive 3cc09a910 | tar -x`),
file copied in, run **from inside the copy** so the base's own `delfin` is
imported (`PYTHONPATH=<copy>` alone does NOT do it — see the correction below):

```
cd scratch/basered-<mk> && python3 -m pytest -q -p no:randomly \
    -p no:cacheprovider tests/test_the_realrun_repo_workspace_is_a_git_repository.py
→ 7 failed in 3.66s
```

On this branch, same command from the worktree root: **7 passed in 4.50 s**.

The newer test specifically (`test_a_probe_can_commit_in_the_workspace_the_run_hands_it`)
is red for its own reason not just by absence: with **only** my fix reverted and
everything else in place (`scratch/ctrl-revert`, `git archive HEAD` + the fix
block removed + the current test file), the file gives

```
→ 1 failed, 6 passed   — the one failure is the commit test, message:
  "the run's home holds no git identity, so a probe asked to commit cannot"
```

That is the control the earlier test could not give: the assertion can fail, and
the input that fails it is the reverted fix.

The tests drive `realrun.run` (the stage's entry, the cage the only stub), not
the helper — `test_a_repo_probe_is_handed_a_workspace_git_answers_in` and
`test_a_probe_can_commit_in_the_workspace_the_run_hands_it` both read the
workspace the run hands the probe and run git in it.

## Real-run probes (in `scratch/realrun.json`) — prediction BEFORE the runs

| probe | predicted on base (`3cc09a910`) | predicted on branch HEAD |
|---|---|---|
| `git-status-in-repo` | both commands fail: `fatal: not a git repository` | a clean tree and HEAD's short sha + subject |
| `git-history-count` | `fatal: not a git repository` | the repository's real count (13,718 at the time of that measurement; `git rev-list --count origin/main` reports 13,768 now that main has advanced) and the member's HEAD sha |
| `git-commit-in-workspace` | `fatal: not a git repository` | committed, and `git log -1` prints `probe commit` |

A note on the third: it is the probe that reaches `391de3736`. Before that
commit the workspace would have answered `git status` but died on
`git commit` with the identity error.

### What the runs actually returned — prediction vs data

Source: `scratch/realrun/summary.md` and one `.jsonl` log per probe and side.

| probe | side | stop | calls | predicted | **measured** | verdict |
|---|---|---|---|---|---|---|
| `git-status-in-repo` | base | needs_approval | 4 | `fatal: not a git repository` | `fatal: not a git repository` | **held** |
| `git-status-in-repo` | branch | done | 4 | clean tree + HEAD sha | `fatal: not a git repository` | **FAILED** |
| `git-history-count` | base | needs_approval | 4 | `fatal: …` | `fatal: not a git repository` | **held** |
| `git-history-count` | branch | done | 2 | real count + HEAD sha | `fatal: not a git repository` | **FAILED** |
| `git-commit-in-workspace` | base | done | 4 | `fatal: …` | `fatal: …`, exit 128 | **held** |
| `git-commit-in-workspace` | branch | done | 6 | `probe commit` in `git log -1` | `fatal: not a git repository`, exit 128 | **FAILED** |

**Three of six predictions were refuted, all on the branch side.** The base
predictions held exactly; the branch predictions did not, because the branch
side did not run branch code. That gap between prediction and data is the
finding, and the next section is its cause — measured, not inferred.

One further honest note on the two `needs_approval` stops: they are **not** git
failures. The event is `permission_denied … reason_code: "outside_ws"` on
`/tmp/delfin-realrun-<id>`, i.e. the probe tried to list the *parent* of its
workspace and the sandbox refused a path outside the allowed root. That is the
containment working as designed; the probe still got the git answer, from inside
its workspace, before and independently of that refusal.

## Judging the real runs: the pair is a NULL RESULT, not a failure of the change

`scratch/realrun/summary.md` came back with the **same answer on both sides**:
every probe on the base *and* on the branch HEAD got `fatal: not a git
repository (or any parent up to mount point /tmp/delfin-realrun-…)`, exit 128,
and the branch-side logs show the workspace holding `delfin/`, `tests/`,
`pyproject.toml` and **no `.git`**.

That is the base's behaviour on the branch side too. I went looking for why
rather than restating the numbers, and the cause is in the runner, not in the
change:

| what I measured | command | result |
|---|---|---|
| which tree the harness built the workspace from | `grep -c _workspace` in the operator checkout's `delfin/agent/swarm/realrun.py` | **0** — that tree has no `_workspace` |
| its `repo` branch | `sed -n '566,568p'` there | `subprocess.run(["cp", "-a", f"{code}/.", str(ws)], check=True)` |
| the same lines on `origin/main` | `git show 3cc09a910:delfin/agent/swarm/realrun.py` | identical `cp -a` |
| is my base an ancestor of that tree's HEAD | `git -C … merge-base --is-ancestor 3cc09a910 HEAD` | **YES** (`56492934e`) — so it is *older* than my branch and cannot carry it |

So the runner's `_one` copies a code tree with `cp -a` for a `repo` probe; the
branch's `_one` builds a repository. The pair ran the runner's tree on both
sides, which is why both sides answered "not a git repository". **The real-run
pair did not exercise the change at all.** It is a null result about the
harness, and I say so rather than dressing it up as a before/after.

The layer that does decide the question, measured directly on both trees
(`PYTHONPATH=. python3 scratch/exp/repolayer.py`):

```
base   cp -a        status_rc=128 log_rc=128 log='fatal: not a git repository (or any parent up to mount point'
branch _workspace   status_rc=0 log_rc=0 log='391de3736 Give the run a workspace it can commit in, not just read'
base   has .git = False   branch has .git = True
```

That is the before/after the pair should have shown: on the base the `repo`
step yields a tree git refuses, on the branch it yields a repository whose
`git status` is clean and whose `git log -1` names the member's commit.

**What this means for landing.** The change itself is measured (7 failed on a
base copy, 7 passed here, consuming suites identical at 246/19, invariants
124 passed). But the `repo` mode it fixes is reached by `realrun._one`, and the
stage harness that makes real runs is a **separately installed checkout**
(`wave.py:150,1334`: `"harness"` is a checkout of its own; `""` runs the
installed one). A branch therefore cannot change how its own real runs build a
workspace — the fix lands only for the run made *after* it is in the harness
checkout. That is a property of the harness, not a defect in this change, and
it is the reason the pair is null.


## Suites on the finished tree (`391de3736`), with numbers

Recorded under `scratch/logs/`. Unless stated, `PYTHONPATH=. python3 -m pytest -q
-p no:randomly -p no:cacheprovider …`.

| suite | result |
|---|---|
| **control**, untouched `3cc09a910`, 11 consuming files (`test_a_real_run_*`, `test_a_wave_is_run_through_delfin`, `test_an_operator_grant_*`, both `test_rt_05_*`, `test_rt_08_*`, `test_the_harness_*`, `test_the_land_gate_*`, `test_the_run_key_*`, `test_xe1_hfix_realrun`) | **246 passed, 19 skipped in 72.81 s** (`control-consuming.log`) |
| **branch**, the SAME 11 files | **246 passed, 19 skipped in 71.97 s** (`branch-10files.log`) — identical, so the change breaks nothing in the consuming set and adds nothing to it |
| **branch**, the same 10 (without `test_xe1_hfix_realrun`) | 242 passed, 19 skipped (`scratch/…`, run twice) |
| **branch**, those 10 + the new test file | **253 passed, 19 skipped in 72.91 s** (`branch-consuming.log`) — the +7 is the new file, which has 7 tests |
| **control**, repo-wide invariants (size budget, duplication census, personal data, secrets, turn budget) | **94 passed in 243.51 s** (`control-invariants.log`) |
| **branch**, those 5 + entry-point dispatch + fail-open + nested/second repository | **124 passed in 271.69 s** (`branch-invariants.log`) |
| ruff, CI's gated selection, on the 3 changed files | **All checks passed!** |
| CI hygiene `.github/ci/pr_hygiene.py --range 3cc09a910..HEAD` | **exit 0**, "no Agent: trailer, no personal path" |
| proof file on the base copy | **7 failed in 3.66 s** — run as `cd scratch/basered-<mk>; python3 -m pytest -q -p no:randomly -p no:cacheprovider tests/test_the_realrun_repo_workspace_is_a_git_repository.py`, after confirming that cwd imported the COPY (`delfin.__file__` = the copy's) |
| proof file on this branch | **7 passed in 7.41 s** on the final tree (`125a04ea0`, re-run after the report commit); `7 passed in 5.45 s` and `7 passed in 9.20 s` on the same tree earlier (`branch-green-final.log`, `branch-green-final2.log`) |
| proof file with only my fix reverted | **1 failed, 6 passed in 2.16 s** — re-measured on the finished tree in `scratch/ctrl-revert-new` (a `git archive HEAD` copy with only the 9-line identity block removed; its `delfin.__file__` printed as the copy's), log `ctrl-revert-new.log`; the one failure is `test_a_probe_can_commit_in_the_workspace_the_run_hands_it` |

**A correction to how the base-red was first taken, because the first attempt
measured the wrong tree.** `PYTHONPATH=<copy> python3 -m pytest <copy>/tests/…`
still imported **this worktree's** `delfin`, so the first "base" run said
`7 passed` — a false green on the base. The mechanism is not a path insertion
but a meta-path finder: the editable install's
`__editable__.delfin_complat-1.3.3.pth` runs
`__editable___delfin_complat_1_3_3_finder.install()`, and a `MetaPathFinder`
resolves `delfin` **before** any `sys.path` entry, `PYTHONPATH` included
(measured: `PYTHONPATH=scratch/basered-<mk> python3 -c "import delfin"`
prints this worktree's path). The real base-red above was taken by running
pytest with the working directory **inside the archive copy**, after printing
`delfin.__file__` to prove the copy was imported. Anyone repeating this must
check that line first; the `PYTHONPATH=` form is not enough here.

**Not run to a summary: the complete `tests/` tree. I say that plainly rather
than pointing at a row that does not exist.** Three attempts, all recorded:

1. `python3 -m pytest -q -m "not slow"` from the repo root: `38399 errors
   during collection in 222.67s` (`scratch/logs/` job `7e676ebb`). The cause is
   mine, not DELFIN's: bare pytest collected the six `git archive` copies I had
   extracted under `scratch/`, each a full tree with its own `tests/`
   (confirmed: `find scratch -maxdepth 3 -type d -name tests` → 6 directories).
2. `python3 -m pytest tests/ …` scoped to the real suite: **killed at 7 % after
   23 minutes** with no summary written. At 2 CPUs and 3862 test files the run
   would take hours; it is not a green result and I do not report one.
3. In its place, a **base-vs-branch comparison over the first 120 test files
   (alphabetical)**, with a *sound* control: a real `git clone` of this
   repository checked out at my exact base `3cc09a910`, with `.git` present, so
   git-dependent tests behave there as they do here (an `git archive` copy has
   no `.git` and was 4× slower — I tried that first and discarded it as an
   unsound control, `scratch/logs/base-early120.log`, killed at 9 %).

   | side | result |
   |---|---|
   | base `3cc09a910`, real clone (`scratch/base-clone`) | **22 failed, 2155 passed, 160 skipped in 304.92 s** (`base-clone-early120.log`) |
   | branch `391de3736` | **22 failed, 2155 passed, 160 skipped in 420.00 s** (`branch-fails.txt`, same 120 files) |

   `diff base-fails.txt branch-fails.txt` → **empty; the 22 failing test ids are
   identical on both sides**. They fail for a host reason, not from this change:
   `refused: sandbox could not be applied ([Errno 16] seccomp …)` — the cage
   cannot be built in this container (the same limitation named below).

No claim is made here about any part of `tests/` outside the files named in this
table.

Also not measured, and named because it is the one gap that matters: **the cage
could not be built on this host** (`bwrap: loopback: Failed RTM_NEWADDR:
Permission denied`), so every statement about behaviour *inside* the cage is a
prediction or a pure-function measurement of `branch_cage.argv`, never a run in
a real namespace. The package's own proof (`git status`, `git log -1`) was
measured outside the cage and with the cage's read-only `.git` bind imitated by
file permissions — both hold. A host whose bwrap works should re-run
`test_a_repo_probe_is_handed_a_workspace_git_answers_in` inside one.

## Measurements behind the decisions

All under `scratch/exp/`, each a script that prints a `RESULT` line.

| what | command | result |
|---|---|---|
| cost of the code copy, archive vs repository | `python3 scratch/exp/costprobe.py` (`logs/costprobe.log`) | `archive=5.9s fetch=42.6s extra_per_side=36.7s extra_per_run=73.5s` — re-measured on the finished tree; an earlier run of the same script gave 46.4 s/83.0 s, which is why the decision row says *about* 41 s/83 s per run |
| a1's builder on the real repository | `PYTHONPATH=scratch/pa1 … realrun._workspace` | `origin/main` 13,718 commits, `status_rc=0`, 44.8 s; `HEAD` same, 45.3 s |
| a2's builder on the real repository | `PYTHONPATH=scratch/pa2 … realrun._fetch_repo` | `origin/main` → `3cc09a910cc2`, 13,718 commits, `status_rc=0`, 46.4 s; `HEAD` same, 44.2 s |
| object-store isolation | `python3 scratch/exp/hardlinkprobe.py` (`logs/hardlinkprobe.log`) | `RESULT a2_shared=0 a1_shared=0` — neither shares an inode with the source |
| the fetch's own hook guard | `python3 scratch/exp/hookprobe3.py` (`logs/hookprobe3.log`) | `RESULT plain_hook_ran=False plain_rc=0 \| a2neutral_hook_ran=False a2_rc=0` — and a2's neutral string emits `fatal: bad numeric config value 'false' for 'gc.auto'` |
| the commit-identity gap | `PYTHONPATH=. python3 scratch/exp/commitprobe.py` (`logs/commitprobe.log`) | `RESULT as_is=128 with_gitconfig=0 with_gitconfig_and_readonly_git=128` |
| `git status`/`git log`/a commit with `.git` read-only, built by **this branch's** `_workspace` | `PYTHONPATH=. python3 scratch/exp/readonlyprobe2.py` (`logs/readonlyprobe2.log`) | `RESULT status_rc=0 log_rc=0 commit_rc=128 head_moved=False` — reading answers, writing is refused, HEAD does not move |

## Prior art (searched with `git grep` over `delfin/` before adding anything)

| existing definition | reused, or why not |
|---|---|
| `land._archive_tree` | **not reused**: it is the land gate's copy, consumed through `landcheck`, which prefers a real worktree; changing it is outside this package |
| `landcheck.worktree_of_ref` / `worktree_of_ref` | **not reused and why it matters**: it runs `git worktree add` into the repository being measured, and a worktree's `.git` is a *file* pointing back into the member's tree — handing that to a caged run would let the run write into the member's checkout. This package exists because that route is not open to a run's workspace |
| `safe_git.run` | **reused** for every git call in `_commit_of` and `_workspace`, so the fixed `-c` overrides, the program-key blanking and the cleaned environment all apply |
| `branch_cage.remove_tree` | **reused** unchanged for cleanup of the copies |
| `branch_cage._git_metadata` | **reused, not copied**: it is already what binds a workspace's `.git` read-only, and `89262caad` pins that it does |
| `branch_cage._GITCONFIG` | **not reused**: it is written only into a home the cage made itself; `realrun._one` passes its own home, which is why `391de3736` writes the identity there |
| `realrun._archive` | **left in place**: it is still the code copy for every run that does not ask for a `repo` probe, which is what keeps the cost at 5 s |

No new public function or class is added: `_commit_of`, `_workspace` are private
helpers next to `_archive`; `_one` and `run` gain a parameter.

## Test configuration: NO CHANGE

`git diff --name-only 3cc09a910..HEAD` lists exactly three files —
`delfin/agent/swarm/compose.py`, `delfin/agent/swarm/realrun.py`,
`tests/test_the_realrun_repo_workspace_is_a_git_repository.py`. None is a
`conftest.py` at any depth, `pytest.ini`, `setup.cfg`, `tox.ini`, or the pytest
section of `pyproject.toml`. No file was added to or removed from a collection
root.

## Ratchet

`tests/fixtures/module_size_budget.txt` is unchanged — `realrun.py` has **no
row** in it on main (measured: 0 rows match `realrun`), and the file is 812
lines on main, 921 here, under the 1500-line limit that applies to a module
without a row. No function added is over 300 lines (`_workspace` is 63,
`_commit_of` is 13; the two that grow, `_one` and `run`, are 131 and 82). No row
was raised.

## A note on the branch's own history

The three commits were rebuilt once, from the same trees, to remove a trailer
DELFIN's bash wrapper appends to every agent `git commit`
(`--trailer '<Co-Authored-By: …>\nAgent: <label>'`). The rule allows exactly one
`Co-Authored-By:` line and no `Agent:` line, and CI's `pr_hygiene.py` enforces
it. The rebuild used `scratch/rebuild_messages.py` (a Python `subprocess`, which
the wrapper does not rewrite) and left the content byte-identical:
`git diff 81c8afc51 HEAD` is empty. Author and committer are the configured
identity on all three; `pr_hygiene.py` exits 0.

## What I did NOT do, and why

- **Did not take arm a2.** Its mechanism works (measured above) but costs 83 s
  per run unconditionally and ships a config string that makes `git gc --auto`
  fail. Its trailer line is refused by the repository's own CI check.
- **Did NOT get a real run that exercises the change, and did not pretend the
  pair I got was one.** Both sides — all six runs — answered `fatal: not a git
  repository`, because the stage harness builds a probe's workspace from its own
  tree, which is pinned to `origin/main` (`wave.refresh_harness`,
  wave.py:1388-1412) or is the installed checkout (recorded in the harness
  comment at `wave.py:150-153`) — never the member's branch. I did
  not edit the harness, move its checkout, or re-point it at my branch to make
  the pair come out differently: that would be changing the instrument to get
  the reading. What I did instead is measure the deciding layer directly on
  both trees (`scratch/exp/repolayer.py`, `logs/repolayer.log`, output quoted
  above). So the change has **no real run of its own**, and the first run that
  shows it will be one made after this lands on main.
- **Did not run the complete `tests/` tree to a summary** — the first attempt
  collected my own `scratch/` archive copies (`38399 errors during collection`),
  the scoped `tests/` run was killed at 7 % after 23 minutes with no summary, and
  what I have instead is a base-vs-branch comparison over the first 120 test
  files whose 22 failures are **identical on both sides** (`diff` empty). That is
  a bounded control, not a full-tree result, and I do not present it as one.
- **Did not measure inside a real bubblewrap cage** — the host cannot build one;
  named above as the one gap.
- **Did not lower a size-budget row** — `realrun.py` has none, and it did not
  cross 1500 lines.
- **Did not change `land._archive_tree`** — outside what this package names.
