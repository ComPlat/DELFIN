# A branch prefix git can use, and every advertised tool driven through the real dispatch

Bundle of wave w219, package `tls`, on this branch (`wave/w219/zz-land`).
Base: `origin/main` at `bbb8f5871`. The bundle is **5 commits** ahead of it: the
merge commit below plus the four the integrator's branch carried.

```
$ git rev-list --count origin/main..HEAD
5
$ git diff --numstat origin/main...HEAD
55      0       delfin/agent/worktree.py
226     0       scratch/PR.md
362     0       tests/test_every_tool_answers_through_the_dispatch.py
```

**Changes to test configuration: none.** No `conftest.py` at any depth, no
`pytest.ini`, `setup.cfg`, `tox.ini`, no pytest section of `pyproject.toml` was
added or edited by the integrator or by this land pass:

```
$ git diff --name-only origin/main...HEAD | grep -E 'conftest|pytest\.ini|setup\.cfg|tox\.ini|pyproject\.toml'
(no output)
```

## Decision table

| package | decision | test | real run | note |
|---|---|---|---|---|
| tls | **landed** — merged `wave/w219/tls-int` with `--no-ff`, no conflicts | `tests/test_every_tool_answers_through_the_dispatch.py` | `prefix-drive` | merge commit `29b2f1b76`; carries `477ffcb14` (the fix and its suite), `501babe56` (origin/main merged in), `0e808a91c` (integration report), `20d984f0a` (real-run judgment) |

## What the change is

`enter_worktree` interpolated `branch_prefix` straight into the branch name it
built, while `base_ref` one line above went through `_valid_ref`. Asked for
`probe/` -- the ordinary spelling when the tool joins the two halves itself --
the call built `probe//<suffix>`, git refused it, and the caller received a
usage error about a name it never wrote, *after* the worktree lock had been
taken. `_branch_prefix()` now normalises what the caller meant (trailing and
repeated separators, padding spaces) and refuses what git cannot use, before
the parent directory, the lock or the branch is created.

It is reached through the product, not by an import:

- `delfin/agent/api_client.py:29737` reads `branch_prefix` from the tool call;
- `delfin/agent/api_client.py:29757` passes it to `_wt.enter_worktree`;
- `delfin/agent/worktree.py:319` calls `_branch_prefix(branch_prefix)` before
  anything is created.

The same test file takes the advertised surface from the product
(`advertisable_tools` over the catalogue, never a hand-written list) and holds
a ratchet: a newly advertised name that is neither exercised nor listed with a
reason fails the suite. It is a **new file**, so it is red on the base by
absence.

## Arm by arm, as measured here (not as reported)

The integrator's table says arm `tls-a2` carried nothing and arm `tls-a3`
carried nothing. The first holds; the second does not.

```
$ for b in a1 a2 a3; do echo -n "tls-$b: "; git rev-list --count origin/main..wave/w219/tls-$b; done
tls-a1: 1
tls-a2: 0
tls-a3: 1
$ git show --stat --format='' wave/w219/tls-a3
 tests/test_every_advertised_tool_does_its_job.py | 664 ++++++++++++++++++++++++
 1 file changed, 664 insertions(+)
```

**`tls-a3` carries a commit the integrator's report says does not exist** --
`a77aac6c9`, "Drive 24 never-called tools through the executor dispatch, and
census the rest", a 664-line new test file with 25 test functions. Its reflog
puts that commit at 21:44-21:48; the integrator's reject row says "0 commits"
and the integration commit `0e808a91c` was written at 01:15 the next day, so
the report is not merely terse, it is stale about a branch that had moved.

The work is **not lost and not silently dropped**: it is named here, on
`wave/w219/tls-a3` at `a77aac6c9`. It is **not in this bundle**, for a reason I
can defend and one I cannot: it was never run on the merged tree by anyone --
not by the integrator, not by me (tests are the land duty's, below) -- and it
overlaps the file that *is* in the bundle (both drive the advertised surface
through `execute()`). Landing a 664-line, never-executed test file on the base
to satisfy a coverage count is exactly the "measured nothing" failure the
brief's rule 5 names. If it should land, it wants its own measurement and its
own pass, not a rider on this one.

Arm `tls-a1` is the only arm whose work is here, and it is the only arm with a
product change. No `UNCOMMITTED.md` exists under any `scratch/arms/<id>/` in
this wave, and no arm worktree was left dirty holding work back.

## Predicted, then measured

Predictions for the two probes were written into this file **before** the runs
(see "Real runs" below). The predictions for the suite were the arm's and the
integrator's; I did not re-measure them, and I say so rather than restating
their numbers as mine -- the land duty runs the proof test itself on the base
and on this branch, and `scratch/landtest/result.json` is where its verdict
lives.

What I measured myself, on this tree, is above: commit counts, the diff and its
size, the absence of test-configuration changes, and the reachability chain
from the tool call to the changed line. What I did not measure: any test run.
The full suite is CI's -- it runs on the pull request this branch becomes, and
re-running it here would spend hours of the wave's critical path on what CI
runs anyway.

## Real runs

```
scratch/realrun.json, probes: prefix-drive, prefix-suite
```

**`prefix-drive` (prediction, written before the run).** The run's workspace is
a copy of the branch's tree with **no `.git`** (the run is staged with
`git archive`), and inside the run's cage it is a bind-mount root, so
`enter_worktree` will refuse at the "not a git repo" check on **both** sides —
that is what happened to the earlier `delegates` probe, and it is a property of
how a run is staged, not of this change. So my prediction is deliberately split:

- **The question is answered from the code, and that is where the before/after
  lives.** On the base, reading `delfin/agent/worktree.py` shows `branch_prefix`
  reaching the f-string `f"{branch_prefix}/{suffix}"` with nothing in between,
  so the answer is "nothing normalises it, and `probe/` yields `probe//<suffix>`".
  On this branch the same reading shows `_branch_prefix()` called before the
  parent directory, the lock and the branch. A person can see the difference in
  the answer, quoting the call: base has no such call, branch has one.
- **The live call will refuse on both sides, for the repo reason.** I predict
  the branch-side answer is the same refusal the base gives, and I will not
  present it as proof of the fix if it is. If the run instead does manage a
  real repository (a model that can reach one), the prediction is the sharper
  one: base answers with git's refusal naming `probe//<suffix>`, branch answers
  `status: ok` with `probe/<8 hex>` and nothing left behind.

The probe log must show a call naming `delfin/agent/worktree.py` on the branch
side, so the run is about this branch's file and not a chat.

**`prefix-suite` (prediction, written before the run).** On the base the file
does not exist, and the honest answer is "it is not here", naming the tests
that do cover the worktree tool. On this branch it exists and passes: 8 passed,
0 failed.

The wave's earlier probe for this package (`delegates`, in
`scratch/arms/tls-int/realrun/`) did **not** show the change: its workspace is
a `git archive` copy, which carries no `.git`, and inside the run's cage it is
a bind-mount root, so `enter_worktree` refused at the "not a git repo" check on
both sides -- *before* `_branch_prefix()` is reached. Its branch-side log also
names no file this branch changed, so it would not have satisfied the gate's
own reach test. Hence the two probes above: one that reads and drives the
changed module directly, and one that runs the file this branch adds.

## What I did not do, and why

- **Ran no tests.** The land stage's test duty does that, in its own process,
  caged; my sandbox cannot build the cage. `scratch/landtest.json` requests it.
- **Did not run the full suite.** It is CI's, on the pull request.
- **Did not land arm `tls-a3`.** Named above, with its branch and commit, and
  the reason: never measured on the bundle, and overlapping the file that is.
- **Did not fix the integrator's stale reject row.** It is the integrator's
  report of its own package; the correction is stated here instead of being
  edited into its words.
- **No patch was needed.** No protected module was touched by this bundle
  (`worktree.py` is not one of them), so there is no `scratch/<module>.patch`.

## Suites

None run by me, by design -- see above. The duty's selection, its base control
and its mutations, with the numbers, are in `scratch/landtest/result.json` when
the stage has run them. The full suite is CI's.
