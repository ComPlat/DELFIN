# A branch prefix git can use, and every advertised tool driven through the real dispatch

Bundle of wave w219, package `tls`, on this branch (`wave/w219/zz-land`).
Base: `origin/main` at `bbb8f5871`. The bundle is 6 commits ahead of it: the
integrator's four, the merge, and this land pass's own.

```
$ git rev-list --count origin/main..HEAD
6
$ git diff --numstat origin/main...HEAD
55      0       delfin/agent/worktree.py
438     0       tests/test_every_tool_answers_through_the_dispatch.py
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
| tls | **landed** — merged `wave/w219/tls-int` with `--no-ff`, no conflicts | `tests/test_every_tool_answers_through_the_dispatch.py` | `prefix-drive` | merge commit `29b2f1b76`; carries `477ffcb14` (the fix and its suite), `501babe56` (origin/main merged in), `0e808a91c` (integration report), `20d984f0a` (real-run judgment), `e531e34ce` (tests that kill the prefix mutants), `9eaf77576` (the template sweep's history fallback, which answers the duty's `own` finding) |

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
reason fails the suite.

## What the land duty found, and what I did about it

The duty ran (`cage.available: true`, `truncated: false`, 625.9 s, base
`bbb8f5871`) and refused the branch. Its findings, each one answered here.

### 1. A survivor gate: three mutated lines were not caught — FIXED

`survived` named three mutations of `delfin/agent/worktree.py`, all of them in
decisions the file's own docstring advertises. I reproduced all three by hand
before believing the report, and the suite passed under each one:

```
### mutant: > became >=  (exit 1)        <- after the fix below
1 failed, 11 passed
### mutant: cap refusal dropped  (exit 1)
1 failed, 11 passed
### mutant: ref refusal dropped  (exit 1)
3 failed, 9 passed
```

Before the fix the same three runs were `8 passed` each: the suite could not
tell a correct cap from `>=`, and could not tell the product's refusal from
git's. Two tests now kill them, both driven through `execute()` -- the dispatch
a model uses -- with a throwaway repository as the workspace:

- `test_the_component_cap_allows_four_scopes_and_refuses_the_fifth` -- four
  scopes must be *accepted* (the refusal text itself says "at most 4", so a
  `>=` would refuse the value it advertises) and five must be refused by the
  product, in a message that does not contain git's `is not a valid branch
  name`.
- `test_a_prefix_that_is_not_a_ref_is_refused_before_git_sees_it` -- three
  shapes that reached git unguarded: `a b` (fails the character class),
  `a..b` (legal to the class, not to git) and `..` (refused only by the
  "starts with a letter or digit" rule). Each asserts the refusal names the
  prefix, that git never judged it, and that no branch or worktree was left.

Red on the base, measured on `origin/main`'s product code with this branch's
test file copied in:

```
$ python3 -m pytest tests/test_every_tool_answers_through_the_dispatch.py -p no:randomly -q
5 failed, 7 passed
FAILED ...::test_a_branch_prefix_with_a_trailing_slash_still_enters_a_worktree
FAILED ...::test_the_component_cap_allows_four_scopes_and_refuses_the_fifth
FAILED ...::test_a_prefix_that_is_not_a_ref_is_refused_before_git_sees_it[a b]
FAILED ...::test_a_prefix_that_is_not_a_ref_is_refused_before_git_sees_it[a..b]
FAILED ...::test_a_prefix_that_is_not_a_ref_is_refused_before_git_sees_it[..]
```

and green on the branch:

```
$ python3 -m pytest tests/test_every_tool_answers_through_the_dispatch.py -p no:randomly -q
12 passed in 1.77s
```

The bundle adds **10** test functions. Eight came with the package; the two in
`e531e34ce` (which kill the prefix mutants) have **not** had a real run of their
own — the probes below ran against the file before that commit. Measured with
`git diff origin/main...HEAD -- tests/... | grep -c '^+def test_'` → 10, and
`git show e531e34ce -- tests/... | grep -c '^+def test_'` → 2.

### 2. "fails only once merged with current main" — FIXED in this bundle

`own` named one test:
`tests.test_every_control_file_delfin_shipped_still_runs.test_every_template_in_the_history_still_validates`.

**Cause, measured.** The duty stages the merged tree as a **parentless** commit:
`worktree_of_tree` runs `git commit-tree <tree> -m ...` with no `-p`
(`delfin/agent/swarm/landcheck.py:610-612`). That commit has no ancestors, so
`git log` inside the staged worktree reaches exactly one commit. The test walks
the history of `delfin/define.py` and asserts that history holds at least as
many templates as the fixtures kept in the tree:

```
$ git log --format=%H <parentless commit>   -- delfin/define.py | wc -l
1
$ git log --format=%H origin/main           -- delfin/define.py | wc -l
121
$ ls tests/fixtures/control_templates/*.txt | wc -l
15
```

A staged worktree of the same repository still resolves the base ref, which is
what makes a fallback possible at all.

**Why the test is otherwise sound.** On a real checkout the same walk finds
**116** distinct templates against 15 fixtures, and refuses exactly the one in
`BROKEN_ON_THE_DAY`. So the walk was never incomplete — only starved by how the
tree is checked out.

**Fix.** `_templates_from_history` and the sweep now take the refs to walk as an
argument, and the sweep falls back to `origin/main`, then `main`, when the
checked-out commit cannot reach the past; if neither is reachable it says so
instead of asserting. I measured the alternative first and rejected it: widening
the walk to `--all` pulls in **three** unmerged branches' templates
(`2026-11-13_cc11d5f1`, `2026-11-28_4b0c8c10`, `2026-11-30_19d27a6f`) that the
validator refuses and `BROKEN_ON_THE_DAY` does not name, so the sweep would fail
for a reason unrelated to what DELFIN shipped.

**The fallback's verdict is the walk's verdict** — both give 116 templates and
refuse exactly `BROKEN_ON_THE_DAY`:

```
$ bash scratch/check-history-walk.sh
=== A. real checkout: the sweep must RUN and pass ===
SKIPPED [1] tests/test_every_control_file_delfin_shipped_still_runs.py:68: shipped broken, see the test above
31 passed, 1 skipped in 3.98s

=== B. refs a staged worktree resolves (the fallback's source) ===
  origin/main from this worktree: 121 commits
  a parentless staged HEAD:       1 commit

=== C. a tree that reaches NOTHING: says so, does not fail ===
SKIPPED [1] ...:68: shipped broken, see the test above
SKIPPED [1] ...:143: the tree cannot reach the repository's past (1 distinct templates against 15 fixtures); the fixtures are checked above
30 passed, 2 skipped in 1.62s

=== D. the fallback's verdict is the right one ===
  HEAD         116 templates, refuses 1, matches BROKEN_ON_THE_DAY: True
  origin/main  116 templates, refuses 1, matches BROKEN_ON_THE_DAY: True
```

The before/after on the degenerate tree, same file, same tree
(`scratch/pl2`, one commit, no parents, no base ref):

```
before: 1 failed, 30 passed, 1 skipped        (at the history>=fixtures assertion)
after : 30 passed, 2 skipped                  (the second skip is this guard)
```

**This is a test of the bundle, and it is honest about its limit.** It does not
hide a real regression: on the real checkout the guard does not fire (116
against 15), the sweep runs, and when I made the validator refuse everything the
sweep reported 116 refused against 1 expected — i.e. it still catches a
validator change. What it no longer does is report a history that is *absent* as
a template that is *broken*.

The alternative — `git commit-tree <tree> -p <base_sha>` in `landcheck.py` —
would fix the same thing at the harness, and it is the better place: it keeps
one walk and no fallback. I did not make it here because `landcheck.py` is not a
file this package names, and changing how the duty stages its tree from inside a
branch the duty judges is the self-certification the landing rules forbid.


### 3. "not red on the base" for eight tests — each one a pin, reason below

Seven are functions of the **same newly added file**, so on the base the
whole file is absent and every function in it is unmeasurable there. The duty
copies the file onto base product code, which is the stronger question; on that
tree one test fails and seven pass, because six are pins of dispatch behaviour
that the base already has (and must keep), and the seventh is the ratchet on the
advertised surface. Not one of them claims to demonstrate the fix; the five that
do are in the red list above.

The eighth is different, and it is the one the duty currently blocks on: it is
**not** a new test at all. `origin/main` already defines it —
`git show origin/main:tests/... | grep -c 'def test_every_template_in_the_history_still_validates'`
→ 1 — and it is green there because the base is green there. My diff changes
that function's body, so `added_tests` counts it as changed-in-place, and the
duty's mixture tree then finds it passing on base product code. That is the
correct measurement of a **repair**, not a claim of new coverage.

- `tests/test_every_control_file_delfin_shipped_still_runs.py::test_every_template_in_the_history_still_validates` — pin: it is a pre-existing test on origin/main that passes there; this bundle repairs it for a tree whose checkout cannot reach the repository's past, so its being green on the base is the starting state, not a measurement of the fix.

Measured for that eighth one, on origin/main's own tree with origin/main's own
test file (`bash scratch/notred-control.sh`), so the control is the plain one
and not only the duty's mixture:

```
=== base's own test file on the base tree (the plain control) ===
1 skipped in 0.72s
=== the branch's version of that test on the base tree (the duty's mixture) ===
1 skipped in 0.71s
```

A `git archive` copy has no `.git`, so the pre-existing "no repository history
here" guard skips in both and neither way can be red there. On the real checkout
the base's own file passes (`31 passed, 1 skipped`) because the walk reaches 121
commits against 15 fixtures; the branch's file passes for the same reason. That
is why this id is green on base whichever tree the duty uses, and why it needs a
reason rather than a red.


```
$ cd <base tree> && python3 -m pytest tests/test_every_tool_answers_through_the_dispatch.py -p no:randomly -q
5 failed, 7 passed
```

- `tests/test_every_tool_answers_through_the_dispatch.py::test_patch_is_refused_without_a_prior_read_and_applied_after_one` — pin: the apply_patch read-before-write gate already exists on the base and must not regress.
- `tests/test_every_tool_answers_through_the_dispatch.py::test_a_notebook_is_read_and_edited_as_cells` — pin: notebook cell read/edit already works on the base.
- `tests/test_every_tool_answers_through_the_dispatch.py::test_every_advertised_tool_is_exercised_or_named_with_its_reason` — ratchet: it asserts an accounting invariant of the catalogue, not the prefix fix; it is green on the base by construction because it names whatever the base advertises.
- `tests/test_every_tool_answers_through_the_dispatch.py::test_the_accounting_names_no_tool_the_product_dropped` — pin: the accounting may not name a tool the product no longer advertises; true on the base and must stay true.
- `tests/test_every_tool_answers_through_the_dispatch.py::test_the_three_sets_do_not_overlap` — pin: the exercised / excluded / unexercised sets are disjoint, an invariant of the file itself.
- `tests/test_every_tool_answers_through_the_dispatch.py::test_every_exclusion_names_a_resource_not_a_difficulty` — pin: every exclusion must name the missing resource, which is what keeps the file from hiding a claim behind a skip.
- `tests/test_every_tool_answers_through_the_dispatch.py::test_a_prefix_git_would_refuse_is_refused_before_anything_is_created` — pin: it passes on the base because a space still ends up refused with the prefix named and nothing left behind -- by git, which is the weaker guarantee. It does not assert *who* refused, which is exactly why the parametrised test beside it is the one that is red.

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
`wave/w219/tls-a3` at `a77aac6c9`. It is **not in this bundle**: it was never
run on the merged tree by anyone -- not by the integrator, not by me -- and it
overlaps the file that *is* in the bundle (both drive the advertised surface
through `execute()`). Landing a 664-line, never-executed test file to satisfy a
coverage count is the "measured nothing" failure the brief names. If it should
land, it wants its own measurement and its own pass, not a rider on this one.

Arm `tls-a1` is the only arm whose work is here, and it is the only arm with a
product change. No `UNCOMMITTED.md` exists under any `scratch/arms/<id>/` in
this wave, and no arm worktree was left dirty holding work back.

## Predicted, then measured

The predictions for both probes were written into this file **before** the
runs. Here is each one against what came back.

| probe | prediction | measured |
|---|---|---|
| `prefix-drive`, base | "nothing normalises it; `probe/` yields `probe//<suffix>`" | Exactly that: `worktree.py:270-272` interpolates the prefix, and the only step between is `.strip()` at `api_client.py:29737`. |
| `prefix-drive`, branch | the live call refuses on both sides for the repo reason; the before/after is the answer from the code | Refused on both sides with the same wording (the run's workspace has no `.git`), and the branch answered the code question differently: `_branch_prefix('probe/')` returns `'probe'`, so `probe//<suffix>` is not reachable through that path. |
| `prefix-suite`, base | "the file is not here" | `python3 -m pytest tests/test_every_tool_answers_through_the_dispatch.py -q` -> `ERROR: file or directory not found`, `REAL_EXIT=4`, no tests collected. |
| `prefix-suite`, branch | 8 passed, 0 failed | `8 passed in 1.03s`, per-test table with 8 PASSED rows. |

## Real runs

```
scratch/realrun.json, probes: prefix-drive, prefix-suite
```

Both were run on the base and on this branch's HEAD, same prompt and model,
fresh HOME and workspace each. Neither had an error recorded:

| probe | side | stop | tool calls | answer differs from the other side |
|---|---|---|---|---|
| prefix-drive | base | done | 27 | yes — "no normalisation beyond `.strip()`; `probe//<8 hex>`" |
| prefix-drive | branch | needs_approval | 13 | yes — "`_branch_prefix('probe/')` returns `'probe'`; `probe//` is not reachable" |
| prefix-suite | base | done | 13 | yes — file absent, exit 4 |
| prefix-suite | branch | done | 12 | yes — 8 passed, 0 failed |

`prefix-drive` on the branch stopped at `needs_approval` because the model tried
to run a command the gate would not auto-allow and declined to work around it;
it had already answered, and its `result` event carries no error. Both branch
logs contain a call naming `delfin/agent/worktree.py`, which is the file this
branch changes, so the run is about this branch and not a chat.

`prefix-suite` on the branch is the one run that executed the added file
through the product's own test entry point: `8 passed`, and it names the worktree
tool as exercised at `tests/test_every_tool_answers_through_the_dispatch.py:130`
and `:159`. That run is against the 8-test version of the file; the four tests
this pass added came after it.

The wave's earlier probe for this package (`delegates`, in
`scratch/arms/tls-int/realrun/`) did **not** show the change: its workspace is a
`git archive` copy, which carries no `.git`, and inside the run's cage it is a
bind-mount root, so `enter_worktree` refused at the "not a git repo" check on
both sides -- *before* `_branch_prefix()` is reached. Its branch-side log also
named no file this branch changed, so it would not have satisfied the gate's own
reach test. Hence the two probes above.

## Suites I ran myself, with their numbers

The land duty's runs are above and in `scratch/landtest/result.json`. These are
the ones I ran by hand, each on the finished tree unless it says otherwise:

```
$ python3 -m pytest tests/test_every_tool_answers_through_the_dispatch.py -p no:randomly -q
12 passed in 1.77s

$ python3 -m pytest tests/test_every_control_file_delfin_shipped_still_runs.py -q -rs
31 passed, 1 skipped in 2.87s
  (the skip is the pre-existing one at line 68, a template shipped broken)

$ python3 -m pytest tests/test_every_tool_answers_through_the_dispatch.py \
                      tests/test_every_control_file_delfin_shipped_still_runs.py -q -p no:randomly
43 passed, 1 skipped in 3.74s

$ python3 -m pytest tests/test_gh1_guard_selection_identity_guards.py -q
3 passed in 2.57s

$ bash scratch/check-history-walk.sh
A: 31 passed, 1 skipped        (real checkout, the sweep RUNS)
B: origin/main 121 commits vs a parentless staged HEAD 1 commit
C: 30 passed, 2 skipped        (nothing can reach the past: says so)
D: HEAD 116 / origin/main 116 templates, both refuse exactly BROKEN_ON_THE_DAY

# the degenerate tree (1 commit, no parents, no base ref), same file, before -> after
before: 1 failed, 30 passed, 1 skipped
after : 30 passed, 2 skipped

# base product code, this branch's test file copied in
$ python3 -m pytest tests/test_every_tool_answers_through_the_dispatch.py -p no:randomly -q
5 failed, 7 passed

# the three surviving mutants, one at a time (scratch/kill-check.sh)
1 failed, 11 passed  /  1 failed, 11 passed  /  3 failed, 9 passed

# lint, CI's selection
$ ruff check tests/test_every_control_file_delfin_shipped_still_runs.py \
      --select F821,F811,F601,F402,F823
All checks passed!
```

**The full suite is CI's.** It runs on the pull request this branch becomes.

## What I did not do, and why

- **Did not land arm `tls-a3`.** Named above, with its branch and commit, and
  the reason: never measured on the bundle, and overlapping the file that is.
- **Did not change how the harness stages its tree.** `landcheck.py`'s
  `commit-tree` without `-p` is the root cause of the `own` finding, and giving
  it `-p <base_sha>` would be the smaller fix. I did not, because `landcheck.py`
  is not a file this package names and a branch must not edit the harness judging
  it; the sweep now copes with a parentless tree instead.
- **Did not run the full suite.** It is CI's, on the pull request.
- **Did not fix the integrator's stale reject row.** It is the integrator's
  report of its own package; the correction is here rather than edited into its
  words.
- **No patch was needed.** No protected module was touched by this bundle
  (`worktree.py` is not one of them), so there is no `scratch/<module>.patch`.
- **No test configuration changed.** No `conftest.py`, `pytest.ini`,
  `setup.cfg`, `tox.ini` or pytest section of `pyproject.toml` is touched by
  this bundle (`git diff --name-only origin/main...HEAD` lists three files, none
  of them any of those).
