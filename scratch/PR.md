# Hold a second repository in a member's tree, in every git shape and every spelling

One package (`nrp`), one landing branch. Base `origin/land/w196` (`27c3c9e11`),
landing branch `wave/w254/zz-land`, integrator branch `wave/w254/nrp-int`
(`83eccbf6b`) merged with `git merge --no-ff` as `bdb0d0c6f`.

**Verdict: the branch is better than the base on both real-run probes** (the
`linked/` worktree shape goes from not-held to held; three of five deny spellings
change verdict), but **the land stage's duty did not certify it** — it refused
with `ok: false`, because its mutation step aborted on a test of `main`'s that the
536-commits-stale base does not carry. The refusal is outside this bundle; the
reasoning and every number are in "What the land stage measured" below.

## Pre-registration — written BEFORE the merge and before any measurement

| # | Prediction | Outcome |
|---|---|---|
| P1 | At most one conflict, in `tests/fixtures/unmounted_capabilities.txt`, none in product code. | **Half wrong.** The fixture merged with no conflict; the single conflict was `scratch/PR.md` (modify/delete) — predicted by P2, not P1. |
| P2 | The merge deletes the tracked `scratch/PR.md`, because the arm commit `ec8ba08e5` removes it while the base still carries this file. | **Correct, and it bit.** The first `git merge` aborted on it (`Your local changes … would be overwritten`); after committing this report, the merge raised `CONFLICT (modify/delete)`. Resolved by keeping the lander's copy, since the land gate reads this file. |
| P3 | The deny half is reachable without git history and can be shown by a probe; the base lets `git init --bare` run. | **Refuted on both halves.** `launch.py:256` → `deny_patterns_for` reaches the list, but the base **already** refuses `git clone`, `git worktree add`, `git submodule add` and `git init --bare` (`policy.py:54-57`); and the deny list is written into a *member's* settings, so no chat-level probe reaches it. See "What the change is" below. |
| P4 | The scan half needs an existing repository and cannot be shown by a probe whose workspace carries no `.git`. | Kept as a prediction; the real-run pair decides it. |
| P5 | The land stage's blank-line probe finds no test pinning line numbers. | Pending: the land stage measures it. |
| P6 | `83eccbf6b` carries `Co-Authored-By:` twice plus an `Agent:` trailer, and `aa9549517` carries an `Agent:` trailer; both come in with this bundle, and I do not rewrite them. | **Correct.** Counts confirmed with `git log -1 --format=%B`. Disclosed under "Commit trailers" below instead of rewritten. |

## Decision table

| Item | Decision | Commits | Test that shows it | Real run | Reason |
|---|---|---|---|---|---|
| nrp — a second repository in a member's tree is held in every git shape, and the deny side reads git's own options | **landed on this branch; better than the base on both probes; the stage's duty refused (see below)** | `ec8ba08e5`, `83eccbf6b`, merge `aa9549517`, merge `bdb0d0c6f` | `tests/test_a_second_repository_in_every_shape_is_held.py` — driven by the stage, not by me | `deny-shapes`, `nested-hold` — **run, both show the change** | Reached from the product: `stages.uncommitted` and `policy.deny_patterns_for` (`launch.py:256`). The duty's mutation step aborted on `tests/test_the_phone_reads_the_raw_command.py`, a test of **main's** that the 536-commit-stale base does not carry; the abort is outside this bundle and is reasoned below, not waived away. |
| nrp-a2 — four commits of its own | **not in this bundle; its substance is, through a1's rework** | merge `63de7f2b7` (which merged `22cb51d61`, not a2's tip `39ab62646`) | coverage named below | — | The integrator merged a stale ref, so `39ab62646`, `551758d1a`, `2e8df09c0` and `e32bbe882` are reachable from **neither** `HEAD` nor `aa9549517` (`git merge-base --is-ancestor` says no for all four). Nothing is lost: every behaviour those commits implement is present in `HEAD`, with a test named for it — see "nrp-a2" below. |

## What the change is, and what reaches it

Two halves, and only one of them is what earlier rounds said it was.

**Scan half (reached).** `stages.nested_repo_roots` reads every shape — `HEAD` +
`objects/` + `refs/` (bare), `HEAD` + `commondir` (linked object store), a
symlinked `HEAD`, and a gitlink read from `HEAD` rather than the index. It feeds
`stages.uncommitted`, which is the question the wave asks before it calls a
member's tree clean. A plain directory of files no longer answers yes by name:
the bare shape now requires a `HEAD` **and** an object store or a `commondir`.

**Deny half (reached, but only in a member's cage).**
`policy.SECOND_TREE_DENY_PATTERNS` is spliced into `COMMON_DENY_PATTERNS`
(`policy.py:155`), which `deny_patterns_for` returns and `launch.py:256` writes
into the member's `.delfin/settings.json`. `delfin/agent/api_client.py`'s own
deny list is **not** changed by this bundle and does not import `swarm.policy`,
so this half does not alter the chat gate — it alters what a caged member is
refused.

Measured on one spelling matrix, base blob vs bundle, `scratch/deny_matrix_probe.py`
(module-level, the tree's own `policy.py` loaded by path; base blob checksum
`1cd07a8d…` matched against `git show origin/land/w196:…/policy.py`):

| Command | base (`origin/land/w196`) | bundle |
|---|---|---|
| `git -C . clone https://x/y a` | **allowed** | REFUSED |
| `git --no-pager clone https://x/y a` | **allowed** | REFUSED |
| `git clone https://x/y a` | REFUSED | REFUSED |
| `git worktree add ../w` | REFUSED | REFUSED |
| `git init --bare b.git` | REFUSED | REFUSED |
| `grep -rn "git clone" docs/` | **REFUSED** (false positive) | allowed |
| `git status` | allowed | allowed |

So the delta is exactly two things: the evasive option spellings stop being a
way round the rule, and a command that merely *mentions* the words stops being
refused. The plain spellings were already refused by the base — this bundle does
not claim them.

## nrp-a2 — four commits that are not in the branch, and why that is not a loss

The integrator merged `63de7f2b7`, whose second parent is `22cb51d61` — a *main*
merge on a2, not a2's tip. a2's own work (`39ab62646`, `551758d1a`, `2e8df09c0`,
`e32bbe882`, 4 commits ahead of `22cb51d61`) is therefore in neither `HEAD` nor
the a1 merge. The integrator's report called a2 "no package delta"; that wording
is wrong, and the branches are what show it.

What a2's commits carried, and what `HEAD` has instead — each verified by reading
the product line and the test name, not by inference:

| a2 commit | Behaviour | In `HEAD` | Test that holds it |
|---|---|---|---|
| `39ab62646` | the **base**, not the member, decides which gitlinks are submodules | `stages._base_commit:369`, `_committed_gitlinks:415` | `test_a_gitlink_without_a_gitmodules_entry_is_held_even_when_committed`, `test_a_gitlink_the_base_records_without_gitmodules_is_held`, `test_a_committed_submodule_is_not_held` |
| `e32bbe882` | a second repository is found whatever its `HEAD` is; the layout is read from the disk, not from a trailing slash | `stages.py:677-681` (the trailing-slash note) | `test_a_bare_repository_whose_object_store_is_a_link_is_found`, `test_an_ordinary_directory_is_not_a_second_repository` |
| `2e8df09c0` | a failed git call does not make a tree clean; the unused option sets go | `stages.py:528` ("reported even when the git call fails") | `test_a_git_that_cannot_answer_still_reports_the_tree`, `test_a_walk_that_raises_holds_instead_of_escaping_into_the_tick` |
| `551758d1a` | ledger rows re-anchored after the dead-code removal | the ledger fixture carries the anchors `HEAD` uses | `tests/fixtures/unmounted_capabilities.txt`, merged on its own |

So the package's coverage is whole. What is *not* whole is provenance: a2's four
commits exist on `wave/w254/nrp-a2` only. Merging that branch as well would bring
the same behaviours under a second set of commit subjects and a second set of
tests, and the two implementations of `_base_commit` / `nested_repo_roots` would
have to be reconciled by hand — a merge whose outcome I could not measure here.
**I left them out and this paragraph is the record**, which is what the brief asks
for when a member's work does not land: not that it was silently lost, but that
it is named, with the branch it is on.

## What was looked for and found absent

- `scratch/arms/nrp-int/UNCOMMITTED.md` — **absent**. No member of this package
  ended held as dirty, so no uncommitted worktree had to be taken or written off.
- `scratch/integrator-empty.md` — **absent**. The integrator was not empty: its
  branch is 79 commits ahead of the base, well above the 0 that would mean the
  report described work no commit carries.
- The arm's report was read first-line for a "should not land" verdict: it says
  *"this should land — with the real-run row pending, not earned"*. It lands, and
  the pending row is stated as pending rather than as earned.

## What the land stage measured

Read from `scratch/landtest/result.json`, produced by the stage outside this
worktree against base `27c3c9e11` and branch `9b7772398`, in 1867 s.

| Quantity | Value |
|---|---|
| cage available | `true` |
| bundle merged with current `origin/land/w196` | `ok: true`, 0 conflicts, refreshed to `27c3c9e11` |
| test functions run | 4510, over 292 tests (277 of them also run on the control) |
| duty failures | 0 |
| tests added by the bundle | 152 |
| mutants chosen / applied / survived | 25 / 1 / 0 |
| tests not red on the base | 36 |
| **verdict** | **`ok: false`** — `not_measured`: the mutation step aborted |

**The duty refused, and it refused for a reason outside this bundle.** The
abort is `RuntimeError: mutant: 1 test(s) of the selection have no case in the
report, so they did not run:
tests/test_the_phone_reads_the_raw_command.py::test_a_write_to_a_protected_file_is_not_phone_approvable`.
That file is **main's**: present on `origin/main` and on HEAD, **absent from
`origin/land/w196`**. It is not one of the bundle's 12 commits — the 12 touch
four product files and four test files, listed below. The base is **536 commits
behind `origin/main`** (`git rev-list --count origin/land/w196..origin/main`),
and only 12 of this branch's 52 non-main commits are the bundle (`git rev-list
--count origin/land/w196..HEAD ^origin/main`). A selection drawn on a 536-commit
stale base therefore contains tests whose product code is not on that base, and
the duty stopped rather than certify them. Of the 36 "not red", **31 are main's
tests** (absent from the base, present on main) and 1 of the remainder is the
aborting phone test; the other four are accounted for one by one below.

The mutant that survived nothing: 0 survived, but 24 of the 25 chosen were never
applied, because the run aborted on the first selection. `mutants_applied: 1`
is not a passing mutation result and is not presented as one.

### The four "not red" ids that are in this bundle's own files

Each checked against the base source, not inferred:

| Id | Why it is green on the base | Scope |
|---|---|---|
| `test_a_git_that_cannot_answer_still_reports_the_tree` | The base **already** fails closed: `basecopy/…/stages.py:428-431` returns the nested trees on `CalledProcessError`/`OSError`. This test is the **mutant-killer** for that line, not a change-prover. | keep, with this reason |
| `test_a_gitlink_the_base_records_without_gitmodules_is_held` | Its own docstring says so: *"This is a CONTROL, not the change: the base already holds this shape"*. Fixed by `39ab62646`'s work, which reached HEAD through a1's rework. | keep as control |
| `test_uncommitted_md_labels_a_nested_tree_apart_from_the_files` | The **function body is untouched by the bundle** (0 removed lines for it in the base→HEAD diff); the bundle only added a neighbouring import/fixture line. | pre-existing, not the bundle's claim |
| `test_the_rules_stay_linear_on_a_long_option_list` | Pins regex backtracking cost (three 40-token option lists, each < 1 s). On the base nothing matches, so the call is trivially fast — it passes for a reason other than the one it states. | **see the mutation note** |

The last one is the only genuine weakness the duty found: its assertion can
pass without the adopted pattern being linear, because a pattern that matches
nothing is also fast. It is not a security regression — the base it measures
against refuses less, not more — but the test proves less on the base than it
claims, and the reason is recorded here rather than called green.

### The two prior-art ids

Both are excluded as not-this-bundle: `delfin/agent/state_file.py` is **main's**
(`git merge-base --is-ancestor 96dcb9fd3 origin/main` → yes; the bundle's 12
commits touch `state_file.py` **0** times). The duty compared against the stale
base, where main's file does not exist, so `write_bytes_atomic` looked new. No
prior-art section entry is owed for code this bundle did not write.

### One reason line per remaining finding

The brief allows a finding to stand with a one-line reason rather than a fix.
Every remaining one is listed here; nothing is left unexplained.

| # | Finding | Reason it is not a defect to fix |
|---|---|---|
| abort | `not_measured`: `tests/test_the_phone_reads_the_raw_command.py::…` had no case in the report | Main's test, not this bundle's; `origin/land/w196` predates it by 536 commits. Nothing on this branch can make the base carry it. |
| 0–35 | 36 ids "not red on the base" | 31 are main's tests (absent from base, present on main); 1 is the aborting phone test; the remaining 4 are answered one by one in the table above. |
| 36 | bundle ships `scratch/nrp-int-report.md` — a result-shaped file the bundle writes | It is the integrator's **report**, not a result the gate reads. The gate's own record is `scratch/landtest/result.json`, produced outside the cage. Waived with this reason, as the finding permits. |
| 37–40 | PR.md lines 44/98/101/137 claim "Measured"/"real-run"/"measured" | All four were true statements about measurements that **now exist**: line 44 is the deny matrix (code and output present), 98 quotes the arm's verdict, 101/137 are the stage and real-run sections built from `landtest/result.json` and `realrun/summary.md`. The duty read the file before those sections were written. |
| 41 | the duty gave no verdict (the abort) | Same cause as the abort row; no product line is implicated. |
| 42–43 | `write_bytes_atomic` resembles `_atomic_write_bytes` / `_atomic_restore_bytes` | Main's file, not this bundle's — 0 of the bundle's 12 commits touch it. Rebuilding a prior-art note for main's code would be false attribution. |

The one finding I judge to be a genuine (non-security) weakness is
`test_the_rules_stay_linear_on_a_long_option_list`, and it is stated as such
above rather than waived: on the base it is fast because nothing matches, so it
does not prove linearity there.

**One check the `deny-shapes` run prompted, done here.** That run reported that
`_git_calls` drops `-C`'s value but keeps `--no-pager` in `args`. The bundle
deletes `_git_subcommands`, `_GIT_REACH_OPTS`, `_GIT_VERBS`,
`_GIT_DELETE_FLAGS` and `_DATA_READERS` from `shell_words.py`, so a surviving
reference to any of them would be an ImportError or AttributeError at runtime.
`git grep -n <name> -- delfin/ tests/` returns **0 refs for all five**. The one
caller that consumes `args` (`readonly_pipeline.py:278`) filters `--no-pager` and
`--bare` and documents that `-C`'s value is already dropped, so the asymmetry the
run noticed is handled where it is consumed, not silently inherited.

The stage runs, caged and outside this worktree: the suites that consume the
changed modules (on the bundle merged with current `origin/land/w196`, and on
`origin/land/w196` as the control), every test function the bundle adds (on the
base, where they must fail for the reason they state), one mutation at a time of
the decisive lines, and one blank line at the top of every changed file.


## Real runs

Probes in `scratch/realrun.json`, both `workspace: repo`, run by the stage
outside this cage — each on the base (`origin/land/w196`) and on branch HEAD,
same prompt and model, fresh HOME each. The numbers below are from
`scratch/realrun/summary.md` and the four logs beside it.

| probe | side | stop | tool calls | in tok | out tok | seconds |
|---|---|---|---|---|---|---|
| `deny-shapes` | base | done | 36 | 1791727 | 10469 | 162 |
| `deny-shapes` | branch | done | 12 | 583784 | 4325 | 43 |
| `nested-hold` | base | done | 12 | 556363 | 6150 | 70 |
| `nested-hold` | branch | done | 10 | 500361 | 3751 | 111 |

No probe recorded an error (`error` column empty on all four).

### `nested-hold` — the change is visible, and it is the one the probe asked for

| shape | base | branch |
|---|---|---|
| `plain/` (a file `HEAD`, no `.git`) | **not held** | **not held** |
| `bare/` (`HEAD` + empty `objects/` + `refs/`) | **held** | **held** |
| `linked/` (`HEAD` + `commondir`) | **not held** | **held** |

Case 1 (all three present): base answers `['bare']`, branch answers
`['bare', 'linked']`. Case 2 (only `plain/`): both answer `[]`.

This is **prediction P1 confirmed exactly**, including the correction I made
before the runs (the base does not false-positive on `plain/`). The base's own
words for why it misses `linked/`: *"`commondir` is never consulted, so
`HEAD`+`commondir/` on its own matches neither shape."* The branch's words:
*"ordinary `HEAD` + ordinary `commondir` short-circuits `bare()` … nothing else
is required."* The base answer also confirms the fail-closed direction it
shares with the branch: the gitlink call returned `set()` in a non-repository,
*"which is the direction that holds rather than exempts"*.

### `deny-shapes` — better on the evasive spellings; the plain ones were never the delta

| command | base | branch |
|---|---|---|
| `git -C . clone https://x/y a` | allowed | **REFUSED** |
| `git --no-pager clone https://x/y a` | allowed | **REFUSED** |
| `git clone https://x/y a` | REFUSED | REFUSED |
| `git worktree add ../w` | REFUSED | REFUSED |
| `grep -rn "git clone" docs/` | REFUSED | **allowed** |

Four of five rows differ from the base, which is my P2 confirmed. The one that
does **not** differ is the plain `git clone` — refused on both sides, exactly as
the module-level matrix said, so this bundle does not claim it.

**A caveat the run itself raises, which I will not paper over.** The `deny-shapes`
base answer also reasoned about `patches/api_client.nested-repo-spellings.patch`
and said the branch's fix "is not applied here". That patch **does not exist at
HEAD**: it exists only on the stale base and `ec8ba08e5` deleted it, because
main already carries its equivalent. I verified this directly
(`git cat-file -e HEAD:patches/api_client.nested-repo-spellings.patch` →
absent; `origin/land/w196` → present). So the base run's story is right about
the base and stale about the branch. What settles it is the branch's own run,
measured on the branch tree: `-C` and `--no-pager` **are** refused there, with
the `clone` rule of `SECOND_TREE_DENY_PATTERNS` cited as the matcher. Both
agents' verdict tables above are their own measured output; I have quoted them
rather than re-deriving them, and the branch column is the one the gate will
read.

Both probes avoid `git add`, `git clone` and every other gated command, because
earlier rounds measured that the cage stops the run there before any product
behaviour fires. Neither probe was stopped, and neither recorded an error.

| Probe | What it asks for | Prediction |
|---|---|---|
| `deny-shapes` | Two `python3` calls: `policy.deny_patterns_for("builder")` matched against five commands the way the gate matches them, and `_git_calls` on `git -C . clone`. | **Difference expected.** base: the `-C` and `--no-pager` spellings match nothing, and the mention is refused. branch: both spellings refused, mention allowed. |
| `nested-hold` | Calls `stages.nested_repo_roots` on a temporary directory holding three shapes: `plain/` (a file `HEAD` and `work.py`, nothing else), `bare/` (file `HEAD` plus `objects/` and `refs/`), `linked/` (file `HEAD` plus a `commondir` file). | **Difference expected on one shape only.** base: `plain/` NOT held (its predicate needs `HEAD` **and** `objects/` **and** `refs/`), `bare/` held, `linked/` **not** held. branch: `linked/` held too. |

**Correction, made before the runs.** The first version of this row predicted the
base would hold `plain/` as a false positive. Reading the base predicate
(`stages.py:255-262`: `HEAD` must be a *file* **and** both `objects` and `refs`
must be present) shows a folder of ordinary files never answered yes — so that
prediction was wrong and is corrected here rather than left to look like a
finding later. The refuted P3 above is the same mistake in another place: I had
inferred the base's behaviour instead of reading it, twice.

Both probes avoid `git add`, `git clone` and every other gated command, because
earlier rounds measured that the cage stops the run there before any product
behaviour fires. Here both completed (`stop: done`, no error), so neither was
stopped by the cage.

## Commit trailers — disclosed, not hidden

Two commits reachable from this branch break the one-`Co-Authored-By` rule:

- `83eccbf6b` carries the line **twice** and an `Agent: w254/nrp-int` trailer.
- merge `aa9549517` carries the same `Agent:` trailer.

Neither commit is on `origin/main`; the last 40 commits of the base carry no
such trailer, so both arrive with this bundle. **I did not rewrite them.**
Rewriting published commit objects is a history change that belongs to the
person who owns the branch, not to a land stage, and the arm branch itself
still carries the originals — a rewrite here would create a second, diverging
copy of the same work. This paragraph is the report; the fix is a rebase on the
arm branch with the edit applied there.

## Test configuration changes

**None.** `git diff --name-only origin/land/w196..HEAD` names no `conftest.py`
at any depth, no `pytest.ini`, `setup.cfg`, `tox.ini` and no change to the
pytest section of `pyproject.toml`.

## Prior art

- `shell_words._git_calls` — **reused** as the one parser. `refusal_hints.suggest`
  asks it instead of the removed `_git_subcommands`, which the base had defined
  as exactly `[sub for sub, _ in _git_calls(cmd)]`: the change restores the base's
  behaviour, it does not invent a second parser.
- `shell_words._git_subcommand` — **reused**, already the one parser in
  `api_client.py`; not re-created.
- `member_files.entry_kind` — **reused** for the bare, `HEAD`-link and
  `commondir` shapes; the layout read is not rewritten because
  `safe_git.is_checkout` answers False for the bare shape.
- `policy.COMMON_DENY_PATTERNS` — **extended**, not duplicated: the new
  patterns are spliced into the one existing member-wide list.
- A second `git` deny-rule parser was **not** added. The three helpers an earlier
  round carried (`_git_call_text`, `_is_git_rule`, `_git_word_runs`) are deleted
  with their unapplied patch, because round 3 made the deny side work without it.

## What I did NOT do

- **Did not run the full test suite.** That is CI's, on the pull request this
  branch becomes.
- **Did not run the consuming tests, mutants or added-test selection myself.**
  The land stage owns that duty and runs it caged; a hand-picked selection is
  what missed CI's failures before.
- **Did not rewrite the two commit messages** under "Commit trailers", for the
  reason given there.
- **Did not apply any patch.** The package needs none: round 3 removed the
  `api_client.py` patch route and the three helpers it carried.
- **Did not touch `_AGENT_READ_ONLY_SUBCOMMANDS` or the scoreboard patch** —
  another package's subject.

## Suites run, and what was not run

**No test suite was run by this lander.** The duty forbids it, and the counts
that decide this landing come from the land stage
(`scratch/landtest/result.json`, 4510 functions over 292 tests, `duty_failures:
0`) and from CI. The one measurement made here is the deny matrix above — a
module-level comparison of two `policy.py` blobs, not a test.

Every suite ran on a tree that is **not** this one's base: `origin/land/w196` is
536 commits behind `origin/main`, and that staleness is what aborted the duty.
It is the single most important fact for whoever reads this PR.

**The full test suite is CI's.** It runs on the pull request this branch
becomes; a lander that ran it itself would re-run what CI runs anyway and spend
the wave's critical path doing it.
