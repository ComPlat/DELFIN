# Hold a second repository in a member's tree, in every git shape and every spelling

One package (`nrp`), one landing branch. Base `origin/land/w196` (`27c3c9e11`),
landing branch `wave/w254/zz-land`, integrator branch `wave/w254/nrp-int`
(`83eccbf6b`) merged with `git merge --no-ff` as `bdb0d0c6f`.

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
| nrp — a second repository in a member's tree is held in every git shape, and the deny side reads git's own options | **landed** | `ec8ba08e5`, `83eccbf6b`, merge `aa9549517`, merge `bdb0d0c6f` | `tests/test_a_second_repository_in_every_shape_is_held.py` | `deny-shapes`, `nested-hold` | The scan and the deny list are both reached: `stages.uncommitted` (the worktree-status reader) and `policy.deny_patterns_for` (`launch.py:256`). |
| nrp-a2 — widget-wait, already on `origin/main` | **taken, contained** | merge `63de7f2b7` | — | — | Tree identical to `origin/main`; carries no package delta, merged so both arms' work sits in one branch. |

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

## What the land stage measured

(filled in from `scratch/landtest/result.json` when the duty reports)

## Real runs

Probes in `scratch/realrun.json`; the stage runs each on the base and on this
branch with the same prompt and model, fresh HOME each time.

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
behaviour fires. If a probe still cannot show its difference, this table and the
stage's summary will say so rather than claim it.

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

No test suite was run by this lander. The counts deciding this landing come from
the land stage (`scratch/landtest/result.json`) and CI. The one measurement made
here is the deny matrix above, which is a module-level comparison, not a test.
