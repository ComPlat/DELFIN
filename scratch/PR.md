# A held lander is recorded once, and after its deadline it reaches a person

## Summary

A lander held by its self-check used to write `land_selfcheck_held` on **every**
tick pass (~2 min), and no person was ever told about any of them. One hold helper
now records the event once per hold, keeps the hold's state in a `<tid>.held`
marker, and after `agent.swarm.land_hold_deadline_h` (default 6 h, `0` = off)
reaches a person **once** through the attention inbox. A different key, a new
final mark or a clean result releases the hold and says so once.

On a replay of one held lander's shape over 7 h of 2-minute ticks:

| quantity | base | branch |
|---|---|---|
| held events recorded | 210 | 1 |
| time until a person is told | never | 6 h |

Both figures are the product's own counters, read in the test (`stages.py`), and
both probes below reproduce them independently through the real entry point.

**The land stage's remaining non-green item, and its reason.** Its record
(`scratch/landtest/result.json`, from before the merge, `head: c6e36b887`) is
`ok: false` with one
entry in `not_red`:
`test_a_clean_result_for_the_head_ends_the_hold_and_removes_the_marker`. That id is
the file's **control case** and is meant to be green on both sides — it proves the
fixture behaves like the product (the base records no held event for a clean record
either). Its docstring says so, and the release claim no longer lives in it: it is
`test_a_clean_result_ends_the_hold_and_records_the_release`, a separate test on a
fresh fixture where the hold is armed, and that one is red on the base and green on
the branch. Everything else in the stage's record is clean: 6,973 tests,
`duty_failures: 0`, `merged.ok: true`, and **9 of 9 mutants killed**.

That record was taken on `c6e36b887`, where the product code and the test file are
exactly what this commit leaves untouched: the only difference between that tree
and this one is this report, so the stage's numbers hold for the code. Its next run
judges the new tip and is the one a person reads.

## Decision table

| item | decision | commit | reason (one line) |
|---|---|---|---|
| package `hd` (held lander) | **landed, from its arm `hd-a2`** — test: `tests/test_a_held_lander_is_said_once_and_escalated_after_its_deadline.py` (red on the base, green here); probes: `held-said-once`, `held-deadline-reaches-person` | `7cb4ed114` (arm), merged as `f8acc024d`, then merged with `origin/main` as `122020bc3` | The integrator's report says *this should land*. Its own branch (`hd-int`, `adac0fde3`) also carries a full implementation of the same feature, so the two could not both land; the arm's was chosen on evidence (table below). |
| `hd-int` (integrator branch) | **not merged** | — | Same file, same function: merging both redefines `_land_hold` twice. Against `hd-a2` it adds 2 dead helpers and a wrong number in the person-facing message (below), and its tests mostly call the new helper directly instead of the tick. |
| `hd-a1` (arm) | **not taken — nothing in it** | — | `git log --oneline origin/main..wave/night-hold-deadline/hd-a1` → **0 commits**, and its worktree is outside this cage's readable roots, so no `UNCOMMITTED.md` could be read. The design its report documents was re-implemented by the integrator and is present in what lands; nothing of a1's is reachable to take. Said here rather than left unsaid. |
| test configuration | **unchanged** | — | No `conftest.py` at any depth, `pytest.ini`, `setup.cfg`, `tox.ini`, or pytest section of `pyproject.toml` touched: `git diff --name-only origin/main...HEAD` lists only the four files below. |

Files changed: `delfin/agent/swarm/stages.py`, `docs/ORCHESTRATING_WAVES.md`,
`tests/test_a_held_lander_is_said_once_and_escalated_after_its_deadline.py`,
`scratch/PR.md`.

### Why the package lands from `hd-a2`, not from the integrator

The integrator's report states both arms carry zero commits, and asks that its
own re-implementation be taken because the arm worktrees were unreadable. The
first half of that is **wrong, and the command that shows it**:

```
$ git log --oneline origin/main..wave/night-hold-deadline/hd-a2 | wc -l
2
```

`hd-a2` carries the product change *and* its tests. Comparing the two
implementations on this tree:

| | `hd-int` (`adac0fde3`) | `hd-a2` (`e4626d1a4`) |
|---|---|---|
| dead helpers added | **2** — `_lander_head` (stages.py:1943), `_findings_key` (1948); `git grep` over the whole tree finds only their `def` | none added |
| `_findings_key` vs existing code | duplicates the base's inline `hashlib.sha256(…)[:16]` (base `stages.py:2189`) | not added |
| findings count in the escalation | `len(marker.get('key',''))` (stages.py:1979) — the **length of the key string**, so a person reads at best `17` | `held["findings"]`, carried in the marker and formatted once (stages.py:1898-1903) |
| its own claim "the HEAD is in the hold identity at all four sites" | **false at the not-asked site**: `_ask_for_self_check(run, tid)` has no worktree, the key is `str(n)` | makes no per-site claim it contradicts |
| tests driving `stages.advance` | 1 of 4 (2 more call `_land_hold`/`_self_check_hold` directly) | 4 of 5 |
| attention kind | `question_pending` | `session_state` |

The kind is not a matter of taste; the base's own code settles it.
`attention.py:108` defines `question_pending` as "the agent is BLOCKED on the
user right now — a turn is waiting for an answer", and `guard._attention`'s
call sites use `session_state` in 10 of 11 places (`guard.py:824, 956, 965,
990, 1043, 1108`; `capacity.py:329`), `security_alert` once. A held member the
tick has moved past is session state, not a blocked turn, and
`emit_attention` raises `ValueError` on an unknown kind outright
(`attention.py:553`).

## Prediction vs result

Written into this file before the first measurement on this tree.

| # | predicted | measured |
|---|---|---|
| P1 | the arm's 5 tests: 4 red / 1 green on the base | **4 failed, 1 passed** — `117 held events; a changed findings set is a new hold` and `210 held events`, the product's own numbers, not a crash |
| P2 | 5 green on the merged branch | **5 passed in 35.07s** |
| P3 | mutating the once-per-hold guard is caught | **caught** — `if held is None:` → `if True:` : 4 of 5 tests fail |
| P3b | mutating the key-change guard is caught | **caught** — `… != key` → `False` : `test_a_changed_findings_set_is_a_new_hold_and_is_said_again` fails |
| P4 | mutating the deadline guard is caught | **caught** — `age_h >= hours` → `True` : `test_the_person_is_told_only_after_the_deadline` fails |

## Controls

A CONTROL is a test that asserts behaviour which already holds on `origin/main`,
kept to show the bundle changes nothing there. The harness reads this section for
the reason behind a test in its `not_red` list, and it matches the **full node id**
(file path and function name on one line) followed by the reason — a bare function
name does not match.

`tests/test_a_held_lander_is_said_once_and_escalated_after_its_deadline.py::test_a_clean_result_for_the_head_ends_the_hold_and_removes_the_marker` — CONTROL: it asserts that a clean record says nothing more, which is true on `origin/main` and on this branch for the same reason (the base emits no held event for a clean record either), so it is green on both by design. It pins that the bundle does not start reporting a clean lander; it is not proof of the new behaviour, and its docstring says so. The release claim that IS new lives in `test_a_clean_result_ends_the_hold_and_records_the_release`, which fails on the base.

Every other test function the bundle adds is red on the base — the per-function
table below is the measurement.

## Every test function the bundle adds is red on the base

Base copy: `git archive origin/main` extracted to `scratch/zz-base`, the test file
copied in, **run with `PYTHONPATH=<that copy>`** so `delfin` resolves to the base
code. The `PYTHONPATH` matters: without it a pytest started *from inside* that
copy still imports `delfin` from the enclosing branch checkout. My first run of
this file was made that way and read the branch while believing it read the base;
the numbers below are from the corrected run. The copy is verified base
code (`grep -c _land_hold` → **0**), and it is the same copy the consumer control
below used — that run demonstrably ran base code, failing with
`210 held events` (its log, `scratch/zz-base-cons.txt:74`).

After the merges, run against each base and each branch tip (`_land_hold` count
**0** in every base copy, so each base run read base code):

| tree | base result | branch result |
|---|---|---|
| `facfa3f35` base → `cd0c29ce3` branch | 5 failed, 1 passed, 46.54 s | 6 passed, 43.21 s |
| `zz-base2` base → `122020bc3` branch | 5 failed, 1 passed, 45.33 s | 6 passed, 50.07 s |
| `70a284ea` base → `d5fe01b6b` branch (current) | see below | 6 passed, 39.31 s |

The same five are red and the same one control green on every base, so nothing
here leaned on a stale base.

| test | base (`PYTHONPATH` = base) | branch |
|---|---|---|
| `test_a_held_lander_is_said_once_over_seven_hours_of_ticks` | FAILED — 210 held events | passed |
| `test_a_held_lander_reaches_a_person_after_its_deadline` | FAILED — 0 attention items | passed |
| `test_the_person_is_told_only_after_the_deadline` | FAILED — told before the deadline | passed |
| `test_a_changed_findings_set_is_a_new_hold_and_is_said_again` | FAILED — 117 held events | passed |
| `test_a_clean_result_ends_the_hold_and_records_the_release` | FAILED — no marker, nothing released | passed |
| `test_a_clean_result_for_the_head_ends_the_hold_and_removes_the_marker` | **passed** (the control) | passed |

| full file | base | branch |
|---|---|---|
| `tests/test_a_held_lander_is_said_once_and_escalated_after_its_deadline.py` | 5 failed, 1 passed, 34.83 s | 6 passed, 34.41 s |

The one base pass is the control case, green on both sides on purpose — it is what
shows the fixture behaves like the product.

### The land stage's first finding, and what it was

The stage reported `test_a_clean_result_for_the_head_ends_the_hold_and_removes_the_marker`
green on the base. It was right, and the cause was worse than a weak assertion: the
test's release half sat behind `if held.marker().exists():`, and at that point in
the test the hold had already been cleared — instrumented, it printed
`MARKER_PRESENT= False` on the branch and never entered the block. Every release
assertion was skipped on **both** sides. The test was green on the base because it
exercised nothing there.

Fixed in the branch tip `01caf00d8`: the release claim moved to
`test_a_clean_result_ends_the_hold_and_records_the_release`, on a fresh fixture
where the hold is genuinely armed (marker exists after a held pass, a clean record
removes it, exactly one `land_selfcheck_released` recorded). The old test keeps
only the half true on both sides and says in its docstring why the other half moved.

## Suites run (all on the finished tree)

**Re-run after merging current `origin/main`** (three merges in all; the later ones
touched the report collector and its test, nothing this bundle changes), because the
earlier numbers were taken against an older base.

Selection: the **169** `.py` test files that mention `swarm.stages` / `swarm
import` (`scratch/zz-cons2-files.txt`; an earlier pass produced 172 lines because
`__pycache__/*.pyc` matched the grep, which pytest cannot collect — the list is now
filtered to `.py`), plus the repository-wide invariant suites.

| suite | merged branch (`122020bc3`; the bundle's files are identical on `cd0c29ce3`) | control: current `origin/main` |
|---|---|---|
| consumers, 169 files, `-p no:randomly` | **22 failed, 2108 passed, 19 skipped, 3 xfailed, 1 error** in 1205.16 s (`scratch/zz-cons2-branch.txt`) | **35 failed, 2095 passed, 19 skipped, 3 xfailed** in 1071.64 s, base code on `PYTHONPATH` (`scratch/zz-cons2-base.txt`) |
| of those, caused by this host's cage | 73 mentions of `bwrap: loopback: Failed RTM_NEWADDR` | **73, the same number** |
| tests that fail on the branch but not on the base (**regressions**) | **0** — `comm -23` of the two sorted `FAILED` lists is empty | — |
| the bundle's own test file | **6 passed** on `122020bc3` (50.07 s) and **6 passed** on `cd0c29ce3` (43.21 s) | **5 failed, 1 passed** on the `7d96d4455` base (45.33 s, `zz-base2`) and **5 failed, 1 passed** on the `facfa3f35` base (46.54 s, `zz-base3`), `_land_hold` count 0 in both |
| invariant suites (`test_no_secrets_are_committed`, `test_no_personal_data_is_committed`) | **52 passed** in 43.70 s | not re-run (they scan the tree they run in) |
| `test_a_test_is_bound_to_delfin_not_to_a_machine`, `test_a_dashboard_kernel_is_reachable_by_its_user_only` | **7 passed, 1 failed** — `test_a_kernel_of_the_server_listens_on_no_port`, a Jupyter kernel that "died before replying to kernel_info" | **the same test fails on the base copy** (1 failed, 3 passed), so it is this host, not the bundle |
| ruff, CI's gated selection `F821,F811,F601,F402,F823` | **All checks passed!** | — |

**Read the control correctly, because it is not symmetric.** The base copy is a
`git archive`: it has **no `.git`**, so tests that shell out to git fail there
and pass on the real branch. Eight tests appear "fixed" by the branch for that
reason alone (`test_the_precheck_runs_ci_s_own_shard.py`, `test_the_lander_always_runs_the_invariant_suites.py`, …); that is an artefact of the control, not an improvement, and it is not counted as one. The comparison that
matters is the other direction — **no test fails on the branch that does not
already fail on the base** (confirmed on the merged tree: 0 by `comm -23`), plus
one flaky error
(`test_the_two_sizing_blocks_are_read_once.py::test_the_status_view_still_answers_for_the_swarms_size`)
that appeared in the first branch run, passed alone on both trees, and did not
recur in the second branch run or the merged-tree run.

**Which tree those consumer figures are from.** Not the pre-fix tree: they were
re-run on the merged tree `122020bc3`, which contains both land-stage fixes
(release test on a fresh fixture, no-`land_hold_proposal_failed` assertion) and
all of current `origin/main`. The control is `origin/main` itself, its own code on
`PYTHONPATH`. The land stage re-runs its full duty on this tip and its numbers
supersede these where they differ.

**Not run here:** the full `tests/` suite. CI runs it on the PR this branch
becomes; a lander that runs it on the wave's critical path spends hours
re-running what CI runs anyway. The land stage's own 6,973-test run covers the
tree, and its record is `scratch/landtest/result.json`.

## Mutation checks (run by me, restored afterwards)

Each mutant was applied to `delfin/agent/swarm/stages.py`, the package test run,
and the file restored (`git diff` empty afterwards).

| mutation | judged by |
|---|---|
| `if True:` instead of `if held is None:` (record every pass) | 4 of 5 tests fail |
| `… != key` → `False` (ever key a new hold) | the changed-findings test fails |
| `age_h >= hours` → `True` (tell at once) | the deadline test fails |
| `not (_proposal is not None and …)` at `:1909` (the stage's survivor) | now the escalation test fails — it asserts no `land_hold_proposal_failed` |

The land stage applied **9** mutants of its own to the same file. In its latest
record, measuring `c6e36b887` (`scratch/landtest/result.json`, `mutants_chosen: 9`,
`killed: 9`, `survived: 0`), **all 9 are killed**. Its killed set covers `:1904`
(`drop_constant_element`, the options list), `:1909` (`negate_condition` — the
mutant that survived the earlier run, now killed by the assertion added for it),
`:1938` (`_land_hold_release`), `:1973`, `:1976`, `:1981`, `:1990` (twice, a
negation and an operator swap), and `:1992`.

## The land stage's self-check, and what I did with each finding

`scratch/landtest/result.json`, the stage's record from before the merge — its
`head: c6e36b887` against its `base_sha: 8d53c5d02`: `ok: false`, **6,973
tests run**, 5,108.7 s, cage available, `merged.ok: true` (the bundle merged onto
`origin/main` as it stood then, with no conflicts), `duty_failures: 0`, **9
mutants chosen and 9 killed, 0 survived**, **1 test green on the base**
(`not_red`, 1 entry), 6 added test functions, 6 real-run rows. `control_missing`
names this bundle's own test file — the base has no such file, which is why its
functions are red there.

The `not_red` entry is the control case, and its reason is in `## Controls` above,
written on one line with its **full node id** — the form `landcheck.not_red_reasons`
matches (`delfin/agent/swarm/landcheck.py:1193-1223`: the line must contain the
node id and at least four characters after it; a bare function name does not
match, which is why the earlier wording would not have been read).

The first run reported 8 killed / 1 survived and 8 mutants chosen; the surviving
mutant is the `stages.py:1909` one below, and it is killed in this record.

The branch has since been merged with current `origin/main`, so the stage's next
run measures `122020bc3` against `7d96d4455`. Its counts supersede these when it
lands; nothing in the bundle's product code or test file changed in that merge
(`delfin/agent/swarm/stages.py` auto-merged; the table under *Prediction vs
result* carries both sides).

| finding | what it was | what I did |
|---|---|---|
| `test_a_clean_result_for_the_head_ends_the_hold_and_removes_the_marker` green on the base — **re-flagged by the stage's second run, and this is its reason** | Not a weak assertion but a dead one: its release half sat behind `if held.marker().exists():`, and the hold had already been cleared by then — instrumented on the branch it printed `MARKER_PRESENT= False` and never entered the block. Every release assertion was skipped on **both** sides. It is now, by design, **the control case**: the one test in the file that must be green on both sides, proving the fixture behaves like the product (the base records no held event for a clean record either). Its docstring says so in those words, and the release claim is no longer in it. | **Fixed, and the id stays green on purpose.** The release claim is now `test_a_clean_result_ends_the_hold_and_records_the_release`, on a fresh fixture where the hold is armed: **red on the base, green on the branch** (5 failed / 1 passed on the base; the 1 pass is this control). The green id the stage reports is the control, not the claim. |
| mutant at `stages.py:1909` survived (`negate_condition`) | The guarded `proposal` call: `proposal` is **not** a module on this base (`find delfin -name proposal.py` → empty; `stages.py:1906-1907` sets `_proposal = None` on `ImportError`), so negating the guard still falls through to `emit_attention` — a person is told either way. What changes is the record: the negated branch writes a spurious `land_hold_proposal_failed` for a call that cannot exist. | **Fixed.** The escalation test now asserts no `land_hold_proposal_failed` is recorded. With the negation applied it fails on exactly that event; restored, all 6 pass. |
| `ok: false` | The two items above are why it was false; both are now addressed, and the control id above carries its one-line reason. | The stage's next run judges this branch's tip, which is this report's own commit. |

Nothing in this section is a self-certificate: the numbers are the stage's, from
its own record, taken outside this cage. The full-suite run is the stage's and CI's,
not mine — what I ran myself is listed under *Suites run* above, with its own
control.

## Real runs

Made outside this cage on the base and on the branch HEAD, same prompt and same
model, fresh HOME and workspace each. Logs: `scratch/realrun/<probe>-<side>.jsonl`;
the numbers below are `scratch/realrun/summary.md`.

| probe | side | stop | tool calls | in tok | out tok | s | error |
|---|---|---|---|---|---|---|---|
| held-said-once | base | done | 92 | 4,489,359 | 62,500 | 569 | — |
| held-said-once | branch | done | 13 | 363,696 | 3,786 | 93 | — |
| held-deadline-reaches-person | base | done | 33 | 1,220,975 | 12,538 | 115 | — |
| held-deadline-reaches-person | branch | done | 16 | 592,912 | 7,972 | 114 | — |
| held-release-ends-it | base | done | 46 | 1,673,905 | 14,562 | 321 | — |
| held-release-ends-it | branch | done | 28 | 1,643,548 | 14,448 | 205 | — |

All six finished `stop: done` with an empty `error` column. (An earlier set of
probes recorded errors on **both** sides — permission refusals, and a workspace
copy lacking `delfin/tools/` so the entry point died with `ModuleNotFoundError`.
That was a harness defect, identical on both sides, and it said nothing about the
branch. These six replaced it and were re-requested; nothing was rerun in-place.)

### Each branch probe reached the change

Every branch-side log calls on a file this branch changed. `held-said-once` greps
and `read_file`s `delfin/agent/swarm/stages.py`; `held-deadline-reaches-person`
greps `land_hold_deadline_h` and `emit_attention` in `delfin/agent/swarm/` and
runs the new test file; `held-release-ends-it` greps `stages.py` and runs
`tests/test_a_held_lander_is_said_once_and_escalated_after_its_deadline.py`,
whose own log shows the suite result in `scratch/realrun/held-release-ends-it-branch.jsonl`.

### Prediction against what the runs show

| probe | predicted | the run | verdict |
|---|---|---|---|
| held-said-once | base re-records every pass and offers no stop; branch records once and says so | base: *"What stops it announcing again every pass: **nothing**"* — the count only grows, ~207 identical `land_selfcheck_held` lines per held lander per 7 h; branch: one event per `(kind, key)`, silent on passes 2…N | **held** |
| held-deadline-reaches-person | base reaches no person; branch delivers one attention item after 6 h | base: the give-up is *"recorded, not pushed"* — `phase: hold_timeout` in the progress file and one line in the job log; branch: one item from `_attention_items`, title and detail carrying `RUN`, `TID`, the findings count and `result.json`, plus options | **held** |
| held-release-ends-it | base releases nothing; branch records `land_selfcheck_released` once | base: a running-marker hold is re-held every tick and never ends, and the findings-held path releases **silently**; branch: `wave.record(run, "land_selfcheck_released", …)` at `stages.py:1941` | **held, with one correction** |

**The correction, because it is not a detail.** I predicted the base "releases
nothing". It does release a lander held *on findings* when a re-measurement comes
back clean — silently, with nothing emitted, so a reader of the run directory sees
a hold that was never lifted. The branch fixes the half I had not predicted: the
release is now *said*. My prediction was too strong by one case; the gap is the
finding, not something to smooth over.

The branch answers cite `stages.py:1857` (`LAND_HOLD_DEADLINE_H = 6.0`), `:1928`
(`_land_hold_release`), `:1941` (the record) and `:1990-1995` (escalation stamped
once). Those lines exist with those meanings in this tree — checked with `grep`
and `read_file`, not taken from the probe's prose.

### One figure I will not repeat as a measurement

The docstrings at `stages.py:1948-1952` and in the test assert field numbers —
*"w252 carried 2,283 held events and w275 1,228 over 36-64 h"*, "on
nine runs". `git grep` finds those numbers **only** in those two docstrings: no
log, fixture or report in this tree backs them, and the wave directories they name
are outside this cage's readable roots. They may be right, but they are not a
measurement I can cite, so this PR does not lean on them. What it reports is the
210 → 1 replay, reproducible from the test in this tree.

## Prior art

| existing definition | reused or not |
|---|---|
| `delfin/agent/state_file.py` `write_json_atomic` | **reused** for the `<tid>.held` marker (`wave.py:1536` already uses it). No second writer added. |
| `delfin/agent/state_file.py` `read_json` | **reused**; the read is in `_land_hold`. |
| `delfin/agent/attention.py:527 emit_attention` | **reused**, called directly with an existing kind (`ATTENTION_KINDS`, attention.py:78 — a new kind would raise). |
| `guard._attention` (`guard.py:360`) | read, **not copied**: it wraps `emit_attention` in `except Exception: pass`, which reports "told" on a failed send — precisely the defect this package must not repeat. A failed send leaves `escalated` unstamped so the next pass retries. |
| `land._swarm_settings()` (`land.py:58`) | **reused** for the deadline, as `_land_test_slot` reads `land_check_max_parallel`. |
| `wave.record` (`wave.py:2280`) | **reused**; it owns the keyword `kind`, so the payload carries the hold kind under `hold=`. |
| the four `wave.record(run, "land_selfcheck_held", …)` sites | **replaced**, not duplicated: `_land_hold` is the only writer of that event (verified: one `wave.record(run, "land_selfcheck_held"` in the file, inside the helper). |
| `landcheck.MAX_RESUMES` | **reused** unchanged as the count that makes a hold. |

## Reachability

`stages.advance` (the tick's own entry, `cli_swarm.py:264` → `h_tick`) reaches
every changed site: `:1104` `_self_check_hold`, `:1638` `_ask_for_self_check`,
`:1587/:1626` `_land_test_gate`. A test drives `stages.advance`, not the helper.

## What I did NOT do, and why

- **The full test suite** — CI's, stated above.
- **`hd-a1`'s uncommitted work** — its worktree is outside this cage; its branch
  has 0 commits. Nothing of it was silently dropped: the design it documented is
  present in what lands, and the gap is named in the table.
- **The decision-inbox path** (`proposal.proposal(...)`): `delfin/agent/swarm/proposal.py`
  is not on this base, so that call is guarded and unexercised (the arm records
  it as its DR-1). The attention route is the one that runs.
- **The PR text**: this file is the body; the title is the commit subject.

## Process notes, said plainly

- My first attempt at fixing a commit message replayed commits onto `main` and
  flattened the merge; it was reverted to the branch's own commit, and the
  branch is at `122020bc3` (the arm merge `f8acc024d` followed by the `origin/main` merge) with both merges' parents intact. No commit of
  another session's was rewritten, and nothing was pushed.
- The three bundle commits were then rebuilt once (same trees, parents and
  subjects) so each carries exactly one `Co-Authored-By:` line: the old tip was
  `ffa1821e7`, and every rebuild kept the tree byte-identical
  (`git rev-parse <tip>^{tree}` matches on both).
- An earlier command of mine (`rm -rf` on a scratch copy) was refused by the
  sandbox and replaced by a fresh directory; a later one dropped two stale git
  in-progress markers (`CHERRY_PICK_HEAD`, `REBASE_HEAD`) left by the botched
  rebase — state files only, no commit and no file content.
- This host refuses `--unshare-net` in a nested namespace, so the graded
  self-check is the land stage's to run; this file carries my own measurements
  as evidence, not as a certificate.

## The full suite is CI's

`tests/` in full runs on the pull request this branch becomes; the selection
above is what the changed module's consumers need.
