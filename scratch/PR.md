# A held lander is recorded once, and after its deadline it reaches a person

## Summary

A lander held by its self-check used to write `land_selfcheck_held` on **every**
tick pass (~2 min): the field's held runs carried 1,228-2,283 copies of the same
event, and no person was ever told about any of them. One hold helper now
records the event once per hold, keeps the hold's state in a `<tid>.held`
marker, and after `agent.swarm.land_hold_deadline_h` (default 6 h, `0` = off)
reaches a person **once** through the attention inbox. A different key, a new
final mark or a clean result releases the hold and says so once.

Measured on a replay of one held lander's shape over 7 h of 2-minute ticks:
held events **210 → 1**; time until a person is told **never → 6 h**.

## Decision table

| item | decision | commit | reason (one line) |
|---|---|---|---|
| package `hd` (held lander) | **landed, from its arm `hd-a2`** | `7a2bd4160` (arm), merged as `2779a73a7` | The integrator's report says *this should land*. Its own branch (`hd-int`, `adac0fde3`) also carries a full implementation of the same feature, so the two could not both land; the arm's was chosen on evidence (table below). |
| `hd-int` (integrator branch) | **not merged** | — | Same file, same function: merging both redefines `_land_hold` twice. Against `hd-a2` it adds 2 dead helpers and a wrong number in the person-facing message (below), and its tests mostly call the new helper directly instead of the tick. |
| `hd-a1` (arm) | **not taken — nothing in it** | — | `git log --oneline origin/main..wave/night-hold-deadline/hd-a1` → **0 commits**, and its worktree is outside this cage's readable roots, so no `UNCOMMITTED.md` could be read. The design its report documents was re-implemented by the integrator and is present in what lands; nothing of a1's is reachable to take. Said here rather than left unsaid. |
| test configuration | **unchanged** | — | No `conftest.py` at any depth, `pytest.ini`, `setup.cfg`, `tox.ini`, or pytest section of `pyproject.toml` touched: `git diff --name-only origin/main...HEAD` lists only the four files below. |

Files changed: `delfin/agent/swarm/stages.py`, `docs/ORCHESTRATING_WAVES.md`,
`tests/test_a_held_lander_is_said_once_and_escalated_after_its_deadline.py`,
`scratch/PR.md`.

### Why the package lands from `hd-a2`, not from the integrator

The integrator's report states both arms carry zero commits, and asks that its
own re-implementation be taken because the arm worktrees were unreadable. The
first half of that is **wrong, measured**:

```
$ git log --oneline origin/main..wave/night-hold-deadline/hd-a2 | wc -l
2
```

`hd-a2` carries the product change *and* its tests. Comparing the two
implementations on this tree:

| | `hd-int` (`adac0fde3`) | `hd-a2` (`87e9fed3e`) |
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

## Prediction vs measured

Written into this file before the first measurement on this tree.

| # | predicted | measured |
|---|---|---|
| P1 | the arm's 5 tests: 4 red / 1 green on the base | **4 failed, 1 passed** — `117 held events; a changed findings set is a new hold` and `210 held events`, the product's own numbers, not a crash |
| P2 | 5 green on the merged branch | **5 passed in 35.07s** |
| P3 | mutating the once-per-hold guard is caught | **caught** — `if held is None:` → `if True:` : 4 of 5 tests fail |
| P3b | mutating the key-change guard is caught | **caught** — `… != key` → `False` : `test_a_changed_findings_set_is_a_new_hold_and_is_said_again` fails |
| P4 | mutating the deadline guard is caught | **caught** — `age_h >= hours` → `True` : `test_the_person_is_told_only_after_the_deadline` fails |

## Every test function the bundle adds is red on the base

Base copy: `git archive origin/main` extracted outside the tracked tree, the new
test file copied in, product code untouched (`_land_hold` absent):

| test | base | branch |
|---|---|---|
| `test_a_held_lander_is_said_once_over_seven_hours_of_ticks` | FAILED — 210 held events | passed |
| `test_a_held_lander_reaches_a_person_after_its_deadline` | FAILED — 0 attention items | passed |
| `test_the_person_is_told_only_after_the_deadline` | FAILED — told before the deadline | passed |
| `test_a_changed_findings_set_is_a_new_hold_and_is_said_again` | FAILED — 117 held events | passed |
| `test_a_clean_result_for_the_head_ends_the_hold_and_removes_the_marker` | **passed** (control case) | passed |

## Suites run (all on the finished tree)

Selection: the **152** test files that mention `swarm.stages` / `swarm import`
(`scratch/zz-cons.txt`), plus the repository-wide invariant suites.

| suite | branch HEAD | control |
|---|---|---|
| consumers, 152 files, `-p no:randomly` | **22 failed, 1817 passed, 19 skipped, 3 xfailed** in 920.84 s — run twice, same 22 tests | **34 failed, 1805 passed, 19 skipped, 3 xfailed** |
| of those, caused by this host's cage | 73 mentions of `bwrap: loopback: Failed RTM_NEWADDR` | **73, the same number** |
| invariant suites (`test_no_personal_data_is_committed`, `test_no_secrets_are_committed`, `test_a_dead_helper_is_not_kept_defined`, `test_a_pull_request_carries_no_agent_trailer_and_no_personal_path`, `test_pc1_invariant_selection`, `test_sa0_invariants`, `test_sa0_adversarial_invariants`) | **84 passed** | not re-run (they scan the tree they run in) |
| ruff, CI's gated selection `F821,F811,F601,F402,F823` | **All checks passed!** (one pre-existing invalid-`# noqa` warning on `tests/test_branch_dropdown_options.py:63`, on main as well) | — |

**Read the control correctly, because it is not symmetric.** The base copy is a
`git archive`: it has **no `.git`**, so tests that shell out to git fail there
and pass on the real branch. Eight tests appear "fixed" by the branch for that
reason alone (`test_the_precheck_runs_ci_s_own_shard.py`, `test_the_lander_always_runs_the_invariant_suites.py`, …); that is an artefact of the control, not an improvement, and it is not counted as one. The comparison that
matters is the other direction — **no test fails on the branch that does not
already fail on the base**, plus one flaky error
(`test_the_two_sizing_blocks_are_read_once.py::test_the_status_view_still_answers_for_the_swarms_size`)
that appeared in the first branch run, passed alone on both trees, and did not
recur in the second branch run.

**Not run here:** the full `tests/` suite. CI runs it on the PR this branch
becomes; a lander that runs it on the wave's critical path spends hours
re-running what CI runs anyway.

## Mutation checks (run by me, restored afterwards)

Each mutant was applied to `delfin/agent/swarm/stages.py`, the package test run,
and the file restored (`git diff` empty afterwards).

| mutation | judged by |
|---|---|
| `if True:` instead of `if held is None:` (record every pass) | 4 of 5 tests fail |
| `… != key` → `False` (ever key a new hold) | the changed-findings test fails |
| `age_h >= hours` → `True` (tell at once) | the deadline test fails |

## Real runs

Probes in `scratch/realrun.json`, predictions written before they run:

- **held-said-once** — on the base the product records one held event per pass
  and offers no mechanism that stops it; on the branch it records one, once,
  and `stages.py` says so.
- **held-deadline-reaches-person** — on the base no person is reached at all;
  on the branch one attention item arrives after 6 h, `session_state` kind.
- **held-release-ends-it** — on the base nothing releases a hold; on the branch
  a clean result removes the marker and records `land_selfcheck_released` once.

The earlier set of probes recorded errors on **both** sides (permission
refusals in a headless run, and a probe workspace whose copy lacked
`delfin/tools/`, so the installed entry point crashed with
`ModuleNotFoundError`). That was a harness defect, identical on both sides, and
it said nothing about the branch; it is recorded here rather than presented as
a result.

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
  branch is at `2779a73a7` with the merge's two parents intact. No commit of
  another session's was rewritten, and nothing was pushed.
- The three bundle commits were then rebuilt once (same trees, parents and
  subjects) so each carries exactly one `Co-Authored-By:` line: the old tip was
  `ffa1821e7`, the new tip is `9d14d2e49`, and the trees are byte-identical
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
