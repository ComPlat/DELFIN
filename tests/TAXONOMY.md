# Test markers: what each one means, and when to use it

A marker is a claim about *how* a test may be run, and every one of them
changes what CI does with the test. The taxonomy below is held to the code by
`tests/test_the_marker_taxonomy_cannot_drift.py`: a marker used in `tests/` or
registered in `tests/conftest.py` and missing from the table fails the suite,
and a row for a marker nothing uses fails it too. Add the row and the use in
the same change.

The table lives between the two HTML comments below. The check reads only that
block, so the surrounding prose may change freely; the rows may not.

<!-- markers:start -->
| marker | what it means | when to use it | who acts on it |
|---|---|---|---|
| `slow` | This test is heavy or order-dependent, and is not part of the merge gate. | A test that builds whole complexes (the slowest single build is ~130 s), or one that only passes in the full serial context because it relies on module-level state an earlier test set up. Prefer making the test isolated over marking it. | `pytest_collection_modifyitems` adds it to every file in `_SLOW_TEST_FILES` (see below); the gate runs `-m "not slow"`, `slow-tests.yml` runs `-m "slow"` nightly. |
| `private_fixtures` | This test reads the private store of real ORCA output (`DELFIN_PRIVATE_FIXTURES`). | Only for a test whose subject is a recorded real run that cannot be committed. It can never be a required check, because the store is not in the repository. | Added automatically by `pytest_collection_modifyitems` when a module mentions `private_fixtures_or_skip`, `private_fixtures_path` or `lc1_fixture_dir`. |
| `fake_agent_cli` | Discovery of an external agent CLI by name finds a stub, whose argv is logged and which exits 0. | A test that measures what DELFIN does when it *finds* `claude`/`codex`, without letting one run. The real binaries and non-loopback connections stay refused either way. | `tests/external_agent_guard.py` (`MARKER`) and the `fake_agent_cli` fixture in `tests/conftest.py`. |
| `real_qm_tools_root` | This test keeps the host's `~/.delfin/qm_tools` as its user QM tool root, instead of the per-test directory every other test is given. | Only for a test that must see the host's own tool copy (e.g. an installer-path test). It may tolerate the host's tools, never assert on them; a test needing tools asks for the `qm_tools_root` fixture and puts stubs there. | The autouse fixture `_the_host_qm_tools_root_stays_out_of_the_test` in `tests/conftest.py` steps aside for it. |
| `person_side` | A child process of this test acts as the person: it answers an approval, stops the agent service, signs with the account key or opens a share. | Only for a test whose subject is an action the person may take and an agent may not. Where an agent's shell started the suite, that child descends from the agent and is refused by design (`approval_guard.started_by_an_agent`), so the test cannot run there. | `tests/_person_side.py` (registered in `tests/conftest.py`): skipped with a reason where the suite's parent chain carries `DELFIN_AGENT_SESSION`, a failure if that happens in CI; every test that starts a service through `tests/tui_service.py` is treated the same, and `tests/fixtures/person_side_count.txt` counts them. |
| `skipif` | Standard pytest: skip when a condition holds. | Last resort. See "Host-bound" below for what must be done first. | pytest. |
| `skip` | Standard pytest: skip unconditionally, with a reason. | A test kept for documentation of a defect that cannot be expressed as `xfail`. | pytest. |
| `xfail` | Standard pytest: expected to fail. Prefer a `strict` xfail so it turns red when it starts passing. | A defect recorded with a cause and an issue, which a later change should remove. | pytest. |
| `parametrize` | Standard pytest: one test, several inputs. | Anything with more than two near-identical cases; the failure names the parameter. | pytest. |
| `usefixtures` | Standard pytest: use a fixture without consuming its value. | A fixture that must run (a guard, a cleanup) whose return value the test ignores. | pytest. |
| `timeout` | pytest-timeout: a per-test deadline in seconds. | A test that can wait on something with no timeout of its own, so a hang becomes a named failure instead of a killed run. | pytest-timeout. |
<!-- markers:end -->

## The four concerns the row above cannot carry alone

The wave brief names four kinds of test. Three of them are markers; one is
not, and pretending otherwise would be the drift this file exists to prevent.

**Heavy.** A test whose wall time is dominated by building something --
a metal complex, a conformer ensemble, a benchmark sweep. Marked `slow`
through `_SLOW_TEST_FILES` in `tests/conftest.py`, which also records why each
file is there. Two files sit deliberately *outside* that set, and the comments
beside them say why: `test_tool_contracts.py` (32 guards, ~1.2 s, so marking it
would hide a red contract from the gate) and `test_user_smiles_suite.py`
(marked per entry instead, because its cases spread from 1.2 s to 702 s).

**Order-dependent.** A test that passes only after another has run, because it
reads module state that the earlier test mutated. Also marked `slow`, and also
recorded in `_SLOW_TEST_FILES` under kind (b). This is paying interest on a
test-isolation debt rather than a category of test worth writing; a new
order-dependent test is a bug in the new test.

**Live.** There is **no `live` marker in this repository.** Tests that drive a
real external process live in a different place: `tui/test/e2e/check_*_tmux.py`
are standalone scripts run as their own CI steps, not pytest items, and the
ORCA-facing tests either supply a stand-in or read a recorded output. A pytest
marker cannot express "this needs a live service" here, because a marked test
would still be *collected*, and collection is what must not ask the host
anything. If such a test appears, it belongs in its own workflow step, as the
tmux checks are.

**Host-bound.** Also **not a marker**, by an explicit project rule: a test
binds to DELFIN, never to this machine. The control is not a marker but
mechanisms, in order of preference:

- *supply it* -- give the test its own stand-in on `PATH`, so the host's copy
  is never consulted;
- *record it* -- keep a real output as a fixture and parse that;
- *skip it* -- last, and only with a named condition.

`tests/test_a_test_is_bound_to_delfin_not_to_a_machine.py` is the ratchet that
holds this: it scans skip conditions for host lookups and fails when a new file
joins its baseline. `tests/_skip_reasons.py` is the companion that makes a skip
name *every* missing precondition rather than the first. Neither is a marker,
and adding a `host_bound` marker would be the wrong fix -- it would label the
problem instead of preventing it.

## Choosing, in one line each

- Long because it builds something? `slow` (via `_SLOW_TEST_FILES`), and say
  the measured seconds in the comment.
- Only passes after another test? `slow`, and file the isolation debt -- do
  not make the suite order-dependent.
- Needs a recorded real run that cannot be committed? `private_fixtures`.
- Needs a binary that happens to be installed? Supply a stand-in instead;
  `skipif` is the fallback and needs a named condition.
- Expected to fail for a known reason? `xfail(strict=True)` with the reason.
- Can hang? `timeout` with a value, so a hang is a named failure.

## Why `slow` is a set of file names, not a decorator

`pytest_collection_modifyitems` adds `slow` to a whole file from
`_SLOW_TEST_FILES`, so a heavy file is marked in one place and a reviewer sees
the decision. Per-test marking is used where a file mixes cheap and expensive
cases (`test_user_smiles_suite.py`), because a file-level mark there would cost
the gate its cheap cases.
