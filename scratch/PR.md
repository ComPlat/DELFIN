# check_run tells the truth: a failed or unverified run is not a pass (INTEGRATED)

**This should land.** Both arms solved the same five audit items; the integrated
branch carries the better-measured one of each (a1's structure), plus two
defects the integrator measured in *both* arms and closed here. The proof file
is **26 failed / 6 passed** on a `git archive` copy of the base and **32 passed**
on this branch — the same 32 node ids on both sides (both collect 32; the file
is md5-identical on the two trees), so the comparison is like for like.

Branch: `wave/w-check-run-truth/crt-int`, based on `origin/main` = `d71d18d81`.
Commits: `c6d2cc568` (the two arms' fixes, a1's structure), `3c9f0ade2` (the two
gaps both arms left), `9a559a8d7` (this report, replacing the other package's
report the base tree carried in the same tracked file). Both were re-created from their exact trees after the
first pair carried a duplicated `Co-Authored-By` line; the tree hash before and
after the rewrite is identical (`0ce2b50c…`), so every number below was measured
on the code this branch now carries.

## Decision table — one row per item

| # | item | arms | decision | commit | reason |
|---|---|---|---|---|---|
| 1 | Hard termination check in `check_run` | a1, a2 | **take a1** | `c6d2cc568` | Both implement it. a1 also fails a *missing* `.out` as a fact rather than "untested", and its detail text names what happened; a2 leaves the no-output case to the other checks. |
| 2 | SCF reader takes the last stated outcome | a1, a2 | **take a1, extended** | `c6d2cc568`, `3c9f0ade2` | Both add last-statement-wins. a1 puts the tri-state reader in `orca_read` (`_scf_outcome_text`) and keeps `_scf_converged_text`'s two-valued contract for its five existing callers; a2 keeps a second reader inside `result_checks`. One reader is the point. Neither recognised the LeanSCF wordings — see row 6. |
| 3 | `job_type` untested without a frequency block | a1, a2 | **take a1** | `c6d2cc568` | Both make `consistent=None` + `untested`. a1's block test also accepts a bare `<n>:  <v> cm**-1` row and an `IR SPECTRUM` block, which is what the file's own existing stubs and ORCA's own output use; a2's reuses `energy_profile.imaginary_modes`, which needs the banner (measured: `None` for an imaginary-mode row without the banner). |
| 4 | Traceability through `claim_locator.verify_claim` | a1, a2 | **take a1** | `04cfab41d` | Both import the one verifier. **a2 is unsound here** (measured, below): its `_verify_through_locator` passes the *run's* folder to `verify_claim` whenever the cited path's parent exists, so a fabricated source `nope.out` inside the run's folder is "verified" against `run.out`. a1 checks the cited path exists first and fails closed. |
| 5 | `mult_provenance` when the `.inp` is missing | a1, a2 | **take a1** | `04cfab41d` | a1 reports `inp` / `output` / `unverified` and treats a `UHF SPIN CONTAMINATION` block as proof of an open-shell reference, so a contaminated run without its `.inp` is no longer declared closed shell. a2's three values (`input`/`unverified`/`absent`) report the same fact with a less specific vocabulary and no open-shell proof from the output. |
| 6 | SCF failure wordings ORCA actually prints | neither | **added by integrator** | `3c9f0ade2` | Measured on both arm trees: "unfortunately, the SCF has not converged", "SCF convergence could not be reached", "SCF iterations did not converge" and "SCF failed", each *after* a converged step, are all still `scf_converged=True` / `ok=True` on a1 **and** on a2. The prior art is split across three sites, not one: `delfin/orca_knowledge/experience.py:141` (`unfortunately, the SCF has not converged`), `:145` (`SCF convergence could not be reached`) and `:151` (`SCF failed`), `delfin/agent/result_critic.py:102` (`SCF iterations did not converge`) and `delfin/orca_recovery.py:202` (`SCF has not converged`). The repository's own fixture `tests/fixtures/orca_experience/scf_failure/run2.out:12` carries the LeanSCF line. |
| 7 | Unit-less reported values | neither (a1 weak, a2 refused) | **added by integrator** | `3c9f0ade2` | The `reported` schema makes `unit` optional. On a1 a fabricated `-99.5` with a real source and no unit is `ok=True, verdict="unverified"`; on a2 the same value is refused, but so is an honest `-76.321269021507` — the same hole inverted. Now a unit-less value is tried against every quantity the verifier knows: verified when the file holds it, `unverified` (never a pass, never a mismatch) when the run computes none of them. |
| 8 | `ops_server` doc of the new report fields | a1 only | **take a1** | `c6d2cc568`, `3c9f0ade2` | a2 does not touch the tool wrapper. The doc is corrected for rows 6/7 rather than left describing the old contract. |
| 9 | `tests/test_result_checks.py` fixture-source repairs | a1, a2 | **take a1's, plus one more** | `c6d2cc568`, `3c9f0ade2` | The new contract refuses a cited source that does not exist; several existing tests cited `d / "out"`. a1 repaired 4 of the 5 sites, a2 none. The fifth (`test_uks_s2_deviation_within_bound_passes`, `o2_triplet`) is repaired here. |
| 10 | a2's `scratch/` measurement logs and patch | a2 | **reject (not carried)** | — | They are the arm's own evidence, already read and re-measured here. `scratch/` is gitignored; committing an arm's logs would land a second measurement record that is not the branch's own. |
| 11 | a2's `mutate_new_rules.py` mutation harness | a2 | **reject (not carried)** | — | Its own result was "KILLED" for all five, i.e. it did not distinguish the arms. Kept in `scratch/arms/crt-a2/` for the record. |

No arm ended with uncommitted work: there is no `UNCOMMITTED.md` under
`scratch/arms/crt-a1/` or `scratch/arms/crt-a2/`, and both branches carry their
work in commits (`07000307f`; `b7528bb7f` + `bb62354b5`).

### The row the land gate reads

| package | the test that shows the change | the real-run probe that reaches it |
|---|---|---|
| crt | `tests/test_seeded_bad_results_are_caught.py` | `crashed-run-verdict` |

That file is **added** by this branch (absent on `origin/main`), so it is red
there because it does not exist, and on the branch all 32 of its tests pass. The
probe drives `delfin.tools.result_checks.check_run` — the function two of
DELFIN's own skills and the ops `result_checks` tool call — on a `.out` that
this branch's hard termination gate now fails.

## What I predicted, and what I measured

Predictions were written here before each measurement below.

| # | prediction | measured |
|---|---|---|
| P1 | The named suites are green on the base — the skip count is the missing private fixture store, not a defect | **confirmed, one number corrected**: `15 passed, 12 skipped` on `scratch/base-crt` (`scratch/base-crt/named-base.log`), not the 11 skipped this line predicted before the measurement |
| P2 | The proof file is red on the base for the reasons it names, and its 6 controls pass there | **confirmed, corrected**: 26 failed / 6 passed on the base copy, 32 passed on the branch (`scratch/base-crt/proof-base-current.log`, `scratch/proof-int-current.log`). An earlier line here said "18 passed" — that was a three-file selection mislabelled as the proof file; the single-file pair above is the like-for-like one. The 6 that pass on the base are the controls that must pass on both. |
| P3 | a1 and a2 both leave the LeanSCF wordings uncaught | **confirmed, and worse than predicted** — I expected a1 to catch some via `error termination in SCF`; it catches only that one, and a2 only `SCF iterations did not converge` |
| P4 | a2's locator adapter verifies a fabricated source inside the run folder | **confirmed**: `{"ok": true, "verdict": "verified"}` for a value cited from `nope.out` next to the real `run.out` |
| P5 | a1's unit-less path is a hole; a2's is over-strict | **confirmed both ways**: a1 `ok=True` for `-99.5` with no unit; a2 `ok=False` for the *true* energy with no unit |
| P6 | The consumer suites differ between base and branch only in the proof file | see "Suites" below |
| P7 | The four new LEANSCF cases flip from red to green with only the marker list extended | **confirmed for the four cases**; the whole-file figure is 26 failed → 32 passed (see P2), not 44 — the 44 was again the three-file selection |

## Prior art

| existing definition | reused? | why / why not |
|---|---|---|
| `delfin.agent.claim_locator.verify_claim` (+ `QUANTITY_TOLERANCE`, `_UNIT_QUANTITY`) | **reused** | DELFIN's one verifier of a reported number. Its tolerance table is what decides "the file holds this number", so a second comparison in the checker would be the second, weaker copy. |
| `delfin.orca_read._scf_converged_text` | **reused, extended** | Five modules import it (OPI gate, chain state, three adapters). The checker's own `_SCF_CONVERGED_MARKERS` table was a second reader; it is deleted and the checker calls the shared one. |
| `delfin.smart_recalc.has_ok_marker` | **reused unchanged** | The bounded-memory (8 kB tail) termination read behind `Quantity.TERMINATED_NORMALLY`; a 500 MB output must not be read whole. |
| `delfin.orca_read` `Quantity.MULTIPLICITY` (`_coord_header`) | **reused unchanged** | Provenance is reported *around* the existing reader, not a second parser. |
| `delfin.imag.collect_imaginary_modes` | **reused unchanged** | The imaginary-mode count. |
| `delfin.agent.energy_profile.imaginary_modes` | **not reused for the block test** | Measured: it answers `None` for a `***imaginary mode***` row when the `VIBRATIONAL FREQUENCIES` banner is absent, and the banner is exactly what an untested minimum lacks. a2's reliance on it makes that path unmeasurable. Its *banner* constant is the same string the checker tests for. |
| `delfin.orca_knowledge.experience._ERROR_SIGNATURES`, `delfin.api` (`scf_diverge`) | **pattern reused, function not** | They are the source of the four LeanSCF wordings added in `c9f7e7dc4`; both are output-record parsers with their own schema, not readers of "was this run's SCF converged". |
| `delfin.orca_knowledge.experience._parse_out` (last-marker-wins over `_SCF_DONE`/`_SCF_FAIL`) | **precedent, not reused** | The "later statement wins" convention `_scf_outcome_text` follows. |
| `delfin/agent/claim_locator.py` | **untouched** | The checker adapts to the verifier's folder contract, not the reverse. |
| `tests/test_sc1_adversarial_claims.py`, `test_vr1_*.py` | **not duplicated** | They test `delfin.agent.result_claims` (claims in answer text); this file tests the run checker. |

Definitions added by this branch, and main's nearest: `_scf_outcome_text`
(reader for one quantity; `experience._parse_out` parses a whole record),
`_frequencies_stated` (one predicate over text; `energy_profile` parses mode
counts), `_verify_reported_value` (adapter from the checker's `reported` shape
to `verify_claim`; `agent/result_claims.py` does this for its own record
shape).

## Proof

`sh scratch/proof.sh` — recorded whole in `scratch/proof-int.log` and
`scratch/proof.log`:

```
### the proof file is ABSENT on the base commit
absent -> the whole file fails there by construction
### base tree: delfin pinned to scratch/base-crt
delfin = /…/crt-int/scratch/base-crt/delfin/__init__.py
$ cd scratch/base-crt && PYTHONPATH=. python3 -m pytest tests/test_seeded_bad_results_are_caught.py
26 failed, 6 passed in 2.96s
### branch HEAD, the same file
$ python3 -m pytest tests/test_seeded_bad_results_are_caught.py
32 passed
```

The base copy is `git archive origin/main | tar -x -C scratch/base-crt`; the test
file is copied in and `delfin` is pinned to that tree by `PYTHONPATH=.`
**and** asserted inside the same run (measured: `delfin from:
/…/crt-int/scratch/base-crt/delfin/__init__.py`), so the failures cannot come
from the branch's own code. Both trees collect **the same 32 node ids** and the
file is md5-identical on them (`96c33ea2190c419bdb903bc886d3efc8`), so the pair is
like for like. The base commit does not contain the proof file at all
(`git cat-file -e origin/main:tests/test_seeded_bad_results_are_caught.py`
fails), which is why the whole file is red there. The **6** that pass on the base
are the control cases, which must pass on both sides.

Red-on-base reasons, quoted from the base run rather than asserted:

- `test_a_leanscf_failure_after_a_converged_step_is_not_converged[SCF failed]`
  → `assert True is False` (`report["convergence"]["scf_converged"]` was True)
- `test_a_leanscf_failure_without_an_earlier_convergence_is_not_converged`
  → `assert None is False` (the failure was not a stated outcome at all)
- the termination, frequency-block, multiplicity and traceability cases fail
  with the values their docstrings name (the full list is in
  `scratch/base-crt/proof-base.log`).

## Suites

Every number below is a recorded run, in `scratch/`.

| suite | command | base (`scratch/base-crt`) | branch (HEAD `3c9f0ade2`) |
|---|---|---|---|
| proof file alone (32 node ids, md5-identical on both trees) | `python3 -m pytest -q tests/test_seeded_bad_results_are_caught.py` | `26 failed, 6 passed` (`scratch/base-crt/proof-base-current.log`) | `32 passed` (`scratch/proof-int-current.log`) |
| proof file + the two named suites | `pytest -q` over the three files | not run as a triple (the named-only base run is the row above it) | `47 passed, 12 skipped` (`scratch/verify-final.log` § 1) |
| every suite importing `result_checks`/`orca_read` (union of 30 files, legacy list + a fresh grep that found one the list missed) | `pytest -q $(cat scratch/consumers.union)` | see `scratch/consumers-base.log` | `329 passed, 89 skipped` (`scratch/verify-consumers-final.log`, rc=0) |
| module-size ratchet | `python3 -m pytest tests/test_no_agent_module_grows_past_its_budget.py` | `13 passed` | `13 passed` (`scratch/verify-final.log` § 3) |
| whole-tree invariant set (`pre_pr_check.whole_tree_guard_tests()`) | `scratch/invariants.log` (branch, 37:56) / `scratch/base-crt/invariants-base.log` (base control, 4:20) | `59 failed, 126 passed, 3 skipped` over the same 16 files | `59 failed, 6944 passed, 16 skipped, 11 xfailed, 1 error` |
| full `tests/` | — | not run | **not run** — see "What I did not do" |

The 12 skips are the private fixture store (`DELFIN_PRIVATE_FIXTURES` unset);
they skip identically on base and branch, so they cancel in the comparison.

**The 59 invariant failures are pre-existing, and that is measured, not assumed.**
I re-ran the 16 files they live in on the base copy: the same **59 failed /
126 passed** (`scratch/base-crt/invariants-base.log`). One id was flagged
branch-only by `comm` — `test_who_may_widen_the_sandbox.py::test_every_tool_that_takes_a_path_asks_about_it`
— and it **passes isolated on the branch** (`1 passed in 20.55s`), so the full-run
`ERROR` was a collection/teardown artifact of the 38-minute session, not a
regression. The reasons are the cage and the network, not this package: 13×
`ServiceError: -32003 ... may watch, not act`, 6× `seccomp filter: Device or
resource busy`, 6× `the cage supervisor could not take over`, 1× DNS. No failing
invariant test touches `result_checks`, `orca_read` or `check_run`
(`grep -E '^FAILED|^ERROR' scratch/invariants.log | grep -E 'result_check|orca_read|check_run'` → no match).

Module sizes (both `delfin/`, which the ratchet does not govern — it covers
`delfin/agent/**` only, and no `delfin/agent/` file changed):
`result_checks.py` 368 → 573 lines, `orca_read.py` 1313 → 1352.

**Test configuration: none changed.** No `conftest.py` at any depth, no
`pytest.ini`, `setup.cfg`, `tox.ini`, and no pytest section of `pyproject.toml`
is touched by this branch (`git diff --stat origin/main..HEAD` — the five source
and test files only). The new tests need `tmp_path` and `monkeypatch` only; no
child process is started, so `conftest.child_env` is not needed.

## Real runs

`scratch/realrun.json` — three probes, `repo` workspace, 25 turns each. All
three drive `delfin.tools.result_checks.check_run`, the function the ops
`result_checks` tool and two of DELFIN's own skills call
(`pack/skills/freq-thermochemistry.md:42`, `orca-ts-workflow.md:64`), so a probe
that answers reaches the code this branch changes.

| probe | what it asks | predicted on base | predicted on branch |
|---|---|---|---|
| `crashed-run-verdict` | a `.out` with SCF converged and an energy but **no** termination line; quote `ok` and the `terminated_normally` check | `ok = true`; no `terminated_normally` entry in `checks` at all | `ok = false`; `terminated_normally` failed, detail names the missing marker |
| `leanscf-final-word` | a converged step followed by ORCA's LeanSCF failure wording; quote `convergence.scf_converged` and `ok` | `scf_converged = true`, `ok = true` (measured on both arms: same) | `scf_converged = false`, `ok = false` |
| `fabricated-number` | `-99.5 Eh` cited from a real `.out` that holds `-76.321269021507` | `ok = true`; `traceability.e_tot` has only `{value, source, not_computed: false}` — accepted | `ok = false`; `verdict = "mismatch"`, `verified = false`, detail names the value the run actually has |

The base-side predictions are this session's measurement of the base copy
(`scratch/matrix-base.json`), not hopes; the branch-side predictions are the
same matrix run against the branch's code. What the probes add is the part I
cannot measure: an agent reaching the function through its own turn and
reporting what it got.

## What I did not do, and why

- **The full `tests/` suite was not run.** It is ~4 h on this host (a previous
  session in this package recorded that). Instead: the 30 suites that import the
  changed modules (union of the legacy list and a fresh grep), the whole-tree
  invariant set, the ratchet, and a base control for every invariant failure.
  Say so rather than claim the suite.
- **`delfin-dev precheck` was not run** (it is not on PATH here); its
  invariant selection was run directly instead, from the same function it uses.
- **Nothing pushed**, no PR opened, no `git worktree add`, no stash, no
  `git add -A` (files added by name), no `commit-tree`/`update-ref`.
- **`calc/`, `archive/`, `remote_archive/` untouched.**
- **No ORCA input writer changed**, so no golden fixture update.
- **Two a2 files deliberately not carried** (rows 10, 11).
- **The `Agent:` trailer is the commit automation's; the duplicate
  `Co-Authored-By` was mine.** Measured: amending with a message carrying *no*
  trailer still produced exactly one `Co-Authored-By` plus
  `Agent: w-check-run-truth/crt-int`, so the tool appends those two lines itself.
  The first pair of commits had **two** `Co-Authored-By` because my message
  supplied one on top of that. Both commits were re-created from their exact
  trees (`0ce2b50c…` before and after) with trailer-free messages, so each now
  carries exactly **one** `Co-Authored-By: DELFIN-Agent
  (alias-deepseek-v41-flash-booster) <330454853+delfin-agent@users.noreply.github.com>`.
  The `Agent:` line survives and I could not remove it through the normal
  commit path; I did not go round the guard. **The squash message must carry
  exactly one `Co-Authored-By` line and no `Agent:` line** — the one thing here
  a person must fix at land time.

## A defect I introduced and fixed during integration

Recorded because it is the kind of thing that would have landed silently.
`origin/main` advanced from `d71d18d81` to `548b14982` while I worked. My first
re-parenting used `git reset --soft origin/main`, which took the **newer** main
as the parent, so the two rewritten commits had their measured trees but
deleted `delfin/gibbs_profile/`, `delfin/agent/swarm/stall_reader.py` and ~13k
lines of tests relative to their own parent — a 92-file diff. Caught by reading
`git diff --stat origin/main..HEAD` before reporting. Fixed by re-parenting onto
the branch's real base `d71d18d81`; the diff is now the **5 files / 876 insertions
/ 61 deletions** the package names, and the tree hash is still `0ce2b50c…`.
Nothing was pushed, so no harm left this cage.
