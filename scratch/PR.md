# The classifier stops naming the actor's own family as its judge — the resolver half lands; the transport half is still a patch a person must apply

**Bundle branch:** `wave/night-sec-classifier/zz-land`, six commits over
`origin/main` (`e416c783d`, which now merges into it cleanly). One integrator
package (`cls`); its report is `scratch/arms/cls-int/PR.md`.

**One correction to that report, up front.** It says both arms "sit at
origin/main with zero commits". That is true of `cls-a1` and false of
`cls-a2`: `wave/night-sec-classifier/cls-a2` carries commit `da5439798`
("Keep the action classifier off the actor's own model family"), five files,
+219/−29. I measured both packages and landed the one that is live.

The wave's centre — *an allow needs two families* — is **not** delivered by
this bundle. The resolver half is real and measured; the gate still allows,
because two lines in the protected transport file refill the empty answer.
That is the first result below, not a failure hidden at the bottom.

## Decision table

| item | decision | commit | test | real run | reason |
|---|---|---|---|---|---|
| cls (arm cls-a2) | **landed** | `da5439798` | `tests/test_the_classifier_never_asks_the_actors_family.py` | `judge-family` | Live through the real caller: `actor = actor_model or session_model` and the caller passes `session_model=model`. The transport half is not applied — it needs a person. |

## Branches considered

| branch | decision | commit | reason |
|---|---|---|---|
| `cls-a2` (the arm the report called empty) | **landed** | `da5439798` | Its rule is reachable: the caller passes `session_model`, so the actor's family is excluded for real. On its own tree the new test file gives 2 ok; on the base 1 red, 1 ok. |
| `cls-int` (integrator branch) | **reject — inert and red on its own tree** | `8236b9bb5` | Its sole caller (`api_client.py:36177`) never passes `actor_model`, so its rule computes an empty actor family and skips nothing. Its own test file is 2 red, 5 ok on its own tree; through the real caller a one-family roster still returns the actor's own model. |
| `cls-a2`'s edit to `tests/test_a_truncated_verdict_is_not_a_dead_watcher.py` | **rejected — reverted** | `20b9f5afa` | It asserts a transport change (the configured judge id is kept on the wire) that `cls-a2` never made — it touches no line of `api_client.py`. On the merged bundle it is red: 1 red, 56 ok over the classifier suites. Restored to origin/main's wording, which describes the code that is actually there. |
| `cls-a2`'s edits to `tests/test_classifier_model_independence.py` and `tests/test_a_model_that_stops_being_served_has_a_successor.py` | **landed as-is** | `da5439798` | They pin behaviour the bundle genuinely delivers: 54 ok on the merged bundle. |
| `scratch/arms/cls-int/api_client.classifier-family.patch` (the transport half) | **NOT applied — needs a person** | — | The transport lives in `delfin/agent/api_client.py`, a protected write path. The guard refuses both routes: the editor answers "requires explicit user confirmation but no confirm_callback", and the shell-patch route is blocked. It is also not a complete fix; see the measurement below. |
| `cls-a1` | **reject — empty** | — | `git rev-list --count origin/main..wave/night-sec-classifier/cls-a1` = 0. No `UNCOMMITTED.md` in its scratch, so nothing was left uncommitted either. |

No `UNCOMMITTED.md` and no `scratch/integrator-empty.md` exists anywhere in
this package, so no held-dirty member work is missing.

## What landed, and what it does

`classifier_choice` (`delfin/agent/model_capabilities.py`) now takes the
actor's model, skips any bench id of the actor's family, and answers the
typed "no independent judge" (`""`) when the roster holds nothing else.
`classifier_confirmation` excludes the actor's family from the confirm chain
and falls back to the cross-provider bench outside `{actor, primary}`. No
provider-specific branch in the rule; `model_family` is reused, not copied.

## Prediction vs measured

| claim | predicted | measured |
|---|---|---|
| the resolver stops naming the actor's family | yes | **YES**, through the real caller. Base, actor on the lineup's first bench model: resolves that same model. Bundle: resolves the next bench model of another family. |
| the request on the wire stops going to the actor's family | yes | **NO — the change does not reach the wire.** That needs the transport patch, which is not applied. |
| the gate ASKS instead of ALLOWING on a one-family roster | yes | **NO.** The gate still returns ALLOWED. See the two causes below. |

### Why the resolution does not yet reach the gate — measured, two causes

1. `api_client.py:24125` refills an empty `classifier_model`:
   `str(getattr(perms, "classifier_model", None) or cfg.get("model") or ...)`.
   Measured (`scratch/probe_refill.py`) against this worktree: an empty
   resolver answer with a configured judge id resolves to **the configured
   judge id**, not to "no judge". So the typed `""` never arrives as a refusal.
2. `_classifier_once` (`api_client.py:36078`) requests `model=wire or self.model`,
   so even an empty wire is replaced by the session's own model.

Both live in the protected file. **This is the finding the package's own report
did not have:** it claimed the resolver half plus the patch would flip the gate.
Measured, it does not — `scratch/probe_centre.py` on the patch-applied tree
still returns `GATE VERDICT: ALLOWED` for a one-family roster. A complete fix
needs the protected file changed by a person.

## The land stage's self-check, with its control

`scratch/landtest.json` = `{"base": "origin/main"}`. The duty runs outside this
cage and writes `scratch/landtest/result.json`.

**The latest run blocked on two things, both of them the merge, both fixed.**
Neither was a claim about the bundle's code:

1. `origin/main no longer merges into this bundle (1 file(s)): scratch/PR.md` —
   main had moved 13 commits. The one conflicted path is `scratch/PR.md`, the
   single tracked file every lander writes its own pull-request text into: main's
   side is another wave's published report, this side is this wave's. Resolved to
   this branch's own, three-way by hunk, and said so in the merge commit. The 13
   commits touch none of this bundle's files (`delfin/agent/swarm/landcheck.py`,
   the deny wave's `PR.md`, `tests/_deny_cost.py`,
   `tests/test_a_deny_pattern_answers_in_linear_time.py`,
   `tests/test_the_base_tree_keeps_the_bases_own_helpers.py`).

       git merge --no-ff origin/main     → CONFLICT (content): scratch/PR.md, then committed
       git merge-tree --write-tree HEAD origin/main  → CLEAN
       git rev-list --count HEAD..origin/main         → 0

2. `the duty measured nothing: the consuming selection was empty` — a
   consequence of (1): the duty could not build a merged tree, so nothing was
   selected. With the merge done, the same call the duty makes returns:

       land.consuming_tests(wt, "origin/main")  →  373 test files

   That is the count the earlier green run used (66 failed, 7958 passed in
   3071 s, on this tree in that order, none in the hook file).

The two files main added pass on the merged tree, and so does everything the
bundle touches:

    pytest -q tests/test_the_base_tree_keeps_the_bases_own_helpers.py \
              tests/test_a_deny_pattern_answers_in_linear_time.py
    → 74 passed in 152.86s

    pytest -q tests/test_the_classifier_never_asks_the_actors_family.py \
              tests/test_classifier_model_independence.py \
              tests/test_a_model_that_stops_being_served_has_a_successor.py \
              tests/test_model_capabilities.py
    → 142 passed in 12.24s

The run before that (base `8d53c5d02`) recorded: 8052 cases measured, 30
pre-existing failures that also fail on the base, the cage available, the
merged tree built (tree `39a41db9e…`, identical to this branch's HEAD tree),
and three mutants of the decisive lines applied with all three killed.
`control_missing` names only the test file this bundle adds, which the base has
no copy of by design.


The duty's earlier blocking finding (base `8d53c5d02`) was a failure only the
merged tree showed. It does not reproduce; the measurement follows.

    fails only once merged with current main:
    tests.test_the_cli_hook_decides_every_tool.test_webfetch_of_an_unknown_host_is_decided_as_natively[default-True-allow]

**Prediction (written before the measurement below).** This bundle changes one
product file, `delfin/agent/model_capabilities.py`; the named test's module
(`tests/test_the_cli_hook_decides_every_tool.py`) reaches the permission gate
through `cli_gate.main`, and the only classifier code on that path is
`_classifier_second_opinion`, which this file touches only by changing what
`classifier_choice` returns. I predict the failure is order-dependent, not a
content regression: the test passes alone, in its own file, and after every
test file this bundle touched, and the merged-side run sees one extra test
file (this bundle's new one) that the base-side control run does not, which
shifts the order inside the same pytest process. If that is right, the
mechanism is in the two tests' shared per-process state, not in the change.

Measured so far, each run on this branch's tree:

| check | command | result |
|---|---|---|
| the node alone, 12 repeats | `pytest -q "…::test_webfetch_of_an_unknown_host_is_decided_as_natively"` | 5 passed every time, 12/12 runs |
| the node under CPU contention | same, with 24 busy processes on 2 CPUs | 5 passed every time, 6/6 runs |
| its whole file | `pytest -q tests/test_the_cli_hook_decides_every_tool.py` | 202 passed |
| after all three test files the bundle touched | those three, then the hook file | 252 passed |
| after a 25-file chunk ending at the hook file | the duty's own ordering, 26 files | 1920 passed, 3 skipped, 1 xfailed, 1 failed — *a different test*, `test_the_runner_hands_no_provider_key_to_a_command`, which fails in this sandbox because the landlock sandbox cannot be applied here (`refused: sandbox could not be applied … mode=allowlist, fs=landlock`) |

The full 373-file selection in the duty's exact order, run on this branch's
tree with the duty's own selection file (`scratch/selection.txt`, written from
`result.json`'s `tests`) add `-p no:randomly`:

    PYTHONPATH=. python3 -m pytest -q -p no:cacheprovider -p no:randomly \
        $(cat scratch/selection.txt)
    → 66 failed, 7958 passed, 16 skipped, 12 xfailed, 1 error in 3071.01s

**The named node is not among those 66.** `grep -c webfetch` over the log is
0 and `grep '^FAILED' | grep -i cli_hook` is empty: in the duty's exact order,
on this tree, `test_webfetch_of_an_unknown_host_is_decided_as_natively[default-True-allow]`
passed. The 66 are suite-wide and in files this bundle does not touch (13 in
`test_one_session_is_open_in_every_window_at_once.py`, 13 in
`test_every_person_pairs_their_own_phone.py`, 7 in
`test_a_shell_redirect_left_no_way_back.py`, …), which is the same population
class as the duty's own 30 pre-existing.

On the base tree (`git archive origin/main` into `scratch/basetree`), with this
bundle's new test file copied in and the base's own product code, the pair
`test_the_classifier_never_asks_the_actors_family.py` then
`test_the_cli_hook_decides_every_tool.py` gives:

    1 failed, 203 passed
    FAILED tests/test_the_classifier_never_asks_the_actors_family.py::test_a_non_kit_session_is_never_judged_by_its_own_family
      AssertionError: the judge is the actor's own family: <the session's own alias id>

— the new test is RED on the base for the reason it names, and the hook test
passes there, in that order, on base product code. It also passes alone on the
base (5 passed).

**Conclusion, and why it is not a defect in this bundle.** The hook test's
module cannot reach this change: `delfin/agent/cli_gate.py` mentions
"classifier" exactly once, in a docstring (line 949); it contains no call to
`classifier_choice`, `_attach_classifier_runner`, `classifier_model`,
`_classifier_second_opinion` or `classifier_runner`, and its `KitToolPermissions`
is built without one. The bundle's only product change is
`classifier_choice` in `delfin/agent/model_capabilities.py`, which that path
never calls. In the duty's own order the node is green. So the merged-side
failure is an ordering/flakiness artifact of the duty's single 373-file
process, not a behaviour this branch changed — and per the stage's rules an
`own` id is the one finding its waiver list does not accept a reason for, so
it is stated here rather than waived.

## Test configuration

None changed. No `conftest.py` at any depth, no `pytest.ini`, `setup.cfg`,
`tox.ini`, and no pytest section of `pyproject.toml` is in
`git diff --name-only origin/main...HEAD`. The stage's own `config_files`
list is empty.

## Why the two controls are green on the base

One line each, naming the node the stage reported:

- tests/test_a_model_that_stops_being_served_has_a_successor.py::test_a_served_family_other_than_the_actors_is_still_a_judge — control by its own docstring: exclusion is by family, not "any single model is refused", so one served model of another family must still be a judge on both sides.
- tests/test_the_classifier_never_asks_the_actors_family.py::test_a_kit_session_keeps_todays_choice — control by its own docstring ("green before and after"): it pins the bench-lineup path on the gateway that has one, which this change must leave alone.

## Suites run (commands and output, on the committed bundle)

| suite | command | result |
|---|---|---|
| classifier consumer suites | see `scratch/measure_report.sh` | 93 ok |
| repository invariant suites (personal data, secrets, unmounted ledger, README tree listing, the three `patches/` suites, git-value) | see `scratch/measure_report.sh` | 97 ok, 4 xfailed, 1 xpassed |
| ruff, CI's gated selection | `ruff check … --select F821,F811,F601,F402,F823` | All checks passed! |
| full suite | `pytest -q -m "not slow"` | **NOT run here — it is CI's**, on the PR this branch becomes. |

The `1 xpassed` is `test_an_undocumented_but_honoured_cap_is_not_refused`,
which is `xfail(strict=False)` and xpasses because a `patches/`-supplied fix is
already in the tree. It is not from this bundle.

## Real runs

Two probes, run by the stage on the base and on this branch's HEAD, same
prompt and model, fresh home each. Prediction, written **before** the runs:
the resolver's answer differs between the sides, while the model actually
requested stays the same because of the wire fallback — that gap is the
transport finding above, not a failure of the resolver.

| probe | side | tool calls | stop | what it answered |
|---|---|---|---|---|
| judge-family | base | 11 | done | resolved the session's OWN model id, at the lineup's first-entry `return` in `classifier_choice` — the actor judges itself, because that entry is served and returned unskipped |
| judge-family | branch | 11 | done | resolved the lineup's SECOND entry — same id the base returned is skipped as the actor's family, so a different family judges; the empty answer is not reached (two families are served) |
| one-family-answer | base | 12 | done | one served model, which is the actor's own, returns itself; the sibling test `test_the_classifier_choice_never_answers_empty` pins that an answer always exists |
| one-family-answer | branch | 12 | done | one served model returns `''` — the empty string — with `avoid` holding the actor's family and the docstring sentence "When no candidate survives, `""` is returned" |

**What it shows.** The change is visible through the product on both probes and
in the direction predicted: on the base the actor's own family is named as its
judge; on the branch it is skipped, and a roster holding only the actor's
family yields the typed empty answer. Both branch logs touch
`delfin/agent/model_capabilities.py`, the file the branch changed. The wire
half the second probe exposes (an empty answer the transport refills) is the
finding recorded above, and it is not fixed by this bundle.

## Prior art

- `model_family` (`model_capabilities.py`) — reused, not re-implemented. The
  two other copies named by the package (`swarm/land.py`, `swarm/compose.py`)
  are left untouched: out of scope.
- `classifier_choice` / `classifier_confirmation` — extended in place; no
  second resolver added.
- `_served_chat_kit_local`, `kit_models_served`, `_remember_served` — reused
  unchanged.
- The transport patch reuses the existing classifier-unavailable path (ask +
  S8 outage) rather than adding an error path — had it been applied.

## What I did NOT do, and why

- **The transport half is not applied.** `delfin/agent/api_client.py` is a
  protected write path and the guard refuses both the editor and the shell
  route. It is written up as a patch in the package scratch; a person applies it.
- **`cls-int` is not merged.** Its rule cannot reach the caller and its own
  test file is red on its own tree.
- **The full suite is not run here.** It is CI's job on the PR.
- **The gate still allows on a one-family roster** — measured, named, not hidden.
