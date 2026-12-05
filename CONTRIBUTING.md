# Contributing to DELFIN

DELFIN automates quantum-chemical calculations that people publish results
from. A change that is merely plausible is not good enough here: a bug can
produce a number that looks entirely reasonable and is wrong. Most of what
follows comes from that.

## Getting set up

```bash
git clone git@github.com:ComPlat/DELFIN.git
cd DELFIN
python3.11 -m venv .venv && . .venv/bin/activate
pip install -e ".[agent,docs,dev]"
pytest -q -m "not slow"
```

Python 3.11 is what production runs and what CI gates on. `pyproject.toml`
also permits 3.10, but nothing verifies it — do not rely on it.

## Before you open a pull request

- **Run the secret guard.** `python scripts/secret_guard.py --staged`
  checks your staged diff; CI scans the whole tracked tree
  (`tests/test_no_secrets_are_committed.py`). Allow markers are inline
  only, with a reason. See SECRET_GUARD.md.
- **Run the fast suite.** `pytest -q -m "not slow"` is the core of the merge
  gate; the full list of required checks is in
  [docs/MAIN_PROTECTION.md](docs/MAIN_PROTECTION.md).
- **Run the project-wide pins first: `delfin-dev precheck`.** A PR can pass
  its own tests and still fail CI on a pin that lives elsewhere. `delfin-dev
  precheck` diffs your branch against `origin/main...HEAD`, runs the changed
  test files plus the pin tests guarding what changed (tool schema
  dispatch, the tool-surface registry, the entry points, the console-script
  gate, child_env, the licence guard, the launcher checksums), ruff with
  CI's gated selection (`F821,F811,F601,F402,F823`), and — when
  `delfin/agent/service/protocol.py` changed — compares
  `tui/src/protocol/generated.ts` against a regeneration done in Python, so
  bun is not needed. It exits non-zero on any failure. `--diff` takes
  another revision range, `--python` another interpreter, `--skip-ruff`
  skips the lint check. The mapping lives in one table in
  `delfin/dev_precheck.py`; run it on the CI interpreter when your local
  one differs.
- **Prove it against the real thing.** If your change affects how ORCA, xTB or
  CREST are driven, run it. Unit tests do not catch that ORCA looks for a
  restart file in its working directory rather than next to the input, or that
  it words an out-of-memory abort differently than the pattern expected. Both
  were found by running, not by reading. For the dashboard's agent tab,
  `scripts/page_check.py` renders the real page in headless Chromium
  against a scripted model ([docs/page_check.md](docs/page_check.md)).
- **Add the test that would have caught it.** Name it after the behaviour it
  protects, not after the function it calls.
- **If you change what an input looks like, say so in the diff.** The inputs
  DELFIN writes for two fixture systems are recorded under
  `tests/fixtures/orca_inputs/`, and the suite compares what the writers
  produce with them. When the change is intended, run the suite once with
  `DELFIN_UPDATE_GOLDEN=1` and commit the changed inputs with their reason;
  the review then sees what every user's next run will look like. The same
  inputs are put through every recovery strategy, and the CONTROL templates
  DELFIN has shipped (`tests/fixtures/control_templates/`) are validated on
  every run, so a file somebody kept for a year keeps working.
- **Say what you measured.** "Fixes the retry" is not reviewable. "Benzene
  Hessian: 161 s cold, 8 s resumed, 0 displacements recomputed" is.

## Things that are easy to get wrong here

- **Do not change what is computed while fixing how it is scheduled.** Cores,
  restarts, logging and recovery may be reorganised freely. Functionals, basis
  sets, solvation and convergence criteria change results and belong in their
  own, separately justified change.
- **CONTROL keys are a user interface.** Renaming or repurposing one breaks
  input files people have kept for years.
- **A killed job is not a failed job.** Anything that decides a job is finished
  has to distinguish "ORCA said it converged", "ORCA gave up" and "the walltime
  ran out". They look alike and mean entirely different things.
- **Outputs get large.** Hundreds of MB is normal. Read a bounded tail, never
  the whole file.

## ChemDarwin's foundation

ChemDarwin is a molecule GA with two packages that a colleague's swarm
extends. The rules for both are in
[docs/design/chemdarwin.md](docs/design/chemdarwin.md); in short:

- **The search** (`delfin/chemdarwin/`) is seams plus one working path:
  `delfin chemdarwin run`. The measurement seams (`delfin/agent/chemdarwin/`)
  are `delfin-agent chemdarwin oracle` and `... bench`. One entry point per
  verb — do not add a verb to both.
- **A contribution is one class, one decorator, and the conformance suite.**
  Register it with `register_operator` / `register_oracle` /
  `register_selector` and pass
  `pytest tests/test_chemdarwin_conformance.py`, which is parametrised over
  the registries. Do not edit `run.py` to accommodate a new piece.
- **The budget, the cache and the failure rule are not yours to reimplement.**
  An oracle writes `score` and nothing else; `BudgetedOracle` enforces the
  rest, once, for every oracle alike.
- **A new test binds to DELFIN, not to the machine.** Pass a fake runner
  unless the test is about the real adapter, and assert the documented
  outcome rather than skipping when xTB happens to be absent.
- **An oracle that runs a binary says where it writes.** It takes the
  destination as an argument and refuses without one; the alternative, a cwd
  default, has already scattered a real xTB run into a checkout.

## Style

`ruff` and `black` are configured in `pyproject.toml`. The lint job in CI is
informational for now while the existing findings are worked down — please do
not add new ones.

Comments should explain why something is the way it is, especially where the
obvious approach fails. The repository has a lot of hard-won detail in its
comments; keep that habit.

## Reporting a security problem

Not through an issue — see [SECURITY.md](SECURITY.md).
