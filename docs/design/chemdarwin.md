# ChemDarwin — the foundation

ChemDarwin is being driven forward by a colleague's own swarm. This
foundation is what they extend: clear seams, small stable interfaces,
documented contracts and a conformance suite. No feature depth beyond what a
first end-to-end run needs.

There are **two packages**, and a contributor needs both:

| Package | What it is | Entry point |
|---|---|---|
| `delfin/chemdarwin/` | the search: `Candidate`, `Operator`, `Oracle`, `Selector`, `Run`, the registries, the run record; and the space: `Source`, `Strategy`, the space record | `delfin chemdarwin {run,space}` |
| `delfin/agent/chemdarwin/` | the measurement seams: `oracle.py` (`XtbOracle`, one geometry measured with xTB) and `benchmark.py` (search strategies at equal budget) | `delfin-agent chemdarwin {oracle,bench}` |

The bridge between the two is `XtbGapOracle`, which lives in the search
package (`delfin/chemdarwin/oracles.py`) and calls into `XtbOracle` — see "An
xTB oracle, end to end" below.

## The one working path

```
delfin chemdarwin run --oracle qed --budget 12 --seed 3 --out DIR
```

Runs a seeded graph GA over the registered operators with one oracle, and
writes `DIR/run.json` — the whole run, including every oracle call with its
provenance. The record is deterministic: same seed, same bytes.

There is exactly one entry point per verb, and it is the `delfin` console
script: `run` lives there, while `delfin-agent chemdarwin` carries `oracle`
and `bench`. A verb offered on both would be two dispatch paths to keep in
step, so it is not.

### What this path does and does not search

Two operators ship (`mutation:oh_to_nh2` and `crossover:biaryl`). What the
GA reaches from the four seeds the run route passes depends on its RNG seed,
and the spread is large. Measured at `--budget 200` with the `qed` oracle
(2026-12-23):

| `--seed` | distinct children scored | generations | `stopped` |
|---|---|---|---|
| 0 | 196 | 68 | `budget_exhausted` |
| 1 | 5 | 5 | `no_valid_offspring` |
| 2 | 1 | 2 | `no_valid_offspring` |
| 3 | 1 | 2 | `no_valid_offspring` |
| 4 | 5 | 6 | `no_valid_offspring` |
| 5 | 196 | 70 | `budget_exhausted` |

Four of these six runs dry up after two to six generations, and for them a
larger budget buys nothing: the parents a generation happens to pair stop
producing children that are new. The other two keep producing until the
budget is spent. The record says which happened, so a saturated run is not
read as a broken one and an early stop is not read as the operators' limit.

What dries up is the supply of NEW children from the parents a generation
pairs, not the chemistry the two operators can reach: enumerating them from
the same four seeds reaches 7 molecules at depth 1, 16 at depth 2 and 433 at
depth 3 (3.6 s; `delfin chemdarwin space`, measured 2026-12-23). The space
verb below is the path that does not depend on the breeding supply.

An empty generation is retried up to `RunConfig.breed_retries` (3) times with
parents re-selected each round before the run calls itself stuck. A retry
costs no oracle calls; the budget is spent only on scored candidates.

## The campaign manifest — frozen before the first measurement

`delfin/chemdarwin/campaign.py` adds the discipline that makes a campaign
impossible to rationalise after the fact. `delfin chemdarwin run` takes an
optional `--manifest FILE` (JSON): the campaign's chemical domain,
measurement protocol, map, objective, comparison, budget, audit sampling and
evidence contract, declared once, in full.

* Every field the schema names is required — a missing or empty one refuses
  the run (exit 4) and names every offending dotted path in one message.
  Nothing is defaulted.
* The manifest's objective declares its `nature`: `measured` or `proxy`. A
  proxy objective must list its proxies and say what each stands in for —
  an orbital gap is not an absorption measurement, and the manifest says so.
* Before the first oracle call, the manifest is hashed (sha256 over its
  canonical JSON) and written to `DIR/campaign_freeze.json`. The digest and
  the manifest itself are recorded in `DIR/run.json`.
* A later run against the same directory whose manifest hashes differently
  REFUSES (exit 4) and names the dotted fields that changed — a hash
  comparison, not a diff of prose. Reformatting the file is not an edit;
  changing any value is.
* The declaration DRIVES the run, and contradictions refuse (exit 4,
  measured 2026-12-23, each naming its field): the molecules the search
  starts from are `comparison.initial_candidates`, the operators it may use
  are `comparison.operators`, the run's `--seed` must be one of
  `comparison.random_seeds`, and `objective.formula` itself must name the
  measurement the oracle performs — so `--oracle qed` under a formula of
  `-homo_lumo_gap_ev` is refused instead of recorded even when
  `measurement.method_version` names QED (reading the two fields as one
  string let the formula declare a different measurement, found
  2026-12-24). `objective.direction` and the formula's sign must agree
  with what the engine does — it keeps the HIGHEST score the oracle
  returns, so `maximize` on `qed` or `minimize` on `-qed`, never
  `minimize` on `qed`. Two further rules come from the ORACLE, which
  declares them rather than having them read off its name (found
  2026-12-24): `measurement.method_version` must name the instrument the
  oracle measures with (`rdkit` for the two descriptor oracles, `xtb` for
  the gap oracle) — naming it in the formula instead left the method
  version free to declare another instrument; and an oracle that returns
  a DISTANCE to a target (`penalised_logp` returns `-|logP - 2.0|`)
  refuses a formula that names only the quantity, with the direction
  judged against the leading sign — the negative distance is maximised,
  the distance itself minimised. What is NOT bound is
  said in `run_mismatches`: the prose declarations (pruning, aggregation,
  audit protocol) have no machine-readable counterpart in a run record, and
  the budget section declares its accounting in words rather than a number,
  so `--budget` cannot be checked against it. Those fields need a reader.
* A run started WITHOUT `--manifest` against a directory that holds a
  `campaign_freeze.json` refuses (exit 4): before that check, omitting the
  flag rewrote `run.json` and the evidence and left the frozen declaration
  beside a record that no longer followed it.

The evidence contract section declares the fields every occupied cell must
link to; the checking of that contract is package cd-evidence's job, not
this module's. Suites:
`tests/test_chemdarwin_a_manifest_missing_a_required_field_refuses_the_run.py`,
`tests/test_chemdarwin_a_manifest_edited_after_the_record_refuses_the_run.py`,
`tests/test_chemdarwin_a_proxy_objective_must_name_its_proxies.py`,
`tests/test_the_manifest_binds_the_run_it_declares.py`.
## The space around a seed

```
delfin chemdarwin space --seed "c1ccccc1" --source operator:crossover:biaryl \
                       --strategy exhaustive --depth 2 --out DIR
```

The second question of the package: not "which molecule scores best" but
"what is reachable from this system at all". `delfin/chemdarwin/space.py`
applies every requested SOURCE to every molecule a STRATEGY hands it and
writes `DIR/space.json` — every molecule with the rule that made it, the
parents it came from and the round it appeared in.

What `exhaustive` means here, exactly: every molecule of the round's shell
is expanded, and a source that combines molecules is offered the molecule
itself and each SEED as its partner — not every pair of molecules found so
far. That bound is what makes the build finish instead of growing
quadratically, and it is visible in the result: from benzene with the biaryl
coupling at depth 3 the space holds 428 molecules with 1, 2, 3, 4, 5, 6 and
8 rings, and none with 7, because a seven-ring product needs a three-ring
and a four-ring partner and neither is a seed (measured 2026-12-23). A
strategy that pairs what the space already holds is a separate
implementation of the same seam, not a change to this one. Nothing is scored: a
space costs RDKit time and no oracle calls, which is what lets a person look
at what is reachable before deciding what is worth measuring.

Two seams, deliberately separate, both in `space.py`:

| Seam | Contract |
|---|---|
| `Source` | `propose(parents, rng)` → `(smiles, rule)` pairs, or `(smiles, rule, parents)` triples naming the parents that took part, or a reason; declares `parents_wanted` and `needs_data`; never scores, never selects |
| `Strategy` | `frontier(space, round)` → which molecules this round expands; never builds a molecule |

Every registered operator is a source through `OperatorSource`, so a curated
reaction SMARTS and a method ported from the literature enter the same way. A
source that needs data the caller did not supply (a reaction collection, a
fragment database, model weights) is refused BY NAME before any work: a
source that silently produces nothing is indistinguishable from a space with
nothing in it.

What the record answers that one method cannot: per source, how many
molecules it proposed, how many were new, and how many **no other source**
found. That last number is the reason to carry several methods at all, and it
is measured rather than asserted.

De-duplication is by canonical SMILES, and the two questions are kept apart:
`origin` is the first path that reached a molecule, `found_by` is every
source that reached it. The origin names the **concrete reaction** and only
the molecules that took part in it: a source driving many rules reports per
product which rule fired (`OperatorOutcome.origins`), because recording the
source name as the rule, with every supplied parent credited, both invents
ancestry and leaves the molecule unreproducible (measured: a one-reactant
mutation of `CCO` recorded as `morphing:ruleset` with benzene as a parent). A space is bounded by `--max-molecules`, and reaching
the cap is recorded as the reason, so a truncated space is never read as a
finished one.

## The evidence record — what it may claim

`delfin/chemdarwin/evidence.py` writes `DIR/evidence/` beside every run:
one directory per occupied cell with `candidate.json`, the coordinates, the
conformer outcomes and the raw output, plus a `manifest.json` over the run.
Every elite on the map gets that directory, not the run's best alone — the
manifest's `cells` names one record per occupied cell, and
`read_candidate_evidence` opens each of them (measured 2026-12-24 on a
seven-cell archive run: seven directories, seven records that read back).
The run's best candidate can sit OFF the grid — its coordinates outside
every bin, which an archive run reaches with a small budget — and then it
is not one of the occupied cells: its record is written all the same and
the manifest names it under `best_off_grid`, so a reader finds the
headline without reading it as a cell that is filled (measured 2026-12-24:
seed 1, budget 2, four bins — benzene wins, `cells` lists ethanol alone).
A run with no map at all (no archive) names its best candidate under
`cells`, which is the one record it has.
Four rules keep it a record rather than a claim (all four were broken and
measured on 2026-12-23):

* **The lineage names molecules.** `provenance` names the RULES a candidate
  came through, so it is not a parent list: the run records, per scored
  candidate, the molecules it was bred FROM, and the record publishes those.
  `identity.seed_smiles` is walked back through those parents to a seed the
  run declared — a descendant inherits the `"seed"` prefix in its
  provenance, so reading that prefix named a child as the run's own seed.
* **The raw output is the measurement.** The adapter's own file
  (`xtb_sp.out`) counts, not only files named after the molecule; the
  oracle-call record is the fallback for oracles that run no binary, and it
  is named as such — an already-parsed score cannot substantiate itself.
* **The policy decision has three answers**, not two: admitted, refused, or
  *not consulted*. The oracle records what the policy answered per molecule;
  the absence of a refusal is never read as an admission, and one
  molecule's failure is never another molecule's refusal.
* **The paths travel.** Every path is stored relative to the evidence root
  and resolved by the readers against the directory they are handed, so the
  tree can be copied and read anywhere. What a reader gets back is
  absolute and normalised without following symlinks, so it opens from any
  working directory and still lies under the directory handed in. Suite:
  `tests/test_the_evidence_names_what_it_measured.py`.

## Interfaces

Everything a contributor extends is one of five seams, all in
`delfin/chemdarwin/types.py`:

| Seam | Contract |
|---|---|
| `Candidate` | canonical SMILES + provenance tuple; the cache key |
| `Operator` | `apply(parents, rng)` → valid candidates or a reason; never raises for a bad molecule |
| `Oracle` | `score(candidate)` → float, or `OracleFailure`; never a number for a failure |
| `Selector` | `select(scored, n, rng)` → at most n parents, drawn from the run's RNG |
| `Run` | owns the RNG, budget and record; the only place loop decisions are made |

The budget, the cache and the failure rule are implemented **once**, in
`BudgetedOracle` (`oracles.py`), which the run wraps around whatever oracle
it was given. A contributed oracle writes only `score` and inherits the
guarantees.

## An xTB oracle, end to end

`XtbGapOracle` (`delfin/chemdarwin/oracles.py`) is the worked example of that
sentence, and the glue between the two packages:

1. canonicalise the candidate and embed it to a 3D xyz with RDKit, under the
   `work_root` it was constructed with (**required** — no cwd default, so a
   caller cannot scatter a run into whatever directory it is in);
2. hand the file to `XtbOracle.measure` (`delfin/agent/chemdarwin/oracle.py`);
3. map the three-outcome answer onto the GA's contract: SUCCESS is the
   number, SKIPPED and FAILED are both `OracleFailure`, because a candidate
   that was not measured must never be scored.

`XtbOracle.measure` answers SKIPPED when there is nothing to measure with:
no `xtb_sp` building block registered, no `xtb` on `PATH`, or the runner's
own "binary not found" wording. On a node without xTB, `delfin-agent
chemdarwin oracle` therefore exits **3**, not 1 — "this machine cannot
measure" is not "this candidate is bad".

Because it is registered like any other oracle, the run wraps it in
`BudgetedOracle` and it inherits the budget and the cache unchanged; a
repeated candidate costs no measurement. What it does **not** do: search
conformers. One embedded conformer is enough for the foundation, and a
contributed oracle deciding otherwise is that oracle's decision.

The xTB launch behind `delfin-agent chemdarwin oracle` goes through
`calc_policy.judge_command` first, like any other calculation the agent
starts. A verdict that does not admit it refuses before xTB runs.

## Extension points

One registry each (`registry.py`); a new operator, oracle or selector is one
decorated class. Every registry iterates in **sorted name order** — a seeded
run must not depend on import order.

- `register_operator` — a mutation (one parent) or a crossover (two).
  Subclass `ReactionSmartsOperator`, name the reaction, done.
- `register_oracle` — a scoring function. Two RDKit descriptors ship plus
  `XtbGapOracle`, which is the xTB rung; a DFT oracle registers the same way
  and inherits the budget, the cache and the failure handling.
- `register_selector` — which scored candidates become the next generation's
  parents.
- Benchmarks: PMO (10k cap) and Tartarus are the planned external
  benchmarks. They are **not built yet**; they will register as oracles or as
  standalone scoring steps once a protocol exists.

Duplicate registry names are refused rather than silently replaced: two
operators with one name would make a run record ambiguous. The registries
also check themselves over `registry.check_registrations`, which `run.py`
calls once its registering imports are done.

## The contribution workflow, for a swarm

Adding a piece is: one class, one decorator, the conformance suite, no
edits to `run.py`.

1. **Write the class** in `operators.py`, `oracles.py` or `selectors.py`,
   with a `name` that is unique in its registry.
2. **Decorate it** with the matching `register_*`.
3. **Run the conformance suite**, `pytest tests/test_chemdarwin_conformance.py`.
   It is parametrised over the registries, so the new piece is tested without
   editing the suite. It asserts offspring validity, determinism under a
   seed, that the budget is never exceeded, that a repeat is a cache hit, and
   that a failure is a failure and never a number.
4. **Respect the budget discipline**: an oracle writes `score` and nothing
   else. Do not count, cache or rate-limit inside it — `BudgetedOracle` does
   all three, once, for every oracle alike.
5. **Say where it writes.** An oracle that runs a binary takes its destination
   as an argument and refuses without one; see `XtbGapOracle.work_root`.

A new piece must not make `delfin/chemdarwin` import `delfin/dashboard`.

## The next operator to lift

`delfin/dashboard/tab_chemdarwin.py` contains metal-aware fragment work
(`mutate_complex_ligands`) and is the obvious source of the next operator.
It is **not** moved or wired up here: this package does not import the
dashboard and the dashboard does not import this package. Lifting one
function into a registered operator is the first contribution a swarm makes.

## The grader

`delfin/chemdarwin/qdscore.py` scores a **reporting archive** — a directory
with `archive.jsonl` (one `{"cell": [...], "value": ..., "budget_used": ...}`
per elite the arm measured) and `archive_manifest.json` (the declared grid
`dims`, the `budget_total`, and the `(lo, hi)` normalisation). It is written
as its own package on purpose: the party being measured does not supply its
own grader, and this module imports nothing but the standard library.

The endpoints: the QD-score (sum of per-cell normalised elites over the
DECLARED cell count), coverage, the terminal best objective — and, as the
**primary** endpoint, the area under the QD-score-versus-budget curve, so an
arm that fills the grid late cannot tie with one that filled it early at the
same terminal score. The normalisation is an input from the manifest, never
inferred from the data graded; a grader run with a different window than the
one recorded refuses. Reach it through `delfin chemdarwin score <dir>`; the
known-answer suite is
`tests/test_the_grader_credits_the_arm_that_filled_the_grid_early.py`.

## What is deliberately NOT built

- No fragmentation/cut operators: a reaction that returns two fragments does
  not map one parent onto one offspring (see `operators.py`'s docstring).
- No DFT oracle: the seam is `register_oracle`, and `XtbGapOracle` is the
  pattern to follow.
- No PMO/Tartarus adapters.
- No dashboard integration: ChemDarwin's drawing pieces live in
  `delfin/dashboard` and are a separate workstream. This package never
  imports them and they do not import it.

## Conformance

`tests/test_chemdarwin_conformance.py` is the suite a contributed operator or
oracle must pass: offspring validity, determinism under a seed, budget never
exceeded, cache hit on repeats, failure handling and the run-record schema —
parametrised over the registries.

Defaults in `run.py` (tournament size, population, seeds) are this package's
own, chosen to be readable and deterministic. They are not from the paper
(Jensen, *Chem. Sci.* 2019, **10**, 3567): the paper's tuned constants were
not readable this session, and no number is passed off as the paper's.
