# ChemDarwin — the foundation

ChemDarwin is being driven forward by a colleague's own swarm. This
package is only the foundation they extend: clear seams, small stable
interfaces, documented contracts and a conformance suite. No feature
depth beyond what a first end-to-end run needs.

## The one working path

```
delfin chemdarwin run --oracle qed --budget 12 --seed 3 --out DIR
```

Runs a seeded graph GA over the registered operators with one oracle,
and writes `DIR/run.json` — the whole run, including every oracle call
with its provenance. The record is deterministic: same seed, same bytes.

There is exactly one entry point per verb, and it is the `delfin` console
script: `run` lives there, while `delfin-agent chemdarwin` carries `oracle`
and `bench`. A verb offered on both would be two dispatch paths to keep in
step, so it is not.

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
`BudgetedOracle` (`oracles.py`), which the run wraps around whatever
oracle it was given. A contributed oracle writes only `score` and
inherits the guarantees.

## Extension points

One registry each (`registry.py`); a new operator, oracle or selector is
one decorated class. Every registry iterates in **sorted name order** —
a seeded run must not depend on import order.

- `register_operator` — a mutation (one parent) or a crossover (two).
  Subclass `ReactionSmartsOperator`, name the reaction, done.
- `register_oracle` — a scoring function. The shipped two are RDKit
  descriptors; an xTB or DFT oracle registers the same way and inherits
  the budget, the cache and the failure handling. This is the ladder's
  first rung.
- `register_selector` — which scored candidates become the next
  generation's parents.
- Benchmarks: PMO (10k cap) and Tartarus are the planned external
  benchmarks. They are **not built yet**; they will register as oracles
  or as standalone scoring steps once a protocol exists.

Duplicate registry names are refused rather than silently replaced: two
operators with one name would make a run record ambiguous.

## What is deliberately NOT built

- No fragmentation/cut operators: a reaction that returns two fragments
  does not map one parent onto one offspring (see `operators.py`'s
  docstring).
- No xTB/DFT oracle yet — the seam is `register_oracle`.
- No benchmark harness, no PMO/Tartarus adapters.
- No dashboard integration: ChemDarwin's drawing pieces live in
  `delfin/dashboard` and are a separate workstream. This package never
  imports them and they do not import it.

## Conformance

`tests/test_chemdarwin_conformance.py` is the suite a contributed
operator or oracle must pass: offspring validity, determinism under a
seed, budget never exceeded, cache hit on repeats, failure handling and
the run-record schema — parametrised over the registries.

Defaults in `run.py` (tournament size, population, seeds) are this
package's own, chosen to be readable and deterministic. They are not
from the paper (Jensen, *Chem. Sci.* 2019, **10**, 3567): the paper's
tuned constants were not readable this session, and no number is passed
off as the paper's.
