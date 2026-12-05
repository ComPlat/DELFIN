# Is the bench-ab acceptance rule calibrated, and at what power?

Protocol for package r1 (rework of #1003), item S1. Baseline commit for every
number below: `origin/land/w108` (af687bdb1). The branch is
`wave/w141/r1-a2`. The simulation calls the PRODUCT's own `TaskAB.ledger`,
`TaskAB.move` and `ABReport.decision`, so the criterion simulated is the one
that ships — not a re-derivation of it (`tests/test_the_bench_ab_recipe_and_its_decision_are_calibrated.py::test_the_shipped_rule_is_calibrated_on_unchanged_code`
keeps one drawing of it as a test).

## 1. The question, and what would falsify the hypothesis

The rule under review decided acceptance by comparing `repaired - regressed`
against `flip_rate x n`, where the flip rate is the share of tasks whose
outcome MULTISET changed on the same commit. Two things are asked:

* **Falsifier A (false acceptance):** if a study with NO real effect is called
  "better" more than ~5% of the time, the rule accepts noise at its stated
  level.
* **Falsifier B (power):** if a study with a real, pre-declared effect is never
  called "better" at any plausible N, the rule cannot report an improvement and
  a change that works cannot land.

The hypothesis: the old rule fails BOTH, in opposite directions at different N,
because the rate it multiplies is measured with a different criterion than the
thing it gates.

## 2. The one factor that varies

The DECISION CRITERION. Everything else is held fixed in each cell: the same
draw of per-task noise parameters, the same repeat count (3), the same effect
applied to the same tasks, the same seed (`random.Random(20261204)`). Four
criteria are compared on identical draws:

| name | criterion |
|---|---|
| `base` | `repaired - regressed > flip_rate x n`, flip rate = any multiset change (origin/land/w108) |
| `claim` | same, but with the LEDGER's own claim rate from the baseline (the previous arm's proposal) |
| `sign` | exact one-sided paired sign test on per-task pass-count differences, alpha 0.05 (this branch) |
| `wilcoxon` | one-sided Wilcoxon signed-rank on the same differences (rejected: see §6) |

## 3. The sample

Simulated, not drawn from runs: this is a calibration of an estimator, and the
truth (whether the effect was applied) is known only in simulation. Each task
gets a type with probability 0.4 always-pass / 0.3 always-fail / 0.3 noisy
(p = 0.5), repeat 3 attempts per side. Cells: N ∈ {20, 40, 100, 200},
800–3000 trials per cell. The baseline for `base`/`claim` is a SEPARATE
unchanged draw of the same N, which is what `bench ab --base X --head X`
produces in the product — not the comparison run's own data.

Effects, both pre-declared:

* `+0.5 on 20%` — every fifth task's head-side pass probability rises by 0.5.
* `0/3 -> 3/3 on 20%` — a randomly chosen fifth moves from all-fail to all-pass,
  the largest per-task effect a repeat-3 study can show.

## 4. Endpoints, each with its denominator

1. **False acceptance**: share of UNCHANGED studies the criterion labels
   `better`. Denominator: all trials in that cell. Target ≤ 5% at alpha 0.05.
2. **Power**: share of studies with the declared effect that the criterion
   labels `better`. Denominator: all trials in that cell.

## 5. What scores zero rather than being excluded

A study where no task moved scores `not better` — it is in the denominator, not
dropped. A task whose two sides ran a different number of attempts is excluded
from the sign test's population and reported as an abstention; that case is
simulated separately (S2) and is not part of these cells.

## 6. What will not be measured, and why

* **Real model behaviour.** A simulated task has a fixed pass probability; a
  real one has dependencies between attempts. The rule's calibration is a
  property of the ESTIMATOR, which the simulation can isolate and a real run
  cannot (n is too small to separate rule error from model variance).
* **Wilcoxon signed-rank.** It was measured (21.2% vs 3.5% false acceptance at
  N=20; 73.8% vs 63.3% power at N=100) and rejected: it gains power by using
  the MAGNITUDE of each move, and the magnitudes here are attempt counts on a
  bounded 0..repeat scale where "3 passes more" is not three times the evidence
  of "1 pass more". The sign test's assumption (each moved task is equally
  likely to move either way under no effect) is the one this instrument
  satisfies, and it is stated in the docstring.

## Result (recorded after the run; the protocol above was written first)

3000 trials a cell, seed 20261204, one draw function for all three scenarios
(`experiments/paired-sign-test-simulation.py`; the branches call the product's own
`TaskAB.ledger`/`move`). Each cell's baseline is a separate unchanged draw, the
way `bench ab --base X --head X` produces one.

| N | criterion | unchanged (false "better") | +0.5 on 20% | 0/3→3/3 on 20% |
|---|---|---|---|---|
| 20 | base | 0.0% | 0.8% | 38.7% |
| 20 | claim | **7.4%** | 25.3% | 99.9% |
| 20 | sign | 1.1% | 7.3% | 23.2% |
| 100 | base | 0.0% | **0.0%** | 40.2% |
| 100 | claim | **12.2%** | 51.1% | 100% |
| 100 | sign | 3.1% | **59.6%** | 98.6% |
| 200 | base | 0.0% | **0.0%** | 37.8% |
| 200 | claim | **9.2%** | 60.0% | 100% |
| 200 | sign | 4.0% | **89.1%** | 100% |

**Prediction vs measurement.** `scratch/PREDICTION.md` predicted (a) the base
rule at ~0% power on `+0.5`, (b) the claim-rate tolerance at 20–45% false
acceptance — anti-conservative — and (c) the sign test at ~5% false acceptance
with 20–50% power at N=100.

| prediction | measured | verdict |
|---|---|---|
| base ≈0% power on +0.5 | 0.0% at N=100 and 200 | confirmed |
| claim rate 20–45% false acceptance | 7.4 / 12.2 / 9.2% | direction confirmed, magnitude overestimated |
| sign ≈5% false, 20–50% power | 1.1–4.0% false, 59.6% power at N=100 | conservative on false acceptance; power higher than predicted |

One cell is measured by the test as well as here, at N = 40 with 400 trials
(the size a unit test can afford): sign 1.8% false-better, 64.2% power on 8 of
40 tasks repaired 0/3 → 3/3. `test_the_shipped_rule_is_calibrated_on_unchanged_code`
asserts exactly that, with a power floor of 0.6, so a rule that simply never
says "better" fails the same test that bounds its false acceptance.

The review's own figures (≤0.2% false "better" for the base; 0% "better" at
N=100 on +0.5; 50–60% on the maximal effect) match within simulation noise on
the first two; the maximal-effect row measures 38–40% here, below the 50–60%
the review reported, and the difference is the noisy-task model (this draw uses
30% at p=0.5, which inflates the baseline flip rate and therefore the tolerance).

**What the measurement actually establishes.** The base rule's failure is
CONFINED TO REALISTIC EFFECTS: it is not arithmetically incapable — it does
decide 38–40% of the time when a fifth of all tasks jumps 0/3 → 3/3 — but it
decides 0.0% of the time on the +0.5-on-20% effect at N=100 and 200, which is
the kind of improvement a change to this codebase actually produces, while the
sign test decides 59.6% and 89.1% of those. That is the defect: the rule is
blind exactly where it is needed. An earlier draft of this section claimed the
base rule could never fire; the 38–40% row refutes that, and the number is left
in the table rather than the claim being quietly dropped.

## Addendum 2026-12-04: the repeat count makes "repaired" impossible at 1

At repeat 1 the Newcombe interval on 0/1 → 1/1 is (−0.122, +1.000), which
contains zero, so the LEDGER can never label a task repaired or regressed and
the decision rule can never fire. Measured at repeat 2: only 0/2 → 2/2
(+0.070, +1.000) and 2/2 → 0/2 (−1.000, −0.070) exclude zero. The product now
says this in the reason line rather than leaving a person with a silent "not
shown"; the sign test is additionally refused below 5 moved tasks, because 4 of
4 up is p = 1/16 and cannot reach 0.05 either.
