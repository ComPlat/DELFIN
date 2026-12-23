# ChemDarwin benchmark record — protocol

One file per recorded run, so a later run can be checked for comparability
before its numbers are compared to these. A record that does not say the
budget, the seeds and the metric definitions cannot be compared to anything.

## Protocol template (copy this block for a new run)

    protocol:        delfin-agent chemdarwin bench  (protocol/1)
    benchmark:       <problem name, e.g. onemax L=20>
    problem source:  arithmetic, no binary, no network
    budget:          <n> distinct evaluations per (strategy, seed)
    seeds:           <the declared list>
    arms:            <strategy names, in run order>
    metric:          best_of_run = best value seen in the arm's whole budget
                     top10_mean  = mean of the 10 best DISTINCT candidates, each at its best value
                                   (absent when fewer than 10 exist)
    budget meter:    every evaluate() call is charged to one meter shared by
                     the driver and the strategy; over_budget_calls records
                     attempts refused after the budget ran out
    determinism:     seeded random.Random per (arm, seed); a row reproduces
    host:            independent of what the machine has installed (no skip)

## RUN 3 — the GA arm selects among measured candidates (2026-12-21)

Recorded on `agent/chemdarwin` after the selection defect in `GaStrategy` was
fixed. Same protocol block as RUN 2: same seeds 1..12, same budgets, same
problem, `over_budget_calls = 0` and `spent = budget` on every row.

**What was wrong.** The strategy filled its population up to `population` with
copies of the parent that carried no fitness, and ranked an unknown fitness as
`-inf`. A tournament drawn from a pool of unknowns is a tournament of ties,
and `max` returns the first maximal element — so selection followed draw order
rather than fitness for as long as the unpriced copies outnumbered the measured
candidates, which is most of a 200-evaluation run. The population now holds
only candidates the arm has paid for, which is what `_trim` already assumed
when it sorted by fitness.

**Prediction, written before the run:** the gap to the baseline at L=40 closes
from 2.25 to under 1.0 `best_of_run_mean`, and the GA still loses.

    L=20  budget 200   random_mutation  best_of_run_mean 20.000  top10_mean 19.100
                       ga               best_of_run_mean 19.833  top10_mean 18.900
    L=40  budget 200   random_mutation  best_of_run_mean 39.917  top10_mean 38.983
                       ga               best_of_run_mean 37.833  top10_mean 36.675
    L=60  budget 300   random_mutation  best_of_run_mean 59.833  top10_mean 58.900
                       ga               best_of_run_mean 56.083  top10_mean 54.975

**The prediction was wrong, and that is the result.** The gap at L=40 moved
from 2.25 to 2.08 — 0.17, not the predicted 1.3 — and at the other two lengths
the GA got slightly *worse* than it was with the defect (L=20: 20.000 → 19.833,
so it no longer saturates; L=60: 56.583 → 56.083). The unpriced random copies
were accidentally supplying exploration, and removing them removed it.

**What follows.** The defect was not what held the GA back here, so no
superiority claim changes. What changed is that the arm now does what its
docstring says: the comparison measures search rather than an artefact of draw
order. The conclusion of RUN 1 and RUN 2 stands unchanged — on this
configuration the GA does not beat the random-mutation baseline — and the
caveat on that conclusion is now the important part: onemax is separable and
unimodal, single-bit hill-climbing from the incumbent is near-optimal on it,
and a GA with crossover cannot win there. **Tuning the GA's constants against
onemax would therefore produce a hill-climber named GA.** A strategy comparison
that says something about ChemDarwin needs a real problem behind the same
`Problem` interface.

## RUN 2 — the same configuration, top10_mean over distinct candidates

Recorded 2026-12-05 on `tmp/fix-1051` (second review of #1051): RUN 1's
`top10_mean` averaged the ten best distinct VALUES, which on integer onemax
collapses to mean(20..11) = 15.5 for any arm that reaches the optimum. It now
averages the ten best distinct CANDIDATES, each at its best value (the PMO
top-10 metric). Same seeds 1..12, same budgets; `best_of_run_mean` is unchanged.

    L=20  budget 200   random_mutation  best_of_run_mean 20.000  top10_mean 19.100
                       ga               best_of_run_mean 20.000  top10_mean 19.100
    L=40  budget 200   random_mutation  best_of_run_mean 39.917  top10_mean 38.983
                       ga               best_of_run_mean 37.667  top10_mean 36.742
    L=60  budget 300   random_mutation  best_of_run_mean 59.833  top10_mean 58.900
                       ga               best_of_run_mean 56.583  top10_mean 55.225

The conclusion of RUN 1 stands: the GA does not beat the baseline here.

## RUN 1 — built-in onemax, after honest budget accounting (old top10_mean)

Recorded 2026-12-04 on branch `wave/w158/cf2-a2`.

    protocol:        delfin-agent chemdarwin bench
    benchmark:       onemax, L=20 / L=40 / L=60
    budget:          200 (L=20, L=40), 300 (L=60)
    seeds:           1..12
    arms:            random_mutation, ga
    spent per arm:   exactly the budget, over_budget_calls = 0 for every row
    host:            no binary, no network

    L=20  budget 200   random_mutation  best_of_run_mean 20.000  top10_mean 15.500
                       ga               best_of_run_mean 20.000  top10_mean 15.458
    L=40  budget 200   random_mutation  best_of_run_mean 39.917  top10_mean 35.417
                       ga               best_of_run_mean 37.667  top10_mean 33.158
    L=60  budget 300   random_mutation  best_of_run_mean 59.833  top10_mean 55.333
                       ga               best_of_run_mean 56.583  top10_mean 51.867

**What this run shows:** on the shipped configuration the GA does **not** beat
the random-mutation baseline; at L=20 both arms saturate, and at L=40/L=60 the
baseline is ahead on both metrics. No superiority claim is made anywhere in the
docs, because the recorded run does not show one.

**What changed between the first and second measurement:** the first run
credited the GA with 200 evaluations while it actually called `evaluate` 3185
times (measured with a counting wrapper). After routing every call through one
meter, both arms spend exactly the budget — and the GA's numbers moved, which
is the evidence that the accounting, not the search, was what the first run
was measuring.

**Caveat on this record:** onemax is a sanity benchmark for the seam, not a
chemistry result. Its optimum is analytic, so it measures the DRIVER (budget,
determinism, record shape), not whether a search is chemically useful. A
strategy comparison that says something about ChemDarwin needs a real problem
behind the same `Problem` interface — that is the extension the colleague's
swarm brings, and this protocol block is what keeps its records comparable to
these.
