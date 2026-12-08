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
