# Experiment protocol — ChemDarwin runs

Fill this in BEFORE reading the results. Prediction first, then the
measurement, then the gap between them — that gap is the finding.

---

**Question:** what does the run change?

**Prediction** (before any run, with numbers):

> With seed S, budget N, oracle qed, I expect the best candidate to be …
> because …, and `budget_used` to be …, with `cache_hits` of … .

**Population:** every candidate the run scored (seed molecules plus
offspring). State it, so a rate over it means something.

**Runs:**

| run | seed | budget | oracle | out dir |
|---|---|---|---|---|
| 1 | 3 | 12 | qed | … |
| 2 | 3 | 12 | qed | … (byte-identity check) |
| 3 | 4 | 12 | qed | … (must differ from run 1) |

**Result:** what was measured, verbatim from the records.

**Gap:** prediction vs. measurement, including when the prediction was
wrong. A wrong prediction is a result.

**Next:** one concrete change, or one concrete next measurement.
