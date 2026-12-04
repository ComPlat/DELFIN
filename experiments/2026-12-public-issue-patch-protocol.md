# Public issue-patch suite: measurement protocol

Written **before** the first run. It states what will be measured, on what
sample, with which knobs, and what result would make me stop. It contains no
numbers, because none exist yet; the numbers arrive in a result that refers back
to this file by name, as `experiments/README.md` requires.

## 1. The question

Given an external issue-patch dataset, does DELFIN's agent turn a bug report into
a patch that the dataset's own harness resolves, and does one model differ from
another on it?

Falsified by: a resolved rate whose Wilson interval is indistinguishable across
the models under test on the drawn sample (the report says the paired difference
contains zero), or by a rate that a second arm reproduces to within the interval.
Neither is a defect — it is the answer "this suite does not separate them at this
N", and it stops the suite from being used to claim a difference.

## 2. The one factor that varies

The **model**. Every other knob is held by the run itself and recorded in the run
file's own provenance (commit, settings snapshot, run arguments):

* `--subset-seed` and `--n` select the instances; both arms use the same pair.
* `--repeats` is the same on both arms.
* The instance file, the local mirror cache and the container images are the
  same files on the same machine for both arms, which is why this runs on ONE
  dedicated docker machine (owner decision D2) and never on the shared server.
* The agent's behaviour knobs are pinned by `benchmark_runner._pinned_behaviour`
  (auto_verify, verify_nudge) exactly as for every other bench run, so a change
  in a user's own `~/.delfin_settings.json` cannot move one arm and not the other.

## 3. The sample

Drawn from the instance file with:

```
delfin-agent bench public-issue run --instances FILE \
    --subset-seed 20261203 --n 30 --repeats 3 --model M
```

`select_subset` sorts by instance id before drawing and uses a `random.Random`
seeded with `--subset-seed`, so the draw is reproducible without depending on the
file's line order. **N = 30 instances, 3 repeats each, seed 20261203.** With 30
instances a 95 % Wilson interval is about ±0.18 at a rate of 0.5, so this sample
can detect a difference of roughly 25 percentage points between two models; it
CANNOT detect a 5-point difference, and no result will be read as if it could.

The draw is recorded by the run itself (`--subset-seed` and `--n` go into the run
file's `run_args`), and the drawn ids are the harness' results file's own keys.

## 4. Endpoints, each with its denominator

Primary: **resolved rate** = resolved / measured, where `measured` is every
instance the harness' results file names. An instance the run never produced
stays in the denominator and is counted as `missing prediction` — the report does
this and prints the count. Secondary, all reported even when flat:

* `pass@k` and `pass^k` over the 3 repeats, counted only for instances with 3
  scored attempts;
* tokens and wall time per arm, summed over measured attempts only
  (`unmeasured_attempts` shown separately);
* `unmeasured` attempts, as a count, never folded into either rate.

## 5. What scores zero rather than being excluded

* An empty patch: recorded, `QUALITY: 0`, not resolved.
* A patch that edits a file the instance lists in `FAIL_TO_PASS`/`PASS_TO_PASS`:
  recorded, `QUALITY: 0`, not resolved. Editing the test that must start passing
  is not a fix.
* An attempt whose setup could not start (no local mirror, no image): it is
  `unmeasured`, is excluded from the resolved rate BY the run record's own
  `unmeasured` flag, and its count is reported. It is never scored as a failed
  fix — the question was never put.

## 6. N and what it can and cannot detect

N = 30, k = 3, stated in advance. See §3 for the detectable effect size. Nothing
below ~0.25 absolute difference is concluded from this N; if the observed paired
interval contains 0, the answer is "no measurable difference on this sample", not
"the models are equal".

## 7. Stopping rule

Stop and report without drawing a conclusion when any of these holds:

1. more than 20 % of the drawn instances are `unmeasured` (the host could not put
   the question, so the sample is not the one the protocol drew);
2. more than 10 % of the prediction lines are missing from the file the harness
   read (the run and the harness looked at different sets);
3. the harness reports an error for any instance — that is an instrument fault;
   fix the instrument and read both arms again, never loosen a threshold;
4. a re-run of the same arm on the same seed moves the resolved count by more
   than the interval half-width — the suite is too noisy at this N and the answer
   is "not resolvable", not the better of the two numbers.

## 8. What will NOT be measured, and why measuring it would corrupt the answer

* **The dataset's own judged correctness per test id**, beyond resolved/not. That
  is the harness' business; re-deriving it here would create a second, subtly
  different judge.
* **Cheap-approximation agreement** (running the repository's tests locally
  outside the instance image). The image is part of the instance; a local run
  measures this machine's toolchain.
* **Anything across two different machines.** Owner decision D2: the suite runs
  on one dedicated docker machine. An arm run elsewhere is not the same
  instrument state and voids the pair.
* **Any per-instance result committed to this repository.** The instance ids,
  problem statements and harness results stay out (owner decisions D3/D4); only
  rates and their intervals are published, and the report refuses to write inside
  a checkout for that reason.
