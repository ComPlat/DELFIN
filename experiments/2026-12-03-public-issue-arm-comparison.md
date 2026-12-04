# 2026-12-03-public-issue-arm-comparison.md

Written before any number exists. P2.2 (the control arm) creates this file
because P2.1's protocol file is not in this branch; P2.1 owns the DELFIN
arm's section and appends it, it does not replace this text.

## 1. The question, and what would falsify it

**Question.** On the same public tasks, with the same model on the same
endpoint, does DELFIN's scaffold reach a higher pass rate than a bare
four-tool loop?

**Falsified when** the control arm's pass rate is at or above DELFIN's on
the same tasks with overlapping confidence intervals, or when the arms
cannot be shown to have used one model on one endpoint -- in that case
there is no comparison, and the run is reported as unmeasured rather than
as a win for either side.

The hypothesis under test is *"the scaffold contributes"*. It is not
"DELFIN is better", which is the same sentence with the alternative
already chosen.

## 2. The one factor that varies

The scaffold, and nothing else. Held fixed by construction, not by
convention:

- **Model and endpoint.** Both arms are given the same `--model` and
  `--base-url`; the control arm records them on every attempt
  (`plain_loop.endpoint_identity`) and `paired_compare.identity_mismatch`
  refuses a pair whose records name two models or two endpoints. A pair
  that differs is not compared.
- **Containment.** Both arms execute through `contained_run.run`, and,
  where the session configures container isolation, through
  `container_exec.session_argv` -- one image, one mount policy, one
  working directory.
- **Tasks.** The same task file, read once per arm, from a dataset that is
  INPUT and never part of this repository (`LICENSE_GUARD.md`, family 0).
- **Turn budget.** Each task's own `max_tool_calls` bounds the control
  arm's rounds.

The control arm deliberately does not share DELFIN's prompt, its tool
catalogue, its gates, its compaction, its memory or its hooks. Those are
the scaffold; a control that shared them would measure nothing.

## 3. The sample

Drawn by a query over public issue reports, not chosen by a person, with
the query and the commit recorded beside the run file. The control arm
adds no filter of its own: whatever the loader selects, it runs.

## 4. The endpoints

- **Primary:** pass rate per arm, denominator = the tasks both arms ran.
  A task one arm did not run is not in the denominator and is listed.
- **Secondary:** quality_0_100 (the existing rubric), tool calls, model
  rounds, and cost. Reported, not optimised: a scaffold that raises the
  pass rate by spending three times the turns has not obviously helped.

## 5. What scores zero rather than being excluded

- An attempt whose endpoint never answered: scored 0 and said to be
  unmeasured in the notes, never dropped (HB2: "unmeasured" is not
  "failed", and dropping it moves the denominator).
- A task whose workspace could not be prepared: same.
- A model naming a tool that does not exist: scored as it lands, with the
  tool error in the trajectory. The control arm's dispatch refuses the
  call rather than executing something else.

## 6. N, stated in advance

N is the number of tasks in the loaded sample, stated when the run file is
written, not after. With the two arms paired on the same tasks, a
difference of one task is not a finding at N < 10; this protocol does not
set a minimum it cannot justify, and says instead that below ten paired
tasks the result is reported as insufficient rather than as a verdict.

## 7. What will not be measured, and why

- **Wall-clock cost of DELFIN's features.** Instrumenting them would change
  the very path under test, and the measurement would be about the
  instrument.
- **Anything about a model the arms were not both given.** The point of the
  identity refusal is that a cross-model number is not a number.
- **In-container execution in the control arm's own unit tests.** No
  container runtime is assumed in CI; the argv-builder contract is tested,
  the in-container run is reported as not exercised there.
