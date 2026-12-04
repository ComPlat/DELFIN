# 2026-12-04 — integration reach: does any test execute the production transport?

Prediction (scratch/PR.md, written before measuring): HTTP send functions —
zero executed; binary exec (git, gh) — executed.

## Method

`coverage run --source=delfin -m pytest <eln/lab suites>`, `coverage json`,
then intersect executed lines with each transport call site's line
(delfin.agent.integrations.scan, AST).

Suites: test_a_person_cannot_rewrite_the_shared_literature_index.py,
test_a_damaged_lab_checkpoint_is_kept_not_replaced.py,
test_a_lab_experiment_runs_through_the_kernel.py (36 passed).

## Result

- Transport call sites found by the scan: **113** across 75 owning functions.
- Executed by any of these tests: **0** production transport lines.
- `delfin.lab.eln_api:_urlopen_send` line 231 (`urllib.request.Request`,
  and the send at 239): **never executed** — the loopback fake sits ABOVE
  the transport, so the production branch is not reached. This is the
  package's trigger, reproduced in the tracer.

Prediction versus data: the prediction said zero HTTP sends executed —
confirmed. The prediction said binary exec (git, gh) sites ARE executed;
in the three suites measured none of them ran (they run in the wider
suite: safe_git/gh suites are outside these three files). The narrower
claim is what was measured: within the ELN/lab suites, no transport
branch was executed, including the one the package names.

## What was NOT measured, and why

The whole-fast-suite coverage run was attempted twice and could not
complete in this environment: the tree-wide pytest job reached 49.9 GB
RSS and was terminated by the harness process budget (32 GB ceiling);
a foreground attempt hit the 600 s cap at ~1/4 of the set. The reach
table above is from the three suites that own the named transport,
not the whole tree. The full-suite coverage run remains the item to
redo on a machine that carries it.

## Scanner defects found by this measurement (fixed in delfin/agent/integrations.py)

1. `"get"/"post"/"run"/"call"` in the call-op sets matched dict.get /
   str.run everywhere — first run reported 1062 "transport functions",
   mostly plain dict reads. Reduced to the urllib/http verbs and the
   subprocess execs that actually carry argv.
2. Ownership: `ast.walk` flattens the tree, so the enclosing function
   recorded was whatever def was walked last — the package's own
   `_urlopen_send` was attributed to `element`, and the send line was
   missed. Replaced with a NodeVisitor that tracks the enclosing def;
   the site is now attributed to `_urlopen_send` at line 231.
