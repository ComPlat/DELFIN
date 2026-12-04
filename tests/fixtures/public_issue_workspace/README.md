# public_issue_workspace

Workspace root for the `public_issue_patch` benchmark class
(`delfin/agent/bench_public/issue_patch_suite.py`).

The directory is empty on purpose. Each attempt's setup script
(`delfin/agent/pack/benchmark/setup/public_issue_patch.py`) clones one instance's
repository at its base commit into `<workspace>/<task id>/` from the operator's
local mirror cache, and the acceptance script
(`delfin/agent/pack/benchmark/accept/public_issue_patch.py`) turns the attempt's
`git diff` into a prediction line. The benchmark runner snapshots this directory
before an attempt and restores it afterwards, so no checkout survives into the
next one.

Nothing here is DELFIN or chemistry: the repositories are public software
projects, each with its own toolchain in its own container image. The purpose is
to measure the agent on the way a general coding agent is judged on real bug
reports, while the correctness verdict stays with the dataset's own harness.

No instance data is committed. The instance file, the problem statements, the
repository names and the mirrors arrive at run time; the committed part of the
prompt is the fixed English header in `issue_patch_suite.PROMPT_HEADER`
(`LICENSE_GUARD.md` rule family 0).
