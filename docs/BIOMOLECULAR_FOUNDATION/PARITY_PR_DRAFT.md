# Bio foundation: pinned GNINA installation and checked docking runtime

Approved for inclusion in existing draft PR #746. No Ready-for-review or merge authorization.

The existing Bio foundation is carried onto main
`51cce004ddcc305d2bfd2de029cf4425366002b3` in its own worktree. This increment
closes GNINA's missing central-installer path: a missing GNINA can be provisioned
through the central installer or the docking execution preflight, while existing
cluster modules retain priority.

GNINA 1.3.3 uses the official Linux x86_64 CUDA 12.8 asset with a fixed URL,
SHA-256 and exact byte size. Downloaded bytes are checked before any execution.
Installation is isolated and atomic; repair requires matching ownership and
preserves the old binary on failure. Managed binaries are checked again before
the docking version probe. Read-only preflight and the global opt-out do not install.

The regression through `delfin.installer.find` and `plan` fails on main because
GNINA is absent from the installer. On this branch, tests additionally cover
installation, corruption, architecture, timeout, repair, module priority and the
public `run_step('gnina_dock', ...)` route using synthetic process boundaries.

Validation: **775 passed, 8 skipped** across 51 files, including 21 GNINA
installer/docking tests. The identical central-installer regression fails on
unmodified main and passes here. Required lint and both viewer checks pass.
Detailed results are recorded in REVIEW.md. No scientific engine, real release
download or installation was run. Actual download, driver compatibility and CPU/GPU
reference docking remain cluster acceptance. smina and ESMFold managed installers,
the 18 missing execution bindings and other documented parity gaps remain open.

Scope is the local installer/docking increment. The swarm's Lander, run-key,
Slurm/specialist, repeat-loop, binary-write/undo, task-reminder and token-limit
work is not changed by this increment. Shared installer tests must remain green.
