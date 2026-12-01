# Bio foundation: pinned GNINA installation and checked docking runtime

The preceding GNINA increment was published in draft PR #746. This follow-up
(pinned smina installation and current main integration) is prepared locally and awaits push approval.
No Ready-for-review or merge authorization.

The existing Bio foundation is carried onto main
`5d01d6be99d09ae283c0ae101e68b5a40f628812` in its own worktree. This increment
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

Validation: **782 passed, 8 skipped** across 52 files, including 21 GNINA
installer/docking tests. The identical central-installer regression fails on
unmodified main and passes here. Required lint and both viewer checks pass.
Detailed results are recorded in REVIEW.md. No scientific engine, real release
download or installation was run. Actual download, driver compatibility and CPU/GPU
reference docking remain cluster acceptance. The ESMFold managed installer,
the remaining execution bindings and other documented parity gaps remain open.

Scope is the local installer/docking increment. The swarm's Lander, run-key,
Slurm/specialist, repeat-loop, binary-write/undo, task-reminder and token-limit
work is not changed by this increment. Shared installer tests must remain green.


The published CI failure was a stale generated `docs/WORKFLOW_CONNECTIVITY.md`,
reproduced locally on draft head `9114fe0e` (1 failed, 6 passed). Regenerating it
through `python -m delfin.workflow_connectivity` fixes the existing assertion
without changing the test or generator. Its seven tests now form part of the
regular Bio review selection and pass in the full selection above. This failure
was reproduced on the affected draft, not on unmodified main. GitHub CI must
rerun after an authorized push; local results do not replace that check.


Local follow-up: smina 2019.10.15 now uses the same checksum-verified native
installer and docking provisioning path as GNINA. The date-style version requires
its full expected banner. Its official artifact URL, SHA-256, byte size and ELF
architecture are pinned; managed bytes are checked before probing or docking.
Installer descriptions report each asset's actual size and reserve the NVIDIA
notice for GNINA. The 45 focused tests cover both tools, including failed repairs,
wrong banners and corrupt downloads. Main `f7d352fd` is integrated. Real smina
download/host compatibility and scientific reproducibility remain cluster checks;
this older upstream binary is not claimed to include later source fixes.

Latest local validation after the smina increment and main integration:
**806 passed, 8 skipped** across 52 files; required lint and both viewer checks pass.


Local follow-up: ProteinMPNN now has a checked execution binding with pinned
local upstream source identity, explicit runtime/assets, chain and fixed-position
selection, controlled sampling/device allocation and native-output validation.
Seven converters make a selected design available to the existing native
prediction exporters; they do not implement seven new inference engines.
The design→ESMFold→model selection→viewer DAG is tested with synthetic inference
boundaries. Explicit protein FASTA headers resolve ambiguous amino-acid strings
without admitting invalid residues or silently reclassifying untyped inputs.
There are now 55 contracts and 38 bindings, leaving 17 catalogue-only backends.
ProteinMPNN runtime installation, scientific acceptance and the wider documented
parity gaps remain open. See PROTEIN_DESIGN.md for the provisioning contract.
