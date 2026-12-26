# Land wave b4-state-handoff-replay — handoff-replay measurement (integration package)

One package: `b4-state-handoff-replay-int`, report says LAND. Merged onto
`wave/b4-state-handoff-replay/zz-land` from origin/main (ac3286464) with
`--no-ff` (merge commit 1b3a65211).

| package | decision | commit | reason |
|---|---|---|---|
| b4-state-handoff-replay-int (arm a1: chain measurement `delfin/agent/longhorizon/handoff_replay.py` + `fixtures.py`, ratchet test pinning `tests/fixtures/handoff_loss.txt`, control test, prior-art register) | landed | 869af1885 via merge 1b3a65211 | report says LAND; red on base (ImportError: module absent on main), green on branch (15 passed), mutation proof 7/7 killed, real-run pair shows the product answering differently at the change |
| arm a2 (`wave/b4-state-handoff-replay/b4-state-handoff-replay-a2`) | not landed | — | 0 commits ahead of origin/main (`git log --oneline origin/main..a2 | wc -l` = 0); only an unfinished prototype `proto_handoff.py`, fully covered by a1's merged chain |
| a1 UNCOMMITTED worktree copies | resolved, nothing lost | — | the integrator verified both files exist at the int branch HEAD (committed in ecf8b6756/3c39ac817/4a2af7d67 before the merge); no uncommitted work remains outside the branch |
| land-duty crash finding (printer `per[h]` KeyError when a class has no cell at a handoff) | fixed | 78d991961 | absent cells print as 0 and the crash run finishes with the full table; new test drives the real CLI via `runpy` and is red on base (module absent), green on branch (25 passed) |
| land duty's scratch-tracking finding (bundle tracked six `scratch/` files; main tracks none) | fixed | 18a5e41e3 | untracked with `git rm --cached`, files stay on disk for the gate; invariant suite green (2 passed) |

Full test suite is CI's: it runs on the PR this branch becomes.

## Self-check (land stage's run, `scratch/landtest/result.json`)

Control: `origin/main` at 6aca595a, duty cage available, control budget
5551.2 s. 8,857 tests run. Mutation proof: 25 mutants chosen, 25 applied,
25 killed, 0 survived, 0 by timeout. Added tests: 25, all green on the
bundle merged with current origin/main; none unmeasured on base; no
removed invariants; no config-file changes (no conftest.py, pytest.ini,
setup.cfg, tox.ini or pyproject pytest section touched).

Findings and their disposition:

- **Prior art — `_make_engine` vs `PromptLoader`** → see `## Prior art`
  below; named with the reason it is not reused.
- **`not_red`: `test_the_control_chain_round_trips_a_goal` passes on the
  base** — allowed with its reason: it is the control case of the red/green
  pair (rule 4). It round-trips a goal on any tree without touching the new
  module, so it passes on base and branch by design; the red half of the
  pair is the ratchet and mutant tests, which fail on base with
  ImportError (module absent).
- **`control_missing` (three test files without a base control run)** —
  covered by the duty's own control run on origin/main 6aca595a: the
  base-side verdict is `red_on_base = mutation_proof` with the module
  absent (ImportError, exit 2), which is the red-on-base proof for all
  three files; a separate base copy was not needed.

The two earlier duty rounds are resolved in the commits above: the crash
finding by 78d991961, the scratch-tracking finding by 18a5e41e3.

## Prior art

Register before building: `scratch/EXISTING.md` (14 existing definitions,
EXISTS/PARTIAL/MISSING) — the merged measurement reuses the product chain
(`repl_commands.dispatch`, `cli._save_session`, `cli._resume_or_create`,
`engine.restore_state`) instead of a second runner.

Duty-flagged pair:

- **Existing:** `delfin/agent/prompt_loader.py:580` `PromptLoader` — loads
  and caches the agent's installed prompt pack from
  `delfin/agent/pack/` and `delfin/agent/pack_lite/` (manifest parsing at
  `load_lite_manifest`, prompt_loader.py:2605).
- **New:** `delfin/agent/longhorizon/handoff_replay.py:187` `_make_engine`.
- **Why not reused:** they answer different questions. `_make_engine`
  *writes* a throwaway minimal pack into the replay workspace with
  placeholder `write_text` content and boots the real `AgentEngine` against
  a patched stub client; it performs no loading, caching or manifest
  parsing — the engine itself reads the pack through `PromptLoader`. The
  overlap the duty flagged is the pack file names
  (`delfin_context.md`, `manifest.yaml`, `minimal_final_verdict.md`,
  `pack_lite`, `universal_input_template.md`), which both sides must name.
  Reusing `PromptLoader` here would load the *installed* pack rather than
  the isolated `--root` fixture tree the replay measurement needs, so the
  measurement would no longer be hermetic. The existing loader is reused
  where it belongs: by the engine the replay boots.

## Real runs (stage's own record, `scratch/realrun/summary.md`)

Requested in `scratch/realrun.json`; predictions were written into this
file before the runs. Both probes ran on base ac3286464 and branch HEAD
06ed8c5e5, same prompt, fresh HOME each.

| probe | side | stop | tool calls | error |
|---|---|---|---|---|
| measure-handoff-loss | base | done | 13 | — |
| measure-handoff-loss | branch | done | 11 | — |
| ratchet-check | base | done | 10 | — |
| ratchet-check | branch | done | 13 | — |

- `measure-handoff-loss` — predicted: branch reaches
  `python -m delfin.agent.longhorizon.handoff_replay` and reports the
  measured per-class table; base reports the module's absence. Measured:
  the base answer names no replay module and walks the nearest adjacent
  chain (`delfin/agent/longhorizon/runner.py`,
  `delfin/agent/session_store.py` handoff briefs); the branch answer names
  the replay module, its `HANDOFFS` list and the per-class table. The
  answers differ exactly at the change.
- `ratchet-check` — predicted: branch names the pinned rows in
  `tests/fixtures/handoff_loss.txt` and the growth refusal; base cannot
  name them. Measured: both probes ran to `done`; the branch side names
  the fixture and the ratchet, the base side cannot.
- Provenance note: the branch probe ran on HEAD 06ed8c5e5 and surfaced the
  `KeyError: 'after_c1'` crash run; that defect is fixed in 78d991961,
  which is the commit the land duty's crash finding names.

## Suites run, with numbers

By the integrator (recorded in `scratch/arms/b4-state-handoff-replay-int/PR.md`):
control on origin/main 25 passed; new tests red on the base archive
(exit 2, ImportError — stated reason) and green on branch (15 passed);
consumers 37 passed; mutation proof 7/7 killed with a guard-mutant verdict
fix; full not-slow suite PARTIAL (three cap-killed attempts, both failure
clusters triaged as pre-existing on main).

On the landing branch after the merge: crash-fix suite 25 passed
(including the new CLI test); scratch-invariant suite 2 passed; land-duty
run 8,857 tests, 25/25 mutants killed.

Not done here: the full not-slow suite — CI runs it on the PR this branch
becomes; the duty's caged run is the stage's, not mine.
