# Land wave b4-state-handoff-replay — handoff-replay measurement (integration package)

One package: `b4-state-handoff-replay-int`, report says LAND. Merged onto
`wave/b4-state-handoff-replay/zz-land` from origin/main (ac3286464) with
`--no-ff` (merge commit 1b3a65211).

| package | decision | commit | reason |
|---|---|---|---|
| b4-state-handoff-replay-int (arm a1: chain measurement `delfin/agent/longhorizon/handoff_replay.py` + `fixtures.py`, ratchet test pinning `tests/fixtures/handoff_loss.txt`, control test, prior-art register) | landed | 869af1885 via merge 1b3a65211 | report says LAND; red on base (ImportError: module absent on main), green on branch (15 passed), mutation proof 7/7 killed, real-run pair shows the product answering differently at the change |
| arm a2 (`wave/b4-state-handoff-replay/b4-state-handoff-replay-a2`) | not landed | — | 0 commits ahead of origin/main (`git log --oneline origin/main..a2 | wc -l` = 0); only an unfinished prototype `proto_handoff.py`, fully covered by a1's merged chain |
| a1 UNCOMMITTED worktree copies | resolved, nothing lost | — | the integrator verified both files exist at the int branch HEAD (committed in ecf8b6756/3c39ac817/4a2af7d67 before the merge); no uncommitted work remains outside the branch |

Test duty requested: `scratch/landtest.json` = `{"base": "origin/main"}` —
the land stage runs the duty in its own caged process; I did not run the
duty myself. Full test suite is CI's: it runs on the PR this branch becomes.

Real runs requested: `scratch/realrun.json`, two probes, each run on
origin/main and on this branch HEAD, same prompt, fresh HOME each.

**Predictions (written before the runs):**

- `measure-handoff-loss` — on the branch, the agent reaches
  `python -m delfin.agent.longhorizon.handoff_replay` and reports the
  measured per-class table (open_item 4/4 lost, key_number 4/4, standing_note
  2/4, all other classes 0, 11 of 60 planted items lost per boundary); on the
  base the module does not exist, so the agent reports the absence. The
  answer differs exactly at the change.
- `ratchet-check` — on the branch, the agent reads
  `tests/fixtures/handoff_loss.txt`, names the pinned rows and the growth
  refusal in the ratchet test; on the base neither the fixture nor the test
  exists, so the answer cannot name them.

Suites already run by the integrator (recorded in
`scratch/arms/b4-state-handoff-replay-int/PR.md`): control on origin/main
25 passed; new tests red on the base archive (exit 2, ImportError — stated
reason) and green on the branch (15 passed); consumers 37 passed; mutation
proof 7/7 killed with a guard-mutant verdict fix; full not-slow suite PARTIAL
(three cap-killed attempts, both failure clusters triaged as pre-existing on
main).
