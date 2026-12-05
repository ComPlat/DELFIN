# Review W1b — branch `wave/weddell2-w1b-0412/w13-shortbond-fix`

Reviewer: solo agent, worktree `weddell2-w1b-0412/w14-review` (HEAD = branch tip `4543734b1`).
Interpreter: `~/micromamba/envs/delfin-ci/bin/python`, `nice -n 15`, ≤4 cores, no inline
interpreter calls (scripts as files), no crystal-data paths opened.

## Scope of the diff (vs `weddell2/dev`)

9 files, +1299: detector `too_short_bond_w1.py`, wiring in `full_verdict.py`,
calibration script, 13 tests, `scratch/PR_W1.md`, 4 scratch probes.
Nothing outside W1 in the diff. *(verified: `git diff weddell2/dev...HEAD --name-only`)*

## Clauses

### Clause 1 — switch off: byte-identical verdicts vs `weddell2/dev`
**Status: pending.**
*(run: off-switch byte-identity probe on a built structure; compare verdict bytes against
weddell2/dev's verdict on the same structure)*

### Clause 2 — fix is universal; each flag class has a root cause
**Status: pending.**
*(run: read detector for element/refcode/system-specific lists; classify each flag class in
scratch/PR_W1.md with a root cause)*

### Clause 3 — hand-built normal-length bonds not flagged; shortened 0.35 Å flagged
**Status: pending.**
*(run: nitrile, aromatic, phosphoryl, M-L hand-built structures through the detector)*

### Clause 4 — calibration prints organic and M-L sensitivity / false-alarm rates separately
**Status: pending.**
*(run: calibration script on a synthetic pool; check report fields)*

### Clause 5 — FLOOR_PAD default matches the report; tests fast; diff clean
**Status: pending.**
*(run: compare default in code vs report text; run test suite timing)*

## Verdict

*(pending — filled after all clauses)*
