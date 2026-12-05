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

**Status: PASS.**

Probe: `scratch/probe_clause1_bytes.py` (runner materialised at
`scratch/clause1_runner.py`, run with `WEDDELL2_SHORT_BOND=0` on both trees,
same interpreter `~/micromamba/envs/delfin-ci/bin/python`).

The runner asserts `delfin.__file__` is under the tree it was given, and the
run printed the two measured copies:

- branch: `weddell2-w1b-0412/w14-review/delfin/__init__.py`
- dev: `w14-review/scratch/dev_snapshot/delfin/__init__.py` (wedell2/dev extracted
  from git objects via `git archive weddell2/dev delfin/`)

Four cases — ethanol and acetic (relaxed organics), and a hand-built Ni(N)4 at
1.98 Å (median) and 1.60 Å (W1-relevant short) — serialized with
`json.dumps(sort_keys=True)` and hashed:

| case | branch | dev | |
|---|---|---|---|
| ethanol | IDENTICAL | IDENTICAL | ✔ |
| acetic | IDENTICAL | IDENTICAL | ✔ |
| ni_m4_normal | IDENTICAL | IDENTICAL | ✔ |
| ni_m4_short | IDENTICAL | IDENTICAL | ✔ |

Mechanism confirmed in code: `full_verdict.py:1875` appends `_W1_ENTRY` to
`_REGISTRY` only when `WEDDELL2_SHORT_BOND=1` — off, the registry object is
byte-identical, and `run_full` iterates the same detectors over the same
inputs (verified live: identical verdict bytes, not just registry equality).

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
