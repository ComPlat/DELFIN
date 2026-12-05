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

**Status: PASS.**

**Universality.** No element-, refcode- or system-specific list is in the detector
(`grep` over `too_short_bond_w1.py` for refcode/element names: no code hits — the
only element names are the shipped band *keys* Fe–N, Mn–N, Mo–O, Ni–N, V–O, W–O in
a comment about wide bands, i.e. data, not logic). Floors are keyed by element
pair / bond order from the shipped COD band tables and apply to ANY structure:

- `delfin/weddell/calibration/_org_bond_prior.json` — 32 `(pair, order)` bands,
  `delfin/weddell/calibration/_ml_prior.json` — 760 `(metal, donor, kind)` bands
  (counted from the shipped JSON: `"C|C|1", "C|O|1", ..., "C|N|3"` etc.).
- `organic_floor` / `ml_floor` (too_short_bond_w1.py:147/168) look the band up by
  key; where a `(pair, order)` band is not shipped the fallback is the always-on
  absolute floor for that element pair; **no bond is flagged from a fabricated
  length** — no shipped band ⇒ the bond is skipped, not guessed.
- The element classes used to route bonds (`_ORG_ELEMS` in
  `find_organic_bond_length.py:72`, `_CENTER`/`_MET` in
  `find_ml_bond_length.py:81-95`, `_ME_DONORS`) are the structural element sets
  shared with the always-on shipped detectors — with a documented fallback
  (`_center_elems`: d/f-block metals, else any metal) so a rare main-group centre
  is still handled. These are element *categories*, not per-system lists.

**Flag classes and their root causes.**

| flag class | root cause (stated in PR_W1.md) | mechanism |
|---|---|---|
| `w1_bond_too_short` (org) | a bond crushed below the p0.5 low edge of its shipped clean-crystal `(pair, order)` band — the injected 0.35 Å defect the always-on absolute-floor detector misses | `too_short_bond_w1.py:249-263`, `organic_floor` → band `lo` |
| `w1_bond_too_short` (ml) | same, for an M-L bond against the `(metal, donor, kind)` band — the always-on detector excludes metals, so this is the only M-L floor | `too_short_bond_w1.py:265-280`, `ml_floor` |
| `w1_ml_systematic` | the WHOLE coordination sphere deviating from the shipped medians in the same direction beyond `ML_SYS_MARGIN` (≥ `ML_SYS_MIN_BONDS` bonds) — a build/optimisation error, not single-bond variability (Jahn-Teller / trans-influence are the documented benign cases) | `too_short_bond_w1.py` part (b), per-centre grouping |

**Honest limitation, stated in the report:** the wide sigma M-L bands (Fe–N, Mn–N,
Mo–O, Ni–N, V–O, W–O) cannot carry a floor low enough for a single 0.35 Å
shortening without flagging real crystal bonds — that single-bond case is
deliberately NOT flagged (it is a real bond); the coordinated case is caught by
`w1_ml_systematic`. PR_W1.md documents this, and Clause 3/4 test it.

### Clause 3 — hand-built normal-length bonds not flagged; shortened 0.35 Å flagged

**Status: PASS.**

Probe: `scratch/probe_clause3_bonds.py` (runner `clause3_runner.py`,
`WEDDELL2_SHORT_BOND=1`, interpreter asserted `delfin.__file__` = this worktree).

| bond class | SMILES | normal | flags | −0.35 Å | W1 axis |
|---|---|---|---|---|---|
| nitrile C#N | `CC#N` | 1.160 Å silent | 0 | 0.810 Å | fired (`w1_bond_too_short`, merged under `core_bond`) |
| aromatic C-C | `c1ccccc1` | 1.395 Å silent | 0 | 1.045 Å | fired (merged) |
| phosphoryl P=O | `CP(C)(C)=O` | 1.501 Å silent | 0 | 1.151 Å | fired (merged) |
| Ni-N sigma sphere | `[Ni](N)(N)(N)(N)` | 2.045 Å silent | 0 | 1.695 Å all 4 N | fired `w1_ml_systematic` |

**Two findings the probe surfaced (both probe-side, not product bugs):**

1. **Merged findings carry the W1 axis in `sources`/`types`, not `type`.** A
   crushed organic bond also fires the always-on `too_short_bonds` + `core`
   detectors; `_dedup` merges same-atom findings and the max-severity type
   (`core_bond`) labels the entry, with `too_short_bond_w1` in `sources`. A
   review checking only `type.startswith("w1_")` sees nothing. The
   per-detector evidence: `per_detector["too_short_bond_w1"] = 1`.

2. **The M-L 0.35 Å defect is the WHOLE-sphere case.** Ni|N|sigma has
   mu−lo = 0.406 Å (mu 2.045, lo 1.639), so ONE median bond shortened
   0.35 Å lands at 1.695 — above the floor, silent **by design** (a real
   bond; PR_W1.md's documented wide-band limitation, and `topodiag` even
   reported my flat-square test geometry as broken, which exposed the
   real bug: my probe put one N at √2·dist). The M-L flag fires on the
   coordinated shortening — all four N moved −0.35 Å → `w1_ml_systematic`,
   direction `short`. This is exactly the clause's "M-L bonds shortened
   by 0.35 Å" reading for the shipped band statistics: single-bond
   shortening of a wide band is a real-bond case, the sphere is the defect.

Red/green check on the probe itself: the first two runs FAILED while the
probe bug was live (wrong `type` filter, wrong ML geometry) — the PASS run
is on the corrected probe, same interpreter, same worktree code.

### Clause 4 — calibration prints organic and M-L sensitivity / false-alarm rates separately

**Status: PASS.**

Run: `scratch/dryrun_w1_calib.py` (the build's synthetic-pool driver — 6
structures: 5 clean organics + Ni(N)4 at the shipped median + one deliberately
crushed C-C) calling `calibrate_short_bond_w1.main()` directly, switch ON,
CI interpreter, no crystal data. Output:

```
FLAG RATE on crystals  : 1/6 = 16.67 %   (target: ~0 ...)
  per-bond too-short   : 1  (organic 1, M-L 0)   systematic centres: 0
  flags per flagged crystal: min 1, median 1, max 1
  org_crushed: 1 flags (C-C1 1.1646A<1.325A)
SENSITIVITY (0.35 A shortening of one typical bond, re-run) : 5/6 = 83.33 %
  (target: 100 %; organic 5, M-L 0)
```

**Separate organic / M-L accounting, both places** (code:
`calibrate_short_bond_w1.py:189-215`):

- **False-alarm side:** `n_org` / `n_ml` counted per flag `source`
  ("organic 1, M-L 0" above) plus `n_sys` for systematic centres.
- **Sensitivity side:** `sens_hit_by` splits hits into
  `organic {sens_hit_by['org']}, M-L {sens_hit_by['ml']}` and prints both.

**The numbers are internally honest.** The 16.67 % flag rate is the crushed
C-C in the synthetic pool — a true positive the report names explicitly
(`org_crushed: 1 flags (C-C1 1.1646A<1.325A)`); the NOTE tells the coordinator
which knob to raise. The 5/6 sensitivity is the documented wide-Ni-N-sigma
single-bond case: `mu - lo = 0.406` Å (Ni-N floor 1.639, median 2.045), so a
0.35 Å shortening of ONE Ni-N lands above the floor — the same known
exception PR_W1.md states, exposed in the report rather than hidden.

### Clause 5 — FLOOR_PAD default is as the report says; tests fast; diff clean

**Status: PASS.**

- **FLOOR_PAD default `0.0`**: `too_short_bond_w1.py:93` (`FLOOR_PAD = 0.0`)
  matches PR_W1.md's table ("extra margin below the band low edge before part
  (a) fires"). The calibration script's `--floor-pad` default carries the same
  constant (`calibrate_short_bond_w1.py:138`, `default=FLOOR_PAD` — one source
  of truth, no drift). Verified live in the Clause 4 run output:
  `thresholds: FLOOR_PAD=0.0 ML_SYS_MARGIN=0.25 ML_SYS_MIN_BONDS=3`,
  matching the PR table.
- **Tests fast (run, not estimated):** `pytest
  tests/test_weddell2_w1_too_short_bond_switch.py` with the CI interpreter —
  **13 passed in 4.40 s** (RDKit-embed + detector; no ORCA/xtb, no crystal
  data). The Clause 1 and 3 probes ran in 7.0 s / 3.5 s under `nice -n 15`,
  single process, ≤4 cores.
- **Nothing unrelated in the diff:** `git diff weddell2/dev...HEAD --name-only`
  lists exactly 9 files — detector, wiring, calibration script, W1 tests, PR
  doc, 4 scratch probes. The always-on `too_short_bonds.py` is unchanged
  (Clause 2 verified its floor fallback is read-only).

## Verdict

**approve with risks.**

All five clauses pass on runs executed in this review (Clause 1 byte-identity,
Clause 2 universality, Clause 3 four bond classes, Clause 4 separate rates,
Clause 5 defaults + bounded diff). Residual risks:

1. **Crystal-rate acceptance is deferred to the coordinator's real run.** The
   synthetic pool is 6 structures, and the 16.67 % "flag rate" is a true
   positive; the real "no new false alarms on crystals" acceptance needs the
   coordinator's calibration run on the real crystal pool (the script prints
   which knob to raise: `FLOOR_PAD`, `ML_SYS_MARGIN`).
2. **Wide-band single-bond blindness is by design but must stay named:**
   Fe–N, Mn–N, Mo–O, Ni–N, V–O, W–O single-bond 0.35 Å defects are not hard
   findings (inside real-bond variability); only the coordinated sphere
   fires. PR_W1.md documents this; the calibration M-L sensitivity (M-L 0 of
   1) reflects it.
3. **Merged-verdict `type` is not the W1 type** when dedup merges the W1
   finding with an always-on finding on the same atoms (`core_bond` labels
   it; `sources`/`types` carry the W1 axis). Anything downstream that
   filters findings by `type` alone must read `sources`/`types` too — worth
   checking in the W15 reviewer's harness.
