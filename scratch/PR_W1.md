# WEDDELL2 W1 — too-short bonds of the SMILES graph + systematic metal-ligand deviation

Paper 1, weakness W1 (defect injection into 600 held-out crystals): bonds **stretched** by 1 Å
are found in 100 %, bonds **shortened** by 0.35 Å in only 47 %, and **systematic deviations of
metal-ligand lengths are not seen at all** (a metal-ligand distance off the crystal statistics is
not a hard finding — by design, that single-bond variability is real). This change adds, behind
ONE default-off switch **`WEDDELL2_SHORT_BOND`**, a detector that closes exactly those two gaps.

## Commits (branch `wave/weddell2-w15-0412/w9-shortbond-build`, base `8087d3a2b`)

| commit | content |
|---|---|
| `5b2ed2ede` | `delfin/weddell/detectors/too_short_bond_w1.py` (new detector) + wiring in `delfin/weddell/detectors/full_verdict.py` (adapter + import-time registry entry) |
| `80c672de8` | `delfin/weddell/tools/calibration/calibrate_short_bond_w1.py` (calibration script) |
| `a7f31b7ad` | `tests/test_weddell2_w1_too_short_bond_switch.py` (13 tests) |

The always-on `too_short_bonds.py` (negative-extreme, metals excluded) is **untouched**.

## Design

### Part (a) — too-short bond, every bond of the SMILES graph

For each bond of the SMILES graph (mapped onto the structure with the existing
`_structure_mapping` stack — identity → full-graph iso → ligand+metal, the same one the M-L axis
uses, so atom order / metal-first builds and even a broken M-L still map) the floor is the
**low edge `lo` of the shipped clean-crystal band** for the bond's type:

- **organic** (both endpoints non-metal): the `(element-pair, bond-order)` band of
  `calibration/_org_bond_prior.json` (32 COD bands, key `eLo|eHi|order`, order ∈ {1,2,3,ar});
  where that (pair, order) is not shipped, the per-element-pair absolute floor the always-on
  `too_short_bonds` already ships.
- **metal-ligand** (exactly one endpoint a coordination centre): the `(metal, donor, kind)` band
  of `calibration/_ml_prior.json` (760 COD bands, key `Metal|Donor|kind`, kind ∈ {sigma, me});
  the always-on detector excludes metals by design, so this is the only floor that reaches an
  M-L bond. M-H is skipped (XRD-soft, heavy-donor-only shipped bands; the dedicated hydride axis
  owns it).

A bond with **no shipped band is skipped, not fabricated** — no invented fallback lengths.

**Why `lo` finds the 0.35 Å shortening.** `lo` is the p0.5 low edge of the band, so 99.5 % of
real bonds of that type are longer. A 0.35 Å shortening of a *typical* (median `mu`) bond lands
at `mu − 0.35`, which is below `lo` for **every** shipped organic (pair, order) band
(mu−lo = 0.05–0.22 Å) and for **593/760** M-L bands — measured on the shipped tables
(`scratch/probe_w1_prior_edges.py`). This is also why the old absolute floor misses it: a C–C
single crushed 1.515 → 1.165 Å is still *above* the C–C absolute floor (1.160, "shortest real
bond") yet *below* the C–C-single band low edge (1.325).

**Honest limitation (documented, not hidden).** The wide sigma M–L bands (Fe–N mu−lo 0.439,
Mn–N 0.565, Mo–O 0.430, Ni–N 0.406, V–O 0.369, W–O 0.608 Å …) cannot have a floor low enough to
flag a 0.35 Å median shortening without flagging *real crystal bonds* — that distance is inside
their genuine variability, and the target is **no new false alarms on crystals**. A single-bond
shortening there is therefore not a hard finding (it is a real bond); a *coordinated* shortening
of the whole sphere is caught by part (b) instead.

### Part (b) — frame-level systematic metal-ligand deviation

For each coordination centre, when **all** of its M-L distances that have a shipped band deviate
from their shipped **medians** `mu` by more than `ML_SYS_MARGIN` in the **same direction**
(all too long, or all too short) and the centre has at least `ML_SYS_MIN_BONDS` such bonds, the
frame is flagged `w1_ml_systematic`. One or two off bonds are Jahn-Teller / trans-influence /
apical elongation — normal variability; the whole sphere moving together is a build/optimisation
error. This is the detector the "systematic deviations of metal-ligand lengths are not seen at
all" gap needs, and it catches exactly the coordinated shortening of the wide M-L pairs where
part (a) is deliberately silent.

### Named thresholds (detector module; tunable without a code change via the calibration script)

| parameter | default | meaning |
|---|---|---|
| `FLOOR_PAD` (Å) | `0.0` | extra margin *below* the band low edge before part (a) fires. 0 = flag exactly at p0.5 (99.5 % of real bonds longer); raise toward 0.1 for a more conservative crystal rate at the cost of the weakest 0.35 Å shortenings |
| `ML_SYS_MARGIN` (Å) | `0.25` | per-bond deviation from `mu` beyond which a bond counts "too long / too short" for part (b). 0.25 Å is inside single-bond J-T / trans-influence spread but not for a whole sphere |
| `ML_SYS_MIN_BONDS` | `3` | minimum M-L bonds (with shipped bands) per centre to assess "systematic" |
| `SEV_SCALE` (Å) | `0.10` | severity scaling (excess / this); a 0.35 Å excess → severity ≈ 4.5 |

### Byte-identity when off

The registry entry is appended **at import time**, gated on the env var (the
`DELFIN_EYE_H_*` precedent in `full_verdict.py`): with `WEDDELL2_SHORT_BOND` unset the list is
literally unchanged — no adapter call, no extra `per_detector` key, no dedup interaction — so
every verdict is byte-identical to before. A call-time `return []` adapter would have broken
this by adding a `per_detector` key; that is why the switch is import-time.

## Calibration script (coordinator runs it on the crystal pool — not in CI)

`delfin/weddell/tools/calibration/calibrate_short_bond_w1.py <crystal_dir> --smiles-pool <pool>`
(`<pool>`: one `<id>|<SMILES>` line; per-crystal `<id>.smi` files also accepted). Reports:

1. **FLAG RATE on the crystals** — the false-alarm rate on top of the judge (which already flags
   ~3.0 %; target: no new false alarms). Per-flag-type breakdown (organic / M-L too-short,
   systematic centres) + flags-per-crystal distribution (an injected defect shows ONE crushed
   bond; systematic over-flagging shows many) + up to 10 examples for inspection.
2. **SENSITIVITY** — one typical C-C / C-N / C-O (else M-L) bond per crystal shortened by 0.35 Å
   (the paper's injected defect size), detector re-run, fraction still found (target: ~100 %).
3. The exact thresholds used are echoed in the report; `--floor-pad / --ml-sys-margin /
   --ml-sys-min-bonds` retune without a code change.

Acceptance reading: flag rate ≈ 0 **and** sensitivity ≈ 100 %; a non-zero rate names the knobs
to raise, a sub-100 % sensitivity names the known wide-M-L-sigma exception (those single-bond
cases are caught by the systematic flag only when the whole sphere moves — by design).

## Verification (worktree, `nice -n 15`, `~/micromamba/envs/delfin-ci/bin/python`, `PYTHONPATH=.`)

- **New tests — 13 passed** (`tests/test_weddell2_w1_too_short_bond_switch.py`):
  - defect **absent**: 4 relaxed organics silent, hand-built Ni(N)₄ at the shipped median silent;
  - defect **present** (a): C–C 1.515 → 1.165 Å (0.35 Å) → hard `w1_bond_too_short` (floor 1.325);
  - defect **present** (b): all-too-short Ni(N)₄ → per-bond **and** systematic flag; whole-sphere
    −0.295 Å (above the floor 1.639, so (a) silent) → systematic flag alone; all-too-long →
    systematic long; **single** too-short M-N → per-bond flag, **not** systematic;
  - negative control: a 1 Å stretch is not a too-short finding (the existing axes own the long side);
  - **on/off discrimination**: off → no `w1_` finding, no `too_short_bond_w1` per_detector key;
    on → hard finding + key present.
- **Red→green**: at base `8087d3a2b` the file fails collection (`ImportError: cannot import
  name 'too_short_bond_w1'`); on the fix 13 passed.
- **Regression (switch off)**: `test_weddell_judges_a_built_structure_without_crystal_data.py`
  6 passed; `test_weddell_polyhedron_search_and_ml_anchor_do_not_depend_on_frame_or_order.py` +
  `test_weddell_atom_correspondence_is_invariant_to_a_rigid_motion.py` — 27 passed in total.
- **Lint**: `ruff check --select F821,F811,F601,F402,F823` clean on all three changed files.
- **Calibration dry-run** (`scratch/dryrun_w1_calib.py`, synthetic pool, no real crystal data):
  5 clean structures silent, 1 deliberately-crushed C-C flagged (true positive), sensitivity
  5/6 — the single miss is the documented wide Ni–N sigma single-bond case, exposed in the
  report rather than hidden.

## Files

- `delfin/weddell/detectors/too_short_bond_w1.py` — detector (`analyze_too_short_bond_w1`,
  `organic_floor`, `ml_floor`, `ml_median`; named thresholds)
- `delfin/weddell/detectors/full_verdict.py` — `adapt_too_short_bond_w1` + import-time `_REGISTRY`
  entry (switch `WEDDELL2_SHORT_BOND`, default off)
- `delfin/weddell/tools/calibration/calibrate_short_bond_w1.py` — calibration script
- `tests/test_weddell2_w1_too_short_bond_switch.py` — 13 tests
- `scratch/`: `probe_w1_prior_edges.py` (floor grounding), `probe_w1_metal.py` (metal-path probe),
  `smoke_w1.py` (switch smoke), `dryrun_w1_calib.py` (calibration dry-run)

Note: the calibration helper is named `_read_xyz_frame0` (the public `read_xyz` in
`delfin/atom_mapping.py` returns a 3-tuple with capitalized symbols and no frame-0 / malformed
tolerance, so it is not reusable here).
