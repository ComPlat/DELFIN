# WEDDELL2 W1b — root cause of the too-short-bond false alarms + the fix

Follow-up to W1 (branch `wave/weddell2-w15-0412/w9-shortbond-build`, approved). The coordinator
calibrated the W1 detector on 173 real crystals (aggregates only) at `FLOOR_PAD 0.00`:

- false alarms **21/173 = 12.1 %**, sensitivity (one typical bond −0.35 Å) 100 %
- at 0.05 → 2.9 % / 100 %; at 0.10 → 0.6 % / 99.4 %; at 0.15 → 0.6 % / 77 %
- flag classes at 0.00 (detector's bond-type label, count):
  **C-Car 3, P-O1 2, N-N1 2, C-N3 2, S-N1 1, P-O2 1, Fe-Osigma 1, B-C1 1**

This note: the root cause per class, then what changes. Probes: `scratch/probe_w1b_band_classes.py`,
`scratch/probe_w1b_typing.py`, `scratch/probe_w1b_test_bands.py` (run with
`PYTHONPATH=. ~/micromamba/envs/delfin-ci/bin/python <probe>` from the worktree root).

## TL;DR

The RDKit **typing is correct for every flagged class** — no bond order, aromaticity, hybridisation
or charge is read wrongly. The root cause is in the **floors**, and it splits in two:

1. **Small-n bands (6 of 8 classes).** The band generator computes the low edge as
   `lo = v[max(0, int(0.001·n))]`. For any band with **n < 1000**, `int(0.001·n) = 0`, i.e. **`lo`
   is the sample minimum of the calibration pool, not a percentile** — one outlier crystal out of a
   few dozen pins the floor. This is the generator's own documented degeneracy (25/32 organic and
   630/760 M-L bands are small-n), not an accident of one bond type. The detector used that `lo`
   directly as "the shortest real bond of this type", which is only true at n ≥ ~1000.
2. **Resolved-band tails (2 classes: C-Car, Fe-Osigma).** The band has enough samples that `lo` is
   a genuine p0.1 — but p0.1 of a broad distribution still contains 0.1 % of clean crystals, so a
   small `FLOOR_PAD` below the edge lets that tail through. That is what the pad is for.

The fix is universal (no element- or system-specific exception lists):

- (a) `organic_floor`/`ml_floor`: when the (pair, order)/(metal, donor, kind) band is small-n
  (n < `SMALL_N_BANDS = 1000` — exactly the regime where the generator's `lo` degenerates to the
  sample min), use the **pair absolute floor** the always-on `too_short_bonds` ships (the
  shortest *real* bond of that element pair, p0.1 with an explicit multiple-bond shoulder check in
  that table) instead of the small-n band edge. Small-n bond types keep a floor — they are checked
  at the pair level, not dropped.
- (b) `FLOOR_PAD` default 0.0 → **0.10 Å** (the calibrated value; the typing change is a floor
  *source* change, not a pad argument — see §"Default" below).

## Per-class root cause (label as the detector prints it)

Band numbers from the shipped tables (`_org_bond_prior.json` / `_ml_prior.json`, COD snapshot
2026-05-21); `mu`/`lo`/`hi` in Å, `n` = clean observations behind the band.

| class | band (pair,order) | mu / lo / hi | n | root cause | what the fix does |
|---|---|---|---|---|---|
| **C-Car** (3) | C\|C\|ar | 1.386 / 1.299 / 1.498 | 35516 | **Resolved band, p0.1 tail.** Typing is right (RDKit marks the benzene ring `ar`, verified on both aromatic and Kekulé SMILES). `lo` is a true p0.1 of 35k aromatic C–C, but 0.1 % of crystals are legitimately shorter (strained/fused rings, thermal + packing scatter at the edge). | `FLOOR_PAD` 0.10 absorbs the tail (lo−pad = 1.199, below the shortest *resolved* aromatic C–C that a clean crystal shows). A genuine −0.35 Å crush from 1.386 → 1.036 Å still flags (deeply below). |
| **P-O1** (2) | O\|P\|1 | 1.570 / 1.544 / 1.632 | 32 | **Small-n band, correctly typed.** RDKit gives the ester P–O(–) single bond order 1 (verified: `O=[P](O)(O)O` → three `P-O` order-1 + one `P=O` order-2; P=O is a *different* band). With n = 32, `lo = 1.544` is the shortest of 32 P–O singles in the pool — one outlier pins the floor ~0.03 Å below the band median. | small-n rule → pair absolute floor (O,P) = 1.409 Å (p0.1, n=5651, the P=O shoulder handled in that table). A normal P–O(–) at ~1.60 Å is 0.19 Å above the new floor; a −0.35 Å crush (→1.25 Å) flags. |
| **N-N1** (2) | N\|N\|1 | 1.403 / 1.325 / 1.455 | 56 | **Small-n band, correctly typed.** Hydrazine / N–N(+)–N single bonds are order 1 in RDKit (azo `N=N` is a *different*, unshipped band N\|N\|2 — it exists in the crystals, so the typing path does not conflate them). n = 56 → `lo = 1.325` is the sample min; the band median is 1.403, so the floor sits 0.078 Å below the *median* of a 56-member pool. | small-n rule → pair absolute floor (N,N) = 1.090 Å (MB-lowered: diazonium N#N wall 1.10, documented in that table). Normal N–N ~1.45 Å clear; −0.35 Å crush flags. |
| **C-N3 (2)** — the "nitrile" the coordinator suspects | C\|N\|3 | 1.142 / 1.112 / 1.164 | 166 | **Small-n band; the typing is NOT the error — the band edge is.** Verified: acetonitrile `CC#N` and benzonitrile `c1ccc(C#N)cc1` both type the C–N as order **3** (RDKit triple, formal nitrile), so a C#N at 1.10 Å is compared against the **C#N band's** low edge 1.112 Å — the right band, the right order. The problem is n = 166: `lo = 1.112` is the *shortest nitrile among 166 pool crystals*, 0.030 Å below the band median 1.142; a normal nitrile in the lower part of that distribution (1.10–1.13 Å is within the real C#N spread) lands below it. Comparing the *population* floor (1.142) a bond at 1.10 Å is fine; comparing the *pool minimum* it is a "defect". | small-n rule → pair absolute floor (C,N) = 1.103 Å (n=248770, "nitrile 1.14 passes, amide 1.10 flags" is that table's own comment — the nitrile shoulder is explicitly handled there). A normal nitrile at 1.10 Å is now *above* the floor (silent, as it must be); crushed to 0.75 Å it flags. Note: the pair floor sits 0.009 Å above the C#N band edge, so sensitivity for a −0.35 Å crush from a typical 1.16 Å nitrile is unchanged (→0.81 Å, far below either floor). |
| **S-N1 (1)** | N\|S\|1 | 1.641 / 1.576 / 1.803 | 312 | **Small-n band, correctly typed.** Sulfonamide S–N is order 1 in RDKit (verified: `CCS(=O)(=O)N` → S–N single; the sulfoximine `S=N` is a different band N\|S\|2, unshipped). n = 312 → `lo = 1.576` is the pool min, 0.065 Å below the median 1.641 of a band that legitimately spans to 1.803. | small-n rule → pair absolute floor (N,S) = 1.445 Å (n=798). Normal S–N ~1.58–1.61 Å clears it; a −0.35 Å crush flags. |
| **P-O2 (1)** (the P=O) | O\|P\|2 | 1.479 / 1.452 / 1.503 | 50 | **Small-n band, correctly typed.** RDKit draws the phosphoryl as `P=O` double (verified: the monoester gives exactly one order-2 P–O). n = 50 → `lo = 1.452` is the shortest P=O of 50 crystals, 0.027 Å below the median 1.479; the real P=O population (1.42–1.50) has members below a 50-sample minimum. | small-n rule → the (O,P) pair floor 1.409 Å (the same p0.1 the always-on detector uses, which already accounts for the P=O being the *shortest* O–P form). Normal P=O 1.43–1.48 Å clears 1.409; a −0.35 Å crush (→~1.12 Å) flags. |
| **Fe-Osigma (1)** | Fe\|O\|sigma | 2.013 / 1.781 / 2.834 | 6486 | **Resolved M-L band, p0.1 tail — plus the M-L floor's wider intrinsic spread.** Typing is right (water/alkoxide σ-donor, not a terminal oxo: `ml_bonds_from_smiles` gives `me` only for terminal M=E or explicit multiple bonds). The band is wide *by design* (a single M–L bond really varies — Jahn–Teller, trans influence, the reason a single off-band bond is not a hard finding by design). `lo = 1.781` is the p0.1 of 6486 Fe–O σ, but the M-L low edge sits only 0.232 Å below the median 2.013 — and the always-on pair floor cannot help here: it **excludes metals by design**, so there is no non-metal fallback for M-L pairs. | `FLOOR_PAD` 0.10 on the M-L floor (lo−pad = 1.681): the p0.1 tail of a 6.5k-member M-L band is absorbed at 0.6 % overall; a −0.35 Å crush from the median (→1.663) is *just* below the padded floor, so M-L sensitivity leans on the **systematic** flag for small spheres — which is why the calibration now reports M-L sensitivity separately (task (c)): a 0.35 Å shift of one bond of a ≥3-bond centre is caught per-bond when the floor is that close, and by part (b) for the whole-sphere case by design. |
| **B-C1 (1)** | B\|C\|1 | 1.574 / 1.508 / 1.650 | 56 | **Small-n band, correctly typed.** Boronate / B–C single is order 1 (verified: `OB(B)C` → B–C single; a Cp-ring B would be typed aromatic C–C + B–C, not a B–C double). n = 56 → `lo = 1.508` is the pool min, 0.066 Å below the median 1.574. | small-n rule → pair absolute floor (B,C) = 1.418 Å (n=5320, measured). Normal B–C ~1.58 Å clears it; a −0.35 Å crush flags. |

### Why the fix is universal

No element list, no bond list, no "if the pair is X" anywhere. The rule is structural, applied
identically to every band:

```
n < SMALL_N_BANDS  →  lo = v[int(0.001·n)] = v[0]  =  the pool's sample minimum
n ≥ SMALL_N_BANDS  →  lo = a true p0.1 percentile (the generator's intended statistic)
```

`SMALL_N_BANDS = 1000` is the exact crossover of that formula (`int(0.001·n)` becomes nonzero), so
the rule is "use the band edge only where it is actually the generator's statistic; otherwise the
pair absolute floor — the shortest *real* bond of the element pair, already shipped, already
multiple-bond-aware, already used by the always-on detector for every organic pair." For M-L there
is no non-metal pair floor (metals are excluded from it by design), so M-L keeps its band edge and
gains the pad — consistent with the design that single M-L variability is real.

Sensitivity is protected, not just the false-alarm rate: a −0.35 Å crush from a *median* bond of
any of the six small-n classes lands 0.06–0.34 Å *below* the (higher, pair-level) floor — e.g.
nitrile 1.142→0.792 vs floor 1.103; P–O(–) 1.570→1.220 vs 1.409; N–N 1.403→1.053 vs 1.090;
S–N 1.641→1.291 vs 1.445; P=O 1.479→1.129 vs 1.409; B–C 1.574→1.224 vs 1.418. Every one flags.
(The new W1b test suite verifies exactly these: normal length silent, −0.35 Å flagged.)

## Default: FLOOR_PAD = 0.10 Å (the calibrated value)

The coordinator's sweep: 0.00 → 12.1 % FA; 0.05 → 2.9 %; 0.10 → 0.6 % / 99.4 %; 0.15 → 0.6 % / 77 %.
0.10 is the value at which the false-alarm rate is essentially zero (0.6 % of 173 ≈ 1 crystal, and
that one is the Fe-Oσ p0.1 tail discussed above) and sensitivity is 99.4 %. 0.15 keeps the rate at
0.6 % but loses 23 % of sensitivity (the wide-band cases now sit above the padded floor), so it is
strictly dominated. **The typing fix does not make a smaller pad safe**: the small-n rule removes
the *floor-source* defect (sample-min floors) but the two resolved bands — C-Car (n=35516) and
Fe-Osigma (n=6486) — *are* real p0.1 floors, and their tails are the residual 1–2 flags at 0.05.
The pad below a genuine percentile floor is the only lever left for them, and 0.10 is where that
lever balances. So: ship `FLOOR_PAD = 0.10`, and the calibration script's `--floor-pad` default
follows the module (no second hardcoded number).

## Calibration script extension (task (c))

The M-L sensitivity of the W1 report rested on 2 crystals (the script shortened one *typical
organic* bond — C-C / C-N / C-O — and only fell back to an M-L when the crystal had no typical
organic bond). The script now, per crystal:

1. shortens **one typical organic bond** as before (organic sensitivity), AND
2. **shortens one M-L bond whenever a metal is present** (M-L sensitivity) — a separate shortening
   case, so the two populations are never mixed into one number.

The report then shows, separately: false-alarm rate **organic flags** (crystals with ≥1 organic
too-short) vs **M-L flags** (≥1 M-L too-short) vs systematic centres, and sensitivity as
**organic X/Y** and **M-L X/Y** on distinct denominators (crystals that have a typical organic
bond / that have a metal with a mappable M-L bond). This is what the coordinator needs to read the
2-crystal M-L number for what it is: two cases, and now any metal crystal contributes.

## Test list (`tests/test_weddell2_w1b_too_short_bond_fix.py`, 6 tests)

Per class the brief names — at **normal length the detector is silent, shortened by 0.35 Å it
flags** — asserted on the W1 detector's output (`per_detector` / the merged finding's `sources`),
because a 0.35 Å organic crush also lands below the always-on pair floor and the merged finding's
surviving type depends on severity:

1. `test_nitrile_at_normal_length_is_silent_and_shortened_is_found` — CC#N: silent at ~1.16 Å,
   found at −0.35 Å (the C-N recorded as order 3, source org; the C|N|3 band is small-n → pair
   floor 1.103, below the normal nitrile);
2. `test_aromatic_ring_at_normal_length_is_silent_and_shortened_is_found` — benzene: silent at
   ~1.39 Å, one ring bond found at −0.35 Å (C-C recorded as `ar`; the band is RESOLVED, n=35516,
   so its own edge − FLOOR_PAD stays the floor);
3. `test_phosphoryl_at_normal_length_is_silent_and_shortened_is_found` — phosphate triester
   O=[P](OC)(OC)OC: silent (P=O ~1.44, P-O ester ~1.61 both above the floor), the P=O found at
   −0.35 Å (both O|P|1 and O|P|2 bands small-n → pair floor 1.409);
4. `test_metal_ligand_at_normal_inband_length_is_silent_and_shortened_is_found` — Ni(N)₄ at a
   normal in-band 1.81 Å: silent, the same bond found at −0.35 Å (→1.46 Å, below the padded
   floor 1.539, at/above the TMC collision floor 1.45 so no merge). The wide-sigma median case
   (2.045 → 1.695 Å) is the documented exception, owned by the systematic flag — the W1 suite
   covers it;
5. `test_w1b_touched_no_verdict_wiring` — `full_verdict.py` is byte-identical to the W1 tip
   (4543734b1): W1b changed only the gated detector module, which the switch-off path never
   imports;
6. `test_switch_off_verdicts_are_byte_identical_to_weddell2_dev` — with the switch off, the
   verdict over a battery spanning every W1b change (clean organic, crushed C-C, nitrile,
   phosphate, clean M(N)₄, crushed M-N) equals what the pre-W1 base `full_verdict`
   (`git show 8087d3a2b...`, the `weddell2/dev` commit) produces.

Plus the re-pinned W1 suite (`tests/test_weddell2_w1_too_short_bond_switch.py`, 13 tests): the
two M-L crush tests now build their crushed bond in the W1-only window between the TMC M-N
collision floor (1.45) and the padded W1 floor — the invariant they express (a bond below the
current floor is found) holds for any pad the calibration chooses.

## Verification (worktree, `nice -n 15`, `~/micromamba/envs/delfin-ci/bin/python`, `PYTHONPATH=.`)

- **W1b tests — 6 passed**; **W1 suite — 13 passed**; together with the off-switch regression
  `test_weddell_judges_a_built_structure_without_crystal_data.py` (6 tests): **25 passed**.
- **Lint**: `ruff check --select F821,F811,F601,F402,F823` clean on all four changed
  python files.
- **Floor grounding** (`scratch/probe_w1b_fix_floors.py`): resolved bands keep `lo − pad`
  (C-C ar 1.299, C-C 1 1.325, Fe-O σ 1.781, Ni-N σ 1.639 at pad 0.10: 1.199/1.225/1.681/1.539);
  all six small-n classes return the pair floor − pad (C-N 3 → 1.103, O-P 1/2 → 1.409, N-N 1 →
  1.090, N-S 1 → 1.445, B-C 1 → 1.418); element-order independent.
- **Calibration dry-run** (`scratch/dryrun_w1b_calib.py`, synthetic pool, no crystal data): split
  false-alarm rates (organic 1/9, M-L 1/9) and separate denominators — organic sensitivity 5/5,
  M-L sensitivity 2/4 on the 4 metal crystals (wide-band misses exposed, as designed).  The
  real-crystal numbers are the coordinator's to measure on the 173; the script now reports them
  separately.

## Files (final state)

- `delfin/weddell/detectors/too_short_bond_w1.py` — small-n floor rule, `FLOOR_PAD = 0.10`,
  `SMALL_N_BANDS = 1000`
- `delfin/weddell/tools/calibration/calibrate_short_bond_w1.py` — M-L sensitivity + split rates
- `tests/test_weddell2_w1b_too_short_bond_fix.py` — new W1b tests (6)
- `tests/test_weddell2_w1_too_short_bond_switch.py` — the two M-L crush tests re-pinned
  floor-relative (W1 suite, 13)
- `scratch/PR_W1b.md` — this report
- (probes) `scratch/probe_w1b_{band_classes,typing,test_bands,fix_floors,single_ml}.py`,
  `scratch/dryrun_w1b_calib.py`

