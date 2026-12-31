# Intended changes to the relativity goldens

The goldens in this folder were written on the base of the relativity PR
(3ff0b6b14), before any code change. This commit rewrites 331 of the 752
files. Every changed file falls under one of the two causes below; no file
under relativity=none changes except one (cause 2), no ZORA file changes
except stability inputs (cause 2), and no file of the rel_set variant changes.

## 1. Bases left at the template follow the Hamiltonian (user decision 1, 2026-12-26)

Under relativity=DKH, DKH2 and X2C a `*_rel` key that holds the template
value (or is empty, for the main basis) is written in the basis family of the
Hamiltonian; the keys the rel_set variant sets are kept as given.

| Key | Template value | DKH / DKH2 | X2C |
|---|---|---|---|
| main_basisset_rel | ZORA-def2-SVP | DKH-def2-SVP | x2c-SVPall |
| metal_basisset_rel | SARC-ZORA-TZVP | SARC-DKH-TZVP | x2c-TZVPall |
| aux_jk_rel | SARC/J | SARC/J | x2c/J |

A 3d metal next to a heavy one (Fe in FeRu) had the family's set at the metal
level on the base already (ZORA-def2-TZVP, DKH-def2-TZVP, x2c-TZVPall); under
X2C a metal level other than def2-TZVP now maps to its x2c level (def2-SVP to
x2c-SVPall, def2-TZVPP to x2c-TZVPPall, ...), which the template does not use.

Files: template variant, DKH, DKH2 and X2C, all 16 writers (17 inputs, fukui
writes two), systems FeRu, Gd, Pt, Ru, RuI, U: 3 x 6 x 17 = 306, of which the
18 stability inputs also carry cause 2; first_sphere variant, DKH, DKH2 and
X2C, classic_opt / esd_S0 / occupier on FeRu and Ru: 18.

Two of these inputs are refused by the start check before they would be
written in a real run (the goldens call the writers directly):
- RuI under DKH and DKH2: DKH-def2-SVP has no basis for iodine (R4; PR 3 gives
  heavy main-group atoms a SARC basis).
- U under X2C: no x2c basis exists for actinides in ORCA 6.1.1 (R17).

## 2. The stability-constant writer uses the policy of every other writer (bug fix)

`stability_constant.build_orca_input` handed `main_basisset` and
`metal_basisset` to `resolve_level_of_theory` explicitly, so a 4d/5d/4f/5f
complex was written as, e.g., "ZORA def2-SVP" with def2-TZVP on Ru: def2
bases (with their ECP from Rb on) under a Hamiltonian, which ORCA 6.1.1
stops on. It now resolves the bases as the classic writers do (Fe in FeRu:
def2-TZVP before, now the family's set as in the classic inputs).

Files: template variant, stability, systems FeRu, Gd, Pt, Ru, RuI, U, under
ZORA (6; the 18 under DKH, DKH2 and X2C are counted under cause 1); and
U under relativity=none (1), which now gets the bases the classic writers
give U under none (ZORA-def2-SVP, SARC-ZORA-TZVP on U, SARC/J) instead of
def2-TZVP, which has no basis for uranium.

Total: 306 + 18 + 6 + 1 = 331 files (tests/support/relativity_golden.py
without --write prints the count).

## Changes the goldens do not record

Three changes of the same pull request reach no golden input, because the
goldens hold every writer on the template and the set-basis variant only:

- **relativity=none with a per-job keyword override to X2C or DKH**
  (`keyword:<job>=X2C`, or a `%rel`/`%method` block in `additions:`). The
  override already swapped the job's def2 + ECP bases for relativistic ones;
  it now takes those of the override's family, by the same rule as decision
  1: x2c-SVPall, x2c-TZVPall and x2c/J under X2C, DKH-def2-SVP and
  SARC-DKH-TZVP under DKH (before: the template's ZORA bases).
  tests/test_relativity_none_heavy_metal_def2_ecp.py pins both kinds.
- **A non-template metal_basisset level under X2C.** A 3d metal next to a
  heavy one keeps the level of `metal_basisset` in the x2c family (def2-SVP
  to x2c-SVPall, def2-TZVPP to x2c-TZVPPall, def2-QZVPP to x2c-QZVPPall); the
  template's def2-TZVP gave x2c-TZVPall before and still does.
- **The OCCUPIER report's CONTROL fallback** (no ORCA input to read the level
  of theory from) now asks the writers' own resolver (`select_rel_and_aux`,
  `set_main_basisset`) and names the Hamiltonian, Rel1C/RelFull and the bases
  the jobs got, instead of naming ZORA for every relativistic value.

## 3. esd_opi_S0: the S0 geometry has every atom (main's fix 9fa9b08ee, 31.12.2026)

The OPI ESD writer read the run's start geometry `start.txt` as if it had an
xyz header and skipped its first two lines. `start.txt` holds bare coordinate
lines, so the S0 input lost its first two atoms, in every system the metal and
the first donor (Fe and N in the Fe ammine case). The goldens of this pull
request were written before that fix and recorded the missing atoms. main's
commit 9fa9b08ee ("esd_opi: start.txt has no xyz header, every atom is read")
reads every line. The 40 esd_opi_S0 goldens (all relativity values and
systems) are rewritten after merging main. Each gains exactly the two missing
atom lines (+80 lines, nothing else changes). No other golden changes.
