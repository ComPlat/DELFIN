# papers/2026_manta_weddell/ — analysis code of the MANTA/WEDDELL paper

This folder holds the code that produced the numbers, tables and figures of the
MANTA/WEDDELL paper, as it was run, with private paths made configurable and
the comments in English (see Language below). It holds **no data**: the structures, inputs, readings and tables
are in the Zenodo record of the paper (DOI: `10.5281/zenodo.XXXXXXX`), and no
crystal structure or table derived from the Cambridge Structural Database (CSD)
is contained in either place.

The construction (MANTA) and the structure judge (WEDDELL) are not in this
folder: they are `delfin/manta` and `delfin/weddell` of this repository. The
paper's MANTA build is commit `c3189ce425ef3883fbf67303941100458998f852`; the
judge configuration of the paper readings is
`delfin/weddell/configs/paper_2026.env`.

## Layout

| Folder | What it is |
|---|---|
| `draft/` | The paper's data chain: `data/` builds every number, table and Supplementary Data file from the readings (`build_paper_data.py`, `si_analyses.py`, ...), `figures/` draws every figure, `tools/` holds the consistency checks of the manuscript; `Makefile` is the entry (`make data`, `make check-numbers`). |
| `harness/` | The development and measurement harness of MANTA, as far as the paper uses it: `loop.py` (builds, reads with the judge, compares against the champion under the landing rule), the queue runner, the freeze tooling (`freeze/`), the hook that confined the coding agent (`hooks/enforce_loop.sh`), the census and self-test scripts the paper cites, and every file these call. |
| `evaluation/` | The evaluation of the frozen build and of the comparison tools: `freeze_readings/` (reading every archive with the frozen judge, merging, the probe, the held-out family check), `judge_environment/` (the judge switches of the paper readings and the launcher that applies them), `tools/` (distinct-frame count, geometry probe, determinism of the comparison tools), `si_remainder/` (the Supplementary analyses run last). |
| `external_check/` | The external identity check of built structures against the published SMILES (calls `xyz2mol_tm`). |
| `inputs/` | Rewriting and filtering of the input SMILES of Rasmussen et al. 2025, and the draw of the held-out evaluation set. |
| `tool_runners/` | How every comparison tool was run: Architector, molSimplify and MACE on the cluster (`cluster/`), rxembed, MeCoBi, Molassembler, and the packing of the GFN2-xTB re-optimisations (`xtb/`). |

## Paths

The scripts were run in a working tree laid out as `~/agent_workspace/`
(`MANTA2/`, `MANTA2/results/`, `FREEZE2_AUSWERTUNG/`, ...) next to a checkout
of this repository at `~/ComPlat/DELFIN`. Every absolute location of the
original runs is now read from the environment:

- Python: `_paper_path("...", workspace=True)` resolves against
  `PAPER_WORKSPACE` (default `~/agent_workspace`), `_paper_path("...")`
  against `PAPER_HOME` (default `~`); a few modules keep their own variables
  (for example `LOOP_MANTA2_ROOT`, `DELFIN_SRC`).
- Shell scripts: `$HOME/...`; the Makefile: `$(HOME)/...`.
- Locations inside docstrings, comments and shell command strings read `~/...`.

Point these at a tree with the same layout (the Zenodo record has the data in
it) to re-run a step.

## Language

The scripts were written with German comments and messages. For publication,
comments, docstrings and printed messages were translated into English and
files with German names were renamed (references updated). Nothing else was
changed: for every Python file the syntax tree, and for every shell file every
line outside comments and messages, is identical to the script as it was run
(checked file by file). Some identifiers and data keys keep their German names,
because the code and the archived readings use them. The same holds for some message
strings and labels that are stored in data structures or parsed by other scripts
(for example report fields and self-test labels): they stay German so that every
script behaves exactly as it did when the paper was made.

## What is not here, and why

- Crystal structures and CSD-derived tables (licence). Every crystal-anchored
  step reads a local crystal folder that a CSD licence holder extracts
  (`delfin/weddell/README.md`, "Rebuilding from the CSD").
- Four development scripts whose file names the repository's licence guard
  reserves for CSD data (`ccdc_*`, `warum_ccdc_*`, the `ccdc_guard.sh` hook)
  and two scripts that call the CSD Mogul client.
- The vendored copy of `xyz2mol_tm` (MIT, Rasmussen et al.; use the upstream
  repository), the queue records of individual development runs, a hook
  that synchronised private notes, and one scratch diagnostic of a borane
  build path that did not parse.
- The probes and one-off diagnostics of the development campaign that no
  result of the paper depends on (about 220 harness scripts). The harness here
  is what the paper cites plus everything those files call.

## Licence

LGPL-3.0-or-later, like the rest of the repository.
