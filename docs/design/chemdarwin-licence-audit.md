# ChemDarwin — licence audit of the candidate sources

Audited 2026-12-21. Every verdict below was read from the licence file of the
repository itself (GitHub licence API plus the file's own text), not from a
package registry, a paper or a README. The audit covers the sources the
ChemDarwin literature survey
(`research/chemdarwin-research-2026-11-29.md`, kept outside this repository)
left as *UNVERIFIED*, plus the sources the "explore what could evolve" design
would build on.

## Method

`gh api repos/<owner>/<repo>/license` for the SPDX identifier and the path of
the file, then the file's text where the identifier was `NOASSERTION`. A
repository whose root carries no licence file is recorded as **no licence**,
which means all rights reserved: silence is not permission.

## Verdict

| Source | What it is | Licence (file read) | May we use the CODE? |
|---|---|---|---|
| `jensengroup/GB_GA` | the graph GA baseline | **MIT** (`LICENSE`) | **yes**, with attribution |
| `wenhao-gao/mol_opt` | PMO benchmark harness | **MIT** (`LICENSE`) | yes |
| `aspuru-guzik-group/selfies` | SELFIES representation | **Apache-2.0** (`LICENSE`) | yes |
| `DrrDom/crem` | fragment-replacement mutation | **BSD-3-Clause** (`LICENSE.txt`) | yes |
| `hkneiding/PL-MOGA` | ligand-level multi-objective GA | **MIT** (`LICENSE`) | yes |
| `leojklarner/gauche` | GP kernels for molecules | **MIT** (`LICENSE`) | yes |
| `MolecularAI/aizynthfinder` | retrosynthesis gate | **MIT** (`LICENSE`) | yes |
| `aspuru-guzik-group/JANUS` | parallel-tempered GA | **Apache-2.0** (`LICENSE`) | yes |
| `grimme-lab/xtb` | GFN2-xTB | **LGPL-3.0** (`COPYING`) | yes |
| `tblite/tblite` | xTB as a library | **LGPL-3.0** (`COPYING`) | yes |
| `lich-uct/molpher-lib` | molecular morphing (Molpher) | **GPL-3.0** (`LICENSE.md`, GPLv3 text) | **no** |
| `lich-uct/nonpher` | hard-to-synthesise morphing | **GPL-3.0** (`LICENSE`) | **no** |
| `Jonas-Verhellen/Argenomic` | GB-EPI, MAP-Elites on GB-GA | **AGPL-3.0** (`LICENSE`) | **no** |
| `Jonas-Verhellen/Bayesian-Illumination` | quality-diversity + Bayesian optimisation | **AGPL-3.0** (same file) | **no** |
| `the-matter-lab/Tartarus` | simulation-based benchmarks | **no licence file** | **no** |
| `the-matter-lab/stoned-selfies` | STONED string edits | **no licence file** | **no** |
| `osc_discovery` (Kunkel) | active ML for organic semiconductors | **no licence file**; upstream not on GitHub | **no** |

GitHub reports `molpher-lib` as `NOASSERTION` only because its licence is a
Markdown-formatted copy; the file begins "GNU GENERAL PUBLIC LICENSE, Version
3, 29 June 2007".

## What follows

**Three groups, three different rules.**

1. **Permissive (MIT/BSD/Apache/LGPL).** Usable as a dependency or as code to
   port, with attribution and a register entry when it becomes an installed
   dependency (`scripts/dependency_licences.toml`; a permissive string needs
   no reviewed entry, it passes the checker on its own).

2. **GPL-3.0 and AGPL-3.0** (Molpher, Nonpher, Argenomic, Bayesian
   Illumination). This repository is LGPL-3.0 and usable commercially, so
   none of this code can be copied, ported or vendored here, and AGPL would
   additionally reach a network service built on it. **The papers, however,
   are open access** (J. Cheminform. CC-BY, Chem. Sci. open access, SciPost
   CC-BY): the method may be implemented from the published description. That
   is a clean-room implementation, and it is how `GaStrategy` was already
   built. An implementation must cite the paper and must not have the code
   open beside it.

3. **No licence at all** (Tartarus, stoned-selfies, osc_discovery). The
   weakest position of the three: without a grant there is no permission,
   whatever the field's habits are. For Tartarus this is a planning fact --
   the benchmark cannot be adopted as code, so a Tartarus comparison needs
   either the authors' permission or a reimplementation of the task
   definition from the paper. For `osc_discovery` the same holds, and it
   matters because a copy sits in a local research tree: reading it is not
   the problem, shipping anything derived from it is.

## Two corrections to what the repository and the survey say

1. `delfin/agent/chemdarwin/benchmark.py` states in `GaStrategy`'s docstring
   that "the licence question around GB_GA is unresolved, so no code is taken
   from it". The question is now resolved: `jensengroup/GB_GA` is **MIT**. The
   clean-room implementation stays correct and need not be redone, but the
   Graph GA baseline may be used directly, which is what the benchmark needs.

2. The survey records the `xtb` licence as conflicting between
   LGPL-3.0-or-later and a GPL/LGPL pair. The repository's `COPYING` is
   **LGPL-3.0**. The g-xTB parameter caveat is untouched by this: those
   parameters are GPL-3.0 and must not be bundled.

## Consequence for the wave plan

The quality-diversity archive (MAP-Elites, the mechanism that answers "the
most interesting in the neighbourhood") must be implemented from Verhellen &
Van den Abeele, *Chem. Sci.* 2020, DOI 10.1039/D0SC03544K, and not from
`Argenomic`. The wave specification must say so, and must forbid the member
from fetching that repository -- a caged member cannot reach it anyway, which
is a guard and not an accident.

## The GB_GA port (arm 4 of the four-arm benchmark)

`delfin/agent/chemdarwin/arms.py` ports the GB_GA operator set for the
four-arm comparison. What the port takes: the SET of mutation families
(append, insert, bond-order change, delete, atom change, ring/cyclisation
edits), their probability weights, and the fragment-and-stitch crossover
scheme. No upstream line is copied verbatim; every draw comes from the
arm's seeded `random.Random` (upstream mixes module-level `random` and
unseeded `numpy.random`), and children pass DELFIN's canonicalisation and
shared validity filter.

MIT requires the copyright and permission notice in all copies or
substantial portions, so the notice ships in three places:

1. the `GraphGaStrategy` docstring and this audit (in-source attribution);
2. `THIRD_PARTY_NOTICES.md` section 1.5 (the repository's record);
3. `REUSE.toml`, where `arms.py` carries an override annotation
   `LGPL-3.0-or-later AND MIT` naming "2018 Jensen Group" — the same
   mixed-file pattern as the vendored 3Dmol bundle.

`LICENSES/` needed no new file: it already ships the MIT text (it is in
use by the 3Dmol bundle annotation).

## Verdict

Port permitted with the notice above. The fourth arm of
`delfin-agent chemdarwin bench --arms four` is therefore an *independent
competitive baseline in the published sense*: the same operators the
method paper reports, run under DELFIN's budget meter and seeds.
