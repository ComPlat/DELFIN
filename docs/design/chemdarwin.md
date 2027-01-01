# ChemDarwin — the foundation

ChemDarwin is being driven forward by a colleague's own swarm. This
foundation is what they extend: clear seams, small stable interfaces,
documented contracts and a conformance suite. No feature depth beyond what a
first end-to-end run needs.

There are **two packages**, and a contributor needs both:

| Package | What it is | Entry point |
|---|---|---|
| `delfin/chemdarwin/` | the search: `Candidate`, `Operator`, `Oracle`, `Selector`, `Run`, the registries, the run record; and the space: `Source`, `Strategy`, the space record | `delfin chemdarwin {run,space}` |
| `delfin/agent/chemdarwin/` | the measurement seams: `oracle.py` (`XtbOracle`, one geometry measured with xTB) and `benchmark.py` (search strategies at equal budget) | `delfin-agent chemdarwin {oracle,bench}` |

The bridge between the two is `XtbGapOracle`, which lives in the search
package (`delfin/chemdarwin/oracles.py`) and calls into `XtbOracle` — see "An
xTB oracle, end to end" below.

## The one working path

```
delfin chemdarwin run --oracle qed --budget 12 --seed 3 --out DIR
```

Runs a seeded graph GA over the registered operators with one oracle, and
writes `DIR/run.json` — the whole run, including every oracle call with its
provenance. The record is deterministic: same seed, same bytes.

There is exactly one entry point per verb, and it is the `delfin` console
script: `run` lives there, while `delfin-agent chemdarwin` carries `oracle`
and `bench`. A verb offered on both would be two dispatch paths to keep in
step, so it is not.

### What this path does and does not search

Two operators ship (`mutation:oh_to_nh2` and `crossover:biaryl`). What the
GA reaches from the four seeds the run route passes depends on its RNG seed,
and the spread is large. Measured at `--budget 200` with the `qed` oracle
(2026-12-23):

| `--seed` | distinct children scored | generations | `stopped` |
|---|---|---|---|
| 0 | 196 | 68 | `budget_exhausted` |
| 1 | 5 | 5 | `no_valid_offspring` |
| 2 | 1 | 2 | `no_valid_offspring` |
| 3 | 1 | 2 | `no_valid_offspring` |
| 4 | 5 | 6 | `no_valid_offspring` |
| 5 | 196 | 70 | `budget_exhausted` |

Four of these six runs dry up after two to six generations, and for them a
larger budget buys nothing: the parents a generation happens to pair stop
producing children that are new. The other two keep producing until the
budget is spent. The record says which happened, so a saturated run is not
read as a broken one and an early stop is not read as the operators' limit.

What dries up is the supply of NEW children from the parents a generation
pairs, not the chemistry the two operators can reach: enumerating them from
the same four seeds reaches 7 molecules at depth 1, 16 at depth 2 and 433 at
depth 3 (3.6 s; `delfin chemdarwin space`, measured 2026-12-23). The space
verb below is the path that does not depend on the breeding supply.

An empty generation is retried up to `RunConfig.breed_retries` (3) times with
parents re-selected each round before the run calls itself stuck. A retry
costs no oracle calls; the budget is spent only on scored candidates.

## The campaign manifest — frozen before the first measurement

`delfin/chemdarwin/campaign.py` adds the discipline that makes a campaign
impossible to rationalise after the fact. `delfin chemdarwin run` takes an
optional `--manifest FILE` (JSON): the campaign's chemical domain,
measurement protocol, map, objective, comparison, budget, audit sampling and
evidence contract, declared once, in full.

* Every field the schema names is required — a missing or empty one refuses
  the run (exit 4) and names every offending dotted path in one message.
  Nothing is defaulted.
* The manifest's objective declares its `nature`: `measured` or `proxy`. A
  proxy objective must list its proxies and say what each stands in for —
  an orbital gap is not an absorption measurement, and the manifest says so.
* Before the first oracle call, the manifest is hashed (sha256 over its
  canonical JSON) and written to `DIR/campaign_freeze.json`. The digest and
  the manifest itself are recorded in `DIR/run.json`.
* A later run against the same directory whose manifest hashes differently
  REFUSES (exit 4) and names the dotted fields that changed — a hash
  comparison, not a diff of prose. Reformatting the file is not an edit;
  changing any value is.
* The declaration DRIVES the run, and contradictions refuse (exit 4,
  measured 2026-12-23, each naming its field): the molecules the search
  starts from are `comparison.initial_candidates`, the operators it may use
  are `comparison.operators`, the run's `--seed` must be one of
  `comparison.random_seeds`, and `objective.formula` itself must name the
  measurement the oracle performs — so `--oracle qed` under a formula of
  `-homo_lumo_gap_ev` is refused instead of recorded even when
  `measurement.method_version` names QED (reading the two fields as one
  string let the formula declare a different measurement, found
  2026-12-24). `objective.direction` and the formula's sign must agree
  with what the engine does — it keeps the HIGHEST score the oracle
  returns, so `maximize` on `qed` or `minimize` on `-qed`, never
  `minimize` on `qed`. Two further rules come from the ORACLE, which
  declares them rather than having them read off its name (found
  2026-12-24): `measurement.method_version` must name the instrument the
  oracle measures with (`rdkit` for the two descriptor oracles, `xtb` for
  the gap oracle) — naming it in the formula instead left the method
  version free to declare another instrument; and an oracle that returns
  a DISTANCE to a target (`penalised_logp` returns `-|logP - 2.0|`)
  refuses a formula that names only the quantity, with the direction
  judged against the leading sign — the negative distance is maximised,
  the distance itself minimised. What is NOT bound is
  said in `run_mismatches`: the prose declarations (pruning, aggregation,
  audit protocol) have no machine-readable counterpart in a run record, and
  the budget section declares its accounting in words rather than a number,
  so `--budget` cannot be checked against it. Those fields need a reader.
* A run started WITHOUT `--manifest` against a directory that holds a
  `campaign_freeze.json` refuses (exit 4): before that check, omitting the
  flag rewrote `run.json` and the evidence and left the frozen declaration
  beside a record that no longer followed it.

The evidence contract section declares the fields every occupied cell must
link to; the checking of that contract is package cd-evidence's job, not
this module's. Suites:
`tests/test_chemdarwin_a_manifest_missing_a_required_field_refuses_the_run.py`,
`tests/test_chemdarwin_a_manifest_edited_after_the_record_refuses_the_run.py`,
`tests/test_chemdarwin_a_proxy_objective_must_name_its_proxies.py`,
`tests/test_the_manifest_binds_the_run_it_declares.py`.
## The space around a seed

```
delfin chemdarwin space --seed "c1ccccc1" --source operator:crossover:biaryl \
                       --strategy exhaustive --depth 2 --out DIR
```

The second question of the package: not "which molecule scores best" but
"what is reachable from this system at all". `delfin/chemdarwin/space.py`
applies every requested SOURCE to every molecule a STRATEGY hands it and
writes `DIR/space.json` — every molecule with the rule that made it, the
parents it came from and the round it appeared in.

What `exhaustive` means here, exactly: every molecule of the round's shell
is expanded, and a source that combines molecules is offered the molecule
itself and each SEED as its partner — not every pair of molecules found so
far. That bound is what makes the build finish instead of growing
quadratically, and it is visible in the result: from benzene with the biaryl
coupling at depth 3 the space holds 428 molecules with 1, 2, 3, 4, 5, 6 and
8 rings, and none with 7, because a seven-ring product needs a three-ring
and a four-ring partner and neither is a seed (measured 2026-12-23). A
strategy that pairs what the space already holds is a separate
implementation of the same seam, not a change to this one. Nothing is scored: a
space costs RDKit time and no oracle calls, which is what lets a person look
at what is reachable before deciding what is worth measuring.

Two seams, deliberately separate, both in `space.py`:

| Seam | Contract |
|---|---|
| `Source` | `propose(parents, rng)` → `(smiles, rule)` pairs, or `(smiles, rule, parents)` triples naming the parents that took part, or a reason; declares `parents_wanted` and `needs_data`; never scores, never selects |
| `Strategy` | `frontier(space, round)` → which molecules this round expands; never builds a molecule |

Every registered operator is a source through `OperatorSource`, so a curated
reaction SMARTS and a method ported from the literature enter the same way. A
source that needs data the caller did not supply (a reaction collection, a
fragment database, model weights) is refused BY NAME before any work: a
source that silently produces nothing is indistinguishable from a space with
nothing in it.

CReM is the second KIND of source: `crem:mutate`, `crem:grow` and `crem:link`
(DrrDom/crem, BSD-3-Clause, reviewed in
`docs/design/chemdarwin-licence-audit.md`) replace a fragment by fragments
occurring in the same chemical context in a reference database, where a
reaction rule answers from a chemist's curated transformations. The record's
"found by no other source" number only means something across kinds, which is
why a context model sits beside the rules rather than behind a second rule.
DELFIN neither ships nor installs the `crem` package and never downloads the
database: the caller passes the fragment database they own as
`--source-data crem:mutate=PATH`, its sha256 is written into the record's
`definition.source_data` (a path says where the database lived, the digest
says which database it was), and every refusal — no data, a path that is not
a file, the package absent — names the source and what it still needs. The
upstream terms are recorded in `scripts/dependency_licences.toml` as a
reviewed entry for the operator who installs it; the entry is not an install.

How the package is called, because a guessed contract is not a seam: the
three operations live in `crem.crem` and each takes an RDKit molecule plus
`db_name` — the PATH of the SQLite fragment database — and returns a
generator of SMILES (crem.readthedocs.io, "Mutate, grow and link", read
2026-12-25). `mutate_mol` is handed an `AddHs` molecule so it may replace a
hydrogen, `grow_mol` must not be (it adds them itself), and `link_mols`
joins two molecules, which is why `crem:link` asks for two parents. DELFIN
reads the database's 16-byte SQLite header — a wrong file is refused by name
before a gigabyte-scale digest — and hashes its bytes for the record;
nothing in a file the caller supplies is ever deserialised, because
unpickling a data file is arbitrary code execution.
Suite: `tests/test_the_crem_source_mutates_from_a_database_the_caller_supplies.py`.

What the record answers that one method cannot: per source, how many
molecules it proposed, how many were new, and how many **no other source**
found. That last number is the reason to carry several methods at all, and it
is measured rather than asserted.

De-duplication is by canonical SMILES, and the two questions are kept apart:
`origin` is the first path that reached a molecule, `found_by` is every
source that reached it. The origin names the **concrete reaction** and only
the molecules that took part in it: a source driving many rules reports per
product which rule fired (`OperatorOutcome.origins`), because recording the
source name as the rule, with every supplied parent credited, both invents
ancestry and leaves the molecule unreproducible (measured: a one-reactant
mutation of `CCO` recorded as `morphing:ruleset` with benzene as a parent). A space is bounded by `--max-molecules`, and reaching
the cap is recorded as the reason, so a truncated space is never read as a
finished one.

## Fragment libraries — building from pieces, not from decoration

A reaction rule changes atoms where a pattern matches, which is how a
substituent gets added. What a search for better MATERIAL properties needs
more often is the exchange of a whole functional building block: this donor
for that donor, this bridge for that bridge. That is the fragment level, and
it is the level published matched-pair work operates on (Dalke, Hert,
Kramer, *J. Chem. Inf. Model.* 58, 902 (2018); Polishchuk,
*J. Cheminform.* 12, 28 (2020)).

`delfin/chemdarwin/fragments.py` carries the two operations, both of them
RDKit's own: `cuts_of` cuts a parent at one or two of its acyclic single
bonds with `rdMMPA.FragmentMol` and reports each cut as "what stays" and
"what came out"; `graft` puts a library piece where the cut piece was with
`Chem.molzip`, which joins two molecules on matching `[*:n]` attachment
labels. The space source is `fragment:<path>`.

**Why the space stays worth measuring.** The same machinery that replaces an
acceptor can also keep the new acceptor and throw the parent away. Matched-pair
analysis's own constraint stops that: the replaced piece is smaller than the
piece that stays. Measured on 4-dimethylamino-4'-nitrostilbene (2026-12-25):
15 cuts without the constraint, 8 with it, and the seven it drops are the ones
that remove more of the parent than they keep. The constraint, the minimum
kept size and the cut count go into the record beside the library's digest,
so a space built with a different filter is identifiable as a different space.

**The libraries are data, and the machinery knows no property.** Six ship
under `delfin/chemdarwin/libraries/`, two domains among them:
`nlo_acceptors.txt` (23), `nlo_donors.txt` (18), `nlo_bridges.txt` (20),
`nlo_ring_systems.txt` (16), `tadf_donors.txt` (14) and
`tadf_acceptors.txt` (16). A bridge carries two
attachment points, an end group one, and the loader refuses an entry with
none — with its file and 1-based line number, the same discipline the rule
files have. Nothing in `fragments.py` or in `FragmentSource` names a
property: a space of chromophores and a space of emitters differ in the file
the caller names.

**Where a piece may go is part of the library.** A cut is offered wherever
the parent has an acyclic single bond that passes the size constraint, and
that includes the bond from a dialkylamino donor's nitrogen to one of its
methyls. Grafting a conjugated end group there gives an N-cyanamide or an
N-nitramine: a molecule RDKit accepts and nobody would synthesise.
Published fragment replacement decides this from the chemical context the
fragment was observed in (Polishchuk 2020); a curated library has no
observations, so it DECLARES its context in a header line —
`# attach: [c,$([CX3]=[CX3])]`, an aromatic or a vinylic carbon — and
`FragmentSource` offers it only the cuts whose exposed atoms match, both of
them for a two-point cut. Measured on the stilbene seed (2026-12-26): the
three NLO libraries reach 211 molecules with every cut offered and 99 with
the declared context, and what goes is the grafts onto the donor nitrogen
and onto sp3 carbon. A library that declares nothing is offered every cut,
which is what a library of whole scaffolds wants.

Measured end to end (2026-12-26) at depth 1: the three NLO libraries on that
seed give 99 molecules and 98 distinct transformations, each recorded as what
came out and what went in. The step from the seed to the published FTC-type
chromophore is

```text
O=[N+]([O-])[*:1] >> [*:1]C1=C(C#N)C(C)(C)OC1=C(C#N)C#N  # TCF
```

and grafting the (E)-vinylene bridge back into the cut that removed it
returns the seed unchanged, stereochemistry included, on every call: RDKit
2026.03 derives the configuration of a grafted double bond from the bond
directions only sometimes (58 of 200 identical calls), so `graft` reads it
back itself. The two
TADF libraries on DMAC-TRZ give 60 molecules and 59 transformations with the
same code and no setting that names a property.

**Where the classes come from.** The libraries are curated from the
published design literature, and each file names its sources in its header
so a reader can check the class rather than trust the file:

* second-order chromophores — Wu, Li, Luo, Jen, *J. Mater. Chem. C* **8**,
  15009 (2020) (review; TCF and CF3-Ph-TCF as the most effective
  acceptors); Dalton et al., *Science* **288**, 119 (2000) (shape-controlled
  CLD chromophores in sub-1-volt modulators); Zhang, Ren, Dalton, Jen et
  al., *Chem. Mater.* **13**, 3043 (2001) (the FTC/CLD series); US
  6,348,992 and US 6,361,717 (sterically stabilised polyene bridges: 55,
  85 and 110 pm/V for FTC, CLD and GLD); Shu et al., *Chem. Mater.* **15**,
  4214 (2003) (configuration-locked polyene); Melikian et al.,
  *Chem. Mater.* **7**, 1319 (1995) (tricyanofuran);
* donors — Liu, Gao, Bo et al., *Phys. Chem. Chem. Phys.* **16**, 20697
  (2014) (julolidine donor, r33 72 pm/V at 1310 nm, about twice the FTC
  reference); Davies, Dalton, Jen et al., *J. Am. Chem. Soc.* **130**,
  10565 (2008) (julolidinyl versus dialkylaminophenyl donors);
* emitters — Uoyama, Goushi, Shizu, Nomura, Adachi, *Nature* **492**, 234
  (2012) (carbazolyl donors on a dicyanobenzene acceptor); Sun, Zhang,
  Zysman-Colman et al., *Adv. Photonics Res.* **3**, 2100213 (2022)
  (triazine emitters by donor identity, number and position); Wong,
  Zysman-Colman, *Adv. Mater.* **29**, 1605444 (2017) (the acceptor
  motifs).

A library is a text file, so a user who disagrees with a class writes their
own file and names it; nothing in the package privileges the five that ship.

## The string level — wide, and only usable with the constraints

`delfin/chemdarwin/strings.py` is the third level of edit the package
offers, beside the reaction level (rule files) and the fragment level
(libraries). A SELFIES string decodes to a valid molecule for **every**
token sequence (Krenn, Häse, Nigam, Friederich, Aspuru-Guzik, *Mach.
Learn.: Sci. Technol.* **1**, 045024 (2020)), so replacing, inserting or
deleting one token gives a random molecule rather than a parse error. That
edit set is the one STONED published (Nigam, Pollice, Krenn, dos Passos
Gomes, Aspuru-Guzik, *Chem. Sci.* **12**, 7079 (2021)) and it is
implemented from the paper: the authors' repository carries no licence
file, so no line of it is used (see
`docs/design/chemdarwin-licence-audit.md`). The source is
`selfies:mutate`; the `selfies` package (Apache-2.0) is neither shipped
nor installed, the import is guarded, and an absent package is refused by
name.

**What it reaches, and what it costs.** This is the level that leaves the
neighbourhood the rules and the libraries can describe: a different ring
size, a different skeleton, an element no rule introduces. Measured on
4-dimethylamino-4'-nitrostilbene (2026-12-26), 200 draws give 113 distinct
molecules — and most of them are valid molecules that are no longer
chromophores: dearomatised rings, phosphines, carbenium ions. Restricting
the alphabet to the parent's own tokens does not fix it. The level is
therefore WIDE, not SAFE.

**With the constraints it becomes a measurement.** Under a chromophore
constraint set — the two aryl rings and the two end groups protected,
exotic elements and cumulenes forbidden — the same 200 draws leave **7
molecules and 172 refusals**, and those 7 are variants a chemist
recognises (a hydroxy on the donor ring, an aminomethyl spacer, an ether
or amine in place of the vinylene). Offering a method and bounding a
method are two different decisions, and the space keeps them apart: the
source stays as wide as the published method, the gate carries the
caller's chemistry, and the record carries both.

## Isosteres and ladders — the replacements a synthesis actually makes

`isosteres.txt` (24 rules) is the third shipped rule file beside
`organic.txt` and `morphing_default.txt`, and it needed no new code at all:
a curated reaction-SMARTS file is already a space source (`ruleset:<path>`)
and already registers as GA operators. What it adds is the chemistry the
other two do not carry.

Two published bodies of work meet in it. The **ladders** come from the
structure-property work on donor-acceptor chromophores (Kanis, Ratner and
Marks, Chem. Rev. 94, 195 (1994); Marder et al., Science 263, 511 (1994);
Bures, RSC Adv. 4, 58826 (2014); Dalton, Sullivan and Bale, Chem. Rev. 110,
25 (2010)): one acceptor or donor is exchanged for the next of its kind, and
each rule is a step a synthesis makes — an aldehyde condensed with
malononitrile, a methoxy replaced by a dialkylamino. The **classic
isosteres** come from the medicinal-chemistry replacement tables (Patani and
LaVoie, Chem. Rev. 96, 3147 (1996); Meanwell, J. Med. Chem. 54, 2529
(2011)), restricted to the ones that keep a chromophore conjugated.

A rule file has one failure mode the loader cannot catch. A malformed line
is refused with its line number; a line that compiles to a pattern matching
nothing a chromophore has loads cleanly, registers as an operator, and
contributes nothing to every space built from the file. So the suite fires
each rule at the reference systems the header cites and fails the rule that
reaches none of them: a dead rule cannot ship.

### Measured: the ladder from DANS and from its aldehyde

beta_HRS in 1e-30 esu, response chain of this package, 2026-12-31, single
embedded conformer. Two seeds (DANS and the aldehyde that replaces its nitro
group), one rule each, 25 products, every one measured:

| product of one rule | beta_HRS |
| --- | --- |
| **thiobarbituric acceptor (from the aldehyde)** | **622.07** |
| dicyanovinyl acceptor (Knoevenagel, from the aldehyde) | 373.07 |
| imine bridge, donor nitrogen first (D-N=CH-A) | 353.57 |
| diphenylamino donor | 315.94 |
| thiophene-2,5-diyl instead of the vinylene bridge | 304.30 |
| pyrrolidino donor | 255.01 |
| tricyanofuran acceptor (from the aldehyde) | 246.44 |
| morpholino donor | 237.84 |
| DANS — the seed | 230.90 |
| thiocarbonyl instead of the aldehyde | 229.71 |
| cyanoacrylate ester (from the aldehyde) | 224.75 / 224.91 |
| azo bridge | 222.78 |
| ethynylene bridge | 167.42 |
| the aldehyde — the second seed | 136.24 |
| carbazol-9-yl donor | 115.55 |
| nitrile acceptor | 98.85 |
| imine bridge, acceptor nitrogen first (D-CH=N-A) | 76.31 |
| methylsulfonyl acceptor | 63.74 |

Four things in that table are worth more than the ordering.

**The best product is 2.7 times the seed**, and it comes from two rules in
series: the nitro group is replaced by an aldehyde (down to 136.24), and the
aldehyde is condensed to the thiobarbituric acceptor (622.07). A ladder that
goes down before it goes up is exactly what a single greedy step cannot
find, and the rule file makes both steps available in one space.

**One rule, two directions, a factor of 4.6.** The imine rule has two
products on the same parent, because an imine is directional: with the
nitrogen on the donor ring 353.57, with it on the acceptor ring 76.31. The
rule does not choose; the space holds both and the oracle decides.

**A standard TADF donor is a poor NLO donor, measured.** Carbazol-9-yl is
the donor of half the TADF literature, and on this chromophore it measures
115.55 — half the dimethylamino seed. The same reason explains both: the
carbazole nitrogen is twisted out of the ring plane and conjugates weakly,
which is what a small singlet-triplet gap wants and what a large first
hyperpolarisability does not. One library serves both tasks because the
oracle, not the library, says which exchange was good.

**The chain agrees with itself across campaigns.** The dicyanovinyl product
here measures 373.07, the same molecule measured 373.07 as a crossover
parent in the section below, from a different seed and a different source.

Two caveats stay with the table. Every value is one embedded conformer, so
the flexible products (the cyanoacrylate ester, the tricyanofuran) deserve a
conformer search before their numbers are quoted; the tricyanofuran acceptor
at 246.44 is below where the published ordering would put it, and the longer
bridge it brings is the first thing to check. And the response chain is a
non-resonant estimate at 1064 nm on an xTB geometry: it ranks, it does not
predict a measurement.

The whole table was measured twice, in two work directories, and 26 of the
27 values came back identical to every printed digit. The single exception
is the cyanoacrylate ester, 224.75 against 224.91 (0.07 %), and it is the
one flexible product in the set: its ester rotor lets the pre-optimisation
settle in two places. Both numbers are given rather than one, because the
spread is a property of the chain on that molecule, not noise to hide.

### Measured: the two bridge rules drop the configuration, and it matters

A reaction SMARTS does not carry E/Z across, so the azo and imine rules
answer a bridge with no configuration at all. The record says so rather
than inventing one, and `stereo:enumerate` is the source that assigns it --
the two compose, and the suite proves it. What the assignment is worth,
measured on the products above:

| bridge, configured | beta_HRS | HOMO-LUMO gap |
| --- | --- | --- |
| imine, N on the donor ring, Z | 1824.01 | **0.151 eV** |
| imine, N on the donor ring, E | 350.31 | 0.755 eV |
| DANS — the seed | 230.90 | 0.983 eV |
| azo, E | 224.03 | 0.322 eV |
| azo, Z | 92.09 | 0.497 eV |
| imine, N on the acceptor ring, E | 78.88 | 0.960 eV |
| imine, N on the acceptor ring, Z | 34.92 | — |

The top row is the most useful result in this section, and it is **not a
find**. A beta of 1824 is eight times the seed, and the gap column says why
it should not be believed: 0.151 eV is a closed gap, where the perturbative
response diverges by construction and the semi-empirical ground state is
outside its validity. The cis imine is also the geometry a single embedded
conformer handles worst. So the campaign that optimises beta alone has a
reachable maximum that is an artefact, one rule and one bond assignment away
from the seed -- which is the measured case for a gap guard on the objective
rather than an argument about one. Until that guard exists, a product whose
gap falls under about 0.5 eV is to be read as the chain leaving its domain.

## Scaffold hopping — a whole ring system, exchanged

Replacing a ring system in the conjugated path needed **no new source and no
new mechanism**: the matched-pair cutter already offers the double cut whose
middle is a ring system, and the fragment source already grafts a two-point
piece into it. What was missing was a library of rings with the context such
a piece belongs in, which is why `nlo_ring_systems.txt` ships (16 entries).

It is a separate file from `nlo_bridges.txt` on purpose, because the two
declare different contexts. A conjugated BRIDGE may only sit between carbons:
an ethynylene on a dialkylamino nitrogen is an ynamine, which nobody makes.
An AROMATIC RING on that nitrogen is an aniline, and on a nitro nitrogen a
nitroarene — the two motifs a push-pull chromophore is built from. So the
ring file declares four attachment atoms (aromatic carbon, vinylic carbon,
nitro nitrogen, dialkylamino nitrogen) and carries ring systems only.

Measured on the seed: the three older NLO libraries reach 100 molecules with
their contexts enforced; the ring library adds 75 of its own, 160 in union.
Every one of its products is a chromophore motif — the ring exchanged on the
acceptor side, on the donor side, or both — and none is an ynamine or an
N-nitramine, which is what the narrower bridge context is there to prevent.

### Measured: which ring is worth which response

beta_HRS in 1e-30 esu, response chain of this package, 2026-12-31, single
embedded conformer:

| ring in the chain | beta_HRS |
| --- | --- |
| **thiophene-2,5-diyl in the DONOR ring** | **433.49** |
| 2-cyano-1,4-phenylene (acceptor ring) | 344.98 |
| thiophene-2,5-diyl (acceptor ring) | 292.43 |
| pyridine-2,5-diyl (acceptor ring) | 256.38 |
| furan-2,5-diyl (acceptor ring) | 253.45 |
| 2,6-difluoro-1,4-phenylene (acceptor ring) | 244.96 |
| 1,4-phenylene — the seed | 230.90 |
| ethynylene instead of the vinylene bridge | 167.41 |
| naphthalene-2,6-diyl (acceptor ring) | 108.93 |

The ordering is the one the push-pull literature reports: lowering the
aromatic stabilisation of the path raises the response (thiophene and furan
above benzene), a fused ring lowers it (naphthalene), and an alkyne bridge is
worse than a vinylene at equal length. That the chain reproduces those
orderings unprompted is the evidence that it measures the right thing — and
the best single ring exchange, thiophene in the DONOR ring at 1.9 times the
seed, is one a single-parent method reaches in one step.

## Configuration — the cheapest mutation, and not a small one

`stereo:enumerate` and `stereo:flip` change the geometry about a double bond
and nothing else. No other source in this package can do that: a rule, a
graft, a recombination and an assembly all change connectivity, and the
configuration they leave is whatever their product happened to carry.

`enumerate` is the ARCHIVE case. An entry that arrives as a flat SMILES is
not one molecule but two, and this source says which two — the property the
loop measures belongs to one of them, not to the string. `flip` is the SEARCH
case: it offers the other configuration of a bond that has one, so a loop can
ask whether the isomer it was handed is the better of the pair instead of
assuming it.

### Measured: the configuration axis is worth more than it looks

beta_HRS in 1e-30 esu, response chain of this package, 2026-12-31:

| molecule | beta_HRS |
| --- | --- |
| stilbene seed, E | 230.90 |
| stilbene seed, Z (one flip) | 113.05 |
| best crossover child, E | 705.41 |
| **the same child, Z (one flip)** | **884.18** |

A flip costs one bond assignment and no chemistry, and it moved the best
molecule of the whole campaign by a quarter — upwards, on the child, and
downwards by half on the seed. A search that does not carry this axis
measures whichever isomer its string happened to name.

Two honest caveats. The values are single embedded conformers: a Z-stilbene
bridge is sterically twisted, so its one conformer is a weaker claim than the
planar E isomer's, and a Z number deserves a conformer search before it is
believed. And the E child measured 705.41 here against 705.73 in the
crossover run — the chain reproduces to about 0.05 percent, which is the
resolution any comparison in this document has.

## BRICS assembly — both parents taken apart and built back up

`brics:build` cuts BOTH parents at the bonds medicinal chemistry breaks and
reassembles molecules from the shared pool, under the published BRICS rules
(Degen, Wagner, Lessel, Rarey, *ChemMedChem* **3**, 1503 (2008)) as RDKit
implements them. It is the one source whose products may keep NEITHER parent
whole: where the fragment source grafts one library piece into one cut and
crossover exchanges one half for another, an assembly rebuilds the scaffold
family itself — the biphenyl and terphenyl homologues of a stilbene, the
swapped donor/acceptor pairings, the short direct push-pull.

A rebuilt double bond comes back WITHOUT a configuration. RDKit cuts the
stilbene bridge into two alkene halves and joins them as `C=C`, and a flat
string folds the E and the Z molecule into one entry. Such a product is
therefore entered as its configurations, each a molecule of its own, up to
`MAX_BRICS_ISOMERS`; a product whose E isomer IS a parent contributes only
its Z isomer, since no source returns a parent. On the molecule the builder
hands over, RDKit answers no potential stereochemistry for the very bridge it
has just rebuilt flat, so the product is read back through SMILES before its
configurations are taken — without that, three of the measured products went
into the space flat.

### Measured: what an assembly of two chromophores is worth

Seed and partner are the stilbene and its dicyanovinyl mutant; the pool is
six BRICS pieces; the assembly answers 23 products. beta_HRS in 1e-30 esu on
the response chain of this package (2026-12-31):

| product | beta_HRS |
| --- | --- |
| parent, E-stilbene (seed) | 230.90 |
| parent, dicyanovinyl mutant | 373.07 |
| biphenyl bridge with the dicyanovinyl acceptor | 190.18 |
| **Z isomer of the seed's own bridge** | **113.05** |
| donor-biphenyl-nitro | 103.00 |
| donor-terphenyl-nitro | 71.43 |
| donor-quaterphenyl-nitro | 62.15 |
| donor directly on dicyanovinyl | 50.43 |
| 4-nitro-N,N-dimethylaniline | 27.36 |
| 4,4'-dinitrostilbene (E) | 0.04 |
| tetracyanoethylene | 0.01 |

Two things to read from it. First, **no product beats either parent**: an
assembly from a push-pull pool rebuilds the scaffold family, and 11 of the 23
products are below 5 because the pool combines donor with donor and acceptor
with acceptor as readily as donor with acceptor. BRICS earns its place as a
source of BREADTH — scaffold homologues and pairings no single-parent method
reaches — not as a source of better children; that is what crossover between
two already-improved parents is for. A run that wants improvement pairs it
with the gate or with a selector, which is the loop's business, not the
source's.

Second, the configuration is not a detail: **the Z isomer of the seed's own
bridge measures 113.05 against the E isomer's 230.90**, a factor of two. A
flat entry would have claimed one number for both molecules.

## Crossover — two parents, one child

Every source above proposes from ONE molecule. `crossover:graph` recombines two:
each parent is cut at its own acyclic bonds by the same matched-pair cutter the
fragment source uses, and the half one parent keeps is grafted onto the half the
other gives up. This is the operator set of the graph-based genetic algorithm
(Jensen, *Chem. Sci.* **10**, 3567 (2019)), which the benchmark literature
measures every later method against, built from the two steps this package
already has rather than from a second engine.

Both directions are proposed, which is that paper's two children. Measured on
4-dimethylamino-4'-nitrostilbene with 1,4-dicyanobenzene (2026-12-31): six
products, three per direction, among them the seed with the partner's nitrile
in place of its nitro group and 4-dimethylaminobenzonitrile, the partner
carrying the seed's donor.

One of those six is the N-cyanamide of the seed's dimethylamino donor, so the
family takes the same declaration the fragment libraries take: a SMARTS the kept
parent's exposed atom must match, given as `--source-data crossover:graph="[c]"`
for the ring positions alone. Nothing is filtered by default -- the published
operator filters nothing either -- and what the run did filter stands in the
record beside the digest of everything else it read.

Ring crossover, which cuts two bonds inside a ring and builds a new ring from
the halves, is NOT this source: the cutter it reuses cuts acyclic bonds only, so
a ring system moves whole or not at all. That operation belongs to a source of
its own with its own guarantees.

The gate reads the parent a product was grown FROM, which this source made
visible: a recombination answers products from both sides of a pair in one
proposal, and with the frontier molecule as the fixed reference, three of the
six products entered a space whose protected nitro group they had lost.

### Measured: crossover of two improved parents, beta as the objective

The point of recombination is to put two beneficial changes from different
parents into one child. Measured end to end on 2026-12-31 with the response
chain of this package (xtb preopt, std2, 1064 nm, beta_HRS in 1e-30 esu), both
parents themselves grown from the stilbene seed by the shipped NLO libraries:

| molecule | beta_HRS |
| --- | --- |
| seed, 4-dimethylamino-4'-nitrostilbene | 230.89 |
| parent 1, acceptor to dicyanovinyl | 373.07 |
| parent 2, donor to pyrrolidin-1-yl | 255.01 |
| **best child, cyano-nitro-vinyl acceptor** | **705.73** |
| second child, dicyanovinyl on an extended polyene bridge | 643.91 |
| third child, dicyanovinyl with the pyrrolidino donor | 423.36 |

The best child
(`CN(C)c1ccc(/C=C/c2ccc(C=C(C#N)[N+](=O)[O-])cc2)cc1`) carries parent 1's
vinylic acceptor scaffold with parent 2's nitro group on it: 1.9 times the
better parent and 3.1 times the seed, and a cyano-nitro-vinyl acceptor is a
class the push-pull literature knows. 24 children came out of the one pair,
4 of them above both parents; one child is the seed itself, which is what a
true recombination of two of its own mutants should be able to give back.

What the number is and is not: beta_HRS from the tight-binding response chain
on ONE embedded conformer, with no solvent model and no vibrational
contribution. The ORDERING is the claim -- the same chain puts benzene at 0.00
and 1,4-dicyanobenzene, the centrosymmetric partner of the first measurement,
at 0.00 as well.

A second measurement says as much about the method: crossed with a WEAK
partner (1,4-dicyanobenzene, beta 0.00) the same source answered 6 children,
none above the seed and the best at 108. Recombination is worth its oracle
calls between two parents that are already good, which is how the genetic
literature uses it and how the loop's selector should feed it.

## The model level — the caller's program, under a contract

Scaffold decoration (LibINVENT), linker design (Link-INVENT), flow networks
and sequence models all answer the question a rule answers — given a
molecule, propose related ones — and all of them carry weights, priors and
reference data whose licence is decided per file, not per package. DELFIN
therefore **embeds none of them**. `delfin/chemdarwin/models.py` defines a
contract and the `model:command` source runs the caller's own program:

```
<command> --smiles <SMILES> --count <N> --seed <INT> [--weights <PATH>]
```

one SMILES per line on standard output, exit 0. A program that ignores the
flags and prints molecules still works. Nothing is downloaded, no model
file is read here: the weights path is the caller's
(`--source-data model:weights=<path>`), it is handed to the program, and
its sha256 goes into the record beside the command's — so a space says
**which** model produced it.

**Why a program and not an import.** A wrapper around a published package
is a guess at that package's API until it is run against it; a contract on
standard output is checkable here, and the caller's wrapper is where their
environment (GPU, conda, licence server) already is. The seam is
deliberately dumb for the same reason a fragment library is a text file:
the part that varies belongs to the user. An in-process adapter against a
package whose API has been verified can sit beside it later as a second
`MODEL_KINDS` entry, without renaming this one.

**What is guarded, because the program is code DELFIN did not write:** it
must be an existing executable file (refused at selection time, with the
path); it is run with argv and never through a shell; the environment is
scrubbed of every variable whose name looks like a credential (measured by
a test that sets one and reads the child's environment); the call is
bounded in time and in output; and every line it prints goes through the
same canonicaliser and the same gate as a rule's product — a model that
proposes a molecule the caller forbade is refused like anything else
(measured: `blocked: 1` on a two-line program under a forbidden `[#6]-[F]`).

**One line of that contract was learnt the hard way** (measured
2026-12-26): a program that printed `I could not sample anything` put
**iodine** into the space, because SMILES allows a title after the molecule
and RDKit read the first token as the molecule and the rest as its name. A
line that is not one token does not answer the contract and is dropped, and
the same reading is now refused for a seed: `build_space` rejects a seed
carrying whitespace instead of building a space around its first token.

## The constraints — what the space may hold

A source decides what it CAN make; the constraints decide what the space is
allowed to hold. `Gate` in `space.py` carries the caller's two pattern
lists and `build_space(..., gate=...)` applies them to **every** source's
products: a fragment graft, a CReM mutation, a rule-set reaction and a
random string edit can each take the donor off a chromophore, and only the
caller knows the donor must stay.

Both checks are the morphing engine's own
(`check_forbidden_patterns`, `check_protected_patterns`) and keep their
reference semantics: the comparison is against the PARENT the product came
from, **counted**, not merely present. A forbidden pattern the parent
already carries is therefore not a reason to refuse the child (measured
2026-12-26: a CF3-stilbene seed under `[#6]-[F]` keeps all three of its
children), and a protected pattern the parent does not carry cannot be lost.
The patterns come from the rule file's own loader
(`rules.load_pattern_file`), so a SMARTS RDKit cannot read is refused with
its 1-based line number before the build starts.

**What this replaced.** `--forbidden-file` and `--protected-file` used to
reach the `ruleset:<path>` source alone, and the command line refused them
beside any other source — a constraint the build never sees is worse than no
constraint. The refusal is gone because the protection moved to the better
place; the rule-set source keeps its own copy as well, and the two do not
double-count, because what its engine stopped never reaches the gate.

**The record says how much the constraints removed.** A blocked candidate
used to be invisible: it appeared as a product that was never proposed.
Each source row now carries `blocked` and names the pattern that refused
(measured 2026-12-26 on 4-dimethylamino-4'-nitrostilbene: the one-entry TCF
library under a protected `N(C)C` keeps the acceptor exchange and blocks
the donor exchange, `blocked: 1`; a trifluoromethyl library under a
forbidden `[#6]-[F]` leaves the seed alone, `blocked: 2`). The definition
carries the files and the patterns themselves, so a space built with a
protected chromophore is identifiable as a different space from one built
without.

## The screen — what is worth an oracle call

The gate above asks what the space may HOLD, relative to the parent a product
came from. The screen asks the other question, and asks it of the molecule
alone: is this product worth paying for. With a cheap descriptor oracle the
difference is bookkeeping; with xTB, and even more with DFT, it is the whole
cost of the run, because a reaction SMARTS that fires on the wrong atom
answers a molecule RDKit parses happily and a calculation cannot tell from a
real candidate until it has been paid for.

`delfin/chemdarwin/screen.py`. Eight rules, each a frozen dataclass with a
`name` and a `reason(mol)`:

| Rule | Refuses | Default |
| --- | --- | --- |
| `elements` | an element the shipped methods were not measured on | the organic set plus B, Si, P, Se |
| `size` | a fragment, or a molecule beyond the geometry work | 4 to 120 heavy atoms |
| `charge` | a net charge no salt explains | ±2 |
| `radicals` | unpaired electrons | none allowed |
| `rings` | an implausible ring, or a welded ring system (a spiro centre is not a fusion) | largest 8, at most 6 fused |
| `pi_system` | no pi system worth calling a chromophore | at least 6 atoms |
| `conjugation` | no measurable donor-acceptor path | span at least 4 |
| `properties` | the Lipinski/Veber window | MW 500, logP 5, 5 donors, 10 acceptors, 10 rotatable bonds, PSA 140 |
| `alerts` | a published alert collection (PAINS, Brenk, NIH, ZINC, ChEMBL) | off |

Five presets compose them, and `--screen` names one. The defaults are not a
matter of taste: they were chosen against seventeen published chromophores --
the classical push-pull dyes (p-nitroaniline, MNA, DANS, Disperse Red 1,
methyl orange, a julolidine nitrostilbene, a dicyanovinyl thiophene, a TCF
chromophore, DCM), the ionic ones (the DAST cation, a Brooker merocyanine)
and the emitter families (4CzIPN, DMAC-TRZ, a phenoxazine triazine, 2CzPN,
ACRSA, a boron-nitrogen emitter core). The fixture is in
`tests/test_the_screen_refuses_what_is_not_worth_measuring.py` and every
number below is one test per molecule, not a sentence. Where a compound has a
constitutional isomer of the same formula the connectivity is checked as
well: the first version of the fixture held the para-dicyano isomer of 4CzIPN
and a DCM isomer with the dicyanomethylene beside the pyran oxygen, and a
formula check passed both.

| Preset | Rules | Of the 17 published chromophores it refuses |
| --- | --- | --- |
| `off` | none | 0 |
| `sanity` | elements, size, charge, radicals, rings | **0** |
| `chromophore` | `sanity` + pi system | **0** |
| `push-pull` | `sanity` + conjugation | 11 |
| `drug-like` | `sanity` + properties + PAINS + Brenk | **17** |

### Why the obvious screen is the wrong one

The obvious way to keep junk out is a published alert set, and RDKit ships
sixteen of them in `FilterCatalog` at no new dependency: PAINS (Baell and
Holloway, J. Med. Chem. 53 (2010) 2719), the Brenk list (Brenk et al.,
ChemMedChem 3 (2008) 435), the NIH and ZINC sets, the ChEMBL collections.
Measured on the seventeen: PAINS and Brenk together refuse **12 of 17**, and
the five they let through are exactly the TADF emitters, which the property
window then refuses for mass or calculated logP -- so the `drug-like` arm
refuses all seventeen, 12 by alert and 5 by window. The alerts fire on the
groups that make a chromophore work:

| Published system | First alert that fires | What the alert is |
| --- | --- | --- |
| DANS | PAINS_A `anil_di_alk_B(251)` | the dialkylamino donor |
| Disperse Red 1 | PAINS_A `anil_di_alk_A(478)` | the donor, again |
| DANS (Brenk alone) | `nitro_group` | the acceptor |
| a dicyanovinyl thiophene | Brenk `conjugated_nitrile_group` | the acceptor |
| a Brooker merocyanine | Brenk `quaternary_nitrogen_1` | the cationic end |
| Disperse Red 1 (NIH) | `azo_aryl` | the bridge |
| a boron-nitrogen emitter core | Brenk `heavy_metal` | the boron |
| 4CzIPN | no alert; the property window, at MW 789 | the four carbazole donors |

A screen assembled from medicinal-chemistry experience therefore throws away
the target of the search. That is why the alert collections are offered by
name, are off in every preset but the comparison arm, and why `drug-like`
exists to make this table reproducible rather than to be run.

### A limit this measurement found in our own descriptor

`push-pull` refuses eleven of the seventeen, and the reason is not the
molecules. The span descriptor identifies a donor as a neutral N/O/S carrying
saturated alkyl neighbours and an acceptor as a pi atom bearing an
electron-withdrawing group, and on this set that definition misses:

- the unsubstituted aniline donor (p-nitroaniline, MNA),
- a ring-fused alkylamine donor (julolidine),
- every aryl-amine donor of the TADF family (carbazole, acridine,
  phenoxazine) -- so all five emitters,
- an anionic phenolate donor (the Brooker merocyanine),
- a cationic pyridinium acceptor (the DAST cation).

Since `conjugated_span` is also an axis of the map, the consequence is larger
than this screen: for the TADF family the span axis currently cannot place
what the loop explores. The screen works around it (the `chromophore` preset
asks only for a pi system, which keeps all seventeen), and widening the donor
and acceptor definitions, measured against the same fixture, is the next
piece of descriptor work rather than something to hide in a screen.

### What a screen-free run actually measures

The preset tables above are measured on published molecules. The question a
run asks is the other way round: of the molecules a run WITHOUT a screen paid
for, how many were worth paying for. Three runs from DANS, budget 60, QED as
the objective, 177 distinct children measured, each child then offered to
every screen:

| Screen | Of those 177 children it would have refused | Why |
| --- | --- | --- |
| `sanity` | 38 (21.5%) | all 38 for size: the couplings grow past 120 heavy atoms |
| `chromophore` | 38 (21.5%) | the same 38; every child that fits has a pi system |
| `push-pull` | 177 (100%) | 38 size, 139 no measurable span |
| `drug-like` | 177 (100%) | 38 size, 139 the property window |

So on a cheap objective a little over one oracle call in five went to a
molecule outside the size window the geometry work was measured on. That is
the part a screen is for, and with xTB or DFT it is the part that costs real
time.

The 100% of `push-pull` is not what it looks like, and it is worth stating
precisely, because it would be easy to read as "the operators destroy the
chromophore". Broken down for one seed (59 children): 11 refused for size,
and **48 refused with one single reason, `ambiguous donor attachment
points`**. The children have not lost the donor -- they have SEVERAL, because
the shipped rules graft further amines onto a molecule that already carries
one, and the span descriptor refuses an ambiguous end rather than picking a
path. Since the span is also an axis of the map, the consequence is that the
map cannot place four out of five children of a push-pull seed, whatever the
screen does. Widening the descriptor (a rule for which donor counts when
several are present, measured against the same fixture) is the open piece of
work this measurement points at; the screen neither causes it nor hides it.

A screen costs wall time rather than saving it when the objective is cheap:
measured over twelve runs of the same shape, `sanity` took 86, 171 and 83
seconds against 56, 79 and 52 for no screen. The cost is not the rules --
they are a handful of atom-list reads -- but the extra breeding draws a run
makes when the screen refuses the products of a generation, each of which
runs the operators again. Against an objective that takes minutes per
molecule the trade is the other way round, which is the case the screen
exists for.

### Where it sits in the loop

Source proposes -> gate refuses relative to the parent -> **screen refuses
absolutely** -> the draw picks one child -> the oracle is paid. The screen is
asked BEFORE the draw, not after: a refused product that could win the draw
would cost the generation its child while a valid sibling sat beside it. With
the default (`off`) the screen is one attribute read and the RNG sees exactly
the candidates it saw before, so every record written before this option
keeps its bytes.

Seeds are not screened. A caller who names ethanol as the seed means it;
screening the seed list would leave the run with nothing to measure and a
record that blamed the operators for it.

The record gains one section, and only when a screen was asked for:

```json
"screen": {
  "name": "chromophore",
  "rules": ["elements", "size", "charge", "radicals", "rings", "pi_system"],
  "refused": {"pi_system": 7, "rings": 2}
}
```

An empty `refused` under a named screen means the screen was asked and
refused nothing, which is a different fact from no screen at all -- hence the
section is present in the one case and absent in the other.

### Not built here

- No synthetic-accessibility score. RDKit ships the Ertl/Schuffenhauer SA
  score in `Contrib`, and its fragment table is a pickle: loading it would
  mean unpickling a data file inside a run, which this package does not do.
  A score computed from the published fragment contributions, with the table
  read from text, is a piece of work on its own.
- No retrosynthesis check. A real one is a service call per molecule; the
  screen must cost less than the oracle it protects.
- No learned filter. A model that says "this looks like a dye" is a model
  source (`model:command`), judged as one, and not a silent gate.
- No preset for macrocycles. A porphyrin is refused by every shipped preset
  for its sixteen-membered ring, deliberately: the shipped methods and
  oracles were not measured on one. A porphyrin search registers its own
  screen -- `register_screen("porphyrin", lambda: Screen([Elements(),
  Size(), Charge(), Radicals(), Rings(largest=16), PiSystem()],
  name="porphyrin"))` -- which is the seam a contributed preset uses, and
  `--screen porphyrin` then names it.

## The evidence record — what it may claim

`delfin/chemdarwin/evidence.py` writes `DIR/evidence/` beside every run:
one directory per occupied cell with `candidate.json`, the coordinates, the
conformer outcomes and the raw output, plus a `manifest.json` over the run.
Every elite on the map gets that directory, not the run's best alone — the
manifest's `cells` names one record per occupied cell, and
`read_candidate_evidence` opens each of them (measured 2026-12-24 on a
seven-cell archive run: seven directories, seven records that read back).
The run's best candidate can sit OFF the grid — its coordinates outside
every bin, which an archive run reaches with a small budget — and then it
is not one of the occupied cells: its record is written all the same and
the manifest names it under `best_off_grid`, so a reader finds the
headline without reading it as a cell that is filled (measured 2026-12-24:
seed 1, budget 2, four bins — benzene wins, `cells` lists ethanol alone).
A run with no map at all (no archive) names its best candidate under
`cells`, which is the one record it has.
Four rules keep it a record rather than a claim (all four were broken and
measured on 2026-12-23):

* **The lineage names molecules.** `provenance` names the RULES a candidate
  came through, so it is not a parent list: the run records, per scored
  candidate, the molecules it was bred FROM, and the record publishes those.
  `identity.seed_smiles` is walked back through those parents to a seed the
  run declared — a descendant inherits the `"seed"` prefix in its
  provenance, so reading that prefix named a child as the run's own seed.
* **The raw output is the measurement.** The adapter's own file
  (`xtb_sp.out`) counts, not only files named after the molecule; the
  oracle-call record is the fallback for oracles that run no binary, and it
  is named as such — an already-parsed score cannot substantiate itself.
* **The policy decision has three answers**, not two: admitted, refused, or
  *not consulted*. The oracle records what the policy answered per molecule;
  the absence of a refusal is never read as an admission, and one
  molecule's failure is never another molecule's refusal.
* **The paths travel.** Every path is stored relative to the evidence root
  and resolved by the readers against the directory they are handed, so the
  tree can be copied and read anywhere. What a reader gets back is
  absolute and normalised without following symlinks, so it opens from any
  working directory and still lies under the directory handed in. Suite:
  `tests/test_the_evidence_names_what_it_measured.py`.

## Interfaces

Everything a contributor extends is one of five seams, all in
`delfin/chemdarwin/types.py`:

| Seam | Contract |
|---|---|
| `Candidate` | canonical SMILES + provenance tuple; the cache key |
| `Operator` | `apply(parents, rng)` → valid candidates or a reason; never raises for a bad molecule |
| `Oracle` | `score(candidate)` → float, or `OracleFailure`; never a number for a failure |
| `Selector` | `select(scored, n, rng)` → at most n parents, drawn from the run's RNG |
| `Run` | owns the RNG, budget and record; the only place loop decisions are made |

The budget, the cache and the failure rule are implemented **once**, in
`BudgetedOracle` (`oracles.py`), which the run wraps around whatever oracle
it was given. A contributed oracle writes only `score` and inherits the
guarantees.

## An xTB oracle, end to end

`XtbGapOracle` (`delfin/chemdarwin/oracles.py`) is the worked example of that
sentence, and the glue between the two packages:

1. canonicalise the candidate and embed it to a 3D xyz with RDKit, under the
   `work_root` it was constructed with (**required** — no cwd default, so a
   caller cannot scatter a run into whatever directory it is in);
2. hand the file to `XtbOracle.measure` (`delfin/agent/chemdarwin/oracle.py`);
3. map the three-outcome answer onto the GA's contract: SUCCESS is the
   number, SKIPPED and FAILED are both `OracleFailure`, because a candidate
   that was not measured must never be scored.

`XtbOracle.measure` answers SKIPPED when there is nothing to measure with:
no `xtb_sp` building block registered, no `xtb` on `PATH`, or the runner's
own "binary not found" wording. On a node without xTB, `delfin-agent
chemdarwin oracle` therefore exits **3**, not 1 — "this machine cannot
measure" is not "this candidate is bad".

Because it is registered like any other oracle, the run wraps it in
`BudgetedOracle` and it inherits the budget and the cache unchanged; a
repeated candidate costs no measurement. Conformers: one by default, the
measurement every number in this document was made with, and several on
request (`--conformers`, see "Conformers — how much of beta is the geometry?"
below), which is one oracle call either way.

The xTB launch behind `delfin-agent chemdarwin oracle` goes through
`calc_policy.judge_command` first, like any other calculation the agent
starts. A verdict that does not admit it refuses before xTB runs.

## The hyperpolarisability oracle — the one the space was built for

`BetaHrsOracle` (`delfin/chemdarwin/oracles.py`, registered as `beta_hrs`) is
the second rung and the same three steps, over
`run_single_hyperpol_workflow` (`delfin/hyperpol.py`) instead of a single
point: xtb geometry, xtb4stda wavefunction, std2 sTDA response. It answers
beta_HRS in 1e-30 esu at 1064 nm by default — the average, the unit and the
wavelength the HRS literature reports, so a number from here can be held
against a measured one without a conversion in between. `wavelength_nm=None`
asks for the static limit instead; `property_name` selects
`beta_hrs_esu_30`, `beta_hrs_au` or `beta_zzz_aligned_esu_30`.

**The anchors.** Measured 2026-12-26 with the oracle's own defaults:

| molecule | beta_HRS, 1e-30 esu | the check |
| --- | --- | --- |
| benzene | 0.00 | centrosymmetric: zero by symmetry |
| p-nitroaniline | 16.48 | EFISH in dioxane ~16.9 |
| 4-dimethylamino-4'-nitrostilbene | 232.20 | EFISH beta_vec ~450-500 |

Benzene must answer zero and does. p-Nitroaniline lands on the measured
value. For the stilbene what is checked is the **order**, not the number:
beta_HRS is a different average of the same tensor than the EFISH beta_vec,
and the factor of 14 between the two chromophores is the published ordering.
Each measurement took 0.3-1.3 s on one core, which is what makes this usable
as a search oracle at all.

**And the seed's own mutants**, from this package's fragment libraries — the
measurement that says the space is worth searching:

| candidate | beta_HRS, 1e-30 esu | vs the seed |
| --- | --- | --- |
| DANS, acceptor → dicyanovinyl | 358.78 | +55% |
| DANS, acceptor → TCF | 252.37 | +9% |
| DANS, donor → julolidine | 251.10 | +8% |
| DANS (seed) | 232.16 | — |

All three above the seed, and each a change a synthetic chemist would
recognise. That is what "survival of the highest beta" needs if the survivor
is to be a molecule anyone would make.

**The response runs single-threaded, and must.** Measured on the stilbene
with an identical geometry and a byte-identical `wfn.xtb`: at one thread,
four runs answered 232.16 four times; at two threads the same four runs
answered 207.21, 0.38, 1.33 and 0.64, and the depolarisation ratio fell from
5.2 (a dipolar chromophore, which it is) to 1.07 (which it is not). The sTDA
stage is unaffected — identical output at both widths — so only the response
is pinned (`delfin/hyperpol.py`), and the geometry and sTDA stages keep the
caller's cores. `delfin hyperpol_xtb` defaults to `--pal 4`, so before the
pin the product's default run returned a hyperpolarisability that changed
from call to call, and nothing said so. A beta that cannot be reproduced
cannot be an oracle, which is how this was found.

**Not built here:** a thermal average over conformers (the ensemble measures
them and the record states their spread; weighting them needs each
conformer's energy from this same chain, which the seam does not return), a
solvent model, vibrational contributions, and a wall-clock bound — the workflow takes no timeout
argument, so the command line's wall limit is passed only to an oracle whose
signature declares it (`_accepts_keyword` in `delfin/chemdarwin/run.py`).
All four move a measured beta, and a foundation that claimed them without
running them would claim more than it measures.

## The guard on the objective — when the method stops applying

The response chain is a perturbative estimate on a semi-empirical ground
state. It is defined where the frontier gap is open and it diverges, by
construction, as that gap closes. A search that maximises the response alone
does not know that, and the mutation space of DANS contains the
counter-example: the cis imine with its nitrogen on the donor ring answers
**beta_HRS 1824.01 at a gap of 0.151 eV**, eight times the seed, one rule and
one bond assignment away from it. Nothing about that molecule is a better
chromophore; the measurement left the range its method describes.

`DomainGuardedOracle` wraps a measuring oracle and a cheap guard:

```text
chemdarwin run --oracle beta_hrs --gap-floor 0.25 --budget 200 ...
```

* The **guard is asked first**. One xTB single point costs 0.2 s; the
  response costs a pre-optimisation and an excited-state chain, measured at
  1.4 to 8.9 s a molecule. A refused candidate never reaches the second, so
  the guard pays for itself on every refusal.
* A refusal is an `OracleFailure`, which is this package's word for
  **unmeasured** and not for bad. `Run._evaluate` counts it as a rejection
  class, and the archive boundary keeps it out of the population, so an
  out-of-domain candidate can never become an elite or a parent. The reason
  names the measured gap and the floor it fell under.
* The **budget meters the objective, not the guard**. `--budget` caps the
  measurements the run was given a budget for; the guard is the cheap
  precondition of each one and is not counted, so a budget of 200 still buys
  200 response measurements.
* When the objective IS the quantity the guard measures (`--oracle xtb_gap
  --gap-floor ...`), it is measured ONCE and the same number answers both
  questions. Measuring it twice ran the same binary over its own restart
  files in the same directory, and the two answers straddled the floor
  (measured on ethanol: 12.310325982426 eV passed the guard, 12.310315975556
  eV was reported as the best, under a floor of 12.31032 eV) — a record that
  said its champion had cleared a floor it had not.
* The record carries `domain_guard` with the quantity, the unit, the floor,
  the oracle the guard measured with, and the gap every ACCEPTED candidate
  passed at — so a reported champion can state the gap it was accepted with.
  The section is absent when no floor was given, which must never be read as
  a guard that refused nothing.

**There is no default floor.** The measured cases of this package separate at
about 0.25 eV: the artefact at 0.151 eV below it, a plausible azo product at
0.322 eV above it, the seed at 0.983 eV and the best real improvement of that
campaign (the thiobarbituric acceptor, 622.07) at 0.708 eV. That is a
judgement on seven molecules of one chemistry, so the floor is the caller's
to state and the record's to carry; a floor nobody chose is a floor nobody
reviewed. A run that names none measures exactly what it measured before.

What this does NOT do: it does not repair the geometry side. Every number
here is one embedded conformer, and a cis bridge is the case a single
conformer handles worst. The guard refuses the molecule whose electronic
structure is out of range; the conformer ensemble is the separate piece of
work and is measured in its own section below — and the two are refused
together on purpose, because a guard that judged one geometry while the
score came from another would be reporting a verdict about a calculation it
did not look at. Nor does it repair the restart behaviour of the
binaries: a guarded run repeated into the SAME work directory can record a
gap in `passed_at` that differs in its last digits from the first run's,
because xTB reads the restart file it left there. That predates the guard
and is why each structure gets its own directory; a fresh work directory
reproduces to every digit.

## Mined pairs — the transformations a series already made

`ruleset:<path>` offers what the literature wrote down. `mmp:<path>` offers
what a SET OF MOLECULES did: matched molecular pair analysis (Hussain and
Rea, *J. Chem. Inf. Model.* **50**, 339 (2010); the indexing and the size
discipline follow mmpdb, Dalke, Hert and Kramer, *J. Chem. Inf. Model.*
**58**, 902 (2018)) over the user's own series, which is where the
replacements nobody published live. The algorithm is theirs, the
implementation is this package's own over RDKit's `rdMMPA` fragmenter, and
no new dependency enters for it.

```
delfin chemdarwin space --seed "CN(C)c1ccc(/C=C/c2ccc([N+](=O)[O-])cc2)cc1" \
    --source "mmp:/home/me/series/our-chromophores.smi" \
    --depth 2 --max-molecules 400 --rng-seed 7 --out spaces/mined
```

The input is a file of SMILES, one per line, with `#` comments — the
separator being a SPACE and a hash, because a bare `#` is a triple bond and
splitting on it truncated every nitrile in the first file this read
(measured on the isostere campaign's own output). The file is read and
mined ONCE, at selection time: an unreadable line is refused with its
1-based number before the build touches a seed, and the sha256 in the
record is of the bytes the transformations were mined from.

Four steps, and the fourth is the one that matters: cut every molecule at
each single acyclic bond; call the larger half the context and the smaller
the variable part; index the variable parts by context; and count in how
many DISTINCT contexts each ordered pair of variable parts was seen — its
**support**.

### Measured: the support floor is the difference between a space and a pile

Mined from the 27 molecules the isostere campaign produced:

| support floor | transformations offered |
| --- | --- |
| 1 | 102 |
| 2 (the default) | 26 |
| 3 | 6 |
| 5 | 4 |

A transformation seen in ONE context is an observation about one molecule.
The 76 that the default floor removes are exactly that, and they are the
junk this package exists not to generate. The floor is in the record, so a
space built at a different one is a different space and says so.

What the mined table then recovers, applied back to the seed it came from:
the donor ladder (pyrrolidino, morpholino, diphenylamino, carbazol-9-yl)
and the nitro → formyl acceptor step — **the curated rules, found in the
data instead of written down**, with the support beside each one (the
acceptor step at 10 contexts, the donor steps at 2).

### Measured: it travels, and it only travels so far

The table mined from a dimethylamino-stilbene series applied to molecules
OUTSIDE that series:

| target | products |
| --- | --- |
| thiophene-bridged chromophore | 5, all new |
| 4-nitroaniline | 1 (nitro → formyl) |
| a carbazolyl-benzonitrile TADF emitter | 0 |

The first row is the point of mining: the donor ladder transplanted onto a
bridge the series never contained. The third row is its limit, and it is
the honest reason to mine the user's OWN series — a table mined from one
family does not reach another family, because the contexts it learned do
not occur there. Nothing about that is a failure of the method; it is what
a matched pair is.

One bound is worth naming because its default is a trap: RDKit's fragmenter
takes a limit on how many bonds it will consider and answers NOTHING for a
molecule that exceeds it — not "the cuts up to the limit", no cuts at all —
and that limit defaults to 20, which a C21 chain already passes. Measured
before it was set explicitly: a series of C21/C22 alcohols and amines mined
to zero transformations while every variable part was a single atom. The
limit here is 100 and explicit, and a molecule that still reaches no cut is
counted in the record rather than dropped quietly — contributing nothing is
not the same as never being read.

**Not built here:** multi-cut pairs (mmpdb indexes two and three cuts,
which need the context to carry several attachment points), property deltas
(this package measures the property itself, so a mined delta would be a
second answer to the question the oracle answers), and any database format —
the input is a file of SMILES, because that is what a user has.
## Conformers — how much of beta is the geometry?

Every beta in this document above this line was measured on ONE embedded
conformer, and every table said so. `--conformers N` measures several and
says, in the record, how far apart they were:

```
delfin chemdarwin run --oracle beta_hrs --budget 40 \
    --conformers 8 --conformer-combine max --conformer-rms 0.5 \
    --seed 7 --out runs/beta-ensemble
```

The ensemble is deterministic — ETKDGv3 at the package's fixed seed on the
CANONICAL SMILES, heavy-atom RMSD pruning, force-field ordering so that the
first conformer of a run is its relaxed, lowest-energy member. The ordering
does **not** make an ensemble of two a prefix of an ensemble of eight:
asking for more conformers samples more of the surface and a lower member
found there takes first place, so two sizes are two samples (measured on
pentane and on the dibutylamino chromophore: a different first geometry at
two and at eight). Each conformer gets its own directory, for the reason
each structure does — xtb reads the restart file it finds where it runs —
and the evidence exporter copies all of them as that cell's
`conformer_outcomes`.

It is ONE oracle call per molecule: the budget counts molecules, not
programs, so `--budget 40` means the same thing at one conformer and at
twelve. An ensemble stopped partway — the calculation policy refusing a
launch, or the seam skipping one, after earlier conformers answered — is
scored on the conformers that answered, and the record says which one
stopped it and why. The programs that ran did run; throwing their numbers
away charged the budget nothing and let the next call run them again.

### Measured: what the ensemble costs and what it changes

The protocol for every number in this section: twelve conformers requested
(`--conformers 12`) on the canonical SMILES, RDKit 2026.03.5, beta_HRS in
1e-30 esu over the same xtb → xtb4stda → std2 chain as every other number
in this document, four cores. The requested count and the threshold are
both part of the protocol: a different request samples a different set, and
the canonical form is what a run embeds, so a table measured on the input
string is not the table a run reproduces.

How many conformers a molecule HAS is then a property of the molecule, not
a setting:

| molecule | 0.5 Å | 0.25 Å | 0.1 Å |
| --- | --- | --- | --- |
| DANS (the seed) | 1 | 1 | 1 |
| thiobarbituric acceptor | 2 | 4 | 5 |
| diphenylamino donor | 5 | 7 | 7 |
| dibutylamino donor | 10 | 12 | 12 |
| hexyloxy nitrostilbene | 12 | 12 | 12 |

And what the ensemble measures at the default threshold (0.5 Å):

| molecule | conformers | lowest | highest | spread | cost |
| --- | --- | --- | --- | --- | --- |
| DANS (the seed) | 1 | 231.33 | 231.33 | 0.0 % | 1.8 s |
| thiobarbituric acceptor | 2 | 625.67 | 629.26 | 0.6 % | 8.4 s |
| diphenylamino donor | 5 | 309.73 | 315.83 | 1.9 % | 17.7 s |
| dibutylamino donor | 10 | 236.55 | 261.35 | 9.5 % | 34.6 s |
| hexyloxy nitrostilbene | 12 | 78.78 | 81.79 | 3.7 % | 25.9 s |

At 0.1 Å the finer sample moves the extremes by about a per cent and the
conclusions not at all: the thiobarbituric acceptor keeps five conformers
over 625.67-633.06 (1.2 %), the dibutylamino donor twelve over
236.55-261.77 (9.6 %), and the other three rows are unchanged.

Four things this says, and the fourth is the one that matters:

1. **The seed is rigid.** DANS keeps a single conformer out of twelve
   embeddings at every threshold tried. The single-conformer numbers in the
   tables above are not an approximation for it — there is nothing else to
   average.
2. **A conjugated change moves beta by a factor; a conformer moves it by
   per cent.** The isostere ladder spans 63 to 622 — a factor of ten —
   while the widest ensemble here spans 9.5 %. So the published rankings in
   this document survive their own caveat, which is a measurement, not a
   hope, and is what the caveat was there to find out.
3. **Flexibility lives in the saturated chains, not in the chromophore.**
   The two widest spreads belong to the two molecules with alkyl chains
   (9.5 % and 3.7 %); the rigid acceptor and the aryl donor stay inside
   2 %, and the seed has no spread at all.
4. **Two chain-bearing molecules within about ten per cent of each other
   are not told apart by one conformer each.** That is the rule this
   measurement buys, and it is the reason to spend the ensemble: a
   difference wider than the spread of the molecules being compared is a
   difference between molecules, and one inside it is a difference between
   geometries until an ensemble says otherwise. For rigid chromophores the
   same rule costs nothing — their spread is under 2 %.

The geometry source itself moves the number less than the conformers do. The
ensemble path embeds with ETKDGv3 and relaxes with MMFF, the single-conformer
path embeds once and relaxes nothing: DANS measures 231.33 on the first and
230.90 on the second, a difference of 0.19 % — smaller than every ensemble
spread in the table.

### What it is not

**Not a thermal average.** Weighting conformers by a Boltzmann factor needs
each conformer's energy from the method that measures the property, and the
seam returns the property alone. `--conformer-combine` therefore offers
`max`, `mean`, `median` and `min` — each a statement a reader can check
against the per-conformer numbers in the record — and refuses `boltzmann` by
name rather than quietly serving a mean. The force-field energies that ORDER
the conformers are not used to weight them, for the same reason: MMFF is not
the method the property is measured with.

**Not a torsion search.** Pruning is by heavy-atom RMSD, which separates a
folded chain from an extended one and barely separates two twists of the
same aryl–aryl junction. For the twist itself the map already has an axis
(`backbone_twist`, below) measured over 64 conformers.

**Not combinable with `--gap-floor` yet, and refused rather than
mismatched.** The guard judges a molecule by one geometry while the ensemble
measures several, so a molecule whose best conformer is the artefact and
whose others are sound would be judged on a geometry its score was not taken
from. Guarding each conformer — dropping the ones the guard refuses and
keeping the rest — is the next piece of work; until it exists, asking for
both is a `ValueError` that says why.
## The map's axes — the chromophore ones too

`--mode archive` grids the map on `--archive-axis` names, and the names are
`SUPPORTED_AXES` in `delfin/chemdarwin/archive.py`. Seven of them are RDKit
numbers (`heavy_atoms`, `mol_wt`, `logp`, `tpsa`, `molar_refractivity`,
`num_rings`, `frac_csp3`); two read the conjugated core itself:

| axis | what it is | bin width | cost |
| --- | --- | --- | --- |
| `conjugated_span` | pi atoms on the donor→acceptor path | 1 atom | under 10 ms |
| `backbone_twist` | largest departure from coplanarity at the junctions, degrees | 5° | 1.4-1.7 s |

Why they are there: a mass × logP grid moves a push-pull chromophore when an
alkyl chain grows — which changes nothing about the chromophore — and barely
moves it when the bridge connectivity changes, which changes everything. The
two shape axes grid the thing the beta oracle is measuring.

The twist's width is chosen above its own reproducibility: across four
embedding seeds the worst seed-to-seed spread at 64 conformers is 2.8°
(`delfin/chemdarwin/descriptors.py`), so a finer bin would put neighbouring
cells inside the noise of the number that fills them. The span is an integer
axis, like `heavy_atoms` and `num_rings` — at width 1 every value sits on a
boundary, so "near the edge" is not a question for it.

A candidate with no donor–acceptor backbone has no span and no twist: the
axis REFUSES it (`descriptor_axes` returns `None`) and the run counts it as
`undescribable` rather than inventing a zero that would bin it with the
coplanar chromophores. One refusing axis refuses the whole coordinate, since
a tuple short of one axis would be binned against the wrong grid.

Because the twist costs what a beta measurement costs, and a run asks for a
candidate's coordinates up to three times (placement, a sibling, a
duplicate), the shape values are cached per `(smiles, axis)`. That is safe
because the two descriptors are a definition and not a measurement of the
host: same SMILES, same embedding seed, same number to the last digit.

## One loop, every method — a space source as a GA operator

The `space` verb grows a neighbourhood with every method the caller names
and scores nothing. The `run` verb breeds and scores. Until the adapter in
`space.py` (`SourceOperator`, the mirror of `OperatorSource`) the two met
nowhere: a run drew from the three registered reaction operators, so a GA
started on a chromophore could not use the fragment libraries, the string
edits, the context model or a program of the caller's own — the methods
that make the realistic changes. Naming a source as an operator is now the
whole of it:

```
delfin chemdarwin run --oracle beta_hrs --budget 6 --seed 1 --out beta/ \
  --operators fragment:delfin/chemdarwin/libraries/nlo_acceptors.txt \
  --mode archive --archive-axis conjugated_span --archive-axis backbone_twist
```

The run's budget meter, its one RNG, its candidate cache, its niche map and
its evidence record are unchanged — the source inherits them. The operator
list is what a caller changes from one loop to the next, so a campaign can
graft fragments in one round and edit strings in the next without a second
engine.

What the adapter owes the operator contract, because a source does not
promise it: canonical products, no product equal to a parent, no duplicate
inside one proposal, a reason whenever nothing survives, and the caller's
constraints (`--forbidden-file`, `--protected-file`) applied to every
product before it can cost an oracle call. A source whose data was not
supplied is refused BY NAME at construction (`the space source 'fragment'
needs ...; supply it with --source-data fragment=<path>`) rather than
breeding nothing and letting the run report "no valid offspring" — a
verdict about the chemistry for what was a missing argument.

### Measured: DANS, the acceptor library, beta as the objective

Budget 6 on one core, seed 1, preopt xtb, std2, 1064 nm, archive mode on
the two chromophore axes. The seed is
4-dimethylamino-4'-nitrostilbene (DANS); every child is the seed with one
peripheral graft from `libraries/nlo_acceptors.txt`.

| Candidate | beta_HRS / 10`-30 esu | against the seed |
|---|---|---|
| DANS (seed) | 232.20 | — |
| TCF acceptor, CF3 | **537.38** | +131 % |
| TCF acceptor, 4-CF3-phenyl | 362.88 | +56 % |
| TCF acceptor, dimethyl | 264.21 | +14 % |
| amino-TCF (ring O to N-CH3) | 166.26 | -28 % |
| benzothiazole grafted over the DONOR | 79.76 | -66 % |

Six measurements, six molecules a synthetic chemist recognises, and the
ordering is the chemistry: strengthening the acceptor raises beta, swapping
the ring oxygen for an amine weakens it, and grafting onto the donor side
removes the push-pull and costs two thirds of the response. "Survival of
the highest beta" picks the first row.

The same run with `--oracle qed` (budget 10) spent all ten calls, bred a
second-generation child (two grafts in one lineage) and filled 2 of 1024
cells on the span/twist grid — the archive and the sources work together
without either knowing about the other.

A library that cannot reach a seed says so per draw instead of running
empty: with the four default aliphatic seeds the acceptor library answers
`none of the 2 cut(s) of CCCO exposes an atom this library attaches to
([c,$([CX3]=[CX3])])`, and the run stops as `no_valid_offspring` with that
reason in the record.

## Extension points

One registry each (`registry.py`); a new operator, oracle or selector is one
decorated class. Every registry iterates in **sorted name order** — a seeded
run must not depend on import order.

- `register_operator` — a mutation (one parent) or a crossover (two).
  Subclass `ReactionSmartsOperator`, name the reaction, done.
- `register_oracle` — a scoring function. Two RDKit descriptors ship plus
  `XtbGapOracle`, which is the xTB rung; a DFT oracle registers the same way
  and inherits the budget, the cache and the failure handling.
- `register_selector` — which scored candidates become the next generation's
  parents.
- Benchmarks: PMO (10k cap) and Tartarus are the planned external
  benchmarks. They are **not built yet**; they will register as oracles or as
  standalone scoring steps once a protocol exists.

Duplicate registry names are refused rather than silently replaced: two
operators with one name would make a run record ambiguous. The registries
also check themselves over `registry.check_registrations`, which `run.py`
calls once its registering imports are done.

## The contribution workflow, for a swarm

Adding a piece is: one class, one decorator, the conformance suite, no
edits to `run.py`.

1. **Write the class** in `operators.py`, `oracles.py` or `selectors.py`,
   with a `name` that is unique in its registry.
2. **Decorate it** with the matching `register_*`.
3. **Run the conformance suite**, `pytest tests/test_chemdarwin_conformance.py`.
   It is parametrised over the registries, so the new piece is tested without
   editing the suite. It asserts offspring validity, determinism under a
   seed, that the budget is never exceeded, that a repeat is a cache hit, and
   that a failure is a failure and never a number.
4. **Respect the budget discipline**: an oracle writes `score` and nothing
   else. Do not count, cache or rate-limit inside it — `BudgetedOracle` does
   all three, once, for every oracle alike.
5. **Say where it writes.** An oracle that runs a binary takes its destination
   as an argument and refuses without one; see `XtbGapOracle.work_root`.

A new piece must not make `delfin/chemdarwin` import `delfin/dashboard`.

## The next operator to lift

`delfin/dashboard/tab_chemdarwin.py` contains metal-aware fragment work
(`mutate_complex_ligands`) and is the obvious source of the next operator.
It is **not** moved or wired up here: this package does not import the
dashboard and the dashboard does not import this package. Lifting one
function into a registered operator is the first contribution a swarm makes.

## The grader

`delfin/chemdarwin/qdscore.py` scores a **reporting archive** — a directory
with `archive.jsonl` (one `{"cell": [...], "value": ..., "budget_used": ...}`
per elite the arm measured) and `archive_manifest.json` (the declared grid
`dims`, the `budget_total`, and the `(lo, hi)` normalisation). It is written
as its own package on purpose: the party being measured does not supply its
own grader, and this module imports nothing but the standard library.

The endpoints: the QD-score (sum of per-cell normalised elites over the
DECLARED cell count), coverage, the terminal best objective — and, as the
**primary** endpoint, the area under the QD-score-versus-budget curve, so an
arm that fills the grid late cannot tie with one that filled it early at the
same terminal score. The normalisation is an input from the manifest, never
inferred from the data graded; a grader run with a different window than the
one recorded refuses. Reach it through `delfin chemdarwin score <dir>`; the
known-answer suite is
`tests/test_the_grader_credits_the_arm_that_filled_the_grid_early.py`.

## What is deliberately NOT built

- No fragmentation/cut operators: a reaction that returns two fragments does
  not map one parent onto one offspring (see `operators.py`'s docstring).
- No DFT oracle: the seam is `register_oracle`, and `XtbGapOracle` is the
  pattern to follow.
- No PMO/Tartarus adapters.
- No dashboard integration: ChemDarwin's drawing pieces live in
  `delfin/dashboard` and are a separate workstream. This package never
  imports them and they do not import it.

## Conformance

`tests/test_chemdarwin_conformance.py` is the suite a contributed operator or
oracle must pass: offspring validity, determinism under a seed, budget never
exceeded, cache hit on repeats, failure handling and the run-record schema —
parametrised over the registries.

Defaults in `run.py` (tournament size, population, seeds) are this package's
own, chosen to be readable and deterministic. They are not from the paper
(Jensen, *Chem. Sci.* 2019, **10**, 3567): the paper's tuned constants were
not readable this session, and no number is passed off as the paper's.
