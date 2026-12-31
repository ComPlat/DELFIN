# DELFIN Ontology — Step 1 of 4

Status: **step 1 built** (the typed core and the chemistry domain pack,
with read-only adapters). Steps 2–5 of the draft below are future work.
Decisions E1–E5 were made with the user on 2026-12-06 (SP7).

## 1. Why

A shared language for everything DELFIN computes, and for the specialists
who work with those results:

1. **Exchange between specialists.** A prediction specialist delivers
   "property X of species Y with method Z", and a design specialist can
   use it without translation.
2. **Result checks out of rules.** The result gate applies the ontology's
   rules — for example, "frequencies only on a geometry optimised with the
   same method" — rather than re-writing them per specialist.
3. **Provenance.** Every number knows where it comes from: calculation,
   method, program version, input. It stays reproducible.
4. **Connection outwards:** ELN (Chemotion), exports, databases, paper SI.

**What it is not:** no academic OWL mega-project up front. This is a
typed data model (Python dataclasses + a generated JSON Schema) with a
mapping table to existing standards. **[E1] = data model plus mapping,
not OWL/RDF.**

## 2. Core concepts

| Term | Meaning | Where today |
|---|---|---|
| **Compound** | chemical identity: SMILES, InChI/InChIKey, name, source | `smiles_converter`, CONTROL |
| **Species** | one state of a compound: charge, multiplicity, spin/protonation/redox state | OCCUPIER, `pka.Species` |
| **Structure** | 3D geometry of a species, and what produced it | xyz files, `xyz_io` |
| **ConformerEnsemble** | structures of one species with Boltzmann weights | CREST, GUPPY, `ensemble_router` |
| **Method** | level of theory: functional, basis, dispersion, RI, solvation, GFN/MLIP level | CONTROL keys, ORCA input |
| **Program** | what computed it: name, version, build | `qm_runtime`, `orca` |
| **Calculation** | one concrete run: type, structure, method, program, settings, status | jobs, `global_manager` |
| **Property** | one result: value, **unit**, **uncertainty**, reference | `esd_results`, `HyperpolResult`, `energies`, `pka` |
| **Spectrum** | a result over an axis: axis, unit, broadening (FWHM), lines | `ir_spectrum`, `uv_vis_spectrum`, `nmr_spectrum` |
| **Run** | a DELFIN run as a whole | run directory, `provenance_record` |
| **Agent/Specialist** | who caused or assessed something: role, model, rule version | presets, sessions |

First property kinds (E2): ΔE_ST, S1, T1 energies, k_RISC / k_ISC (TADF),
redox potential (vs a named reference electrode, in a named solvent), plus
the basic energies they derive from (electronic energy, ZPE, G at T).

## 3. Relations

- Compound **has** species; a species **has** structures; an ensemble
  **consists of** structures.
- A structure **is optimised with** a method (through a calculation).
- A calculation **uses** a method and a program, **runs on** a structure,
  **produces** properties and spectra.
- A property **is derived from** other properties: a redox potential from
  the ΔG of two species plus a reference; ΔE_ST from S1 and T1.
- A run **contains** calculations; an agent **caused** or **assessed**.

Provenance follows the W3C PROV-O pattern: Entity (Structure, Property),
Activity (Calculation), Agent (Program, Specialist, user) — `core/prov.py`.
DELFIN's own `PROVENANCE.json` is mapped onto it by the chemistry pack
(`provenance_from_record` in `domains/chemistry/adapters.py`).

## 4. Rules, out of which result checks come

Error only for the physically impossible or the inconsistent; everything
else is a warning (E3 — the same cut as today's lint). Rules themselves
are step 2; the fields they need exist here.

The seven step-2 result adapters (adapters.py, this wave) now turn the
result readers' own objects into ontology values with the units their
readers state; each row's Today column names the adapter that reads it:

| Result type | Reader | Adapter | Kind / axis, unit |
|---|---|---|---|
| NMR shieldings | `nmr_spectrum.parse_nmr_orca` | `nmr_spectrum_from_nmr_result` | Spectrum, `chemical_shift`, ppm (TMS ref a condition) |
| UV-vis transitions | `uv_vis_spectrum.parse_absorption_spectrum` | `uv_vis_spectrum_from_transitions` | Spectrum, `transition_energy` in eV, `oscillator_strength` in 1 |
| IR modes | `ir_spectrum.parse_ir_spectrum` | `ir_spectrum_from_modes` | Spectrum, wavenumber cm-1, `infrared_intensity` km/mol |
| redox potentials | `cli_calculations.calculate_redox_potentials` / `select_final_potentials` | `redox_potential_property` | Property, `redox_potential`, V (reference electrode a condition; None and unnamed reference refused) |
| OCCUPIER spin contamination | `occupier._orca_s2_deviation` | `spin_contamination_property` | Property, `spin_contamination`, 1 (None refused) |
| CREST ensemble | `crest_ensemble.parse_ensemble` | `conformer_ensemble_from_crest_frames` | ConformerEnsemble (weights only at a stated T, via `boltzmann_weights`) |
| energetic span | `gibbs_profile.analysis.energetic_span` | `energetic_span_property` | Property, `energetic_span`, kcal/mol (TDTS/TDI conditions) |

| Rule | Kind | Today |
|---|---|---|
| Frequencies only on a geometry optimised with the same method | consistency | partial |
| A minimum has 0 imaginary modes, a TS exactly 1 | physics | `result_critic` |
| SCF and geometry converged, else no valid property | validity | `result_critic` |
| Spin contamination under threshold, else warning/error | quality | `result_critic` |
| A derived quantity only from quantities of one method | consistency | — |
| A redox potential names its reference electrode and solvent | completeness | partial |
| ΔE_ST only from S1 and T1 of one calculation/method | consistency | — |
| Every number has a unit; comparisons only within one dimension | units | — |
| A spectrum for comparison with experiment names its broadening | completeness | `result_critic` |
| A prediction states its uncertainty against a benchmark | scientific | — |

The unit rule is enforced at construction: `Quantity` refuses a unit code
outside the registry. The unit table is the mechanism (codes, dimensions,
the refusal of a cross-dimension conversion); its numbers are not its own.
The Hartree conversions and the calorie are written once, in
`delfin/common/units.py` (CODATA 2018), and the chemistry pack reads them
from there, so 1 Eh through the ontology and `HARTREE_TO_KJ_MOL` /
`HARTREE_TO_KCAL_MOL` / `HARTREE_TO_EV` are one number. The pack adds only
what has no home there: cm-1 from the exact SI constants h, c and N_A, the
angstrom and the Debye. The ~40 open-coded factors elsewhere in `delfin/`
migrate onto `delfin/common/units.py` in a later wave, proven on the archive.
CODATA 2022 moved the Hartree energy by 2.5e-13 relative; DELFIN states the
2018 values throughout.

## 5. How specialists use it

- A specialist's inputs and outputs are ontology types: a TADF prediction
  specialist takes a Species and delivers ΔE_ST, k_RISC, method and
  uncertainty.
- **Result gate:** before a report, the harness checks the rules of
  section 4 for every delivered property (the gate of the w195 specialist
  frame — the "station graph", so named to avoid the collision with
  molecular topology, `topology_hard_gate.py`).
- **Inverse design:** candidate (Compound) → species and structures →
  prediction (properties with uncertainty) → selection against targets.
  Every step speaks the same language, so the selection is traceable.

## 6. Standards

| Area | Standard |
|---|---|
| chemical identity | InChI / InChIKey, SMILES; ChEBI for known compounds |
| computational-chemistry terms | CHEMINF (mapping table per property kind) |
| units | UCUM codes (or QUDT ids); a small exact-factor table, no new dependency |
| provenance | W3C PROV-O |
| materials (later) | OPTIMADE |
| ELN | mapping to the Chemotion data model |

E4: units as codes on every quantity, no new third-party dependency; the
core's `Identifier` carries scheme + value so SMILES, InChI and InChIKey
never get compared as if they answered the same question.

## 7. Implementation steps (of the draft)

1. The draft and decisions E1–E5 — agreed with the user (2026-12-06).
2. **This step:** the core data model in `delfin/ontology/core/`, the
   chemistry domain pack in `delfin/ontology/domains/chemistry/`, and
   read-only adapters for `esd_results`, `hyperpol`, `pka` and
   `energies` — nothing rewritten; workflows deliver identical results.
3. Rules in one place (mapping `result_critic` and `scientific_lint`
   onto the terms, plus the new consistency rules) — step 2.
4. Specialists use it; the w195 result gate checks ontology rules —
   measured on the two reference specialists.
5. Export: provenance (PROV) and the Chemotion mapping.

**Universality proof of the core:** a second, non-chemical pack
(`tests/_materials_domain.py`: GPa, Da, eV/atom and molar concentration
units, an ICSD identifier scheme, a `Material` class, bulk-modulus and
formation-energy kinds and a stability rule) registers through the public
API with zero changes to the core, and its rule runs through the core's
`run_rule` — see `tests/test_the_ontology_core_admits_a_second_domain.py`.
`tests/test_the_ontology_core_names_no_domain_vocabulary.py` reads the
core's source for chemistry vocabulary and its import graph for any
dependency on a domain pack or the product.

## 8. Boundaries

`delfin/manta/**` and `delfin/weddell/**` stay untouched — frozen paper
code of another session. The ontology may **read** their results later
through adapters, but never changes them. Existing workflows and output
files do not change: the ontology is a view and a check layer above them.
