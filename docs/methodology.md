# DELFIN Methodology Documentation

## Overview

DELFIN (DFT-based automated prediction of preferred spin states and associated redox potentials) is a fully automated workflow that determines preferred spin states and computes ground-state redox potentials for open- and closed-shell systems, encompassing up to three sequential reduction and oxidation steps. For closed-shell species, it further provides excited-state redox potentials and E₀₀ energies. Starting from 2D structures or SMILES strings, DELFIN integrates GOAT/CREST with xTB for global conformer exploration and refines geometries with high-level DFT in ORCA, including automated energy and wavefunction analyses to resolve preferred configurations and track orbital occupations across redox sequences.

## Theoretical Foundation

### 1. Density Functional Theory Framework

DELFIN runs its density functional theory (DFT) calculations with ORCA; the installation instructions name ORCA 6.1.1, and the version found at run time is not checked. Global conformer searches and preoptimisations use xTB/CREST or machine-learned potentials. The basis sets and the relativistic treatment are chosen from the metals present (non-relativistic def2 basis sets for metal-free and pure 3d-metal systems, ZORA basis sets when 4d/5d or 4f/5f metals are present) unless CONTROL.txt sets them; the exchange-correlation functional is the one named in CONTROL.txt (`functional`, PBE0 in the template).

### 2. Spin State Prediction

The core methodology revolves around calculating energies for different spin multiplicities (2S+1) to identify the preferred electronic configuration:

- **Even electron systems**: Calculations typically performed for singlet (S=0), triplet (S=1), quintet (S=2) states
- **Odd electron systems**: Calculations for doublet (S=1/2), quartet (S=3/2), sextet (S=5/2) states

The ground state is determined by comparing total electronic energies or Gibbs free energies across all calculated spin states.

### 3. Redox Potential Calculations

Redox potentials are computed using the thermodynamic cycle approach, following the methodology established by Marenich et al. (2014):

<!-- recipe: not-runnable — formula, not code -->
```
E°(M^n+/M^(n-1)+) = [G(M^n+) - G(M^(n-1)+)] / nF - E_ref
```

Where:
- G(M^n+), G(M^(n-1)+): Gibbs free energies of oxidized and reduced species
- n: Number of electrons transferred
- F: Faraday constant (96,485 C/mol)
- E_ref: Reference electrode potential (solvent-dependent)

**Reference Electrode Potentials (V vs SHE):**
- DMF: 4.795 V
- DCM: 4.805 V
- Acetonitrile: 4.745 V
- THF: 4.905 V
- DMSO: 4.780 V
- Acetone: 4.825 V

By default, DELFIN reports potentials versus the ferrocene/ferrocenium (Fc/Fc⁺) couple, applying solvent-specific corrections based on established experimental correlations.

## Computational Methodology

### 1. Workflow Architecture

DELFIN implements three primary calculation modes:

#### OCCUPIER Method
- **Purpose**: Systematic exploration of spin states with broken-symmetry DFT for transition metal complexes and systems with non-innocent ligands
- **Implementation**: Calculations ordered by the `from` dependency of each sequence entry; independent entries may run in parallel. With `pass_wavefunction=yes` (default `no`) an entry starts from the wavefunction (`%moinp`) of the entry it depends on
- **Theoretical Framework**: Based on broken-symmetry (BS) DFT approach widely used to describe antiferromagnetic coupling between metal-centered d electrons and ligand-centered π* electrons
- **Features**:
  - Approximate spin projection using Noodleman/Ruiz/Yamaguchi methods
  - Broken-symmetry entries in the shipped sequences: BS(1,1) and BS(2,2) for multiplicity 1, BS(3,1) and BS(4,2) for multiplicity 3 (ORCA `BrokenSym NA,NB` with NA ≥ NB)
  - Per-atom basis set assignment for metal centers and first coordination sphere
  - Automatic electronic state assignment using energy and spin contamination analysis

#### Classic Method
- **Purpose**: Standard DFT calculations for each redox state
- **Implementation**: Independent calculations for each oxidation state
- **Features**:
  - Geometry optimization for each state
  - Frequency calculations for thermodynamic corrections
  - Excited state calculations (TD-DFT) when requested
  - Shared orchestration in `parallel_classic_manually.py` with automatic multiplicity detection from the current electron count

#### Manual Method
- **Purpose**: User-defined calculation sequences
- **Implementation**: Flexible workflow based on CONTROL.txt specifications
  - Uses the same parallel orchestrator but honours explicit `multiplicity_ox<n>`/`multiplicity_red<n>` and `BrokenSym_ox<n>`/`BrokenSym_red<n>` entries from `CONTROL.txt`; you set every multiplicity yourself: an empty multiplicity slot of a switched-on step is refused (the message suggests the parent's neighbours M-1 / M+1), a set one that does not fit the electron count of its charge is refused, and nothing is filled in (that is method=classic)

### Input File Preparation

- `delfin.common.paths.resolve_path` normalises all filesystem paths (user expansion plus absolute paths) so CONTROL and geometry assets remain reproducible across runs.
- `convert_xyz_to_input_txt` and `create_control_file` emit paired console messages and log records so that batch experiments retain a human-readable audit trail without changing existing behaviour.
- `normalize_input_file` converts CONTROL-referenced `.xyz` inputs into ORCA-ready `.txt` geometries prior to starting the pipeline.

### Dashboard GUI and Voila Deployment

DELFIN provides an interactive dashboard (`delfin.dashboard.create_dashboard`) for
submission, recalc, ORCA/TURBOMOLE builder workflows, monitoring, and archive
inspection. The same GUI can be delivered in two modes:

- **Jupyter mode** (Notebook/Lab) for interactive exploratory operation
- **Voila mode** for a notebook-free browser interface suitable for shared or HPC setups

Dashboard tabs reuse the same backend execution code paths (local/SLURM) and do
not define a separate computational model; they are an orchestration/UI layer on
top of DELFIN's existing CLI and workflow modules.

### SMILES Isomer Workflow and GUPPY Sampling

SMILES processing for coordination complexes combines RDKit and Open Babel:

1. Multi-seed conformer embedding and Open Babel conformer pools
2. Coordination fingerprinting plus geometry/topology filters
3. Topological/linkage/binding-mode enumeration for missed arrangements
4. Optional UFF refinement and final sanity checks

The dashboard exposes this via `CONVERT SMILES`, `QUICK CONVERT SMILES`, and
`CONVERT SMILES + UFF`.  
`smiles_converter=MANTA` reuses the same conversion core to generate multiple
chemically distinct start structures for xTB optimization and energy ranking.

### 2. Basis Set Selection Policy

DELFIN implements an intelligent basis set selection policy based on metal composition:

```python
# Metal classification from utils.py:61-78
def classify_tm_presence(found_metals):
    """
    Classify transition metals:
    - '3d': Only 3d metals (Sc-Zn)
    - '4d5d': Only 4d/5d metals
    - 'mixed': Both 3d and 4d/5d present
    - 'none': No transition metals
    """
```

**Policy Implementation**:
- **3d metals only**: Non-relativistic def2-SVP family as global main basis. Optional per-metal overrides are taken from the `metal_basisset` control key when provided.
- **4d/5d metals**: Relativistic ZORA-def2-SVP family as main basis together with any `metal_basisset_rel` overrides (e.g. SARC-ZORA-TZVP when present in the CONTROL file).
- **Mixed systems**: Treated like 4d/5d metals to ensure relativistic settings for all transition metals in the structure.

### 3. Per-Atom Basis Set Assignment

For transition metal complexes, DELFIN employs sophisticated per-atom basis set assignment:

<!-- recipe: not-runnable — source excerpt, the signature is elided with (...) -->
```python
# From occupier.py:174-296
def read_and_modify_file_OCCUPIER(...):
    """
    - Global method line with main_basisset
    - Per-atom NewGTO "metal_basisset" for metals
    - Optional per-atom NewGTO for first coordination sphere
    """
```

**First Coordination Sphere Detection**:
- Uses covalent radii from Pyykkö (2009) or Cordero (2008) datasets
- Bonds identified by: `d(M-X) ≤ scale × (r_cov(M) + r_cov(X))`
- Default scaling factor: 1.20 (configurable)

#### Mathematical Formulation for Spin Projection
When broken-symmetry solutions are obtained, approximate spin projection corrects for spin contamination:

<!-- recipe: not-runnable — formula, not code -->
```
E_projected = E_BS + (E_HS - E_BS) × [S(S+1) - ⟨S²⟩_BS] / [⟨S²⟩_HS - ⟨S²⟩_BS]
```

Where:
- E_BS: Broken-symmetry energy
- E_HS: High-spin energy
- S: Target spin quantum number
- ⟨S²⟩: Expectation value of spin operator

### 4. Relativity Treatment

Relativistic effects are applied when a 4d, 5d, 4f or 5f metal is present
(alone or next to a 3d metal); metal-free and 3d-only systems run without a
Hamiltonian.

**Available Hamiltonians** (every scalar-relativistic one of ORCA 6.1.1):
- **ZORA**: Zeroth-order regular approximation (template default), with the ZORA-recontracted def2 and SARC bases.
- **IORA**: Infinite-order regular approximation; ORCA has no IORA-contracted bases, so the ZORA families are used.
- **DKH** (= DKH2) and **DKH1**: Douglas-Kroll-Hess to second / first order, with the DKH-recontracted def2 and SARC bases.
- **X2C** and **DLU-X2C**: Exact two-component, ORCA's recommended Hamiltonian (analytic gradients), with the x2c-*all bases and x2c/J; DLU-X2C uses the diagonal local approximation to the decoupling.
- **none**: def2 bases with the small-core def2-ECP on Rb-Rn.

Bases a CONTROL leaves at the template follow the Hamiltonian; spin-orbit
coupling is refused while any atom carries an ECP. The user manual
(*Relativistic treatment*) lists what is refused and why.

### 5. Solvent Effects

Implicit solvation is handled through ORCA's continuum models:

```python
# From config.py:142-161
def get_E_ref(config):
    """Reference electrode potentials (V vs SHE)"""
    solvent_E_ref = {
        "dmf": 4.795, "dcm": 4.805, "acetonitrile": 4.745,
        "thf": 4.905, "dmso": 4.780, "acetone": 4.825
    }
```

**Implementation**:
- CPCM (Conductor-like Polarizable Continuum Model) default
- SMD (Solvation Model based on Density) available
- Solvent-specific reference electrode potentials for redox calculations

### 6. Geometry Optimization and Conformational Search

DELFIN integrates with xTB and CREST for pre-optimization and conformational analysis:

<!-- recipe: not-runnable — source excerpt, the signature is elided with (...) -->
```python
# From xtb_crest.py:23-64
def XTB(multiplicity, charge, config):
    """Semi-empirical geometry optimization with xTB"""

def run_crest_workflow(...):
    """Conformational search with CREST"""
```

**Workflow**:
1. **XTB pre-optimization**: Fast geometry optimization using GFNn-xTB methods
2. **GOAT/CREST conformational search**: Systematic exploration of conformational space
3. **DFT refinement**: High-level optimization of selected conformers

### 7. Energy Extraction and Analysis

DELFIN implements robust energy parsing from ORCA output files:

```python
# From energies.py:30-51
def find_gibbs_energy(filename):
    """Extract Gibbs free energy from ORCA output"""

def find_electronic_energy(filename):
    """Extract final single point energy"""
```

**Energy Types**:
- **Electronic energy**: SCF convergence energy
- **Gibbs free energy**: Thermodynamically corrected energy (when frequencies calculated)
- **Zero-point energy**: Vibrational zero-point correction

### 8. Excited State Calculations

For photochemical applications, DELFIN supports time-dependent DFT calculations:

```python
# From energies.py:99-137
def find_state1_mit_SOC(filename):
    """Extract S1 state energy with spin-orbit coupling"""

def check_and_execute_SOC(filename, config):
    """Handle SOC-corrected excited states"""
```

**Features**:
- TD-DFT for singlet and triplet excited states
- Spin-orbit coupling corrections (optional)
- Emission spectra calculations from optimized excited states

## Validation and Quality Control

### 1. Convergence Criteria

- SCF convergence: Configurable maximum iterations (default: 125)
- Geometry optimization: ORCA default criteria
- Frequency calculations: Analytical Hessian when available

### 2. Error Handling

- Automatic detection of calculation failures
- Wavefunction passing between related calculations
- Recalculation mode for incomplete jobs

### 3. Output Validation

- Systematic checking for "ORCA TERMINATED NORMALLY" in output files
- Energy extraction with error handling for malformed outputs
- Logging of calculation progress and issues

## Implementation Details

### 1. File Management

DELFIN maintains organized directory structures:
- Input files: `input.txt`, `input2.txt`, etc.
- ORCA inputs: `.inp` files with systematic naming
- Results: `DELFIN.txt` and `OCCUPIER.txt` summary reports

### 2. Parallel Processing and Global Resource Management

DELFIN implements sophisticated multi-level parallelization with a **global job manager singleton** to ensure consistent resource allocation across all computational workflows:

#### Global Job Manager Architecture
- **Singleton pattern**: A single `GlobalJobManager` instance coordinates all workflows throughout execution
- **Centralized PAL management**: CPU cores (`PAL`) are read once from `CONTROL.txt` at startup and managed globally
- **Thread-safe coordination**: All parallel workflows coordinate through a shared `DynamicCorePool` with proper locking
- **Subprocess coordination**: the pipeline's OCCUPIER and ESD adapters start the engine as a subprocess with the parent's environment; the child takes `PAL` from its folder's CONTROL.txt (OCCUPIER builds its own job manager from it), so its cores are not counted against the parent's pool
- **No double allocation**: When oxidation and reduction workflows run in parallel, cores are automatically split (e.g., PAL=12 → 6 cores per workflow)

#### Dynamic Core Pool Management
- **Intelligent resource allocation**: Dynamic distribution of CPU cores across concurrent jobs through the global pool
- **Memory-aware scheduling**: Jobs allocated based on both core and memory requirements
- **Priority-based execution**: High-priority jobs receive preferential resource allocation
- **Automatic PAL splitting**: When `parallel_workflows = yes` and both ox/red workflows are configured, PAL is divided between workflows
- **Sequential mode**: When `parallel_workflows = no`, each workflow uses the full PAL sequentially

#### Workflow-Level Parallelization
- **Oxidation/Reduction workflows**: Independent execution of redox workflows with automatic core splitting
- **OCCUPIER FoB parallelization**: Multiple Fragments of Bulk (FoB) calculations executed simultaneously within allocated resources
- **Dependency-aware scheduling**: Jobs with dependencies scheduled appropriately to maximize throughput
- **Thread-safe file operations**: `thread_safe_helpers.py` ensures proper handling of CONTROL.txt updates and geometry files

#### ORCA Integration
- **PAL process management**: Configurable number of CPU cores per ORCA calculation (`PAL` parameter)
- **PAL enforcement**: ORCA jobs scheduled through the job manager receive their `%pal` from the pool allocation; ORCA jobs started directly (`delfin run_orca`, the Fukui and pKa commands, the dashboard submit tab) use the `%pal` of their own input
- **Memory optimization**: Per-job memory allocation (`maxcore` specification)
- **Cluster environment detection**: Automatic resource detection on SLURM/PBS/LSF systems via `cluster_utils.py`

#### Implementation Details
- **Main process**: Initializes global manager with full PAL from CONTROL.txt
- **Parallel execution**: when oxidation and reduction steps are both configured and `parallel_workflows` is not `disable`, the OCCUPIER engine targets `max(2, PAL // 2)` cores per workflow
- **CONTROL.txt propagation**: each OCCUPIER subfolder receives a copy of CONTROL.txt with `input_file` and `charge` updated; `PAL` is not rewritten there, and the per-job core count reaches ORCA through the `%pal` block of each input
- **Environment bootstrap**: `bootstrap_global_manager_from_env` can initialise a child's job manager from a `DELFIN_CHILD_GLOBAL_MANAGER` JSON payload, but the only helper that writes that payload (`thread_safe_helpers._run_occupier_in_directory`) has no caller

Within one DELFIN process, a job from the global pool starts only when its minimum core count fits the free cores, so the pool's allocation stays within PAL. The bound is per process and has gaps: a separate DELFIN process (a dashboard job, an engine subprocess started by a pipeline adapter) builds its own pool from its own PAL, and a nested workflow inside a running pool job uses a local pool that does not check the sum of its jobs' cores against the parent job's share. The CO2 coordinator's parallel orientation scan is an exception: each of its workers runs an ORCA job with PAL cores, and the number of workers (`max_workers`, 4 in the generated CO2 control file, otherwise `cpu_count // PAL`) is capped by the machine's core count, not by PAL.

### 3. Reproducibility

- Complete parameter logging in output files
- Systematic file naming conventions
- Configuration file preservation

## Performance and Validation

### Benchmark Performance

The repository holds four benchmark sets of calculated against experimental
potentials, each as a raw `<SET>.csv` (with an `<SET>_adjusted.csv` beside it) under `examples/DELFIN_Paper_Calcualtions/statistics/<SET>/`
(QCPAS, OROP, OMROP, PPRPP; 623 ground-state points with both values). Every
number in this section is recomputed from those files by

`python scripts/redox_benchmark_stats.py --markdown`

and `tests/test_the_redox_benchmark_numbers_are_the_csv_ones.py` fails when the
table below and the script's output differ. Potentials are in V; errors are
calculated minus experimental.

How the points are counted and treated:

- **Raw**: every row with both a calculated and an experimental value; nothing
  removed, no offset. Rows with an experimental value but no calculated one are
  not counted. OROP contributes one point per compound (the oxidation pair if
  complete, otherwise the reduction pair).
- **Treated** (the protocol of `calc_combined_stats.py` next to the data): per
  set, the 5 points with the largest absolute error are removed, and the mean
  signed error of the remaining points is subtracted from every calculated value.
  The offset is fitted on the same points it is evaluated on, so MD is 0 by
  construction and the treated MAE is not an out-of-sample error.
- **Pooled**: the four sets concatenated. The treated pooled row combines four
  separately shifted sets; it is not the error of one protocol.

<!-- redox-stats:begin -->
| Set | N raw | MAE raw (V) | MD raw (V) | RMSE raw (V) | max abs. error raw (V) | R² raw | N treated | offset removed (V) | MAE treated (V) | R² treated |
|---|---|---|---|---|---|---|---|---|---|---|
| QCPAS | 253 | 0.180 | -0.107 | 0.240 | 0.86 | 0.91 | 248 | -0.100 | 0.144 | 0.94 |
| OROP | 192 | 0.250 | -0.047 | 0.405 | 2.64 | 0.93 | 187 | -0.032 | 0.214 | 0.96 |
| OMROP | 119 | 0.470 | -0.240 | 0.629 | 2.31 | 0.61 | 114 | -0.203 | 0.384 | 0.76 |
| PPRPP (E_red) | 59 | 0.083 | +0.046 | 0.113 | 0.36 | 0.93 | 54 | +0.043 | 0.054 | 0.97 |
| Pooled | 623 | 0.248 | -0.100 | 0.388 | 2.64 | 0.93 | 603 | per set | 0.203 | 0.96 |

Pooled raw MAE, 95 % bootstrap interval (2000 resamples, seed 0): 0.225 to 0.272 V.

| PPRPP column | N raw | MAE raw | R² raw | N treated | MAE treated | R² treated |
|---|---|---|---|---|---|---|
| PPRPP E_ox | 59 | 0.114 | 0.86 | 54 | 0.093 | 0.90 |
| PPRPP E_00 | 59 | 0.102 | 0.53 | 54 | 0.069 | 0.72 |
| PPRPP E_red* | 59 | 0.123 | 0.76 | 54 | 0.089 | 0.89 |
| PPRPP E_ox* | 59 | 0.159 | 0.80 | 54 | 0.133 | 0.87 |
<!-- redox-stats:end -->

MAE values in the second table are in eV for E_00 and in V otherwise. The raw
MAE is the error of the protocol as it was run on these sets; the treated MAE
describes the scatter after a per-set constant shift. No train/holdout split
exists for these sets.

#### Computational Efficiency
- **Global optimization**: GOAT/CREST integration for robust geometry prediction
- **Parallel execution**: Multi-level parallelization for oxidation/reduction workflows
- **Automated workflows**: Minimal user intervention required

### Accuracy Comparison
No comparison against manual DFT calculations or other tools is part of the
repository's data, so none is claimed here.

## Computational Parameters and Convergence Criteria

### OCCUPIER Selection Parameters
- **Tolerance threshold**: `occupier_epsilon = 5e-4` (default tolerance on occupations for the tolerance selection method)
- **Maximum iterations**: `maxiter_occupier = 125`
- **Numerical precision**: `occupier_precision = 3` (default; integer 0-10, digits used by the rounding and truncation methods)
- **Selection method**: `tolerance | truncation | rounding`

### State Selection Criteria
- **Clean override window**: `clean_override_window_h = 0.002` Hartree (a user-specified configuration is preferred over the winner within this energy gap)
- **Quality improvement threshold**: `clean_quality_improvement = 0.05` (a fraction, not an energy: how much lower a candidate's occupation deviation must be to replace the winner)
- **Bias window**: `energy_bias_window_h = 0.001` Hartree (energy bias tolerance)
- **Spin contamination tolerance**: System-dependent ⟨S²⟩ analysis

### ORCA Convergence Settings
- **SCF convergence**: Default ORCA criteria with configurable `maxiter`
- **Geometry optimization**: Standard BFGS with automatic coordinate propagation
- **Frequency calculations**: Analytical Hessian when available

### Grid and Numerical Settings
- **DFT integration grid**: DELFIN writes no grid keyword, so ORCA's default grid applies (DefGrid2 in ORCA 6)
- **RI approximation**: RIJCOSX with def2/J or SARC/J auxiliary sets
- **Memory allocation**: `maxcore` parameter (auto-detected or user-specified)

### 9. Broken-Symmetry DFT and Electronic Structure Analysis

#### Theoretical Background
DELFIN employs broken-symmetry (BS) DFT to describe systems with antiferromagnetic coupling, particularly relevant for transition metal complexes with non-innocent ligands. This approach addresses the challenge of modeling systems where unpaired electrons are coupled between metal centers and ligand π* orbitals.

#### Spin Contamination and State Selection
- **Spin contamination analysis**: Uses ⟨S²⟩ deviations from ideal values to identify appropriate electronic descriptions
- **State ranking**: Based on electronic energies (or Gibbs free energies) with spin-contamination diagnostics as tie-breakers
- **Approximate spin projection**: When BS-DFT is used, projected energies correct for spin contamination effects

#### Exchange-Correlation Functional Selection
Recent benchmarks identify optimal functionals for spin-state energetics:
- **PBE0**: Robust hybrid functional for transition metal spin states
- **TPSSh**: Alternative hybrid showing good performance for spin-crossover systems
- **r²SCAN**: Semilocal meta-GGA with excellent spin-state accuracy

### 10. Time-Dependent DFT for Excited States

For closed-shell species, DELFIN computes S₁/T₁ optimizations and E₀₀ transition energies:

#### S₁ State Optimization
- **Method**: TD-DFT with `TDDFT_nroots` roots (15 by default)
- **State tracking**: the `FollowIRoot` option (`TDDFT_followiroot=true` by default) follows the target state by overlap when roots reorder during the optimisation
- **Vertical transitions**: Absorption/emission spectra calculated from optimized geometries

#### Spin-Orbit Coupling
- **Optional SOC corrections**: Account for relativistic effects in excited states
- **Implementation**: Perturbative treatment of spin-orbit coupling for improved accuracy

## Error Analysis and Quality Control

### Systematic Error Sources
- **Functional dependence**: Choice of exchange-correlation functional affects spin-state energetics
- **Basis set incompleteness**: Finite basis set effects on energy differences
- **Solvation model limitations**: Continuum models vs. explicit solvation effects
- **Conformational sampling**: Global optimization may not capture all relevant minima

### Statistical Error Analysis
- **Energy precision**: set by the SCF and geometry convergence criteria of the ORCA input; not measured as a separate quantity here
- **Spin contamination**: ⟨S²⟩ deviations monitored for broken-symmetry states
- **Geometry optimization**: RMS gradient convergence to 10⁻⁴ Hartree/Bohr

### Quality Metrics
- **State assignment confidence**: Based on energy gaps and spin contamination analysis
- **Wavefunction stability**: no general SCF stability analysis is run. One case is detected: a collapsed TD-DFT root (an excitation energy near zero or negative), the signature of a triplet instability of a closed-shell reference under full TD-DFT; with `enable_auto_recovery=yes` (the template default) the job is retried with the Tamm-Dancoff approximation (`tda true`)
- **Convergence monitoring**: Systematic tracking of SCF and geometry convergence

### Error Propagation
- **Redox potential uncertainty**: an error of 1 mEh in a Gibbs energy difference moves a 1-electron potential by 0.027 V; no propagated uncertainty is reported per potential
- **Temperature effects**: Entropy contributions affect Gibbs free energy differences
- **Reference electrode**: Solvent-specific E_ref uncertainties

## Scope and Limitations

### System Requirements
- **Software dependencies**: ORCA 6.1.1+, optional xTB 6.7.1+ and CREST 3.0.2
- **Operating systems**: Linux and macOS; started directly on Windows (not in WSL), the calculation commands run, while the agent and the dashboard refuse to start

### Methodological Scope
- **Redox steps**: Up to 3 sequential oxidation/reduction steps
- **Spin multiplicities**: Automatic detection from singlet to high-spin states
- **System types**: Closed-shell and open-shell molecules, transition metal complexes
- **Solvents**: Implicit solvation (CPCM/SMD), optional explicit solvation

### Current Limitations
- **System size**: Practical limit ~500 atoms for routine calculations
- **Heavy atoms**: Requires appropriate relativistic treatment (4d/5d metals)
- **Strongly correlated systems**: Single-reference DFT may be insufficient
- **Dynamic effects**: Static calculations do not capture dynamic solvation

### Accuracy Expectations
- **Ground-state redox potentials**: raw MAE 0.083-0.470 V per set and 0.248 V pooled (N = 623); see the table under *Benchmark Performance* for N, treatment and interval.
- **E₀₀ and excited-state redox potentials**: PPRPP only (N = 59 raw), raw MAE 0.102 eV for E₀₀ and 0.123-0.159 V for E_red* and E_ox*; same table.
- **Spin-state assignment** and **geometry accuracy**: no reference set is in the repository, so no success rate or RMSD is stated.

### Best Practice Recommendations
- **Input preparation**: Use reasonable starting geometries, validate with XRD when available
- **Functional selection**: PBE0-D4 recommended for most systems, test alternatives for spin-crossover
- **Basis sets**: Default selection adequate for most cases, consider larger sets for accuracy-critical applications
- **Convergence**: Monitor SCF and geometry convergence, increase iterations if needed

## References

The methodology implemented in DELFIN builds upon established computational chemistry protocols and leverages the capabilities of:

### Core Software Components
- **ORCA**: Neese, F. et al. *J. Chem. Phys.* **152**, 224108 (2020). doi:10.1063/5.0004608
- **xTB methods**: Bannwarth, C. et al. *WIREs Comput. Mol. Sci.* **11**, e1493 (2021). doi:10.1002/wcms.1493
- **CREST**: Pracht, P. et al. *J. Chem. Phys.* **160**, 114110 (2024). doi:10.1063/5.0197592

### Theoretical Foundations
- **DFT Framework**: Kohn, W. & Sham, L. J. *Phys. Rev.* **140**, A1133 (1965). doi:10.1103/PhysRev.140.A1133
- **Broken-Symmetry DFT**: Noodleman, L. *J. Chem. Phys.* **74**, 5737 (1981). doi:10.1063/1.440939
- **Redox Potential Calculations**: Marenich, A. V. et al. *Phys. Chem. Chem. Phys.* **16**, 15068 (2014). doi:10.1039/c4cp01572j
- **Spin-State Energetics**: Radoń, M. et al. *Chem. Sci.* **15**, 20189 (2024). doi:10.1039/d4sc04903d
- **PBE0 Functional**: Adamo, C. & Barone, V. *J. Chem. Phys.* **110**, 6158 (1999). doi:10.1063/1.478522
- **ZORA Relativistic Method**: van Lenthe, E. et al. *J. Chem. Phys.* **99**, 4597 (1993). doi:10.1063/1.466059
- **IORA**: Dyall, K. G. & van Lenthe, E. *J. Chem. Phys.* **111**, 1366 (1999). doi:10.1063/1.479395
- **DKH**: Hess, B. A. *Phys. Rev. A* **33**, 3742 (1986). doi:10.1103/PhysRevA.33.3742
- **X2C**: Kutzelnigg, W. & Liu, W. *J. Chem. Phys.* **123**, 241102 (2005). doi:10.1063/1.2137315
- **DLU-X2C**: Peng, D. & Reiher, M. *J. Chem. Phys.* **136**, 244108 (2012). doi:10.1063/1.4729788
- **x2c bases**: Pollak, P. & Weigend, F. *J. Chem. Theory Comput.* **13**, 3696 (2017). doi:10.1021/acs.jctc.7b00593
- **TD-DFT**: Petrenko, T. et al. *J. Chem. Phys.* **134**, 054116 (2011). doi:10.1063/1.3533441

### Solvation Models
- **CPCM**: Garcia-Ratés, M. & Neese, F. *J. Comput. Chem.* **41**, 922 (2020). doi:10.1002/jcc.26139
- **SMD**: Marenich, A. V. et al. *J. Phys. Chem. B* **113**, 6378 (2009). doi:10.1021/jp810292n

The specific implementation details for transition metal basis set policies, relativistic corrections, automated spin-state assignment, and parallel processing represent novel automation approaches developed for this software package.
