# delfin/define.py
# -*- coding: utf-8 -*-
import re
from pathlib import Path

from delfin.common.logging import get_logger
from delfin.common.paths import resolve_path

logger = get_logger(__name__)

TEMPLATE = """input_file=input.txt
NAME=
SMILES=
charge=[CHARGE]
------------------------------------------------------
Solvation:
----------
implicit_solvation_model=CPCM
solvent=[SOLVENT]
XTB_SOLVATOR=no
number_explicit_solv_molecules=2
------------------------------------------------------
SMILES conversion:
----------
smiles_converter=[QUICK|NORMAL|MANTA|ARCHITECTOR|MOLSIMPLIFY|MACE|RXEMBED|MOLASSEMBLER|METALLOGEN|MECOBI]
------------------------------------------------------
Global geometry optimisation:
----------
xTB_method=XTB2
XTB_preOPT=no
global_optimizer=[none|GOAT|CREST]
global_opt_method=[xtb|mlip:aimnet2|mlip:orb|mlip:mace|mlip:uma]
global_opt_mlip_model=
global_opt_time_limit=
multiplicity_global_opt=
------------------------------------------------------
Imaginary mode elimination:
----------
IMAG=yes
IMAG_scope=all
IMAG_option=2
allow_imaginary_freq=-50
IMAG_sp_energy_window=1e-5
IMAG_optimize_candidates=no
IMAG_max_rounds=2
------------------------------------------------------
Redox steps:
------------------
method=[classic|manually|OCCUPIER]
calc_initial=yes
oxidation_steps=
reduction_steps=
calc_potential_method=2
E_ref=
---------------------------------
MANUALLY:
----------
multiplicity_0=
BrokenSym_0=
multiplicity_ox1=
BrokenSym_ox1=
multiplicity_ox2=
BrokenSym_ox2=
multiplicity_ox3=
BrokenSym_ox3=
multiplicity_red1=
BrokenSym_red1=
multiplicity_red2=
BrokenSym_red2=
multiplicity_red3=
BrokenSym_red3=
---------------------------------
OCCUPIER-Settings:
----------
OCCUPIER_method=auto
OWN_TREE_PURE_WINDOW=3
OWN_progressive_from=no
fob_equal_weights=yes
OCCUPIER_compare=FSPE
occupier_selection=tolerance
occupier_precision=3
occupier_epsilon=5e-4
clean_override_window_h=0.002
clean_quality_improvement=0.05
clean_quality_good=0.05
maxiter_occupier=125
geom_opt_OCCUPIER=OPT
pass_wavefunction=no
approximate_spin_projection_APMethod=2
---------------------------------
OCCUPIER_sequence_profiles:
-3,-2,-1,0,+1,+2,+3=[
even electron number:
even_seq = [
  {"index": 1, "m": 1, "BS": "",    "from": 0},
  {"index": 2, "m": 1, "BS": "1,1", "from": 1},
  {"index": 3, "m": 1, "BS": "2,2", "from": 2},
  {"index": 4, "m": 3, "BS": "",    "from": 1},
  {"index": 5, "m": 3, "BS": "3,1", "from": 4},
  {"index": 6, "m": 3, "BS": "4,2", "from": 5},
  {"index": 7, "m": 5, "BS": "",    "from": 4}
]
---------------------------------
odd electron number:
odd_seq = [
  {"index": 1, "m": 2, "BS": "",    "from": 0},
  {"index": 2, "m": 2, "BS": "2,1", "from": 1},
  {"index": 3, "m": 2, "BS": "3,2", "from": 2},
  {"index": 4, "m": 4, "BS": "",    "from": 1},
  {"index": 5, "m": 4, "BS": "4,1", "from": 4},
  {"index": 6, "m": 4, "BS": "5,2", "from": 5},
  {"index": 7, "m": 6, "BS": "",    "from": 4}
]
]
---------------------------------
ORCA base overrides (optional):
----------
keyword:basename=[]
additions:basename=[]
---------------------------------
calc_prop_of_interest=no
properties_of_interest=IP,EA
reorganisation_energy=lambda_p,lambda_m
------------------------------------------------------
ESD module (excited state dynamics):
------------------
ESD_modul=no
ESD_modus=[TDDFT|deltaSCF|hybrid1]
ESD_T1_opt=[uks|tddft]
ESD_frequency=yes
states=[S1,T1,S2,T2]
ISCs=[S1>T1,T1>S1]
ICs=[S1>S0]
emission_rates=[f,p]
phosp_IROOT=1,2,3
phosp_keywords=
fluor_keywords=
TROOTSSL=-1,0,1
addition_S0=
DOHT=TRUE
ESD_LINES=LORENTZ
ESD_LINEW=50
ESD_INLINEW=250
ESD_NPOINTS=auto
ESD_MAXTIME=auto
hybrid1_geom_MaxIter=60
---------------------------------
Electrical Properties:
----------
elprop_Dipole=no
elprop_Quadrupole=no
elprop_Hyperpol=no
elprop_Polar=no
elprop_PolarVelocity=no
elprop_PolarDipQuad=no
elprop_PolarQuadQuad=no
---------------------------------
deltaSCF Settings:
----------
deltaSCF_DOMOM=true
deltaSCF_PMOM=false
deltaSCF_keepinitialref=true
deltaSCF_SOSCFHESSUP=LSR1
deltaSCF_keywords=FreezeAndRelease
deltaSCF_maxiter=300
deltaSCF_SOSCFConvFactor=500
deltaSCF_SOSCFMaxStep=0.1
---------------------------------
TDDFT Settings:
----------
TDDFT_nroots=15
TDDFT_maxdim=auto
TDDFT_maxiter=500
TDDFT_TDA=TRUE
TDDFT_followiroot=true
TDDFT_SOC=false
TDDFT_additions=
------------------------------------------------------
Level of Theory:
----------
functional=PBE0
disp_corr=D4
ri_jkx=RIJCOSX
relativity=ZORA
aux_jk=def2/J
aux_jk_rel=SARC/J
main_basisset=def2-SVP
main_basisset_rel=ZORA-def2-SVP
metal_basisset=def2-TZVP
metal_basisset_rel=SARC-ZORA-TZVP
first_coordination_sphere_metal_basisset=no
first_coordination_sphere_scale=1.3
geom_opt=OPT
freq_type=FREQ
initial_guess=PModel
temperature=298.15
maxiter=125
qmmm_option=QM/PBEH-3c
------------------------------------------------------
Prints:
----------
print_MOs=no
print_Loewdin_population_analysis=no
------------------------------------------------------
Resource Settings:
----------
PAL=48
maxcore=4500
parallel_workflows=yes
pal_jobs=4
orca_parallel_strategy=auto
enable_job_timeouts=no
job_timeout_hours=36
opt_timeout_hours=14
frequency_timeout_hours=36
sp_timeout_hours=3
------------------------------------------------------
Automatic Error Recovery & Retry:
----------
enable_auto_recovery=yes
max_recovery_attempts=3
enable_adaptive_parallelism=yes
enable_performance_metrics=yes
------------------------------------------------------
MANTA_settings:
----------
MANTA_QUALITY=extreme
MANTA_SEEDS=
MANTA_NUM_CONFS=
MANTA_CONSTRUCTION=champion
MANTA_MAX_ISOMERS=0
MANTA_BINDING_MODES=yes
MANTA_HAPTO=auto
MANTA_UFF=yes
MANTA_DETERMINISTIC=yes
MANTA_ENV=
----------
MANTA_CLEAN_GATE=yes
MANTA_TOPOLOGY_GATE=yes
MANTA_DEDUP=yes
----------
MANTA_SCREEN=
MANTA_SCREEN_ABOVE=30
MANTA_SCREEN_KEEP=all
MANTA_OPT=xtb
MANTA_OPT_METHOD=
MANTA_MULTIPLICITIES=auto
MANTA_REFINE=goat
MANTA_REFINE_TOPK=0
MANTA_RMSD_CUTOFF=0.3
MANTA_ENERGY_WINDOW=25.0
MANTA_PARALLEL_JOBS=auto
MANTA_TIME_BUDGET=3600
------------------------------------------------------
Thermodynamics:
----------
thermodynamics=no
thermodynamics_mode=[auto|reaction]
thermodynamics_reaction=a*{SMILES}+b*{SMILES}...>>>c*{SMILES}+d*{SMILES}...
n_explicit_solvent=6
logK_exp=
thdy_smiles_converter=[QUICK|NORMAL|MANTA|ARCHITECTOR|MOLSIMPLIFY|MACE|RXEMBED|MOLASSEMBLER|METALLOGEN|MECOBI]
thdy_preopt=[none|xtb|crest|goat]
"""

NEW_TEMPLATE = """input_file=input.txt
NAME=
SMILES=
charge=[CHARGE]
------------------------------------------------------
Solvation:
----------
implicit_solvation_model=CPCM
solvent=[SOLVENT]
------------------------------------------------------
1) Structure: SMILES -> 3D frames
----------
PRESET=STANDARD
smiles_converter=[AUTO|BEST|MANTA|RXEMBED|MOLASSEMBLER|ARCHITECTOR|MOLSIMPLIFY|MACE|METALLOGEN|MECOBI|QUICK|NORMAL]
------------------------------------------------------
2) WEDDELL: the judge picks the frames
----------
SELECTION=[WEDDELL|NONE]
SELECTION_SCOPE=[ISOMERS_CONFORMERS|ONE|BEST_ISOMER|ALL_ISOMERS]
SELECTION_TOP_K=
SELECTION_CONFORMERS_PER_ISOMER=
------------------------------------------------------
3) GUPPY: xTB on the picked frames
----------
GUPPY_METHOD=[XTB2|GXTB|XTB1|XTB0|XTBFF|none]
GUPPY_OPT=[held_shell|free|none]
GUPPY_KEEP=
------------------------------------------------------
4) Global optimisation of the winner -> start.txt
----------
global_optimizer=[none|GOAT|CREST]
global_opt_method=[XTB2|GXTB|XTB1|XTB0|XTBFF|mlip:aimnet2|mlip:orb|mlip:mace|mlip:uma]
------------------------------------------------------
5) Calculation
------------------
method=[classic|manually|OCCUPIER]
oxidation_steps=
reduction_steps=
calc_potential_method=2
E_ref=
---------------------------------
MANUALLY:
----------
multiplicity_0=
BrokenSym_0=
multiplicity_ox1=
BrokenSym_ox1=
multiplicity_ox2=
BrokenSym_ox2=
multiplicity_ox3=
BrokenSym_ox3=
multiplicity_red1=
BrokenSym_red1=
multiplicity_red2=
BrokenSym_red2=
multiplicity_red3=
BrokenSym_red3=
---------------------------------
OCCUPIER-Settings:
----------
OCCUPIER_candidates=[auto|custom|dcount|dcount_all]
OWN_TREE_PURE_WINDOW=3
OWN_progressive_from=no
fob_equal_weights=yes
OCCUPIER_compare=FSPE
occupier_selection=tolerance
occupier_precision=3
occupier_epsilon=5e-4
clean_override_window_h=0.002
clean_quality_improvement=0.05
clean_quality_good=0.05
maxiter_occupier=125
geom_opt_OCCUPIER=OPT
pass_wavefunction=no
approximate_spin_projection_APMethod=2
---------------------------------
OCCUPIER_sequence_profiles:
-3,-2,-1,0,+1,+2,+3=[
even electron number:
even_seq = [
  {"index": 1, "m": 1, "BS": "",    "from": 0},
  {"index": 2, "m": 1, "BS": "1,1", "from": 1},
  {"index": 3, "m": 1, "BS": "2,2", "from": 2},
  {"index": 4, "m": 3, "BS": "",    "from": 1},
  {"index": 5, "m": 3, "BS": "3,1", "from": 4},
  {"index": 6, "m": 3, "BS": "4,2", "from": 5},
  {"index": 7, "m": 5, "BS": "",    "from": 4}
]
---------------------------------
odd electron number:
odd_seq = [
  {"index": 1, "m": 2, "BS": "",    "from": 0},
  {"index": 2, "m": 2, "BS": "2,1", "from": 1},
  {"index": 3, "m": 2, "BS": "3,2", "from": 2},
  {"index": 4, "m": 4, "BS": "",    "from": 1},
  {"index": 5, "m": 4, "BS": "4,1", "from": 4},
  {"index": 6, "m": 4, "BS": "5,2", "from": 5},
  {"index": 7, "m": 6, "BS": "",    "from": 4}
]
]
---------------------------------
ORCA base overrides (optional):
----------
keyword:basename=[]
additions:basename=[]
---------------------------------
calc_prop_of_interest=no
properties_of_interest=IP,EA
reorganisation_energy=lambda_p,lambda_m
------------------------------------------------------
ESD module (excited state dynamics):
------------------
ESD_modul=no
ESD_modus=[TDDFT|deltaSCF|hybrid1]
ESD_T1_opt=[uks|tddft]
ESD_frequency=yes
states=[S1,T1,S2,T2]
ISCs=[S1>T1,T1>S1]
ICs=[S1>S0]
emission_rates=[f,p]
phosp_IROOT=1,2,3
phosp_keywords=
fluor_keywords=
TROOTSSL=-1,0,1
addition_S0=
DOHT=TRUE
ESD_LINES=LORENTZ
ESD_LINEW=50
ESD_INLINEW=250
ESD_NPOINTS=auto
ESD_MAXTIME=auto
hybrid1_geom_MaxIter=60
---------------------------------
Electrical Properties:
----------
elprop_Dipole=no
elprop_Quadrupole=no
elprop_Hyperpol=no
elprop_Polar=no
elprop_PolarVelocity=no
elprop_PolarDipQuad=no
elprop_PolarQuadQuad=no
---------------------------------
deltaSCF Settings:
----------
deltaSCF_DOMOM=true
deltaSCF_PMOM=false
deltaSCF_keepinitialref=true
deltaSCF_SOSCFHESSUP=LSR1
deltaSCF_keywords=FreezeAndRelease
deltaSCF_maxiter=300
deltaSCF_SOSCFConvFactor=500
deltaSCF_SOSCFMaxStep=0.1
---------------------------------
TDDFT Settings:
----------
TDDFT_nroots=15
TDDFT_maxdim=auto
TDDFT_maxiter=500
TDDFT_TDA=TRUE
TDDFT_followiroot=true
TDDFT_SOC=false
TDDFT_additions=
------------------------------------------------------
Level of Theory:
----------
functional=PBE0
disp_corr=D4
ri_jkx=RIJCOSX
relativity=ZORA
aux_jk=def2/J
aux_jk_rel=SARC/J
main_basisset=def2-SVP
main_basisset_rel=ZORA-def2-SVP
metal_basisset=def2-TZVP
metal_basisset_rel=SARC-ZORA-TZVP
first_coordination_sphere_metal_basisset=no
first_coordination_sphere_scale=1.3
geom_opt=OPT
freq_type=FREQ
initial_guess=PModel
temperature=298.15
maxiter=125
qmmm_option=QM/PBEH-3c
------------------------------------------------------
Prints:
----------
print_MOs=no
print_Loewdin_population_analysis=no
------------------------------------------------------
Resource Settings:
----------
PAL=48
maxcore=4500
parallel_workflows=yes
pal_jobs=4
orca_parallel_strategy=auto
enable_job_timeouts=no
job_timeout_hours=36
opt_timeout_hours=14
frequency_timeout_hours=36
sp_timeout_hours=3
------------------------------------------------------
Automatic Error Recovery & Retry:
----------
enable_auto_recovery=yes
max_recovery_attempts=3
enable_adaptive_parallelism=yes
enable_performance_metrics=yes
------------------------------------------------------
Thermodynamics:
----------
thermodynamics=no
thermodynamics_mode=[auto|reaction]
thermodynamics_reaction=a*{SMILES}+b*{SMILES}...>>>c*{SMILES}+d*{SMILES}...
n_explicit_solvent=6
logK_exp=
thdy_smiles_converter=[NORMAL|QUICK|MANTA|ARCHITECTOR|MOLSIMPLIFY|MACE|RXEMBED|MOLASSEMBLER|METALLOGEN|MECOBI]
thdy_preopt=[xtb|none|crest|goat]
"""

#: NEW_TEMPLATE_READY: the maintainers' switch.  True since 23.12.2026: the
#: approved new CONTROL head is the text of `delfin --define`, the dashboard
#: Submit tab and every derived default.  False would bring back the head
#: shipped before.  Tests run BOTH templates either way.
NEW_TEMPLATE_READY = True

#: The CONTROL head shipped until 23.12.2026, byte for byte.  Every CONTROL
#: file written from it must keep loading and running the path it ran then
#: (no PRESET, no funnel unless its own converter asks for one).  So it stays
#: the source of the defaults for every key a CONTROL file does not write
#: (delfin.config.CONTROL_TEMPLATE), whatever NEW_TEMPLATE_READY says: a
#: missing key means what it always meant.  Defaults from the new head would
#: hand every old file PRESET=STANDARD with its preset fills -- the funnel and
#: new MANTA_* values.  A file from the new head writes its PRESET, SELECTION
#: and GUPPY lines itself, and PRESET fills what it leaves open.
OLD_TEMPLATE = TEMPLATE

TEMPLATE = NEW_TEMPLATE if NEW_TEMPLATE_READY else OLD_TEMPLATE

# ---------------------------------------------------------------------------
# Small CONTROL templates: one for each Submit-tab calculation that is not
# the DELFIN workflow.
#
# Each holds the keys its run reads and nothing else, grouped the way the
# run uses them (docs/CALC_TYPES_MAP.md, section 0, names the readers).  A
# key a template leaves out is one its run never reads; the value a
# template writes is the big template's, so a job sent from a small template
# writes the same ORCA and xTB inputs and asks for the same resources as
# one sent from the big template
# (tests/test_each_calculation_template_holds_what_its_run_reads.py).
#
# hyperpol_xTB and tadf_xTB run from their own block plus start.txt alone:
# method=none, the value cli.py's method gate reads to skip
# OCCUPIER/classic/manually (method_lower in {'', 'none', 'esd'}).  No
# method phase runs, so no global optimisation either (XTB_GOAT is called
# from the method phases only): their templates carry no step 4.
#
# The blocks stay valid keys in the big templates above: an old CONTROL
# that names hyperpol_xTB=yes next to method=OCCUPIER keeps running the
# same way it always did.
#: The input and the structure steps 1-3 the small templates share,
#: verbatim from NEW_TEMPLATE so a SMILES is built the same way.
_SMALL_TEMPLATE_STRUCTURE = """input_file=input.txt
NAME=
SMILES=
charge=[CHARGE]
------------------------------------------------------
Solvation:
----------
implicit_solvation_model=CPCM
solvent=[SOLVENT]
------------------------------------------------------
1) Structure: SMILES -> 3D frames
----------
PRESET=STANDARD
smiles_converter=[AUTO|BEST|MANTA|RXEMBED|MOLASSEMBLER|ARCHITECTOR|MOLSIMPLIFY|MACE|METALLOGEN|MECOBI|QUICK|NORMAL]
------------------------------------------------------
2) WEDDELL: the judge picks the frames
----------
SELECTION=[WEDDELL|NONE]
SELECTION_SCOPE=[ISOMERS_CONFORMERS|ONE|BEST_ISOMER|ALL_ISOMERS]
SELECTION_TOP_K=
SELECTION_CONFORMERS_PER_ISOMER=
------------------------------------------------------
3) GUPPY: xTB on the picked frames
----------
GUPPY_METHOD=[XTB2|GXTB|XTB1|XTB0|XTBFF|none]
GUPPY_OPT=[held_shell|free|none]
GUPPY_KEEP=
------------------------------------------------------
"""

#: The resources of the two xTB runs. PAL and maxcore name what the submit
#: path runs (RESOURCE_DEFAULTS in delfin/dashboard/submit_form.py: 4 cores
#: / 2000 MB), so the shown CONTROL matches the submitted one; pal_jobs and
#: parallel_workflows size the global job manager that hands the xTB run its
#: cores (pipeline._resolve_pipeline_job_limits).
_XTB_TEMPLATE_RESOURCES = """Resource Settings:
----------
PAL=4
maxcore=2000
parallel_workflows=yes
pal_jobs=4
------------------------------------------------------
"""

#: Step 4 of the two xTB runs: no DFT chain. multiplicity_global_opt is the
#: spin cli.py hands the xTB run (and the structure build reads); empty means
#: the electron count decides.
_XTB_TEMPLATE_CALCULATION = """4) Calculation: xTB only, no DFT chain
------------------
multiplicity_global_opt=
method=none
------------------------------------------------------
"""

#: xTB Hyperpolarizability: the sTD-DFT-xTB run on start.txt.
HYPERPOL_XTB_TEMPLATE = _SMALL_TEMPLATE_STRUCTURE + _XTB_TEMPLATE_CALCULATION + """xTB Hyperpolarizability (sTD-DFT-xTB):
----------
hyperpol_xTB=yes
hyperpol_xTB_xyz=start.txt
hyperpol_xTB_preopt=none
hyperpol_xTB_engine=std2
hyperpol_xTB_bfw=no
hyperpol_xTB_wavelengths=1064,532
hyperpol_xTB_energy_window=15.0
------------------------------------------------------
""" + _XTB_TEMPLATE_RESOURCES

#: xTB TADF screening: the sTDA/sTD-DFT run on start.txt.
TADF_XTB_TEMPLATE = _SMALL_TEMPLATE_STRUCTURE + _XTB_TEMPLATE_CALCULATION + """xTB TADF Screening:
----------
tadf_xTB=yes
tadf_xTB_xyz=start.txt
tadf_xTB_preopt=none
tadf_xTB_excited_method=stda
xTB_method=XTB2
tadf_xTB_bfw=no
tadf_xTB_energy_window=10.0
tadf_xTB_run_t1_opt=yes
------------------------------------------------------
""" + _XTB_TEMPLATE_RESOURCES

#: Global optimisation only: the structure, GOAT (or CREST) on it, and no
#: calculation after it.  Step 5 holds what
#: delfin.dashboard.submit_form.only_global_optimisation writes into every
#: GOAT-only job, so the CONTROL shown is the CONTROL sent; global_optimizer
#: becomes GOAT unless it names CREST.  XTB_preOPT runs before the optimiser
#: and XTB_SOLVATOR after it (pipeline.run_classic_phase).  PAL and maxcore
#: are the entry's resource form (RESOURCE_DEFAULTS: 12 cores / 600 MB).
GOAT_ONLY_TEMPLATE = _SMALL_TEMPLATE_STRUCTURE + """4) Global optimisation of the winner -> start.txt
----------
global_optimizer=[GOAT|CREST]
global_opt_method=[XTB2|GXTB|XTB1|XTB0|XTBFF|mlip:aimnet2|mlip:orb|mlip:mace|mlip:uma]
global_opt_mlip_model=
global_opt_time_limit=
multiplicity_global_opt=
xTB_method=XTB2
XTB_preOPT=no
XTB_SOLVATOR=no
number_explicit_solv_molecules=2
------------------------------------------------------
5) Calculation: none, the run ends after step 4
------------------
method=classic
calc_initial=no
oxidation_steps=
reduction_steps=
ESD_modul=no
calc_prop_of_interest=no
hyperpol_xTB=no
tadf_xTB=no
thermodynamics=no
co2_coordination=off
------------------------------------------------------
Resource Settings:
----------
PAL=12
maxcore=600
parallel_workflows=yes
pal_jobs=4
------------------------------------------------------
"""

#: Fukui indices: three ORCA single points (N, N+1, N-1) on the input
#: geometry -- built and optimised first when the input is a SMILES
#: (delfin/cli_fukui.py).  No DFT chain runs, so method=none.  The
#: reference spin is multiplicity_0, else multiplicity_global_opt (which the
#: pre-optimisation and the structure build read), else the electron count.
#: The level of theory is the big template's, key for key; geom_opt,
#: freq_type and temperature shape the pre-optimisation only.  PAL and
#: maxcore are the entry's resource form (RESOURCE_DEFAULTS: 4 cores /
#: 3000 MB).
FUKUI_TEMPLATE = _SMALL_TEMPLATE_STRUCTURE + """4) Calculation: Fukui indices from three single points (N, N+1, N-1)
------------------
multiplicity_0=
multiplicity_global_opt=
method=none
------------------------------------------------------
Level of Theory:
----------
functional=PBE0
disp_corr=D4
ri_jkx=RIJCOSX
relativity=ZORA
aux_jk=def2/J
aux_jk_rel=SARC/J
main_basisset=def2-SVP
main_basisset_rel=ZORA-def2-SVP
metal_basisset=def2-TZVP
metal_basisset_rel=SARC-ZORA-TZVP
first_coordination_sphere_metal_basisset=no
first_coordination_sphere_scale=1.3
geom_opt=OPT
freq_type=FREQ
initial_guess=PModel
temperature=298.15
maxiter=125
qmmm_option=QM/PBEH-3c
------------------------------------------------------
Prints:
----------
print_MOs=no
print_Loewdin_population_analysis=no
------------------------------------------------------
Resource Settings:
----------
PAL=4
maxcore=3000
------------------------------------------------------
"""

# ---------------------------------------------------------------------------
# What the Submit tab's CONTROL field shows for these four entries: only what
# a person decides there.  At submit the tab completes the field from the
# entry's template above (delfin.dashboard.submit_form.completed_for_the_run):
# every other key the run reads, at the template's value, a field line wins.
# The job's CONTROL.txt is therefore whole and reproducible, and a job sent
# from the untouched field is the job the template sends.
#
# smiles_converter and PRESET stand in every field, for whoever skips step 2:
# the builder of a SMILES input, and the funnel behind it (PRESET fills the
# SELECTION and GUPPY keys the template leaves unset).  The spin key is
# multiplicity_global_opt in all four: the structure build and the xTB and
# GOAT runs read it, and Fukui takes it when multiplicity_0 is empty.
#: The lines every field opens with.
_FIELD_HEAD = """charge=[CHARGE]
multiplicity_global_opt=
smiles_converter=AUTO
PRESET=STANDARD
------------------------------------------------------
Solvation:
----------
implicit_solvation_model=CPCM
solvent=[SOLVENT]
------------------------------------------------------
"""

GOAT_ONLY_FIELD = _FIELD_HEAD + """Global optimisation:
----------
global_optimizer=[GOAT|CREST]
global_opt_method=[XTB2|GXTB|XTB1|XTB0|XTBFF|mlip:aimnet2|mlip:orb|mlip:mace|mlip:uma]
------------------------------------------------------
"""

FUKUI_FIELD = _FIELD_HEAD + """Level of Theory:
----------
functional=PBE0
main_basisset=def2-SVP
disp_corr=D4
------------------------------------------------------
"""

HYPERPOL_XTB_FIELD = _FIELD_HEAD + """xTB Hyperpolarizability (sTD-DFT-xTB):
----------
hyperpol_xTB_engine=std2
hyperpol_xTB_wavelengths=1064,532
------------------------------------------------------
"""

TADF_XTB_FIELD = _FIELD_HEAD + """xTB TADF Screening:
----------
tadf_xTB_excited_method=stda
------------------------------------------------------
"""

#: Thermodynamics (stability constant), as an entry of its own.  The phase
#: (stability_constant.run_stability_constant_phase, called by cli.py after
#: the method phases; it gates on stability_constant, the key thermodynamics=
#: is read as through config._CONTROL_KEY_ALIASES) takes the complex's free
#: energy from initial.out -- in auto mode always, in reaction mode for a
#: reaction naming {input}.  Only a method phase writes initial.out
#: (stability_constant._find_initial_output), so a run with method=none stops
#: at "Cannot find initial.out" in auto mode.  The entry is therefore the
#: DELFIN workflow's own thermodynamics run: the classic chain with no redox
#: step (calc_initial=yes: the initial OPT + FREQ), then the phase.  That
#: chain reads the whole template, so the job template is the big one, as
#: CO2's, with method=classic and thermodynamics=yes.
THERMODYNAMICS_TEMPLATE = re.sub(
    r"(?m)^thermodynamics=.*$", "thermodynamics=yes",
    re.sub(r"(?m)^method=.*$", "method=classic", TEMPLATE))


def _template_lines(template, keys):
    """*keys*' lines as *template* writes them: the field shows its values."""
    return "".join(re.search(rf"(?m)^{key}=.*$", template).group(0) + "\n" for key in keys)


#: The phase's own choices (each read by stability_constant.py: the mode, the
#: reaction, the explicit solvent shell of auto mode, the measured log K, how
#: the species are built and pre-optimised) and the level of theory of every
#: ORCA job it starts.
THERMODYNAMICS_FIELD = (
    _FIELD_HEAD + "Thermodynamics:\n----------\n"
    + _template_lines(THERMODYNAMICS_TEMPLATE, (
        "thermodynamics_mode", "thermodynamics_reaction", "n_explicit_solvent",
        "logK_exp", "thdy_smiles_converter", "thdy_preopt"))
    + "------------------------------------------------------\nLevel of Theory:\n----------\n"
    + _template_lines(THERMODYNAMICS_TEMPLATE, ("functional", "main_basisset", "disp_corr"))
    + "------------------------------------------------------\n")

#: CO2 coordination: the FULL normal template with the CO2 keys as a block
#: at the bottom (the CO2 workspace is recovered from the OCCUPIER chain's
#: outputs, so the whole chain has to run). The normal template no longer
#: carries the CO2 block -- the keys live only in this entry's template,
#: appended as a block in the approved style. method becomes OCCUPIER
#: because the CO2 setup reads spin and geometry artifacts only the
#: OCCUPIER phase writes (.delfin_occ_auto_state.json,
#: <species>_OCCUPIER/OCCUPIER.txt, job_dir/<species>.xyz); a classic run
#: spends the whole DFT chain and still aborts the CO2 setup with "Could
#: not determine multiplicity".  No key is cut: the chain reads the whole
#: template, and co2/chain_setup.py reads the CONTROL text itself, without
#: the template defaults (its MANUALLY fallback for spin and BrokenSym).
CO2_COORDINATION_TEMPLATE = (NEW_TEMPLATE if NEW_TEMPLATE_READY else TEMPLATE)
CO2_COORDINATION_TEMPLATE = re.sub(
    r"(?m)^method=.*$", "method=OCCUPIER",
    CO2_COORDINATION_TEMPLATE)
CO2_COORDINATION_TEMPLATE += """
CO2 Coordination:
----------
co2_coordination=on
co2_species_delta=0
------------------------------------------------------
"""
# -------------------------------------------------------------------------------------------------------
def _is_coordinate_line(line: str) -> bool:
    """True if `line` looks like an XYZ atom row: 'El x y z' (≥3 numeric cols)."""
    ls = line.strip()
    if not ls or ls == "*":
        return False
    parts = ls.split()
    if len(parts) < 4:
        return False
    if not re.match(r"^[A-Za-z]{1,2}", parts[0]):
        return False
    try:
        float(parts[1]); float(parts[2]); float(parts[3])
    except ValueError:
        return False
    return True
# -------------------------------------------------------------------------------------------------------
def _coordinate_lines(text: str) -> list:
    """Return the atom rows from a coordinate block (also works on a full XYZ:
    the natoms/comment header lines are not coordinate rows and are dropped)."""
    return [ln for ln in text.splitlines() if _is_coordinate_line(ln)]
# -------------------------------------------------------------------------------------------------------
def _has_coordinates(path) -> bool:
    """True if `path` exists and holds at least one XYZ-style atom row."""
    try:
        return bool(_coordinate_lines(path.read_text(encoding="utf-8", errors="ignore")))
    except Exception:
        return False
# -------------------------------------------------------------------------------------------------------
def convert_input_txt_to_xyz(src_txt: str, dst_xyz: str = "input.xyz") -> str:
    """Build an XYZ file from a DELFIN coordinate block by prepending the 2-line
    XYZ header (atom count + comment). Inverse of ``convert_xyz_to_input_txt``;
    used to recover a missing ``input.xyz`` on a recalc whose geometry survived
    only as ``input.txt`` / ``start.txt``."""
    src_path = resolve_path(src_txt)
    dst_path = resolve_path(dst_xyz)

    atom_lines = _coordinate_lines(src_path.read_text(encoding="utf-8", errors="ignore"))
    if not atom_lines:
        raise ValueError(f"No XYZ coordinates found in '{src_txt}'; cannot build '{dst_xyz}'.")

    body = "\n".join(line.strip() for line in atom_lines)
    content = (
        f"{len(atom_lines)}\n"
        f"Regenerated by DELFIN from {src_path.name} (recalc recovery)\n"
        f"{body}\n"
    )
    dst_path.write_text(content, encoding="utf-8")
    message = f"Built '{dst_xyz}' from '{src_txt}' ({len(atom_lines)} atoms, recalc recovery)."
    print(message)
    logger.info(message)
    return dst_xyz
# -------------------------------------------------------------------------------------------------------
def convert_xyz_to_input_txt(src_xyz: str, dst_txt: str = "input.txt") -> str:
    """Convert an XYZ file to input.txt by dropping the first two lines."""
    src_path = resolve_path(src_xyz)
    dst_path = resolve_path(dst_txt)

    if not src_path.exists():
        # Recalc recovery: the .xyz named in CONTROL.txt was not staged to the
        # run directory, but a real coordinate block may still survive as the
        # target .txt (or start.txt). Rebuild the missing .xyz from it instead of
        # clobbering the geometry with an empty file — otherwise the downstream
        # electron-count / OCCUPIER steps abort on an empty geometry.
        recovery_src = None
        if _has_coordinates(dst_path):
            recovery_src = dst_path
        else:
            start_path = src_path.parent / "start.txt"
            if start_path != dst_path and _has_coordinates(start_path):
                recovery_src = start_path
        if recovery_src is not None:
            convert_input_txt_to_xyz(str(recovery_src), str(src_path))
            # Ensure dst_txt also carries the bare coordinate block.
            if recovery_src != dst_path:
                convert_xyz_to_input_txt(str(src_path), str(dst_path))
            logger.warning(
                "Regenerated missing '%s' from '%s' (recalc recovery); "
                "geometry preserved instead of aborting.", src_xyz, recovery_src.name,
            )
            return dst_txt

        message = f"XYZ source '{src_xyz}' not found. Creating empty {dst_txt} instead."
        print(message)
        logger.warning(message)
        dst_path.touch(exist_ok=True)
        return dst_txt

    lines = src_path.read_text(encoding="utf-8", errors="ignore").splitlines(keepends=True)
    content = "".join(lines[2:]) if len(lines) >= 2 else ""
    if content and not content.endswith("\n"):
        content += "\n"

    dst_path.write_text(content, encoding="utf-8")
    message = f"Converted '{src_xyz}' → '{dst_txt}' (dropped first two lines)."
    print(message)
    logger.info(message)
    return dst_txt
# -------------------------------------------------------------------------------------------------------
def create_control_file(filename: str = "CONTROL.txt",
                        input_file: str = "input.txt",
                        overwrite: bool = False) -> None:
    """
    Create a CONTROL.txt and create an input file.
    If input_file ends with '.xyz', convert it to 'input.txt' by dropping the first two lines.
    """
    # The input file belongs beside the CONTROL file it is named in, not in
    # whichever directory the command was typed in: ``delfin /path/to/project
    # --define`` used to write CONTROL.txt into the project and input.txt into
    # the caller's directory, leaving a workspace without its geometry and
    # saying nothing about it.
    control_path = resolve_path(filename)
    workspace = control_path.parent

    def _in_workspace(name: str) -> Path:
        candidate = Path(name).expanduser()
        return candidate if candidate.is_absolute() else workspace / candidate

    # If user passed an .xyz, convert to input.txt and use that in CONTROL.txt
    target_input = input_file
    if str(input_file).lower().endswith(".xyz"):
        target_input = convert_xyz_to_input_txt(input_file, str(_in_workspace("input.txt")))
    else:
        # Ensure empty input file exists
        target_path = resolve_path(_in_workspace(target_input))
        if not target_path.exists():
            target_path.parent.mkdir(parents=True, exist_ok=True)
            target_path.touch()
            message = f"{target_path} has been created (empty)."
            print(message)
            logger.info(message)

    if control_path.exists() and not overwrite:
        message = f"{filename} already exists. Use --overwrite to replace it."
        print(message)
        logger.warning(message)
        return

    content = TEMPLATE
    control_path.write_text(content, encoding="utf-8")
    message = f"{filename} has been written (input_file={target_input})."
    print(message)
    logger.info(message)
# -------------------------------------------------------------------------------------------------------
