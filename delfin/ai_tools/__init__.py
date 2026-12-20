"""AI/ML tools for DELFIN.

Provides unified availability checks and lazy access to:

Foundation Models:
  - MoLFormer    — SMILES-based molecular embeddings & property prediction
  - Uni-Mol      — 3D-aware molecular representation & property prediction
  - ChemBERTa    — SMILES-based QSAR/ADMET classification

Generative:
  - REINVENT4    — goal-directed molecular design (RL + Transformer)
                   (own environment; REINVENT4, MatterGen, CDVAE and AiZynthFinder
                   each live in one, built by ``python -m delfin.installer --install``)
  - SyntheMol    — synthesisable molecule generation

Conformers:
  - GeoMol       — DL-based 3D conformer generation
  - torsional-diffusion — diffusion-based conformer generation

Crystal Generation:
  - MatterGen    — crystal structure generation (diffusion)
  - CDVAE        — crystal diffusion variational autoencoder

Retrosynthesis:
  - AiZynthFinder — retrosynthetic route planning
  - RXNMapper     — atom-mapping in chemical reactions
  - LocalRetro    — template-based retrosynthesis

Screening:
  - DeepChem     — broad ML platform for life sciences
  - ADMETlab     — ADMET property prediction

Metal Complex ML:
  - molSimplify  — ML-based transition metal complex design
  - architector  — automated metal complex structure generation
  - epic-MACE    — stereomers and 3D conformers of metal complexes
                   (own Python 3.7 environment, called as an external program)
  - rxembed      — every isomer + conformers of a SMILES (own Python 3.12 environment)
  - Molassembler — stereoisomers + distance-geometry conformers (own environment)
  - MetalloGen   — coordination-complex conformers, GFN2-xTB through ORCA (own environment)

Visualization:
  - plotly       — interactive plots for dashboards

Wrapper Libraries:
  - pymatgen     — materials analysis and structure handling
  - QCEngine     — uniform driver for quantum-chemistry programs
  - MDAnalysis   — trajectory analysis
  - pymolpro     — Molpro from Python

The headings are the categories of _TOOL_REGISTRY below; keep them in step.
"""

from __future__ import annotations

import importlib
import shutil
from typing import Optional


def _has_spec(module: str) -> bool:
    try:
        return importlib.util.find_spec(module) is not None
    except (ModuleNotFoundError, ValueError):
        return False


def _pkg_version(dist_name: str) -> Optional[str]:
    try:
        from importlib.metadata import version
        return version(dist_name)
    except Exception:
        return None


# ── Foundation Models ─────────────────────────────────────────────────

def molformer_available() -> bool:
    return _has_spec("transformers") and _has_spec("torch")

def get_molformer_version() -> Optional[str]:
    if not molformer_available():
        return None
    return _pkg_version("transformers") or "installed"

def unimol_available() -> bool:
    return _has_spec("unimol_tools")

def get_unimol_version() -> Optional[str]:
    if not unimol_available():
        return None
    return _pkg_version("unimol_tools") or "installed"

def chemberta_available() -> bool:
    return _has_spec("transformers") and _has_spec("torch")

def get_chemberta_version() -> Optional[str]:
    if not chemberta_available():
        return None
    return _pkg_version("transformers") or "installed"


# ── Generative Models ────────────────────────────────────────────────

def _in_own_env(name: str) -> bool:
    """Whether the installer's environment of its own for tool *name* holds it."""
    from delfin import installer
    return installer.present(installer.find(name))

def reinvent_available() -> bool:
    """REINVENT4 here, or in its own environment (DELFIN_REINVENT_PYTHON)."""
    return _has_spec("reinvent") or _has_spec("reinvent4") or _in_own_env("reinvent")

def get_reinvent_version() -> Optional[str]:
    if not reinvent_available():
        return None
    if _in_own_env("reinvent"):
        return _own_env_version("reinvent", "reinvent")
    return _pkg_version("REINVENT4") or _pkg_version("reinvent") or "installed"

def synthemol_available() -> bool:
    return _has_spec("synthemol")

def get_synthemol_version() -> Optional[str]:
    if not synthemol_available():
        return None
    return _pkg_version("synthemol") or "installed"

def geomol_available() -> bool:
    return _has_spec("geomol")

def get_geomol_version() -> Optional[str]:
    if not geomol_available():
        return None
    return _pkg_version("geomol") or "installed"

def torsional_diffusion_available() -> bool:
    return (_has_spec("torsional_diffusion")
            or _has_spec("diffusion_hopping")
            or _has_spec("tordiff"))

def get_torsional_diffusion_version() -> Optional[str]:
    if not torsional_diffusion_available():
        return None
    return (_pkg_version("torsional-diffusion")
            or _pkg_version("torsional_diffusion")
            or "installed")

def mattergen_available() -> bool:
    """MatterGen here, or in its own environment (DELFIN_MATTERGEN_PYTHON)."""
    return _has_spec("mattergen") or _in_own_env("mattergen")

def get_mattergen_version() -> Optional[str]:
    if not mattergen_available():
        return None
    if _in_own_env("mattergen"):
        return _own_env_version("mattergen", "mattergen")
    return _pkg_version("mattergen") or "installed"

def cdvae_available() -> bool:
    """CDVAE here, or in its own environment (DELFIN_CDVAE_PYTHON)."""
    return _has_spec("cdvae") or _in_own_env("cdvae")

def get_cdvae_version() -> Optional[str]:
    if not cdvae_available():
        return None
    if _in_own_env("cdvae"):
        return _own_env_version("cdvae", "cdvae")
    return _pkg_version("cdvae") or "installed"


# ── Retrosynthesis & Reactions ───────────────────────────────────────

def aizynthfinder_available() -> bool:
    """AiZynthFinder here, or in its own environment (DELFIN_AIZYNTHFINDER_PYTHON)."""
    return _has_spec("aizynthfinder") or _in_own_env("aizynthfinder")

def get_aizynthfinder_version() -> Optional[str]:
    if not aizynthfinder_available():
        return None
    if _in_own_env("aizynthfinder"):
        return _own_env_version("aizynthfinder", "aizynthfinder")
    return _pkg_version("aizynthfinder") or "installed"

def rxnmapper_available() -> bool:
    return _has_spec("rxnmapper")

def get_rxnmapper_version() -> Optional[str]:
    if not rxnmapper_available():
        return None
    return _pkg_version("rxnmapper") or "installed"

def localretro_available() -> bool:
    return _has_spec("localretro")

def get_localretro_version() -> Optional[str]:
    if not localretro_available():
        return None
    return _pkg_version("localretro") or "installed"


# ── Screening & ADMET ────────────────────────────────────────────────

def deepchem_available() -> bool:
    return _has_spec("deepchem")

def get_deepchem_version() -> Optional[str]:
    if not deepchem_available():
        return None
    return _pkg_version("deepchem") or "installed"

def admetlab_available() -> bool:
    return _has_spec("admetlab3") or _has_spec("admet")

def get_admetlab_version() -> Optional[str]:
    if not admetlab_available():
        return None
    return _pkg_version("admetlab3") or _pkg_version("admet") or "installed"


# ── Metal Complex ML ─────────────────────────────────────────────────

def molsimplify_available() -> bool:
    return _has_spec("molSimplify") or _has_spec("molsimplify")

def get_molsimplify_version() -> Optional[str]:
    if not molsimplify_available():
        return None
    return _pkg_version("molSimplify") or _pkg_version("molsimplify") or "installed"

def architector_available() -> bool:
    return _has_spec("architector")

def get_architector_version() -> Optional[str]:
    if not architector_available():
        return None
    return _pkg_version("architector") or "installed"

def epic_mace_available() -> bool:
    """epic-MACE in its own environment (or where DELFIN_MACE_PYTHON points)."""
    from delfin import installer
    return installer.present(installer.find("epic_mace"))

def get_epic_mace_version() -> Optional[str]:
    if not epic_mace_available():
        return None
    from delfin.common.external_builders import tool_python
    from pathlib import Path
    prefix = Path(tool_python("mace")).resolve().parent.parent
    for meta in prefix.glob("lib/python*/site-packages/epic_mace-*.dist-info"):
        return meta.name[len("epic_mace-"):-len(".dist-info")]
    return "installed"


def _own_env_version(builder: str, dist: str) -> str:
    """The version of *dist* in the environment of its own that *builder* runs in."""
    from delfin.common.external_builders import tool_python
    from pathlib import Path
    prefix = Path(tool_python(builder)).resolve().parent.parent
    for meta in prefix.glob("lib/python*/site-packages/*.dist-info"):
        name, _, version = meta.name[:-len(".dist-info")].partition("-")
        if name.lower().replace("-", "_") == dist.lower():
            return version
    return "installed"

def rxembed_available() -> bool:
    """rxembed in its own environment (Python >= 3.12, RDKit >= 2026.9; DELFIN_RXEMBED_PYTHON)."""
    from delfin import installer
    return installer.present(installer.find("rxembed"))

def get_rxembed_version() -> Optional[str]:
    return _own_env_version("rxembed", "rxembed") if rxembed_available() else None

def molassembler_available() -> bool:
    """Molassembler in its own environment (DELFIN_MOLASSEMBLER_PYTHON)."""
    from delfin import installer
    return installer.present(installer.find("molassembler"))

def get_molassembler_version() -> Optional[str]:
    return (_own_env_version("molassembler", "scine_molassembler")
            if molassembler_available() else None)

def metallogen_available() -> bool:
    """MetalloGen in its own environment (DELFIN_METALLOGEN_PYTHON).  Its builds also need ORCA."""
    from delfin import installer
    return installer.present(installer.find("metallogen"))

def get_metallogen_version() -> Optional[str]:
    return _own_env_version("metallogen", "metallogen") if metallogen_available() else None


# ── Visualization ────────────────────────────────────────────────────

def plotly_available() -> bool:
    return _has_spec("plotly")

def get_plotly_version() -> Optional[str]:
    if not plotly_available():
        return None
    return _pkg_version("plotly") or "installed"


# ── Summary ──────────────────────────────────────────────────────────

_TOOL_REGISTRY = [
    # (label, category, avail_fn, ver_fn, description, install_hint)
    ("MoLFormer", "Foundation Models", molformer_available, get_molformer_version,
     "SMILES-based molecular embeddings & property prediction",
     "pip install transformers torch"),
    ("Uni-Mol", "Foundation Models", unimol_available, get_unimol_version,
     "3D-aware molecular representation & property prediction",
     "pip install unimol_tools"),
    ("ChemBERTa", "Foundation Models", chemberta_available, get_chemberta_version,
     "SMILES-based QSAR/ADMET classification",
     "pip install transformers torch"),
    ("REINVENT4", "Generative", reinvent_available, get_reinvent_version,
     "Goal-directed molecular design (RL + Transformer)",
     "python -m delfin.installer --install reinvent"),
    ("SyntheMol", "Generative", synthemol_available, get_synthemol_version,
     "Synthesisable molecule generation",
     "pip install synthemol"),
    ("GeoMol", "Conformers", geomol_available, get_geomol_version,
     "DL-based 3D conformer generation",
     "no package; scripts at github.com/PattanaikL/GeoMol"),
    ("torsional-diffusion", "Conformers", torsional_diffusion_available, get_torsional_diffusion_version,
     "Diffusion-based torsional conformer generation",
     "no package; scripts at github.com/gcorso/torsional-diffusion"),
    ("MatterGen", "Crystal Generation", mattergen_available, get_mattergen_version,
     "Crystal structure generation via diffusion model",
     "python -m delfin.installer --install mattergen"),
    ("CDVAE", "Crystal Generation", cdvae_available, get_cdvae_version,
     "Crystal diffusion variational autoencoder",
     "python -m delfin.installer --install cdvae"),
    ("AiZynthFinder", "Retrosynthesis", aizynthfinder_available, get_aizynthfinder_version,
     "Retrosynthetic route planning (AstraZeneca)",
     "python -m delfin.installer --install aizynthfinder"),
    ("RXNMapper", "Retrosynthesis", rxnmapper_available, get_rxnmapper_version,
     "Atom-mapping in chemical reactions",
     "pip install rxnmapper"),
    ("LocalRetro", "Retrosynthesis", localretro_available, get_localretro_version,
     "Template-based retrosynthesis prediction",
     "no package; scripts at github.com/kaist-amsg/LocalRetro"),
    ("DeepChem", "Screening", deepchem_available, get_deepchem_version,
     "Broad ML platform for life sciences",
     "pip install deepchem"),
    ("ADMETlab", "Screening", admetlab_available, get_admetlab_version,
     "ADMET property prediction",
     "web service, no package: admetlab3.scbdd.com"),
    ("molSimplify", "Metal Complex ML", molsimplify_available, get_molsimplify_version,
     "ML-based transition metal complex design & property prediction",
     "pip install molSimplify"),
    ("architector", "Metal Complex ML", architector_available, get_architector_version,
     "Automated metal complex structure generation",
     "pip install architector"),
    ("epic-MACE", "Metal Complex ML", epic_mace_available, get_epic_mace_version,
     "Stereomers and 3D conformers of metal complexes (own Python 3.7 environment)",
     "python -m delfin.installer --install epic-mace"),
    ("rxembed", "Metal Complex ML", rxembed_available, get_rxembed_version,
     "Every isomer and conformers of a SMILES, metal complexes included "
     "(own Python 3.12 / RDKit 2026.9 environment)",
     "python -m delfin.installer --install rxembed"),
    ("Molassembler", "Metal Complex ML", molassembler_available, get_molassembler_version,
     "Stereoisomers and distance-geometry conformers of inorganic molecules "
     "(own environment; no dative-bond SMILES)",
     "python -m delfin.installer --install molassembler"),
    ("MetalloGen", "Metal Complex ML", metallogen_available, get_metallogen_version,
     "3D conformers of coordination complexes, relaxed with GFN2-xTB through ORCA "
     "(own environment; needs ORCA, not Gaussian)",
     "python -m delfin.installer --install metallogen"),
    ("plotly", "Visualization", plotly_available, get_plotly_version,
     "Interactive plots for dashboards",
     "pip install plotly"),
    # ── Wrapper Libraries (unified interfaces to external codes) ──
    ("pymatgen", "Wrapper Libraries", lambda: _has_spec("pymatgen"),
     lambda: (_pkg_version("pymatgen") or "installed") if _has_spec("pymatgen") else None,
     "Materials science library (VASP, CP2K, Gaussian, LAMMPS, Lobster, Phonopy interfaces)",
     "pip install pymatgen"),
    ("QCEngine", "Wrapper Libraries", lambda: _has_spec("qcengine"),
     lambda: (_pkg_version("qcengine") or "installed") if _has_spec("qcengine") else None,
     "MolSSI unified interface for QM programs (Psi4, NWChem, GAMESS, Turbomole, ...)",
     "pip install qcengine"),
    ("MDAnalysis", "Wrapper Libraries", lambda: _has_spec("MDAnalysis"),
     lambda: (_pkg_version("MDAnalysis") or "installed") if _has_spec("MDAnalysis") else None,
     "Trajectory analysis for GROMACS, LAMMPS, AMBER, NAMD",
     "pip install MDAnalysis"),
    ("pymolpro", "Wrapper Libraries", lambda: _has_spec("pymolpro"),
     lambda: (_pkg_version("pymolpro") or "installed") if _has_spec("pymolpro") else None,
     "Python interface to Molpro quantum chemistry",
     "pip install pymolpro"),
]


def available_tools() -> list[str]:
    """Return names of all available AI tools."""
    return [label for label, _, avail_fn, *_ in _TOOL_REGISTRY if avail_fn()]


def collect_ai_summary() -> dict:
    """Return a dict summarising all AI tool status for dashboard/diagnostics."""
    tools_info = []
    for label, category, avail_fn, ver_fn, description, install_hint in _TOOL_REGISTRY:
        ok = avail_fn()
        tools_info.append({
            "name": label,
            "category": category,
            "installed": ok,
            "version": ver_fn() or "" if ok else "",
            "description": description,
            "install_hint": install_hint,
        })
    return {"tools": tools_info}
