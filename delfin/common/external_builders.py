"""Architector, molSimplify, epic-MACE, rxembed, Molassembler, MetalloGen and MeCoBi as SMILES constructors.

One definition per tool.  The dashboard (Submit Job and ORCA Builder, through
the shared structure editor) and the CONTROL pipeline (``smiles_converter=
ARCHITECTOR`` / ``MOLSIMPLIFY`` / ``MACE`` / ``RXEMBED`` / ``MOLASSEMBLER`` /
``METALLOGEN`` / ``MECOBI``) all build through :func:`build_frames`, the same way the MANTA
entry points all build through :mod:`delfin.common.manta_build`.

rxembed, Molassembler, MetalloGen and MeCoBi run in environments of their own
(rxembed needs Python >= 3.12 and RDKit >= 2026.9.1, which DELFIN's RDKit is
not); their builds are defined once in
:mod:`delfin.cluster_bench.tool_workers.smiles_tools`, which the worker here
and the cluster batch worker both import.  rxembed and Molassembler take the
SMILES as written; MetalloGen and MeCoBi take DELFIN's split (cut here, like
epic-MACE's).  MetalloGen runs only its ORCA calculator (GFN2-xTB through
ORCA; its default calculator needs Gaussian).  MeCoBi delivers its end product
as shipped: the default build relaxes with its own GFN2-xTB
(``relax=True``, ``xtb_bin`` beside its interpreter), ``relax=False`` is an
option for construction-only comparisons.
``python -m delfin.installer --install rxembed``
(``molassembler``, ``metallogen``, ``mecobi``) builds the environment;
``DELFIN_RXEMBED_PYTHON`` / ``DELFIN_MOLASSEMBLER_PYTHON`` /
``DELFIN_METALLOGEN_PYTHON`` / ``DELFIN_MECOBI_PYTHON`` point elsewhere.

epic-MACE (Chernyshov & Pidko, J. Chem. Theory Comput. 2024, 20, 2313;
github.com/EPiCs-group/epic-mace, GPL-3.0) is called as an external program in
an environment of its own -- Python 3.7 with RDKit 2020.09 -- and is never
imported into DELFIN.  ``python -m delfin.installer --install epic-mace``
builds that environment; ``DELFIN_MACE_PYTHON`` overrides where it is.

How a build runs
----------------
1. The SMILES is split into metal + free ligands (:func:`split_complex_smiles`):
   every metal-donor bond is cut in the SMILES *as written*; a dative bond
   leaves the donor neutral (L-type), a covalent bond of order *n* leaves it
   with charge -*n* (X-type), a donor carbon with two sigma bonds left becomes
   a singlet carbene, ``[MHn]`` becomes *n* hydrides.  The coordination number
   is the sum of the denticities and the oxidation state is the total charge
   minus the ligand charges.  Neither tool is left to guess either of them:
   without ``coreCN`` Architector fills the core up with water, and without
   ``metal_ox`` it reads the SMILES charge as the metal charge.
2. The spec is turned into the tool's own input (:func:`architector_input`,
   :func:`molsimplify_inputs`, :func:`mace_job`).  For epic-MACE the spec is
   cut in the caller's interpreter (current RDKit) and handed to the worker,
   which only writes it into MACE's input.
3. The tool runs in a subprocess (``python -m delfin.common.external_builders``)
   so that its crashes, its ``quit()`` calls and its stdout never reach the
   caller (a Voila kernel, a pipeline), and so that it can live in another
   Python environment than DELFIN: ``DELFIN_ARCHITECTOR_PYTHON`` /
   ``DELFIN_MOLSIMPLIFY_PYTHON`` / ``DELFIN_MACE_PYTHON`` name that
   interpreter; default is the tool's managed environment when DELFIN built
   one (epic-MACE), else the running one.
4. Every frame the tool returns comes back, lowest energy first when the tool
   gives energies.  Nothing falls back to another builder: a missing tool or a
   failed build is an error message.

Known pitfalls handled here (Architector 0.0.10, molSimplify 2.0.0):

* Architector computes a default spin through an API that mendeleev >= 1.0 no
  longer has, so the spin is always computed here and passed explicitly.
* rdkit is imported before the tools, otherwise a foreign libstdc++ from
  ``LD_LIBRARY_PATH`` (e.g. ORCA's) can be loaded first and rdkit fails.
* molSimplify's ``-isomers`` only works with its own ligand dictionary, so it
  builds one structure per geometry of the coordination number.
* molSimplify fills sites in ligand order: ligands go by decreasing denticity.
* ``-keepHs yes``: the protonation written in the SMILES is final.
* molSimplify drops implicit H on very small SMILES ligands and treats any
  ligand string similar to one of its dictionary names as that ligand
  (``CO`` -> carbonyl); ligands are re-spelled until neither happens.

epic-MACE (GitHub commit efb5778e, the hapto centroids and the TET / SPY /
TBP / SAN geometries of its unreleased 0.6.0; PyPI 0.5.0 has OH and SP only):

* Each ligand of the spec becomes a ligand SMILES with atom-mapped donors, and
  ``mace.ComplexFromLigands`` puts them on the central atom ``[M+ox]``.
* Donors of one ligand bonded to each other form one hapto group, written as
  one centroid dummy atom: bonded to one carbon of a 5- or 6-membered carbon
  ring (MACE expands it to the ring), else bonded to every group atom with the
  bonds inside the group removed.  The centroids (element X in MACE's output)
  are dropped from the frames.
* The geometry follows from the number of sites, not from the CN (a hapto
  group is one site): ``paper`` = OH for 6, SP for 4 (the geometries of the
  paper); ``extended`` (default) adds SPY + TBP for 5, TET for 4 and SAN for
  two hapto centroids.  Every geometry that fits is built.
* Stereomers: ``GetStereomers(regime='all', dropEnantiomers=False,
  minTransCycle=None, merRule=False)`` -- every arrangement at the metal and at
  unassigned ligand stereocentres, enantiomers kept; ``merRule=True`` (the
  library default) returns no stereomer at all for fac-only tripods.
* 3D: ``AddConformers(numConfs=10, maxAttempts=10, rmsThresh=-1)`` per
  stereomer, ordered by MACE's force-field energy (UFF, kcal/mol).  MACE has
  no random seed, so two builds can differ.

This module has no import-time dependency beyond the standard library and runs
under Python 3.7, so the worker runs in a tool environment that only has
rdkit and the tool (and openbabel for Architector and molSimplify).
"""

from __future__ import annotations

import json
import multiprocessing
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

#: Tools this module knows, keyed by the name used everywhere in DELFIN.
TOOLS = {
    "architector": {
        "display": "Architector",
        "module": "architector",
        "pip": "architector",
        "python_env": "DELFIN_ARCHITECTOR_PYTHON",
    },
    "molsimplify": {
        "display": "molSimplify",
        "module": "molSimplify",
        "pip": "molSimplify",
        "python_env": "DELFIN_MOLSIMPLIFY_PYTHON",
    },
    "mace": {
        "display": "epic-MACE",
        "module": "mace",
        "python_env": "DELFIN_MACE_PYTHON",
        # Built by install_ai_tools.sh (INSTALL_EPIC_MACE) under the AI tools
        # root: Python 3.7 + RDKit 2020.09, which DELFIN itself cannot run in.
        "managed_env": ".mamba_env/epic_mace",
        "install": "python -m delfin.installer --install epic-mace",
        "spec_in_caller": True,
        "energy_unit": "kcal/mol, UFF",
        # Geometry by geometry as listed (the paper's OH / SP first), lowest
        # energy first within each: force-field energies of a square and a
        # tetrahedron are no ranking of the two.
        "keep_order": True,
    },
    # Built by install_ai_tools.sh under the AI tools root, each in an environment of its own;
    # the builds are delfin.cluster_bench.tool_workers.smiles_tools.
    "rxembed": {
        "display": "rxembed",
        "module": "rxembed",
        "python_env": "DELFIN_RXEMBED_PYTHON",
        # Python >= 3.12 and RDKit >= 2026.9.1 (pinned GitHub commit 9c0ba5a6).
        "managed_env": ".mamba_env/rxembed",
        "install": "python -m delfin.installer --install rxembed",
        "smiles_input": True,
    },
    "molassembler": {
        "display": "Molassembler",
        "module": "scine_molassembler",
        "python_env": "DELFIN_MOLASSEMBLER_PYTHON",
        # pip scine-molassembler 3.0.1 (Python 3.11).
        "managed_env": ".mamba_env/molassembler",
        "install": "python -m delfin.installer --install molassembler",
        "smiles_input": True,
        "partial_frames": True,
    },
    "metallogen": {
        "display": "MetalloGen",
        "module": "MetalloGen",
        "python_env": "DELFIN_METALLOGEN_PYTHON",
        # Python 3.11 + RDKit + numpy/scipy/cclib/pulp, pinned GitHub commit fa26e2ad.
        "managed_env": ".mamba_env/metallogen",
        "install": "python -m delfin.installer --install metallogen",
        "spec_in_caller": True,
        "needs_orca": True,
        "energy_unit": "Eh, GFN2-xTB via ORCA",
        # Every arrangement is relaxed with xTB through ORCA: minutes, not seconds.
        "timeout": 7200,
        "partial_frames": True,
    },
    "mecobi": {
        "display": "MeCoBi",
        "module": "mecobi",
        "python_env": "DELFIN_MECOBI_PYTHON",
        # MIT, v0.1.1, pinned GitHub commit 1e6b047ec3db; xtb sits beside the
        # interpreter (xtb_bin = <env>/bin/xtb) for its default GFN2 relaxation.
        "managed_env": ".mamba_env/mecobi",
        "install": "python -m delfin.installer --install mecobi",
        "spec_in_caller": True,
        "energy_unit": "Eh, GFN2-xTB (relax=True)",
        # Every geometry is one build_complex call with its own GFN2 relaxation:
        # minutes, not seconds.
        "timeout": 7200,
        "partial_frames": True,
    },
    # DELFIN's own RDKit builds the ensemble in this interpreter: no managed
    # environment, no worker subprocess of its own (delfin/common/etkdg_builder.py,
    # the AUTO organic route's builder for metal-free SMILES).
    "etkdg": {
        "display": "ETKDG",
        "module": "delfin.common.etkdg_builder",
        "in_process": True,
        "energy_unit": "kcal/mol",          # MMFF94s, or UFF where MMFF has no types
    },
}

#: Programs that live in an environment of their own the installer builds under
#: the same root, the same way, but are not structure builders: build_frames
#: does not know them (tool_key refuses them); managed_python / tool_python /
#: own_env do.
PROGRAMS = {
    # orca-mlips (MIT), the program ORCA's ExtOpt starts as ProgExt
    # (delfin/mlp_tools/orca_mlips.py): a CUDA build of PyTorch and the aimnet2
    # (MIT) and orb (Apache-2.0) plugins, whose pins DELFIN's own environment
    # cannot hold. install_ai_tools.sh (INSTALL_ORCA_MLIPS) builds it; ExtOpt
    # then names the absolute <env>/bin/orca-mlips-<backend>, which a compute
    # node finds without any PATH set up. Its package is orca_mlips_plugins, so
    # it is found by its distribution, orca-mlips.
    "orca_mlips": {
        "display": "orca-mlips",
        "module": "orca_mlips_plugins",
        "dist": "orca-mlips",
        "python_env": "DELFIN_ORCA_MLIPS_PYTHON",
        "managed_env": ".mamba_env/orca_mlips",
        "install": "python -m delfin.installer --install orca-mlips",
    },
    # orca-mlips with the UMA plugin's stack (fairchem-core), opt-in, in an
    # environment of its own: fairchem-core pins torch~=2.13.0 and e3nn>=0.5,
    # which neither the torch of the environment above nor MACE's e3nn==0.4.4
    # allows. Its presence is the model stack's distribution, fairchem-core.
    "orca_mlips_uma": {
        "display": "orca-mlips (UMA)",
        "module": "orca_mlips_plugins",
        "dist": "fairchem-core",
        "python_env": "DELFIN_ORCA_MLIPS_UMA_PYTHON",
        "managed_env": ".mamba_env/orca_mlips_uma",
        "install": "python -m delfin.installer --install orca-mlips-uma",
    },
    # orca-external-tools (FACCTs, GPL-3.0; github.com/faccts/orca-external-tools),
    # the second ExtOpt provider (delfin/mlp_tools/oet.py): one long-lived,
    # multi-process model server per job (oet_server) and a slim client
    # (oet_client) as ProgExt, so a GOAT with many workers neither starts one
    # model per worker nor pays a Python start-up with torch on every call.
    # A separately installed external program DELFIN only starts; never
    # vendored. install_ai_tools.sh (INSTALL_ORCA_EXTERNAL_TOOLS) builds it with the aimnet2
    # extra (MIT weights) and a CUDA build of PyTorch.
    "oet": {
        "display": "orca-external-tools",
        "module": "oet",
        "dist": "oet",
        "python_env": "DELFIN_OET_PYTHON",
        "managed_env": ".mamba_env/oet",
        "install": "python -m delfin.installer --install orca-external-tools",
    },
    # AI tools pip cannot put beside DELFIN, each built by install_ai_tools.sh
    # in an environment of its own under the same root, the same way: REINVENT4
    # and CDVAE are not on PyPI (pinned GitHub archives), MatterGen pins a
    # CUDA 11.8 torch and numpy<2, AiZynthFinder Python < 3.13 and numpy<2, and
    # CDVAE Python 3.8 with torch 1.8. Found by their distributions.
    "reinvent": {
        "display": "REINVENT4",
        "module": "reinvent",
        "dist": "reinvent",
        "python_env": "DELFIN_REINVENT_PYTHON",
        "managed_env": ".mamba_env/reinvent",
        "install": "python -m delfin.installer --install reinvent",
    },
    "mattergen": {
        "display": "MatterGen",
        "module": "mattergen",
        "dist": "mattergen",
        "python_env": "DELFIN_MATTERGEN_PYTHON",
        "managed_env": ".mamba_env/mattergen",
        "install": "python -m delfin.installer --install mattergen",
    },
    "cdvae": {
        "display": "CDVAE",
        "module": "cdvae",
        "dist": "cdvae",
        "python_env": "DELFIN_CDVAE_PYTHON",
        "managed_env": ".mamba_env/cdvae",
        "install": "python -m delfin.installer --install cdvae",
    },
    "aizynthfinder": {
        "display": "AiZynthFinder",
        "module": "aizynthfinder",
        "dist": "aizynthfinder",
        "python_env": "DELFIN_AIZYNTHFINDER_PYTHON",
        "managed_env": ".mamba_env/aizynthfinder",
        "install": "python -m delfin.installer --install aizynthfinder",
    },
}

#: Tools whose build is defined in delfin.cluster_bench.tool_workers.smiles_tools.
SMILES_TOOLS = ("rxembed", "molassembler", "metallogen", "mecobi")

#: epic-MACE settings, the same for the dashboard and for CONTROL.
MACE_DEFAULTS = {"geometries": "extended", "num_confs": 10, "max_attempts": 10}

#: epic-MACE geometries per number of donor sites (a hapto group is one site).
MACE_GEOMS = {"paper": {6: ["OH"], 4: ["SP"]},
              "extended": {6: ["OH"], 5: ["SPY", "TBP"], 4: ["SP", "TET"]}}

#: molSimplify geometries (its coordinations.dict names) per coordination number.
MS_GEOMS = {2: ["li"], 3: ["tpl"], 4: ["sqp", "thd"], 5: ["spy", "tbp"],
            6: ["oct", "tpr"], 7: ["pbp"], 8: ["sqap", "tdhd"]}

#: Wall-clock limit of one build subprocess, seconds.
DEFAULT_TIMEOUT = float(os.environ.get("DELFIN_EXTERNAL_BUILDER_TIMEOUT", "1800"))

# Everything that is not a metal for the purpose of "which atom is the core".
_NON_METALS = {
    "H", "He", "B", "C", "N", "O", "F", "Ne", "Si", "P", "S", "Cl", "Ar",
    "Ge", "As", "Se", "Br", "Kr", "Sb", "Te", "I", "Xe", "At", "Rn",
}


class BuildError(ValueError):
    """A SMILES that cannot be handed to the tool, with the reason."""


def tool_key(tool: str) -> str:
    key = str(tool or "").strip().lower()
    if key not in TOOLS:
        raise ValueError(f"unknown external builder {tool!r} "
                         f"(known: {', '.join(sorted(TOOLS))})")
    return key


def own_env(tool: str) -> dict:
    """The entry of a builder (:data:`TOOLS`) or a program (:data:`PROGRAMS`)."""
    key = str(tool or "").strip().lower()
    if key in PROGRAMS:
        return PROGRAMS[key]
    return TOOLS[tool_key(key)]


def managed_python(tool: str, environ=None):
    """The interpreter of the environment DELFIN's installer builds for *tool*.

    ``<AI tools root>/<managed_env>/bin/python`` (the root is
    ``DELFIN_AI_TOOLS_ROOT``, else ``~/.delfin/ai_tools``, where the installer
    puts it), or ``None`` when the tool has no environment of its own.
    """
    rel = own_env(tool).get("managed_env")
    if not rel:
        return None
    return str(ai_tools_root(environ) / rel / "bin" / "python")


def ai_tools_root(environ=None) -> Path:
    """Where DELFIN's AI-tools installer runs and builds the environments of
    their own: ``DELFIN_AI_TOOLS_ROOT``, else ``~/.delfin/ai_tools``. The one
    root the install (:func:`delfin.installer.install`), the lookup
    (:func:`managed_python`) and the lock (:func:`env_lock`) all use."""
    env = os.environ if environ is None else environ
    root = (env.get("DELFIN_AI_TOOLS_ROOT") or "").strip()
    return Path(root).expanduser() if root else Path.home() / ".delfin" / "ai_tools"


def tool_python(tool: str, environ=None) -> str:
    """The interpreter the tool runs in.

    Its env variable, else its managed environment when that exists, else this
    one.  An in-process tool (TOOLS entry with ``in_process: True``, e.g.
    etkdg) runs in THIS interpreter -- there is no environment of its own to
    name, so the honest answer is the running one.
    """
    if TOOLS.get(tool, {}).get("in_process"):
        return sys.executable
    env = os.environ if environ is None else environ
    named = (env.get(own_env(tool)["python_env"]) or "").strip()
    if named:
        return named
    managed = managed_python(tool, env)
    if managed and os.access(managed, os.X_OK):
        return managed
    return sys.executable


class EnvBusy(RuntimeError):
    """The environment of a tool is being installed or updated, or a build runs from it."""


class EnvLockUnavailable(RuntimeError):
    """No lock can be taken on the environment of a tool: its lock file cannot be
    opened at all, or is a symbolic link. An install or update is refused then."""


def env_lock_path(tool: str, environ=None):
    """The lock file of the environment DELFIN's installer builds for *tool*:
    ``<AI tools root>/.mamba_env/.<env>.lock``, beside it; None without one."""
    managed = managed_python(tool, environ)
    if not managed:
        return None
    env_dir = Path(managed).parent.parent
    return env_dir.parent / f".{env_dir.name}.lock"


def env_lock(tool: str, *, exclusive: bool, environ=None):
    """Hold the lock of *tool*'s environment, or raise :class:`EnvBusy` at once.

    An install or update holds it exclusively (:func:`delfin.installer.install`),
    a build shared (:func:`build_frames`): two kernels, or an update while a
    build runs, never work in the same environment at once. ``flock`` on a
    file beside the environment, so it holds across processes and is let go
    when its holder ends, however it ends. Without ``fcntl`` (Windows) nothing
    is held: there DELFIN cannot build that environment either.

    The lock file is opened without following a link, and for reading when it
    cannot be written (a shared root: ``flock`` works on either). When it
    cannot be opened at all, or is a link, an exclusive lock raises
    :class:`EnvLockUnavailable` -- the install or update is refused rather
    than run unlocked; a build, which changes nothing there, runs unlocked.
    """
    import contextlib

    @contextlib.contextmanager
    def held():
        path = env_lock_path(tool, environ)
        try:
            import fcntl
        except ImportError:
            fcntl = None
        fd = None
        if path is not None and fcntl is not None:
            fd, why = _open_lock_file(path)
            if fd is None and exclusive:
                raise EnvLockUnavailable(f"{path}: {why}")
        try:
            if fd is not None:
                try:
                    fcntl.flock(fd, (fcntl.LOCK_EX if exclusive else fcntl.LOCK_SH) | fcntl.LOCK_NB)
                except BlockingIOError:
                    raise EnvBusy(str(path)) from None
            yield path if fd is not None else None
        finally:
            if fd is not None:
                os.close(fd)

    return held()


def _open_lock_file(path: Path):
    """``(fd, '')`` for the lock file at *path*, or ``(None, why)``.

    Made readable by its owner only when it is not there; opened for writing,
    else for reading, never through a symbolic link (``O_NOFOLLOW``).
    """
    import errno

    nofollow = getattr(os, "O_NOFOLLOW", 0)
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
    except OSError:
        pass
    try:
        return os.open(str(path), os.O_RDWR | os.O_CREAT | nofollow, 0o600), ""
    except OSError as exc:
        if exc.errno == errno.ELOOP or path.is_symlink():
            return None, "the lock file is a symbolic link, not the lock DELFIN made"
        first = exc
    try:
        return os.open(str(path), os.O_RDONLY | nofollow), ""
    except OSError as exc:
        if exc.errno == errno.ELOOP:
            return None, "the lock file is a symbolic link, not the lock DELFIN made"
        return None, f"the lock file cannot be opened ({(first.strerror or str(first)).lower()})"


def not_installed_message(tool: str, python: str) -> str:
    info = TOOLS[tool_key(tool)]
    if info.get("install"):
        return (f"{info['display']} is not installed in {python}. Install it with "
                f"{info['install']} (it builds an environment of its own), "
                f"or set {info['python_env']} to a Python interpreter that has it.")
    return (f"{info['display']} is not installed in {python}. Install it with "
            f"pip install 'delfin-complat[ai-complex]' (or pip install {info['pip']}), "
            f"or set {info['python_env']} to a Python interpreter that has it.")


# ---------------------------------------------------------------------------
# SMILES -> tool-neutral spec
# ---------------------------------------------------------------------------

def split_complex_smiles(smiles: str) -> dict:
    """Metal, oxidation state, coordination number and free ligands of a SMILES.

    Returns ``{'metal', 'metal_ox', 'cn', 'total_charge', 'ligands': [...]}``;
    each ligand is ``{'smiles', 'coordList' (0-based), 'charge', 'denticity',
    'flags'}``.  Raises :class:`BuildError` for what neither tool can build: no
    metal, more than one metal, a fragment not bound to the metal, a ligand
    left as a radical.
    """
    from rdkit import Chem

    smi = str(smiles or "").strip()
    raw = Chem.MolFromSmiles(smi, sanitize=False)
    if raw is None or raw.GetNumAtoms() == 0:
        raise BuildError("the SMILES could not be parsed")
    metals = [a.GetIdx() for a in raw.GetAtoms() if a.GetSymbol() not in _NON_METALS]
    if not metals:
        raise BuildError("the SMILES contains no metal atom (Architector and "
                         "molSimplify build metal complexes)")
    if len(metals) != 1:
        raise BuildError(f"the SMILES contains {len(metals)} metal atoms; only "
                         "mononuclear complexes can be built with this tool")
    total_charge = int(sum(a.GetFormalCharge() for a in raw.GetAtoms()))
    # Freeze the hydrogen count every atom has as written.  An unbracketed
    # donor (the Cl of [Pt](Cl)...) would otherwise be given a fresh implicit H
    # once its metal bond is cut and come back as HCl instead of chloride.
    raw.UpdatePropertyCache(strict=False)
    for a in raw.GetAtoms():
        a.SetNumExplicitHs(a.GetTotalNumHs())
        a.SetNoImplicit(True)
    m = metals[0]
    metal_sym = raw.GetAtomWithIdx(m).GetSymbol()
    rw = Chem.RWMol(raw)
    for a in rw.GetAtoms():
        a.SetIntProp("_ridx", a.GetIdx())
    n_hydride = rw.GetAtomWithIdx(m).GetNumExplicitHs()
    donors, flags = [], []
    for b in list(rw.GetAtomWithIdx(m).GetBonds()):
        donors.append(b.GetOtherAtomIdx(m))
    for d in donors:
        rw.RemoveBond(m, d)
    for b in rw.GetBonds():  # dative bonds inside a ligand -> charge separated
        if b.GetBondType() == Chem.BondType.DATIVE:
            b.SetBondType(Chem.BondType.SINGLE)
            s, e = b.GetBeginAtom(), b.GetEndAtom()
            s.SetFormalCharge(s.GetFormalCharge() + 1)
            e.SetFormalCharge(e.GetFormalCharge() - 1)
    rw.RemoveAtom(m)
    mol = rw.GetMol()
    mol.UpdatePropertyCache(strict=False)
    Chem.AssignRadicals(mol)
    dset = set(donors)
    for a in mol.GetAtoms():
        if a.GetIntProp("_ridx") not in dset:
            continue
        r = a.GetNumRadicalElectrons()
        if r == 0:
            continue                      # closed shell without the metal: L-type
        val = sum(bd.GetBondTypeAsDouble() for bd in a.GetBonds()) + a.GetTotalNumHs()
        if a.GetSymbol() == "C" and int(round(val)) == 2:
            a.SetFormalCharge(0)          # two sigma bonds only: singlet carbene
            a.SetNumRadicalElectrons(2)
            a.SetNoImplicit(True)
            continue
        a.SetFormalCharge(a.GetFormalCharge() - r)   # X-type: fill with electrons
        a.SetNumRadicalElectrons(0)
        a.SetNoImplicit(True)
    ligands = []
    for fi in Chem.GetMolFrags(mol, asMols=False, sanitizeFrags=False):
        fdon = [i for i in fi if mol.GetAtomWithIdx(i).GetIntProp("_ridx") in dset]
        if not fdon:
            raise BuildError("the SMILES has a fragment that is not bound to the "
                             "metal (counter-ion or solvent); give the complex alone")
        sub = Chem.RWMol(mol)
        for i in sorted(set(range(mol.GetNumAtoms())) - set(fi), reverse=True):
            sub.RemoveAtom(i)
        fm = sub.GetMol()
        try:
            Chem.SanitizeMol(fm)
        except Exception as exc:
            raise BuildError(f"a ligand could not be sanitised after cutting the "
                             f"metal off: {exc}") from exc
        rid = {a.GetIntProp("_ridx"): a.GetIdx() for a in fm.GetAtoms()}
        dl = [rid[mol.GetAtomWithIdx(i).GetIntProp("_ridx")] for i in fdon]
        if any(fm.GetAtomWithIdx(i).GetAtomicNum() == 1 for i in dl):
            raise BuildError("a hydrogen is bound to the metal as a donor atom")
        fh = Chem.RemoveHs(fm)
        rid2 = {a.GetIntProp("_ridx"): a.GetIdx() for a in fh.GetAtoms()}
        dl = [rid2[fm.GetAtomWithIdx(i).GetIntProp("_ridx")] for i in dl]
        mk = Chem.Mol(fh)
        Chem.Kekulize(mk, clearAromaticFlags=True)
        s = Chem.MolToSmiles(mk, kekuleSmiles=True, canonical=True)
        order = list(mk.GetPropsAsDict(True, True)["_smilesAtomOutputOrder"])
        pos = {old: i for i, old in enumerate(order)}
        coord = sorted(pos[i] for i in dl)
        chk = Chem.MolFromSmiles(s)
        if chk is None:
            raise BuildError(f"ligand {s} does not round-trip through RDKit")
        lflags = []
        for c in coord:
            ca = chk.GetAtomWithIdx(c)
            if ca.GetSymbol() == "C" and ca.GetNumRadicalElectrons() == 2:
                lflags.append("carbene")
        if sum(a.GetNumRadicalElectrons() for a in chk.GetAtoms()) and "carbene" not in lflags:
            raise BuildError(f"ligand {s} is left as a radical after cutting the metal off")
        ligands.append({"smiles": s, "coordList": coord,
                        "charge": int(Chem.GetFormalCharge(chk)),
                        "denticity": len(coord), "flags": lflags + flags})
    for _ in range(n_hydride):
        ligands.append({"smiles": "[H-]", "coordList": [0], "charge": -1,
                        "denticity": 1, "flags": ["hydride"]})
    if not ligands:
        raise BuildError("the metal has no ligands in the SMILES")
    metal_ox = total_charge - sum(l["charge"] for l in ligands)
    if not 0 <= metal_ox <= 8:
        raise BuildError(f"oxidation state {metal_ox} of {metal_sym} read from the "
                         "SMILES is outside 0..8")
    return {"metal": metal_sym, "metal_ox": int(metal_ox),
            "cn": int(sum(l["denticity"] for l in ligands)),
            "total_charge": total_charge, "ligands": ligands}


# ---------------------------------------------------------------------------
# spec -> tool input (needs the tool itself; runs in the worker)
# ---------------------------------------------------------------------------

def default_unpaired(metal: str, ox: int) -> int:
    """Architector's own default number of unpaired electrons.

    Its reference table when the oxidation state is the reference one, else
    the aufbau rule of mendeleev -- through the current mendeleev API, because
    the one Architector 0.0.10 calls is gone in mendeleev >= 1.0.
    """
    from architector import io_ptable
    import mendeleev

    if ox == io_ptable.metal_charge_dict.get(metal, 100):
        return int(io_ptable.metal_spin_dict[metal])
    return int(mendeleev.element(metal).ec.ionize(ox).unpaired_electrons())


def _ob_parses(smi: str) -> bool:
    from openbabel import openbabel as ob

    conv = ob.OBConversion()
    conv.SetInFormat("smi")
    m = ob.OBMol()
    return bool(conv.ReadString(m, smi)) and m.NumAtoms() > 0


def _architector_sites(lig: dict) -> int:
    """Core sites Architector gives one ligand: 3 for a 'sandwich' (every donor in one aromatic
    ring, more than two donors -- Architector's own test), else one per donor.  Architector fills
    coreCN minus its site count with water, so coreCN is counted the same way."""
    from architector import io_obabel

    c = lig["coordList"]
    if len(c) > 2:
        obmol = io_obabel.get_obmol_smiles(lig["smiles"])  # keep alive: rings point into it
        for ring in obmol.GetSSSR():
            if all(ring.IsInRing(x + 1) for x in c) and ring.IsAromatic():
                return 3
    return len(c)


def architector_input(spec: dict, params=None) -> dict:
    from architector import io_ptable
    from architector.io_core import Geometries

    if spec["metal"] not in io_ptable.all_metals:
        raise BuildError(f"Architector does not support the metal {spec['metal']}")
    ligs = []
    for l in spec["ligands"]:
        if not _ob_parses(l["smiles"]):
            raise BuildError(f"OpenBabel cannot read ligand {l['smiles']}")
        ligs.append({"smiles": l["smiles"], "coordList": list(l["coordList"])})
    core_cn = sum(_architector_sites(l) for l in ligs)
    if core_cn not in Geometries().cn_geo_dict:
        raise BuildError(f"Architector has no geometry for coordination number {core_cn}")
    p = {"metal_ox": int(spec["metal_ox"]),
         "metal_spin": default_unpaired(spec["metal"], int(spec["metal_ox"]))}
    p.update(params or {})
    return {"core": {"metal": spec["metal"], "coreCN": int(core_cn)},
            "ligands": ligs, "parameters": p}


_LICORES = None


def _ms_collides(s: str) -> bool:
    import difflib

    global _LICORES
    if _LICORES is None:
        from molSimplify.Scripts.io import getlicores
        _LICORES = list(getlicores().keys())
    if s in _LICORES:
        return True
    return max(difflib.SequenceMatcher(None, s, k).ratio() for k in _LICORES) > 0.6


def _smiles_variants(smi, coord):
    """Equivalent spellings of a ligand SMILES, donor positions re-mapped."""
    from rdkit import Chem

    m = Chem.MolFromSmiles(smi)
    if m is None:
        return
    Chem.Kekulize(m, clearAromaticFlags=True)
    for allh in ((True, False) if m.GetNumAtoms() <= 3 else (False, True)):
        for root in range(-1, m.GetNumAtoms()):
            s = Chem.MolToSmiles(m, kekuleSmiles=True, canonical=True,
                                 rootedAtAtom=root, allHsExplicit=allh)
            order = list(m.GetPropsAsDict(True, True)["_smilesAtomOutputOrder"])
            pos = {old: i for i, old in enumerate(order)}
            yield s, sorted(pos[c] for c in coord)


def molsimplify_inputs(spec: dict) -> list:
    """One molSimplify input per geometry of the coordination number."""
    if spec["cn"] not in MS_GEOMS:
        raise BuildError(f"molSimplify has no geometry for coordination number {spec['cn']}")
    if max(l["denticity"] for l in spec["ligands"]) > 6:
        raise BuildError("molSimplify cannot place a ligand with more than six donors")
    smis, cats = [], []
    for l in sorted(spec["ligands"], key=lambda l: -l["denticity"]):
        if not _ob_parses(l["smiles"]):
            raise BuildError(f"OpenBabel cannot read ligand {l['smiles']}")
        chosen = next(((s, c) for s, c in _smiles_variants(l["smiles"], l["coordList"])
                       if not _ms_collides(s)), None)
        if chosen is None:
            raise BuildError(f"ligand {l['smiles']} cannot be spelled so that molSimplify "
                             "does not mistake it for one of its dictionary ligands")
        smis.append(chosen[0])
        cats.append(chosen[1])
    spin = default_unpaired(spec["metal"], int(spec["metal_ox"]))
    base = {"-core": spec["metal"],
            "-lig": ",".join(smis),
            "-ligocc": ",".join("1" for _ in smis),
            "-smicat": "[" + ",".join("[" + ",".join(str(c + 1) for c in cc) + "]"
                                      for cc in cats) + "]",
            "-coord": str(spec["cn"]),
            "-oxstate": str(int(spec["metal_ox"])),
            "-spinmultiplicity": str(spin + 1),
            "-ff": "uff", "-ffoption": "BA",
            "-keepHs": ",".join("yes" for _ in smis)}
    return [(g, dict(base, **{"-geometry": g})) for g in MS_GEOMS[spec["cn"]]]


def _mace_donor_groups(mol, coord):
    """Connected components of the donor atoms in the ligand graph (sorted)."""
    cs = set(coord)
    seen, groups = set(), []
    for d in sorted(cs):
        if d in seen:
            continue
        comp, stack = [], [d]
        seen.add(d)
        while stack:
            a = stack.pop()
            comp.append(a)
            for n in mol.GetAtomWithIdx(a).GetNeighbors():
                j = n.GetIdx()
                if j in cs and j not in seen:
                    seen.add(j)
                    stack.append(j)
        groups.append(sorted(comp))
    return groups


def _mace_carbon_ring(mol, group):
    """The ring a hapto group is, when it is a whole 5- or 6-membered carbon ring."""
    if len(group) not in (5, 6):
        return None
    gs = set(group)
    if not all(mol.GetAtomWithIdx(i).GetAtomicNum() == 6 for i in group):
        return None
    for ring in mol.GetRingInfo().AtomRings():
        if len(ring) == len(gs) and set(ring) == gs:
            return list(ring)
    return None


def _mace_ring_anchor(rw, ring):
    """Give one ring carbon a free valence for the centroid; its index.

    Only the Lewis structure changes, never the atoms or their hydrogens:
    adjacent radical carbons are joined into a double bond; a radical carbon
    left without a double bond, or a charged / radical carbon, is the anchor;
    else a ring double bond at the anchor becomes single and its partner a
    carbocation (an sp2 cation keeps the ring planar for RDKit 2020.09, where a
    radical would be typed sp3 and MACE would read eta1 instead of the ring).
    """
    from rdkit import Chem

    rs = set(ring)
    n = len(ring)
    for k in range(n):
        i, j = ring[k], ring[(k + 1) % n]
        ai, aj = rw.GetAtomWithIdx(i), rw.GetAtomWithIdx(j)
        b = rw.GetBondBetweenAtoms(i, j)
        if (b is not None and b.GetBondType() == Chem.BondType.SINGLE
                and ai.GetNumRadicalElectrons() > 0 and aj.GetNumRadicalElectrons() > 0
                and not any(x.GetBondType() == Chem.BondType.DOUBLE
                            for x in list(ai.GetBonds()) + list(aj.GetBonds()))):
            b.SetBondType(Chem.BondType.DOUBLE)
            ai.SetNumRadicalElectrons(ai.GetNumRadicalElectrons() - 1)
            aj.SetNumRadicalElectrons(aj.GetNumRadicalElectrons() - 1)
    for i in ring:
        a = rw.GetAtomWithIdx(i)
        if a.GetNumRadicalElectrons() > 0 and not any(
                x.GetBondType() == Chem.BondType.DOUBLE for x in a.GetBonds()):
            a.SetNumRadicalElectrons(a.GetNumRadicalElectrons() - 1)
            return i
    for i in ring:
        a = rw.GetAtomWithIdx(i)
        if a.GetFormalCharge() != 0:
            a.SetFormalCharge(0)
            return i
        if a.GetNumRadicalElectrons() > 0:
            a.SetNumRadicalElectrons(a.GetNumRadicalElectrons() - 1)
            return i
    for i in ring:
        for b in rw.GetAtomWithIdx(i).GetBonds():
            j = b.GetOtherAtomIdx(i)
            if j in rs and b.GetBondType() == Chem.BondType.DOUBLE:
                b.SetBondType(Chem.BondType.SINGLE)
                p = rw.GetAtomWithIdx(j)
                p.SetFormalCharge(p.GetFormalCharge() + 1)
                return i
    return ring[0]


def mace_ligand(lig: dict) -> tuple:
    """A spec ligand as epic-MACE's ligand SMILES; ``(smiles, sites)``.

    Donor atoms carry atom-map number 1; each hapto group becomes one centroid
    dummy ``[*:1]`` (see the module docstring).  Raises :class:`BuildError`.
    """
    from rdkit import Chem

    m = Chem.MolFromSmiles(lig["smiles"])
    if m is None:
        raise BuildError(f"ligand {lig['smiles']} cannot be read by the RDKit of epic-MACE")
    try:
        Chem.Kekulize(m, clearAromaticFlags=True)
    except Exception as exc:
        raise BuildError(f"ligand {lig['smiles']} cannot be kekulized: {exc}") from exc
    for a in m.GetAtoms():          # the hydrogens are final
        a.SetNumExplicitHs(a.GetTotalNumHs())
        a.SetNoImplicit(True)
    rw = Chem.RWMol(m)
    sites = []
    for g in _mace_donor_groups(m, lig["coordList"]):
        if len(g) == 1:
            rw.GetAtomWithIdx(g[0]).SetAtomMapNum(1)
            sites.append({"kind": "atom", "elem": m.GetAtomWithIdx(g[0]).GetSymbol()})
            continue
        ring = _mace_carbon_ring(m, g)
        star = rw.AddAtom(Chem.Atom(0))
        rw.GetAtomWithIdx(star).SetAtomMapNum(1)
        if ring is not None:
            rw.AddBond(star, _mace_ring_anchor(rw, ring), Chem.BondType.SINGLE)
            sites.append({"kind": "hapto", "eta": len(g), "enc": "anchor"})
        else:
            gs = set(g)
            for b in list(m.GetBonds()):
                i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
                if i in gs and j in gs:
                    rw.RemoveBond(i, j)
            for i in g:
                rw.AddBond(star, i, Chem.BondType.SINGLE)
            sites.append({"kind": "hapto", "eta": len(g), "enc": "star"})
    mol = rw.GetMol()
    try:
        mol.UpdatePropertyCache(strict=False)
        Chem.SanitizeMol(mol)
    except Exception as exc:
        raise BuildError(f"ligand {lig['smiles']} cannot be written for epic-MACE: "
                         f"{str(exc)[:120]}") from exc
    return Chem.MolToSmiles(mol), sites


def mace_job(spec: dict, geometries: str = "extended") -> dict:
    """The epic-MACE input of a spec: ligands, central atom, geometries.

    ``{'geoms', 'ligands', 'CA', 'info'}``.  Raises :class:`BuildError` when no
    epic-MACE geometry has the number of sites.
    """
    if geometries not in MACE_GEOMS:
        raise ValueError(f"unknown epic-MACE geometry set {geometries!r} "
                         f"(known: {', '.join(sorted(MACE_GEOMS))})")
    ligs, sites = [], []
    for lig in spec["ligands"]:
        s, info = mace_ligand(lig)
        ligs.append(s)
        sites += info
    n_sites = len(sites)
    hapto = [(s["eta"], s["enc"]) for s in sites if s["kind"] == "hapto"]
    ox = spec.get("metal_ox")
    ca = (f"[{spec['metal']}+{ox}]" if isinstance(ox, int) and 0 < ox <= 8
          else f"[{spec['metal']}]")
    geoms = list(MACE_GEOMS[geometries].get(n_sites, []))
    if geometries == "extended" and n_sites == 2 and len(hapto) == 2:
        geoms = ["SAN"]
    if not geoms:
        have = ", ".join(f"{k} ({'/'.join(v)})" for k, v in sorted(MACE_GEOMS[geometries].items()))
        raise BuildError(f"epic-MACE has no geometry for {n_sites} donor sites "
                         f"(a hapto ligand is one site; it has: {have}"
                         + ("; two hapto sites: SAN" if geometries == "extended" else "") + ")")
    return {"geoms": geoms, "ligands": ligs, "CA": ca,
            "info": {"n_sites": n_sites, "hapto": hapto}}


# ---------------------------------------------------------------------------
# the worker (runs in the tool's interpreter)
# ---------------------------------------------------------------------------

def _run_architector(spec: dict, work: str, options: dict) -> tuple:
    from architector import build_complex
    from architector.io_process_input import inparse
    from architector import io_ptable

    params = {"temp_prefix": work.rstrip("/") + "/"}
    if options.get("mode", "full") == "full":
        # every distinct symmetry (isomer) per core geometry is relaxed and returned
        params.update({"n_symmetries": 10, "n_conformers": 10})
    inp = architector_input(spec, params)
    out = build_complex(inp)
    if not out and max(l["denticity"] for l in spec["ligands"]) >= 2:
        # Architector's own rescue for chelates: scaled metal radii.
        from architector.complex_construction import build_complex_driver
        for larger in (True, False):
            out = build_complex_driver(io_ptable.map_metal_radii(inparse(inp), larger=larger))
            out = {k: v for k, v in out.items() if "_init_only" not in k}
            if out:
                break
    frames = []
    for key, v in out.items():
        at = v.get("ase_atoms")
        if at is None:
            continue
        e = v.get("energy")
        frames.append({"label": str(key), "symbols": at.get_chemical_symbols(),
                       "coords": at.get_positions().tolist(),
                       "energy": float(e) if e is not None else None})
    return frames, {}


def _molsimplify_child_runner(inputs: dict) -> None:
    """startgen_pythonic of one molSimplify geometry, as the child sees it.

    Module level (not a closure): a spawn child re-imports this module in a
    fresh interpreter, and that import must not drag in anything beyond the
    standard library -- see the module docstring.  A Python error that
    startgen_pythonic raises is written to a small JSON file in the rundir
    (``-errorjson``) before the exit, so the parent can record the exception
    type and message instead of only "no structure written".
    """
    from molSimplify.Scripts.generator import startgen_pythonic
    try:
        startgen_pythonic(inputs, write=True)
    except BaseException as exc:
        path = inputs.get("-errorjson")
        if path:
            try:
                with open(path, "w") as fh:
                    json.dump({"type": type(exc).__name__, "message": str(exc)},
                              fh)
            except OSError:
                pass
        raise


def _molsimplify_child_error(rundir: str):
    """The (exception type, message) a failed child left in its rundir, else None."""
    try:
        data = json.loads((Path(rundir) / "delfin_error.json").read_text())
    except (OSError, ValueError):
        return None
    t = data.get("type")
    if not isinstance(t, str) or not t:
        return None
    m = data.get("message")
    return (t, m if isinstance(m, str) else "")


def _molsimplify_child(inputs: dict, timeout: float | None = None):
    """One startgen_pythonic attempt in a fresh child; (exit_code, signal, timed_out).

    A spawn context, not a fork: the child re-imports in a clean interpreter,
    so nothing this process may hold (a Voila kernel, an old libstdc++)
    reaches it, and a child that aborts can never take the caller down with it.
    Each attempt is bounded by *timeout*, else DEFAULT_TIMEOUT
    (DELFIN_EXTERNAL_BUILDER_TIMEOUT, like the other builder routes): a child
    that hangs is terminated, killed if still alive, and reported as timed out,
    with the exit code and signal left as None.  *timeout* lets a caller that
    carries its own wall budget join each attempt with only what is left of it,
    so the budget holds for the whole build, not per attempt.
    """
    ctx = multiprocessing.get_context("spawn")
    proc = ctx.Process(target=_molsimplify_child_runner, args=(inputs,))
    proc.start()
    proc.join(timeout if timeout is not None else DEFAULT_TIMEOUT)
    if proc.is_alive():
        proc.terminate()
        proc.join(5)
        if proc.is_alive():
            proc.kill()
            proc.join(5)
        return (None, None, True)
    code = proc.exitcode
    return (code, -code if isinstance(code, int) and code < 0 else None, False)


def _run_molsimplify(spec: dict, work: str, options: dict) -> tuple:
    import glob

    frames, per_geo = [], {}
    # The wall budget, when the caller gave one (build_frames gives molSimplify
    # one by default, as it does Molassembler): every attempt joins with the
    # smaller of DEFAULT_TIMEOUT and what is left of the budget, so the build
    # cannot outgrow the interpreter limit and lose every geometry it built;
    # a geometry the loop reaches after the deadline has already passed is
    # skipped before its first attempt and recorded as 'not started: wall
    # budget used' -- it is never attempted.
    deadline = (time.time() + float(options["wall_s"])
                if options.get("wall_s") else None)
    # What the wall budget cut: geometries never started, and geometries whose
    # last attempt the budget (not the per-attempt cap) stopped.
    n_geo, not_started, stopped = 0, 0, 0
    for geo, d in molsimplify_inputs(spec):
        n_geo += 1
        if deadline is not None and time.time() >= deadline:
            per_geo[geo] = "not started: wall budget used"
            not_started += 1
            continue
        rd = os.path.join(work, geo)
        name = f"delfin_{geo}"
        d = dict(d, **{"-rundir": rd + "/", "-name": name,
                       "-errorjson": os.path.join(rd, "delfin_error.json")})

        def attempt(dd):
            """One child attempt: (exit_code, signal, timed_out, xyz files,
            error text, join bound).  Bounded by DEFAULT_TIMEOUT, or by
            whatever is left of the wall budget when there is one and less
            than that; the bound the child actually joined with is returned
            last, so a record can say the time that was really spent, not
            just the per-attempt cap."""
            if deadline is not None:
                # min(DEFAULT_TIMEOUT, time left): the attempt never outlives
                # the per-attempt cap, and never outlives the budget.
                left = max(0.0, deadline - time.time())
                bound = min(DEFAULT_TIMEOUT, left)
                c, s, t = _molsimplify_child(dict(dd), bound)
            else:
                bound = DEFAULT_TIMEOUT
                c, s, t = _molsimplify_child(dict(dd))
            xs = sorted(glob.glob(os.path.join(rd, "**", name + ".xyz"),
                                  recursive=True))
            err = _molsimplify_child_error(rd)
            return c, s, t, xs, err, bound

        def timed_out_text(bound):
            """The record for a hung attempt: the join bound it actually spent,
            whole seconds (at least one), and '(wall budget)' when the budget,
            not the per-attempt cap, set that bound."""
            secs = max(1, round(bound))
            text = f"{secs} s"
            if deadline is not None and bound < DEFAULT_TIMEOUT:
                text += " (wall budget)"
            return text

        code, sig, timed_out, xyzs, _first_err, bound = attempt(d)
        if timed_out or sig is not None or code != 0 or not xyzs:
            # A failed attempt, in every form the child can take: the
            # bond-length ANN -- a Keras 2.2 model current Keras cannot
            # load -- aborting it by signal with no exception to catch here,
            # a Python error / quit() exiting it non-zero, or an exit (or a
            # crash) that left no structure.  The build itself does not need
            # the ANN, so retry it without.  A non-zero exit with a (partial)
            # xyz is failed too: the xyz is discarded with the rundir.
            per_geo[geo + "_ann"] = (f"ANN attempt timed out after {timed_out_text(bound)}"
                                     if timed_out
                                     else f"ANN attempt aborted by signal {sig}"
                                     if sig is not None
                                     else f"ANN attempt exited with code {code}"
                                     if code != 0
                                     else "ANN attempt wrote no structure")
            import shutil
            shutil.rmtree(rd, ignore_errors=True)
            rcode, rsig, rtimeout, xyzs, rerr, rbound = attempt(dict(d, **{"-skipANN": "True"}))
            if rtimeout or rsig is not None or rcode != 0 or not xyzs:
                # The retry failed too.  Record its exit code / signal, and
                # the exception it passed back through the rundir, if any;
                # an attempt that ran out of time is recorded as timed out
                # either way.  An exception passed back by a child that died
                # by signal is recorded with that signal: the exception is
                # what the child tried to say, the signal is how it ended.
                if rtimeout:
                    per_geo[geo] = f"timed out after {timed_out_text(rbound)}"
                    if deadline is not None and rbound < DEFAULT_TIMEOUT:
                        stopped += 1
                elif rerr is not None:
                    # The exception the child left in its rundir, with how the
                    # attempt ended: by signal, or with its exit code.  An
                    # empty message is recorded without the colon, so no branch
                    # can print a bare ": ".
                    rtype, rmsg = rerr
                    per_geo[geo] = ((f"{rtype}: {rmsg[:160]}"
                                     if rmsg else f"{rtype}")
                                    + (f" (aborted by signal {rsig})"
                                       if rsig is not None
                                       else f" (exit code {rcode})"))
                elif rsig is not None:
                    per_geo[geo] = f"aborted by signal {rsig}"
                elif rcode != 0:
                    per_geo[geo] = f"exited with code {rcode}"
                else:
                    per_geo[geo] = "no structure written"
                continue
        per_geo[geo] = "ok"
        for f in xyzs:
            ln = Path(f).read_text().splitlines()
            n = int(ln[0].split()[0])
            syms, xyz = [], []
            for row in ln[2:2 + n]:
                p = row.split()
                syms.append(p[0])
                xyz.append([float(p[1]), float(p[2]), float(p[3])])
            frames.append({"label": geo, "symbols": syms, "coords": xyz, "energy": None})
    extra = {"per_geometry": per_geo}
    if not_started or stopped:
        # Only a cut run carries this key.
        extra["deadline_cut"] = {
            "unit": "geometries",
            "cut_by": "wall budget of the build deadline",
            "wall_budget_s": round(float(options["wall_s"]), 1),
            "geometries_built": sum(1 for v in per_geo.values() if v == "ok"),
            "geometries_total": n_geo,
            "geometries_not_started": not_started,
            "geometries_stopped": stopped,
            "frames_returned": len(frames),
        }
    return frames, extra


def _run_mace(spec: dict, work: str, options: dict) -> tuple:
    import mace

    opts = dict(MACE_DEFAULTS, **(options or {}))
    job = mace_job(spec, opts["geometries"])
    frames, per_geo = [], {}
    for geom in job["geoms"]:
        try:
            X = mace.ComplexFromLigands(job["ligands"], job["CA"], geom)
            # As MACE's own command line does before a stereomer search: every
            # donor mapped (and marked) alike, the complex rebuilt from that.
            for idx in X._DAs:
                X.mol.GetAtomWithIdx(idx).SetAtomMapNum(1)
                X.mol.GetAtomWithIdx(idx).SetIsotope(1)
            X = mace.ComplexFromMol(X.mol, X.geom)
            stereomers = X.GetStereomers("all", False, None, False)
        except Exception as exc:
            text = str(exc).strip().splitlines()
            per_geo[geom] = f"{type(exc).__name__}: {text[0][:160] if text else ''}"
            continue
        n_before = len(frames)
        for k, x in enumerate(stereomers):
            try:
                x.AddConformers(numConfs=int(opts["num_confs"]),
                                maxAttempts=int(opts["max_attempts"]), rmsThresh=-1)
            except Exception:
                continue
            if not x.GetNumConformers():
                continue
            x.OrderConfsByEnergy()
            for j in range(x.GetNumConformers()):
                block = x.ToXYZBlock(j).splitlines()
                n = int(block[0])
                try:
                    e = json.loads(block[1]).get("E")
                except ValueError:
                    e = None
                syms, xyz = [], []
                for row in block[2:2 + n]:
                    p = row.split()
                    if p[0] == "X":      # a hapto centroid, not an atom
                        continue
                    syms.append(p[0])
                    xyz.append([float(p[1]), float(p[2]), float(p[3])])
                frames.append({"label": f"{geom}-iso{k}-conf{j}", "symbols": syms,
                               "coords": xyz, "energy": float(e) if e is not None else None})
        mine = frames[n_before:]
        mine.sort(key=lambda f: (f["energy"] is None, f["energy"] or 0.0))
        frames[n_before:] = mine
        per_geo[geom] = (f"{len(stereomers)} stereomers, {len(frames) - n_before} frames"
                         if len(frames) > n_before else
                         f"{len(stereomers)} stereomers, no conformer embedded")
    return frames, {"per_geometry": per_geo, "mace_input": {k: job[k] for k in ("ligands", "CA")}}


def _is_the_tool(key: str) -> bool:
    """Whether the importable module is the tool and not a namesake.

    ``import mace`` is also the MACE machine-learning potential (mace-torch),
    which DELFIN installs into its own environment; epic-MACE is the one with
    ``ComplexFromLigands``.
    """
    if key != "mace":
        return True
    try:
        import mace
    except Exception:
        return False
    return hasattr(mace, "ComplexFromLigands")


_RUNNERS = {"architector": _run_architector, "molsimplify": _run_molsimplify,
            "mace": _run_mace}


def _smiles_tool_runner(key: str):
    """The build of rxembed / Molassembler / MetalloGen (one definition, shared with the
    cluster batch worker)."""
    from delfin.cluster_bench.tool_workers import smiles_tools
    return smiles_tools.RUNNERS[key], smiles_tools.NotExpressible


def _missing_module(key: str) -> str:
    """The first module a build of *key* needs that this interpreter cannot find, or ''.

    Every module DELFIN's installer counts the tool by (:data:`delfin.installer.TOOLS`),
    not only the tool's own package: MeCoBi's sat there without stk and every
    build failed on importing it. Asked here, in the interpreter the build runs
    in, rather than with ``installer.present`` -- that looks at the managed
    environment on disk, and a build may run from another one
    (``DELFIN_<TOOL>_PYTHON``, ``python=``).
    """
    import importlib.util

    modules = [TOOLS[key]["module"]]
    try:
        from delfin import installer

        tool = next((t for t in installer.TOOLS if t.own_env == key), None) or installer.find(key)
        if tool is not None:
            modules.extend(tool.modules)
    except Exception:                                     # noqa: BLE001 - the tool's own module still counts
        pass
    for module in dict.fromkeys(modules):
        try:
            if importlib.util.find_spec(module) is None:
                return module
        except (ImportError, ValueError):
            return module
    return ""


def _worker(tool: str, request_path: str, result_path: str, environ=None, stop=None) -> int:
    # rdkit before any tool: see the module docstring (libstdc++).  Only Molassembler's
    # environment has no rdkit, and it needs none; everywhere else a missing rdkit is an error.
    result = {"frames": [], "error": None}
    try:
        key = tool_key(tool)
        info = TOOLS[key]
        if key == "molassembler":
            try:
                from rdkit import RDLogger  # noqa: F401
                RDLogger.DisableLog("rdApp.*")
            except ImportError:
                pass
        elif not info.get("in_process"):
            # (in process: the builder silences RDKit's log for its own build
            # only -- this process's log is the caller's)
            from rdkit import RDLogger  # noqa: F401
            RDLogger.DisableLog("rdApp.*")
        req = json.loads(Path(request_path).read_text())
        if info.get("in_process"):
            # DELFIN's own interpreter builds it (etkdg): no managed environment,
            # no worker of its own.  The request's options and the environment
            # build_frames was given reach the runner (ETKDG_CONFORMERS rides
            # either: the funnel's option, or the environment).
            from delfin.common.etkdg_builder import BuildStopped, NotExpressible, run_etkdg
            try:
                frames, extra = run_etkdg(req["smiles"], req["work"],
                                          req.get("options") or {},
                                          os.environ if environ is None else environ,
                                          stop=stop)
            except NotExpressible as exc:
                result["error"] = str(exc)
                result["not_expressible"] = True
            except BuildStopped as exc:
                result["error"] = str(exc)
                result["stopped"] = True
            else:
                result.update(extra)
                result["frames"] = frames
        elif _missing_module(key) or not _is_the_tool(key):
            result["error"] = not_installed_message(key, sys.executable)
            result["not_installed"] = True
        elif key in SMILES_TOOLS:
            runner, not_expressible = _smiles_tool_runner(key)
            source = req["smiles"] if info.get("smiles_input") else req.get("spec")
            if source is None:
                source = split_complex_smiles(req["smiles"])
            if not info.get("smiles_input"):
                result["spec"] = source
            try:
                frames, extra = runner(source, req["work"], req.get("options") or {})
            except not_expressible as exc:
                frames, extra = [], {}
                result["error"] = str(exc)
                result["not_expressible"] = True
            result.update(extra)
            result["frames"] = frames
            if not frames and not result["error"]:
                detail = "; ".join(f"{k}: {v}" for k, v in extra.get("per_geometry", {}).items())
                result["error"] = (f"{info['display']} returned no structure"
                                   + (f" ({detail})" if detail else ""))
        else:
            # A spec cut by the caller (spec_in_caller) is taken as it is.
            spec = req.get("spec") or split_complex_smiles(req["smiles"])
            result["spec"] = spec
            frames, extra = _RUNNERS[key](spec, req["work"], req.get("options") or {})
            result.update(extra)
            result["frames"] = frames
            if not frames:
                detail = "; ".join(f"{k}: {v}" for k, v in extra.get("per_geometry", {}).items())
                result["error"] = (f"{TOOLS[key]['display']} returned no structure"
                                   + (f" ({detail})" if detail else ""))
    except BuildError as exc:
        result["error"] = str(exc)
    except (Exception, SystemExit) as exc:
        import traceback
        result["error"] = f"{type(exc).__name__}: {exc}"
        result["traceback"] = traceback.format_exc()[-3000:]
    if result_path is None:
        # The in-process caller (etkdg) reads the dict directly.
        return result
    Path(result_path).write_text(json.dumps(result))
    return 0


# ---------------------------------------------------------------------------
# the one entry point
# ---------------------------------------------------------------------------

def _xyz_body(symbols, coords) -> str:
    return "\n".join(f"{s}  {x:.6f}  {y:.6f}  {z:.6f}" for s, (x, y, z) in zip(symbols, coords))


class _Stopped(Exception):
    """The builder was stopped or ended by the login-node guard
    (delfin.hpc_guard); ``noted`` is what the guard noted, ``("", "")`` if
    nothing."""

    def __init__(self, noted=("", "")):
        super().__init__(noted[1])
        self.noted = noted


def _wait_watching(proc, timeout):
    """``proc.wait(timeout)`` that raises :class:`_Stopped` for a stopped one,
    and for one the guard ended (its memory rule; otherwise only "exit -15")."""
    import time as _time

    from delfin import hpc_guard

    started = _time.time()
    deadline = _time.monotonic() + float(timeout)
    while True:
        try:
            proc.wait(timeout=max(0.0, min(5.0, deadline - _time.monotonic())))
            noted = hpc_guard.guard_note(proc.pid, since=started) if proc.returncode else ("", "")
            if noted[1]:
                raise _Stopped(noted)
            return
        except subprocess.TimeoutExpired:
            if hpc_guard.is_stopped(proc.pid):
                raise _Stopped(hpc_guard.guard_note(proc.pid, since=started)) from None
            if _time.monotonic() >= deadline:
                raise


def _deadline_report(report, key, timeout, frames, cut=None):
    """Fill *report* (a caller's dict, or None) with what a time limit cut off.

    The frames still come back as they are (none, when the limit left none);
    the report only says the ensemble is incomplete: the builder, its limit in
    seconds, the frames returned and the builder's own counts of what it
    reached (``cut``: Molassembler's isomers embedded of those enumerated in
    the shapes its time shares stopped, molSimplify's geometries built of
    those it had).  Nothing is written when no limit cut the build.
    """
    if report is None:
        return
    # Without the builder's counts the outer limit killed the build process:
    # only the frames it had finished are known, not how many it would have built.
    entry = {"stage": "build", "tool": key, "deadline_s": int(timeout),
             **(cut or {"unit": "frames",
                        "cut_by": "outer time limit (build process stopped)"}),
             "frames_returned": len(frames)}
    report.update({"deadline_truncated": True, **entry})


def _in_process_frames(info, frames, result):
    """An in-process build's frames as ``(xyz_body, n_atoms, label)``, every
    label carrying what the subprocess builders' labels carry (the energy
    and its unit) and what the build's own record says about the ensemble:
    the force field, the frames its stereo check dropped, and a time limit
    that cut it short (a partial ensemble says so)."""
    notes = [str(result.get("optimiser") or "")]
    if result.get("stereo_dropped"):
        notes.append(f"{result['stereo_dropped']} stereo-changed conformer(s) dropped")
    if result.get("timed_out"):
        notes.append(f"partial ensemble: time limit {result.get('wall_s'):g} s, "
                     f"{result.get('n_optimised', 0)} of "
                     f"{result.get('n_conformers_requested', '?')} conformers optimised")
        import logging
        logging.getLogger(__name__).warning("%s: %s", info["display"], notes[-1])
    note = "; ".join(n for n in notes if n)
    out = []
    for i, f in enumerate(frames, start=1):
        label = f"{info['display']} {f.get('label') or i}"
        e = f.get("energy")
        if e is not None:
            label += f" (E = {e:.4f} {info.get('energy_unit', '')}"
            label += f", {note})" if note else ")"
        elif note:
            label += f" ({note})"
        out.append((_xyz_body(f["symbols"], f["coords"]), len(f["symbols"]), label))
    return out


def partial_ensemble_note(labels):
    """``'partial (time limit X s, n of N optimised)'`` when the frame labels
    say a time limit cut the ensemble short (:func:`_in_process_frames`),
    else ``None``: the line the funnel's build log carries."""
    import re
    for label in labels:
        m = re.search(r"partial ensemble: time limit (\S+) s, (\d+) of (\S+) "
                      r"conformers optimised", str(label))
        if m:
            return f"partial (time limit {m[1]} s, {m[2]} of {m[3]} optimised)"
    return None


def build_frames(tool: str, smiles: str, *, options=None, python=None,
                 timeout=None, workdir=None, environ=None, report=None):
    """Build *smiles* with *tool*; ``([(xyz_body, n_atoms, label), ...], error)``.

    Frames come back lowest energy first when the tool gives energies (it is
    Architector's order anyway; a frame without an energy goes last), else in
    the tool's order (epic-MACE: geometry by geometry, lowest energy first
    within each).  The time limit is *timeout*, else
    ``DELFIN_EXTERNAL_BUILDER_TIMEOUT``, else the tool's own (MetalloGen
    7200 s), else 1800 s; MetalloGen writes each finished arrangement to a
    partial xyz that a time-out keeps and names.  *error* is ``None``
    on success, else a message for the user.  *options* for Architector:
    ``{'mode': 'full'}`` (default: every isomer it finds) or ``'default'``
    (its own defaults, one structure per core geometry).  For epic-MACE:
    :data:`MACE_DEFAULTS` (``geometries`` ``'extended'`` or ``'paper'``,
    ``num_confs``, ``max_attempts``).  For rxembed, Molassembler and MetalloGen:
    ``RXEMBED_DEFAULTS`` / ``MOLASSEMBLER_DEFAULTS`` / ``METALLOGEN_DEFAULTS``
    of :mod:`delfin.cluster_bench.tool_workers.smiles_tools`; MetalloGen gets
    the ORCA that DELFIN finds (``orca`` overrides it).  *report*, when a dict is
    given, receives ``deadline_truncated`` and the counts when a time limit cut
    the ensemble short (:func:`_deadline_report`); it stays empty otherwise.
    """
    kwargs = dict(options=options, python=python, timeout=timeout,
                  workdir=workdir, environ=environ, report=report)
    if not TOOLS[tool_key(tool)].get("in_process"):
        return _build_frames_with_token(tool, smiles, **kwargs)
    # An in-process build registers before any work, so a new build's cancel
    # that comes while this one still prepares its input reaches it, and it
    # unregisters on every exit path, an early error included.
    from delfin.common import build_registry
    token = build_registry.InProcessBuild()
    build_registry.started(token)
    try:
        return _build_frames_with_token(tool, smiles, token=token, **kwargs)
    finally:
        build_registry.finished(token)


def _build_frames_with_token(tool: str, smiles: str, *, options=None, python=None,
                             timeout=None, workdir=None, environ=None, token=None,
                             report=None):
    """:func:`build_frames`' work; *token* is the in-process build's cancel
    token, registered by it."""
    key = tool_key(tool)
    info = TOOLS[key]
    # The one input rule (delfin.common.constructor_inputs.input_for): the form this
    # tool builds best from and the worker options it asks for (rxembed: the dative
    # form, every polyhedron; Molassembler: charge-separated, every shape
    # combination).  Every entry point builds through here, so the dashboard's
    # buttons, CONTROL and the pipeline block hand the same input; an option the
    # caller passes wins over the rule's.
    from delfin.common.constructor_inputs import input_for
    best = input_for(key, smiles)
    smiles = best["smiles"]
    if best["options"]:
        options = dict(best["options"], **(options or {}))
    if info.get("in_process"):
        # DELFIN's own interpreter builds it: no subprocess, no interpreter of
        # its own to resolve — an in_process entry carries no python_env and
        # tool_python would raise on it (own_env -> KeyError).
        python = None
    else:
        python = python or tool_python(key, environ)
    if python == sys.executable:
        import importlib.util
        if importlib.util.find_spec(info["module"]) is None:
            return [], not_installed_message(key, python)
    if info.get("needs_orca") and not (options or {}).get("orca"):
        try:
            from delfin.qm_runtime import find_tool_executable
            orca = find_tool_executable("orca")
        except Exception:                                 # noqa: BLE001
            orca = None
        if not orca:
            return [], (f"{info['display']} runs here only with its ORCA calculator (GFN2-xTB "
                        "through ORCA; its default calculator needs Gaussian), and no ORCA "
                        "executable was found. Install ORCA or put it on PATH.")
        options = dict(options or {}, orca=str(orca))
    spec = None
    if info.get("spec_in_caller"):
        # Cut here, with DELFIN's RDKit; the tool's environment may carry an
        # RDKit years older (epic-MACE: 2020.09) that only has to write it out.
        try:
            spec = split_complex_smiles(smiles)
        except BuildError as exc:
            return [], f"{info['display']}: {exc}"
    import delfin

    repo_root = str(Path(delfin.__file__).resolve().parent.parent)
    env = dict(os.environ if environ is None else environ)
    if info.get("managed_env"):
        # Another Python version: nothing of this one's paths may reach it.
        env["PYTHONPATH"] = repo_root
        env["PYTHONNOUSERSITE"] = "1"
    else:
        env["PYTHONPATH"] = repo_root + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    env["PYTHONHASHSEED"] = "0"
    for var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
        env.setdefault(var, "1")
    # On a login node every builder keeps to one core (delfin.hpc_guard).
    from delfin import hpc_guard
    env.update(hpc_guard.login_build_env())
    env.setdefault("OMP_STACKSIZE", "1G")
    if timeout is None:
        named = (os.environ.get("DELFIN_EXTERNAL_BUILDER_TIMEOUT") or "").strip()
        timeout = float(named) if named else float(info.get("timeout", DEFAULT_TIMEOUT))
    timeout = float(timeout)

    tmp = tempfile.mkdtemp(prefix=f"delfin_{key}_", dir=workdir)
    work = os.path.join(tmp, "work")
    os.makedirs(work, exist_ok=True)
    request_path = os.path.join(tmp, "request.json")
    result_path = os.path.join(tmp, "result.json")
    log_path = os.path.join(tmp, "tool.log")
    partial_path = os.path.join(tmp, "partial.xyz")
    run_options = dict(options or {})
    if info.get("partial_frames"):
        run_options.setdefault("partial_xyz", partial_path)
    if key in ("molassembler", "molsimplify"):
        # Each shape combination / each geometry gets its share of what is
        # left before the limit: molSimplify may take two attempts per
        # geometry, and the outer kill must not fire mid-retry and lose
        # every geometry built so far.
        run_options.setdefault("wall_s", max(30.0, timeout - 60.0))
        run_options["deadline"] = time.time() + timeout - 60.0
    elif info.get("in_process"):
        # No subprocess to kill: the in-process builder keeps to the limit
        # itself (etkdg_builder: the embed's timeout, then step by step).
        run_options.setdefault("wall_s", timeout)
    Path(request_path).write_text(json.dumps(
        {"smiles": str(smiles).strip(), "work": work, "options": run_options,
         "spec": spec}))
    if info.get("in_process"):
        # DELFIN's own interpreter builds it (etkdg): no subprocess, no
        # environment of its own, so no tool_python lookup — an in_process
        # entry carries no python_env and tool_python would raise.  The temp
        # dir goes on every exit path, an exception included.  The build is
        # registered like a subprocess build (build_frames), so a new build in
        # the same editor cancels it (build_registry.cancel).
        import shutil
        cancelled = token.cancelled if token is not None else None
        try:
            result = _worker(key, request_path, None, environ=environ, stop=cancelled)
            frames = result.get("frames") or []
            if result.get("timed_out"):
                # Its own time limit (wall_s = the build limit) stopped the
                # ensemble: the conformers optimised of those asked for.
                _deadline_report(report, key, timeout, frames, cut={
                    "unit": "conformers",
                    "cut_by": "the builder's own time limit",
                    "conformers_embedded": result.get("n_confs"),
                    "conformers_optimised": result.get("n_optimised"),
                    "conformers_requested": result.get("n_conformers_requested")})
            if result.get("error") and not frames:
                return [], f"{info['display']}: {result['error']}"
            return _in_process_frames(info, frames, result), None
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
    cmd = [python, "-m", "delfin.common.external_builders", key, request_path, result_path]
    keep = os.environ.get("DELFIN_EXTERNAL_BUILDER_KEEP", "0") == "1"
    # A build from the environment DELFIN's installer made holds that
    # environment's lock shared: no update replaces it under the build, and
    # while one is running (another kernel, another process) nothing starts.
    import contextlib
    lock = contextlib.ExitStack()
    if info.get("managed_env") and python == managed_python(key, environ):
        try:
            lock.enter_context(env_lock(key, exclusive=False, environ=environ))
        except EnvBusy:
            import shutil
            shutil.rmtree(tmp, ignore_errors=True)
            return [], (f"{info['display']} is being installed or updated right now; "
                        "build again when that has finished.")
    try:
        with open(log_path, "w") as log:
            try:
                proc = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT,
                                        cwd=work, env=env, start_new_session=True)
            except OSError as exc:
                return [], f"{info['display']} could not be started with {python}: {exc}"
            from delfin.common import build_registry
            build_registry.started(proc)
            try:
                _wait_watching(proc, timeout)
            except _Stopped as stop:
                from delfin.common.manta_build import kill_process_group
                kill_process_group(proc)
                return [], hpc_guard.stopped_message(info['display'], stop.noted)
            except subprocess.TimeoutExpired:
                from delfin.common.manta_build import kill_process_group
                kill_process_group(proc)
                if key == "molassembler":
                    # Molassembler returns the frames it finished; the other
                    # partial-frames builders keep them on disk and name the file.
                    if os.path.exists(partial_path) and os.path.getsize(partial_path):
                        keep = True
                        from delfin.cluster_bench.tool_workers.smiles_tools import st_read_xyz_frames
                        out = []
                        for _c, syms, coords in st_read_xyz_frames(partial_path):
                            lbl = "%s frame %d" % (info['display'], len(out) + 1)
                            out.append((_xyz_body(syms, coords), len(syms), lbl))
                        _deadline_report(report, key, timeout, out)
                        return out, (f"partial: deadline; {info['display']} did not finish "
                                     f"within {int(timeout)} s; finished frames read from "
                                     f"{partial_path}")
                    _deadline_report(report, key, timeout, [])
                    return [], f"{info['display']} did not finish within {int(timeout)} s"
                # No frame comes back, but the time limit, not the molecule,
                # ended the build: the caller's report says so.
                _deadline_report(report, key, timeout, [])
                if os.path.exists(partial_path) and os.path.getsize(partial_path):
                    keep = True
                    return [], (f"{info['display']} did not finish within {int(timeout)} s; "
                                f"the arrangements it finished are kept in {partial_path}")
                return [], f"{info['display']} did not finish within {int(timeout)} s"
            finally:
                build_registry.finished(proc)
        if not os.path.exists(result_path):
            tail = Path(log_path).read_text(errors="replace")[-600:]
            keep = True
            return [], (f"{info['display']} ended without a result (exit code "
                        f"{proc.returncode}); log kept in {log_path}:\n{tail}")
        res = json.loads(Path(result_path).read_text())
        frames = res.get("frames") or []
        if res.get("traceback"):
            keep = True
        cut = res.get("deadline_cut")
        if res.get("error") and not frames:
            if cut:
                # No frame, and the time limit cut at least one shape or
                # geometry (the others may have failed for other reasons):
                # the build failed, and the report says the limit had a part.
                _deadline_report(report, key, timeout, [], cut=cut)
            return [], f"{info['display']}: {res['error']}"
        if (frames and not info.get("keep_order")
                and any(f.get("energy") is not None for f in frames)):
            # Lowest energy first; a frame without an energy (a failed relaxation) last.
            frames = sorted(frames, key=lambda f: (f.get("energy") is None, f.get("energy") or 0.0))
        out = []
        for i, f in enumerate(frames, start=1):
            e = f.get("energy")
            label = f"{info['display']} {f.get('label') or i}"
            if e is not None:
                # Architector: its xTB energy in ASE units; epic-MACE: UFF;
                # MetalloGen: GFN2-xTB through ORCA, Hartree.
                label += f" (E = {e:.4f} {info.get('energy_unit', 'eV')})"
            out.append((_xyz_body(f["symbols"], f["coords"]), len(f["symbols"]), label))
        if cut:
            _deadline_report(report, key, timeout, out, cut=cut)
        return out, None
    finally:
        lock.close()
        if not keep:
            import shutil
            shutil.rmtree(tmp, ignore_errors=True)


def build_first_xyz(tool: str, smiles: str, **kwargs):
    """The first frame as an XYZ body, for the CONTROL pipeline: the lowest-energy one when
    the tool gives energies (Architector, MetalloGen), else the tool's first (epic-MACE: the
    lowest of its first geometry; rxembed / Molassembler: first conformer of the first isomer)."""
    frames, error = build_frames(tool, smiles, **kwargs)
    if error:
        return None, error
    if not frames:
        return None, f"{TOOLS[tool_key(tool)]['display']} returned no structure"
    return frames[0][0], None


if __name__ == "__main__":
    if len(sys.argv) != 4:
        print("usage: python -m delfin.common.external_builders TOOL REQUEST.json RESULT.json")
        sys.exit(2)
    sys.exit(_worker(*sys.argv[1:]))
