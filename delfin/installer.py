"""Everything DELFIN can install, and the one place that says how.

What DELFIN installs used to be listed wherever something got installed: the
shell installer, the on-demand installs in :mod:`delfin.qm_health`, the tool
registry the Tools tab reads, the CENSO auto-install of the browser workflows.
The lists drifted, and each drift was a bug somebody met -- g-xTB installable
from the structure editor and absent from Settings, a request for cclib that
installed CENSO and Packmol besides, a switch spelt ``INSTALL_TORCHANI`` on one
side and ``INSTALL_ANI2X`` on the other, the Tools tab installing into a
directory the resolver never reads.

This module is the list, and :func:`install` is the way through it. The family
installers under ``qm_tools/``, ``analysis_tools/``, ``mlp_tools/``,
``csp_tools/`` and ``ai_tools/`` still do the work; what is asked of them is
decided here.

Nothing outside the standard library is imported at module level, so the shell
installer can read the list with any Python before DELFIN's venv exists::

    python -m delfin.installer --list
    python -m delfin.installer --profile standard
    python -m delfin.installer --install crest gxtb ketcher
    python -m delfin.installer --update          # every installed tool
    python -m delfin.installer --repair          # check, and fix what is broken
"""

from __future__ import annotations

import contextlib
import os
import re
import shlex
import signal
import shutil
import subprocess
import sys
import threading
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Dict, Iterable, List, Optional, Tuple

#: In the order they are installed and listed.
GROUPS: Tuple[str, ...] = ("qm", "analysis", "mlp", "csp", "ai", "bio", "py", "ketcher")

#: What the test gate needs to run the suite, by module name. Kept in one
#: tuple so the catalog tool's presence check and its install command name
#: the same packages and never drift apart.
TEST_GATE_MODULES: Tuple[str, ...] = ("pytest", "pytest_timeout")

PROFILES: Tuple[str, ...] = ("core", "standard", "all")


@dataclass(frozen=True)
class Tool:
    """One installable thing.

    ``switch`` is the ``INSTALL_*`` variable of a family installer that does
    everything whose switch is not turned off; the QM installer takes names as
    arguments instead and has none. ``modules`` are the imports that prove a
    Python package is there. ``licensed`` tools are never part of a profile or
    an automatic install: they are installed when somebody names them.
    ``own_env`` names the :mod:`delfin.common.external_builders` tool (or program) whose
    interpreter the package lives in, for a tool that cannot live in DELFIN's
    own environment (epic-MACE needs Python 3.7): its installer builds that
    environment, and ``modules`` are looked for there, not here: every one of
    them (a dotted one by its file), the first being what a build imports,
    which a repair imports. MeCoBi's own package sat there without stk and
    counted as installed while every build failed on importing it.
    ``dist`` is the distribution that proves the tool is in that environment
    when it is not the environment's own (an extra stack added to an
    environment that already exists, like orca-mlips' MACE). ``notice`` is
    said before the tool is installed: the licence a licensed tool comes
    under and what its user has to do. ``unpackaged`` says why a tool cannot
    be installed at all (no package exists, only a repository of scripts or a
    web service): it is in no profile, and naming it says so instead of
    running an installer that can only fail.
    """

    name: str
    group: str
    label: str
    switch: str = ""
    modules: Tuple[str, ...] = ()
    aliases: Tuple[str, ...] = ()
    licensed: bool = False
    size: str = ""
    own_env: str = ""
    dist: str = ""
    notice: str = ""
    unpackaged: str = ""


_TORCH = "it brings PyTorch with it, which is a large download"

TOOLS: Tuple[Tool, ...] = (
    # QM programs. install_qm_tools.sh takes these names, aliases included.
    Tool("xtb", "qm", "xtb"),
    Tool("gxtb", "qm", "g-xTB", aliases=("g-xtb",)),
    Tool("mopac", "qm", "MOPAC"),
    Tool("crest", "qm", "CREST"),
    Tool("dftb+", "qm", "DFTB+", aliases=("dftbplus",)),
    Tool("xtb4stda", "qm", "xtb4stda/sTDA", aliases=("stda",)),
    Tool("std2", "qm", "std2"),
    # Analysis: install_analysis_tools.sh.
    Tool("censo", "analysis", "CENSO", switch="INSTALL_CENSO", aliases=("c2anmr", "nmrplot")),
    Tool("anmr", "analysis", "anmr", switch="INSTALL_ANMR"),
    Tool("cclib", "analysis", "cclib", switch="INSTALL_CCLIB", modules=("cclib",)),
    Tool("morfeus", "analysis", "morfeus", switch="INSTALL_MORFEUS", modules=("morfeus",),
         aliases=("morfeus-ml",)),
    Tool("nglview", "analysis", "nglview", switch="INSTALL_NGLVIEW", modules=("nglview",)),
    Tool("packmol", "analysis", "Packmol", switch="INSTALL_PACKMOL"),
    # GFN2/GFN1 energies and gradients in process (PyPI wheels for every
    # current Python); the viewer's live hand, the coordinate drive and the
    # pull under load take their gradients from it where xtb's own Python
    # module is missing.  The climb keeps xtb's own program.
    Tool("tblite", "analysis", "tblite", switch="INSTALL_TBLITE", modules=("tblite",)),
    Tool("multiwfn", "analysis", "Multiwfn", switch="INSTALL_MULTIWFN", licensed=True),
    # Machine-learning potentials: install_mlp_tools.sh.
    Tool("ani2x", "mlp", "TorchANI", switch="INSTALL_ANI2X", modules=("torchani",),
         aliases=("torchani",), size=_TORCH),
    Tool("aimnet2", "mlp", "AIMNet2", switch="INSTALL_AIMNET2", modules=("aimnet2calc",),
         aliases=("aimnet2calc",), size=_TORCH),
    Tool("mace", "mlp", "MACE", switch="INSTALL_MACE", modules=("mace",), size=_TORCH),
    Tool("chgnet", "mlp", "CHGNet", switch="INSTALL_CHGNET", modules=("chgnet",), size=_TORCH),
    Tool("m3gnet", "mlp", "M3GNet", switch="INSTALL_M3GNET", modules=("matgl",),
         aliases=("matgl",), size=_TORCH),
    Tool("schnetpack", "mlp", "SchNetPack", switch="INSTALL_SCHNETPACK", modules=("schnetpack",),
         size=_TORCH),
    Tool("nequip", "mlp", "NequIP", switch="INSTALL_NEQUIP", modules=("nequip",), size=_TORCH),
    Tool("alignn", "mlp", "ALIGNN", switch="INSTALL_ALIGNN", modules=("alignn",), size=_TORCH),
    # Crystal structure prediction: install_csp_tools.sh.
    Tool("genarris", "csp", "Genarris", aliases=("gnrs",)),
    # AI tools: install_ai_tools.sh.
    Tool("molformer", "ai", "MoLFormer", switch="INSTALL_MOLFORMER", modules=("transformers",)),
    Tool("chemberta", "ai", "ChemBERTa", switch="INSTALL_CHEMBERTA", modules=("transformers",)),
    Tool("unimol", "ai", "Uni-Mol", switch="INSTALL_UNIMOL", modules=("unimol_tools",)),
    # REINVENT4, MatterGen, CDVAE and AiZynthFinder each in an environment of
    # their own (micromamba): pip cannot put any of them beside DELFIN (REINVENT4
    # and CDVAE are not on PyPI; MatterGen pins a CUDA 11.8 torch and numpy<2,
    # AiZynthFinder Python < 3.13 and numpy<2, CDVAE Python 3.8 and torch 1.8).
    Tool("reinvent", "ai", "REINVENT4", switch="INSTALL_REINVENT", modules=("reinvent",),
         own_env="reinvent", size=_TORCH),
    Tool("synthemol", "ai", "SyntheMol", switch="INSTALL_SYNTHEMOL", modules=("synthemol",)),
    # No package exists for these four: they are in no profile, and naming one
    # says where it is instead of a pip that can only fail.
    Tool("geomol", "ai", "GeoMol", switch="INSTALL_GEOMOL", modules=("geomol",),
         unpackaged="it is a repository of training and sampling scripts with no package "
                    "(github.com/PattanaikL/GeoMol); nothing installs it"),
    Tool("torsional_diffusion", "ai", "torsional-diffusion", switch="INSTALL_TORSIONAL_DIFFUSION",
         modules=("torsional_diffusion",), aliases=("torsional-diffusion",),
         unpackaged="it is a repository of training and sampling scripts with no package "
                    "(github.com/gcorso/torsional-diffusion); nothing installs it"),
    Tool("mattergen", "ai", "MatterGen", switch="INSTALL_MATTERGEN", modules=("mattergen",),
         own_env="mattergen", size=_TORCH),
    Tool("cdvae", "ai", "CDVAE", switch="INSTALL_CDVAE", modules=("cdvae",),
         own_env="cdvae", size=_TORCH),
    Tool("aizynthfinder", "ai", "AiZynthFinder", switch="INSTALL_AIZYNTHFINDER",
         modules=("aizynthfinder",), own_env="aizynthfinder"),
    Tool("localretro", "ai", "LocalRetro", switch="INSTALL_LOCALRETRO", modules=("localretro",),
         unpackaged="it is a repository of training and prediction scripts with no package "
                    "(github.com/kaist-amsg/LocalRetro); nothing installs it"),
    Tool("rxnmapper", "ai", "RXNMapper", switch="INSTALL_RXNMAPPER", modules=("rxnmapper",)),
    Tool("deepchem", "ai", "DeepChem", switch="INSTALL_DEEPCHEM", modules=("deepchem",)),
    Tool("admetlab", "ai", "ADMETlab", switch="INSTALL_ADMETLAB", modules=("admetlab3",),
         unpackaged="ADMETlab 3.0 is a web service (admetlab3.scbdd.com) with no package to "
                    "install"),
    Tool("molsimplify", "ai", "molSimplify", switch="INSTALL_MOLSIMPLIFY", modules=("molSimplify",)),
    Tool("architector", "ai", "architector", switch="INSTALL_ARCHITECTOR", modules=("architector",)),
    # Python 3.7 + RDKit 2020.09 in an environment of its own (micromamba).
    Tool("epic_mace", "ai", "epic-MACE", switch="INSTALL_EPIC_MACE", modules=("mace",),
         aliases=("epic-mace",), own_env="mace"),
    # Each in an environment of its own (micromamba), called as an external program:
    # rxembed needs Python >= 3.12 and RDKit >= 2026.9.1; Molassembler and MetalloGen
    # Python 3.11.  MetalloGen is run with its ORCA calculator only (it needs ORCA).
    Tool("rxembed", "ai", "rxembed", switch="INSTALL_RXEMBED", modules=("rxembed",),
         own_env="rxembed"),
    Tool("molassembler", "ai", "Molassembler", switch="INSTALL_MOLASSEMBLER",
         modules=("scine_molassembler",), aliases=("scine-molassembler",), own_env="molassembler"),
    Tool("metallogen", "ai", "MetalloGen", switch="INSTALL_METALLOGEN", modules=("MetalloGen",),
         own_env="metallogen"),
    # MeCoBi (MIT, v0.1.1, pinned commit 1e6b047ec3db), in an environment of its own
    # (micromamba); its GFN2-xTB relaxation needs xtb beside its interpreter.
    # Found by what a build imports (smiles_tools.run_mecobi: mecobi.pipeline,
    # which imports stk, whose MCHammer optimiser imports mchammer) and the
    # torch of its ligand perception; "mecobi" alone was there without them.
    Tool("mecobi", "ai", "MeCoBi", switch="INSTALL_MECOBI",
         modules=("mecobi.pipeline", "stk", "mchammer", "torch"), own_env="mecobi"),
    # orca-mlips, the ProgExt program of ORCA's ExtOpt (MLIP GOAT / Opt), in an
    # environment of its own (micromamba): a CUDA build of PyTorch and the
    # aimnet2 (MIT) and orb (Apache-2.0) plugins, whose pins DELFIN's own
    # environment cannot hold. Built by install_ai_tools.sh, where the
    # environments of their own are built; ExtOpt names its absolute
    # orca-mlips-<backend> (delfin.mlp_tools.orca_mlips.resolve_progext).
    Tool("orca_mlips", "ai", "orca-mlips (ORCA ExtOpt MLIPs: AIMNet2, ORB)",
         switch="INSTALL_ORCA_MLIPS", modules=("orca_mlips_plugins",),
         aliases=("orca-mlips",), own_env="orca_mlips",
         size="it brings a CUDA build of PyTorch with it, several GB"),
    # The two orca-mlips plugins whose weights are not licence-clean for any
    # use: installed only when named (licensed), each saying its terms first.
    # MACE's stack goes into the environment above (mace-torch beside the
    # torch there); UMA's has one of its own (fairchem-core pins torch~=2.13.0
    # and e3nn>=0.5, which that torch and MACE's e3nn==0.4.4 exclude).
    Tool("orca_mlips_mace", "ai", "orca-mlips MACE plugin (mace-torch)",
         switch="INSTALL_ORCA_MLIPS_MACE", modules=("mace",), aliases=("orca-mlips-mace",),
         licensed=True, own_env="orca_mlips", dist="mace-torch",
         size="mace-torch and its dependencies, into the orca-mlips environment",
         notice="MACE foundation-model weights (MACE-OMOL-0, MACE-OFF, MACE-MP) are under "
                "the Academic Software License: non-commercial (academic) use only. "
                "https://mace-docs.readthedocs.io/en/latest/guide/foundation_models.html"),
    Tool("orca_mlips_uma", "ai", "orca-mlips UMA plugin (fairchem-core)",
         switch="INSTALL_ORCA_MLIPS_UMA", modules=("fairchem",), aliases=("orca-mlips-uma",),
         licensed=True, own_env="orca_mlips_uma",
         size="an environment of its own with a CUDA PyTorch and fairchem-core, several GB",
         notice="UMA weights are under the FAIR Chemistry licence and gated on HuggingFace: "
                "they download only with your own HuggingFace login after you accept the "
                "model terms at https://huggingface.co/facebook/UMA. Log in once with "
                "'hf auth login' (older huggingface_hub: 'huggingface-cli login'); "
                "DELFIN never handles the token."),
    # orca-external-tools (FACCTs, GPL-3.0), the faster ExtOpt provider: one
    # long-lived model server per job and a slim client as ProgExt
    # (delfin.mlp_tools.oet). Its own environment with a CUDA PyTorch and the
    # aimnet2 extra; a separately installed program DELFIN starts, never vendored.
    Tool("orca_external_tools", "ai", "orca-external-tools (ORCA ExtOpt server: AIMNet2)",
         switch="INSTALL_ORCA_EXTERNAL_TOOLS", modules=("oet",),
         aliases=("orca-external-tools", "oet"), own_env="oet",
         size="it brings a CUDA build of PyTorch with it, several GB"),
    Tool("plotly", "ai", "plotly", switch="INSTALL_PLOTLY", modules=("plotly",)),
    # Python packages DELFIN needs to do its own work, installed with pip
    # into the session venv -- never --user / ~/.local. A missing pytest
    # was installed with ``pip install --user`` in a field session; being
    # in this group is what makes it offered as a proposal instead.
    Tool("pytest", "py", "pytest", modules=TEST_GATE_MODULES,
         size="small; it runs every DELFIN test"),
    # The structure editor, fetched into DELFIN's published directory.
    Tool("ketcher", "ketcher", "Ketcher"),
)

from delfin.tools.bio.environments import RECIPES as _BIO_RECIPES
TOOLS += tuple(Tool(item.name, "bio", item.name, modules=item.modules,
                    size=f"{item.release.size:,} bytes; pinned {item.release.system} {item.release.machine} release" if item.release else "",
                    notice="GNINA: requires a compatible host NVIDIA driver for GPU use; no driver installation." if item.name == "gnina" else "",
                    aliases=tuple(command for command in item.commands if command != item.name))
               for item in _BIO_RECIPES.values())

_BY_NAME: Dict[str, Tool] = {}
for _tool in TOOLS:
    for _key in (_tool.name, *_tool.aliases):
        _BY_NAME[_key.lower()] = _tool


class UnknownTool(KeyError):
    """A name that is not in :data:`TOOLS`."""


def find(name: str) -> Optional[Tool]:
    """The tool a name or alias stands for, or None."""
    return _BY_NAME.get(str(name or "").strip().lower())


def names(group: Optional[str] = None) -> List[str]:
    return [tool.name for tool in TOOLS if group is None or tool.group == group]


def profile(which: str) -> List[str]:
    """What a profile installs. Licensed and unpackaged tools are in none of them."""
    if which == "core":
        return []
    if which == "standard":
        return [tool.name for tool in TOOLS
                if not tool.licensed and tool.group in ("qm", "analysis", "py", "ketcher")]
    if which == "all":
        return [tool.name for tool in TOOLS if not tool.licensed and not tool.unpackaged]
    raise KeyError(f"unknown profile: {which} (one of {', '.join(PROFILES)})")


def plan(requested: Iterable[str]) -> Dict[str, List[Tool]]:
    """The tools asked for, by group and in install order, each once."""
    wanted: List[Tool] = []
    unknown: List[str] = []
    for name in requested:
        tool = find(name)
        if tool is None:
            unknown.append(str(name))
        elif tool not in wanted:
            wanted.append(tool)
    if unknown:
        raise UnknownTool(", ".join(unknown))
    grouped: Dict[str, List[Tool]] = {}
    for group in GROUPS:
        members = [tool for tool in TOOLS if tool in wanted and tool.group == group]
        if members:
            grouped[group] = members
    return grouped


def switches(group: str) -> Tuple[str, ...]:
    """Every ``INSTALL_*`` switch the installer of *group* has."""
    return tuple(tool.switch for tool in TOOLS if tool.group == group and tool.switch)


def switch_env(group: str, wanted: Iterable[object]) -> Dict[str, str]:
    """Each switch of *group* off, and the wanted ones on.

    All of them, not only the wanted ones: these installers do everything whose
    switch is not turned off, so asking for one means naming all the others.
    """
    chosen = set()
    for item in wanted:
        tool = item if isinstance(item, Tool) else find(str(item))
        if tool is not None and tool.switch:
            chosen.add(tool.switch)
    return {switch: ("1" if switch in chosen else "0") for switch in switches(group)}


def qm_installable() -> Tuple[str, ...]:
    """Every name the QM installer accepts."""
    out: List[str] = []
    for tool in TOOLS:
        if tool.group == "qm":
            out.extend((tool.name, *tool.aliases))
    return tuple(out)


def packages() -> Dict[str, Dict[str, str]]:
    """Python modules that can be installed on demand, and what installs each."""
    out: Dict[str, Dict[str, str]] = {}
    for tool in TOOLS:
        if (tool.group not in ("analysis", "mlp", "ai") or tool.licensed or tool.own_env
                or tool.unpackaged):
            continue
        for module in tool.modules:
            if module in out:
                continue
            spec = {"family": tool.group, "flag": tool.switch, "label": tool.label, "tool": tool.name}
            if tool.size:
                spec["size"] = tool.size
            out[module] = spec
    return out


# ---- Running the installers --------------------------------------------------

_SCRIPTS: Dict[str, Tuple[str, str, Tuple[str, ...]]] = {
    "qm": ("stage_packaged_qm_tools", "install_qm_tools.sh", ("DELFIN_QM_ROOT", "DELFIN_QM_TOOLS_ROOT")),
    "analysis": ("stage_packaged_analysis_tools", "install_analysis_tools.sh", ("DELFIN_ANALYSIS_TOOLS_ROOT",)),
    "mlp": ("stage_packaged_mlp_tools", "install_mlp_tools.sh", ("DELFIN_MLP_TOOLS_ROOT",)),
    "csp": ("stage_packaged_csp_tools", "install_csp_tools.sh", ("DELFIN_CSP_TOOLS_ROOT",)),
    "ai": ("stage_packaged_ai_tools", "install_ai_tools.sh", ("DELFIN_AI_TOOLS_ROOT",)),
}


def _stage(group: str) -> Path:
    """The user's copy of a family's installer -- where the Settings buttons install.

    The AI tools' at :func:`delfin.common.external_builders.ai_tools_root`
    (``DELFIN_AI_TOOLS_ROOT`` when set): where DELFIN looks for their
    environments and where their locks are, so an install with a root of its
    own is the environment its lock guards.
    """
    from delfin import runtime_setup

    stage = getattr(runtime_setup, _SCRIPTS[group][0])
    if group == "ai":
        from delfin.common import external_builders

        return Path(stage(external_builders.ai_tools_root()))
    return Path(stage())


def _run(command: List[str], *, cwd: Path, env: Dict[str, str],
         on_line: Optional[Callable[[str], None]], timeout: Optional[float]) -> Tuple[bool, List[str]]:
    """Run an installer, handing on each line as it is printed."""
    lines: List[str] = []
    try:
        process = subprocess.Popen(
            command, cwd=str(cwd), env=env, text=True,
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
            start_new_session=True,
        )
    except OSError as exc:
        return False, [f"the installer could not be started: {exc}"]
    def stop_group():
        try:
            os.killpg(process.pid, signal.SIGKILL)
        except (ProcessLookupError, PermissionError):
            if process.poll() is None:
                process.kill()
    timer = threading.Timer(timeout, stop_group) if timeout else None
    if timer is not None:
        timer.start()
    try:
        assert process.stdout is not None
        for raw in process.stdout:
            text = raw.rstrip("\n")
            lines.append(text)
            if on_line is not None:
                try:
                    on_line(text)
                except Exception:
                    pass
        process.wait()
    finally:
        if timer is not None:
            timer.cancel()
    if timer is not None and process.returncode is not None and process.returncode < 0:
        lines.append(f"stopped after {timeout:.0f} s")
    return process.returncode == 0, lines


def _core_constraints(root: Path) -> Optional[Path]:
    """DELFIN's own requirements as a pip constraints file, or None.

    Every pip the family installers start is held to them. Installed without,
    MACE pulled numpy 2.4 and Uni-Mol numpy 2.2 into the environment DELFIN
    runs in, which requires numpy<2 -- rdkit, pymol and mendeleev with it. A
    tool that cannot live with DELFIN's pins now fails to install and is
    reported missing, instead of breaking what everything else runs on.
    """
    try:
        from importlib.metadata import requires

        wanted = [line for line in (requires("delfin-complat") or []) if "extra ==" not in line]
    except Exception:
        return None
    if not wanted:
        return None
    target = root / "delfin_core_constraints.txt"
    try:
        target.write_text("\n".join(wanted) + "\n", encoding="utf-8")
    except OSError:
        return None
    return target


_COMPILER_VARS = (("CC", "gcc"), ("CXX", "g++"), ("FC", "gfortran"), ("F77", "gfortran"), ("F90", "gfortran"))
_FLAG_VARS = ("CFLAGS", "CXXFLAGS", "FFLAGS", "FCFLAGS")
# "gcc (GCC) 13", "GNU Fortran ...", and Debian/Ubuntu's "gcc (Ubuntu 13.3.0-...) 13.3.0".
_GNU_BANNER = re.compile(r"GCC|GNU|^(gcc|g\+\+|cc|c\+\+) \(")
_INTEL_FLAG = re.compile(r"(^|\s)-a?x[A-Z]")


def _compiler_is_gnu(command: str) -> bool:
    try:
        done = subprocess.run([command.split()[0], "--version"], capture_output=True, text=True, timeout=20)
    except (OSError, IndexError, subprocess.SubprocessError):
        return False
    first = (done.stdout or "").splitlines()[:1]
    return bool(first) and bool(_GNU_BANNER.search(first[0]))


def _has_foreign_toolchain(env: Dict[str, str]) -> bool:
    if any(env.get(var) and not _compiler_is_gnu(env[var]) for var, _ in _COMPILER_VARS):
        return True
    return any(_INTEL_FLAG.search(env.get(var, "")) for var in _FLAG_VARS)


def gnu_build_env(env: Dict[str, str]) -> Tuple[Dict[str, str], str]:
    """The environment a tool build runs in, and what was set aside ('' if nothing).

    The same rule install.sh applies (use_gnu_toolchain / use_own_openmpi), for
    the two routes that do not go through it: the Settings tab's install
    buttons and the install a calculation starts when it needs a tool. Beside a
    compiler module that is not GNU (HAICORE loads Intel oneAPI: CC=icx,
    CFLAGS=-xCORE-AVX2, MPICC at an icx-built OpenMPI 5.0) builds get the
    system's gcc/g++/gfortran without the shell's flags, and MPI builds the
    OpenMPI ~/.delfin_env.sh names. Anything else is returned unchanged;
    DELFIN_KEEP_COMPILER_ENV=1 keeps it in any case.
    """
    if env.get("DELFIN_KEEP_COMPILER_ENV") == "1" or not _has_foreign_toolchain(env):
        return env, ""
    out = dict(env)
    changed = [var for var in _FLAG_VARS if out.pop(var, "")]
    for var, gnu in _COMPILER_VARS:
        was = out.get(var, "")
        if shutil.which(gnu, path=out.get("PATH")):
            if was and was != gnu:
                changed.append(var)
            out[var] = gnu
        elif was:
            changed.append(var)
            out.pop(var)
    ompi = out.get("OPENMPI_PREFIX", "")
    if ompi and os.access(os.path.join(ompi, "bin", "mpicc"), os.X_OK):
        out.update(MPICC=os.path.join(ompi, "bin", "mpicc"), MPICXX=os.path.join(ompi, "bin", "mpicxx"),
                   MPIFC=os.path.join(ompi, "bin", "mpifort"), MPIRUN=os.path.join(ompi, "bin", "mpirun"),
                   MPI_ROOT=ompi)
        from delfin.common.paths import search_path

        out["PATH"] = search_path(os.path.join(ompi, "bin"), inherited=out.get("PATH"))
        out["LD_LIBRARY_PATH"] = search_path(os.path.join(ompi, "lib"),
                                             inherited=out.get("LD_LIBRARY_PATH"))
    return out, ("builds use the system GNU compilers; set aside from this shell: " + " ".join(changed)
                 + " (DELFIN_KEEP_COMPILER_ENV=1 keeps them)")


def _install_family(group: str, tools: List[Tool], *, on_line, env, timeout) -> Tuple[bool, List[str]]:
    import sysconfig

    root = _stage(group)
    script = root / _SCRIPTS[group][1]
    run_env = os.environ.copy()
    # Into the interpreter that will import what is installed.
    run_env.setdefault("DELFIN_PYTHON", sys.executable)
    # And its commands on the PATH, as they are for anybody using DELFIN. Run
    # from a shell whose venv is not activated, an installer that had just put
    # c2anmr into the venv looked for it on the PATH and said it was missing.
    scripts = sysconfig.get_path("scripts")
    if scripts:
        from delfin.common.paths import search_path

        run_env["PATH"] = search_path(scripts, inherited=run_env.get("PATH"))
    for variable in _SCRIPTS[group][2]:
        run_env[variable] = str(root)
    constraints = _core_constraints(root)
    if constraints is not None:
        run_env["PIP_CONSTRAINT"] = str(constraints)
    run_env.update(switch_env(group, tools))
    if group == "qm" and any(tool.name == "std2" for tool in tools):
        # std2 has no binary release; the Settings button builds it too.
        run_env.setdefault("INSTALL_STD2_FROM_SOURCE", "1")
    if env:
        run_env.update({str(key): str(value) for key, value in env.items()})
    run_env, toolchain_note = gnu_build_env(run_env)
    if toolchain_note:
        _say(on_line, toolchain_note)
    command = ["bash", str(script)]
    if group == "qm":
        command.extend(tool.name for tool in tools)
    return _run(command, cwd=root, env=run_env, on_line=on_line, timeout=timeout)


def _install_ketcher(on_line, force: bool, timeout: Optional[float]) -> Tuple[bool, List[str]]:
    from delfin.dashboard import ketcher

    lines: List[str] = []

    def say(text: str) -> None:
        lines.append(text)
        if on_line is not None:
            try:
                on_line(text)
            except Exception:
                pass

    kept = ketcher.stored_version()
    if kept and not force:
        say(f"Ketcher {kept} is already installed at {ketcher.stored_directory()}")
        return True, lines
    result = ketcher.install(on_line=say, timeout=timeout or 900.0, folder=ketcher.stored_directory())
    say(str(result.get("status") or ""))
    return bool(result.get("ok")), lines


def _install_python_tools(tools: List[Tool], *, on_line=None,
                          timeout: Optional[float] = None) -> Tuple[bool, List[str]]:
    """Install ``py``-group tools with pip, into the session venv only.

    These are Python packages DELFIN needs to do its own work. The argv is
    :func:`python_tools_install_argv`, of which the command a proposal shows
    is the quoted form, so the shown and the run install are the same --
    the same no-``--user``, session-venv rule holds for both.
    """
    lines: List[str] = []

    def say(text: str) -> None:
        lines.append(text)
        if on_line is not None:
            try:
                on_line(text)
            except Exception:
                pass

    ok = True
    for tool in tools:
        argv = python_tools_install_argv(tool)
        if not argv:
            say(f"{tool.name}: no install command (not a py-group tool?)")
            ok = False
            continue
        say(f"installing {tool.name}")
        done = subprocess.run(argv, capture_output=True,
                              text=True, timeout=timeout or 1800.0)
        if done.returncode != 0:
            ok = False
            say((done.stderr or done.stdout or "pip failed").strip()[:400])
    return ok, lines


#: What makes each family's installer update rather than keep what is there --
#: the same switches the update buttons in Settings have always used.
_UPDATE_ENV: Dict[str, Dict[str, str]] = {
    "qm": {"FORCE_REDOWNLOAD": "1", "FORCE_CONDA_UPDATE": "1"},
    "analysis": {"FORCE_REINSTALL": "1", "CENSO_PREFER_LATEST": "1"},
    "mlp": {"FORCE_REINSTALL": "1"},
    "csp": {"FORCE_REINSTALL": "1"},
    "ai": {"FORCE_REINSTALL": "1"},
}


def _lock_environments(locks: "contextlib.ExitStack", tools: List[Tool],
                       update: bool) -> Tuple[List[Tool], List[str], List[str]]:
    """Take the lock of every environment of its own this run will build or
    replace (:func:`delfin.common.external_builders.env_lock`), into *locks*.

    An update replaces every one named; an install only builds what is not
    there. Returns ``(busy, refused, held)``: the tools whose environment is in
    use -- a build running from it, or an install or update in another kernel
    or process --, why a lock could not be taken at all (its lock file cannot
    be opened, or is a symbolic link), and the names of the environments whose
    lock is held. With anything busy or refused nothing is held: the family's
    installer is not run.
    """
    from delfin.common import external_builders

    wanted = [tool for tool in tools if tool.own_env and (update or not present(tool))]
    taken: Dict[str, Tool] = {}
    busy: List[Tool] = []
    refused: List[str] = []
    held: List[str] = []
    for tool in sorted(wanted, key=lambda t: str(external_builders.env_lock_path(t.own_env))):
        path = str(external_builders.env_lock_path(tool.own_env))
        if path in taken:
            continue
        try:
            locks.enter_context(external_builders.env_lock(tool.own_env, exclusive=True))
            taken[path] = tool
            held.append(Path(external_builders.managed_python(tool.own_env)).parent.parent.name)
        except external_builders.EnvBusy:
            busy.append(tool)
        except external_builders.EnvLockUnavailable as exc:
            refused.append(f"{tool.label}: not updated or installed, no lock can be taken on its "
                           f"environment -- {exc}")
    if busy or refused:
        locks.close()
    return busy, refused, held


def install(requested: Iterable[str], *, on_line: Optional[Callable[[str], None]] = None,
            env: Optional[Dict[str, str]] = None, timeout: Optional[float] = None,
            force: bool = False, update: bool = False) -> Dict[str, object]:
    """Install the named tools, each family's installer run once.

    ``update`` fetches and reinstalls what is already there instead of keeping
    it. Returns ``{'ok': bool, 'results': [{'group', 'tools', 'ok', 'lines'}]}``.
    One family failing does not stop the next: a missing compiler for Genarris
    is no reason to leave CREST uninstalled.
    """
    results: List[Dict[str, object]] = []
    for group, tools in plan(requested).items():
        for tool in [tool for tool in tools if tool.unpackaged and not present(tool)]:
            line = f"{tool.label} cannot be installed: {tool.unpackaged}"
            _say(on_line, line)
            results.append({"group": group, "tools": [tool.name], "ok": False,
                            "missing": [tool.name], "lines": [line]})
        tools = [tool for tool in tools if not tool.unpackaged]
        if not tools:
            continue
        for tool in tools:
            if tool.notice:
                _say(on_line, f"{tool.label}: {tool.notice}")
        if group == "ketcher":
            ok, lines = _install_ketcher(on_line, force or update, timeout)
        elif group == "py":
            ok, lines = _install_python_tools(tools, on_line=on_line, timeout=timeout)
        elif group == "bio":
            from delfin.tools.bio import environments
            result = environments.install([tool.name for tool in tools], on_line=on_line, timeout=timeout or 1800, repair=force or update)
            ok = result["ok"]
            lines = [line for row in result["results"] for line in row["lines"]]
        else:
            with contextlib.ExitStack() as locks:
                busy, refused, held = _lock_environments(locks, tools, update)
                if busy or refused:
                    said = list(refused)
                    if busy:
                        said.append(f"{', '.join(tool.label for tool in busy)}: its environment is "
                                    "in use (a build from it, or another install or update, is "
                                    "running); try again when that has finished")
                    for line in said:
                        _say(on_line, line)
                    entry = {"group": group, "tools": [tool.name for tool in tools],
                             "ok": False, "missing": [], "lines": said}
                    if busy:
                        entry["busy"] = [tool.name for tool in busy]
                    results.append(entry)
                    continue
                group_env = dict(_UPDATE_ENV.get(group, {})) if update else {}
                group_env.update(env or {})
                # The environments whose lock this process holds: install_ai_tools.sh
                # takes the same lock when run by hand, and not these (it would wait
                # on its own caller).
                group_env["DELFIN_HELD_ENV_LOCKS"] = " ".join(held)
                ok, lines = _install_family(group, tools, on_line=on_line, env=group_env,
                                            timeout=timeout)
        # Asked afterwards, not taken from the exit code: these installers say
        # "Packmol installation requires conda" and still return 0.
        missing = [tool.name for tool in tools if not present(tool)]
        if missing:
            ok = False
            lines = list(lines) + [f"not installed after its installer ran: {' '.join(missing)}"]
            _say(on_line, lines[-1])
        results.append({"group": group, "tools": [tool.name for tool in tools], "ok": ok,
                        "missing": missing, "lines": lines})
    return {"ok": all(result["ok"] for result in results), "results": results}


# ---- What is there, updating it, putting it right ----------------------------

def _say(on_line: Optional[Callable[[str], None]], text: str) -> None:
    if on_line is not None:
        try:
            on_line(text)
        except Exception:
            pass


def _module_present(module: str) -> bool:
    import importlib.util

    try:
        return importlib.util.find_spec(module) is not None
    except (ImportError, ValueError):
        return False


def _own_python(tool: Tool) -> Optional[str]:
    """The interpreter of a tool with an environment of its own, if there is one."""
    from delfin.common import external_builders

    python = external_builders.tool_python(tool.own_env)
    if python == sys.executable or not os.access(python, os.X_OK):
        return None
    return python


def _own_env_has(tool: Tool, python: str) -> bool:
    """Whether *tool*'s package sits in the site-packages beside *python*.

    By its distribution metadata when the environment's entry names the
    distribution (``dist``: orca-mlips, whose package is not named like it),
    else by the files of every one of its modules. Read from disk; that
    interpreter is not run.
    """
    prefix = Path(python).resolve().parent.parent
    from delfin.common import external_builders

    dist = tool.dist or external_builders.own_env(tool.own_env).get("dist")
    if dist:
        # By the *.dist-info directory names, normalised (PEP 503): a listing,
        # never importlib.metadata, whose path lookups are cached by the
        # directory's mtime and missed a stack added within the same tick.
        import re

        def norm(name: str) -> str:
            return re.sub(r"[-_.]+", "_", name).lower()

        wanted = norm(dist)
        for site in prefix.glob("lib/python*/site-packages"):
            try:
                names = [entry.name for entry in site.iterdir()]
            except OSError:
                continue
            if any(name.endswith(".dist-info")
                   and norm(name[:-len(".dist-info")].partition("-")[0]) == wanted
                   for name in names):
                return True
        return False
    def on_disk(site: Path, module: str) -> bool:
        path = site.joinpath(*module.split("."))
        return (path / "__init__.py").is_file() or path.with_name(path.name + ".py").is_file()

    return any(tool.modules and all(on_disk(site, module) for module in tool.modules)
               for site in prefix.glob("lib/python*/site-packages"))


def _probe_name(tool: Tool) -> str:
    """The name qm_health checks a program under."""
    return "gnrs" if tool.name == "genarris" else tool.name


def session_python() -> str:
    """The interpreter DELFIN may install into: the venv this process runs
    inside, or ``sys.executable`` when there is no venv.

    This is the ONLY target a python install is offered against -- the
    session venv, never the user's home (no ``--user``, no ``~/.local``).
    Deliberately a plain determinant, cheap to call and easy to test.
    """
    if hasattr(sys, "base_prefix") and sys.base_prefix != sys.prefix:
        # We are inside a venv; its interpreter is the one that imports
        # what is installed, so that is what pip must run under.
        return str(Path(sys.prefix) / ("bin" if os.name != "nt" else "Scripts")
                   / ("python.exe" if os.name == "nt" else "python"))
    return sys.executable


def _plain_interpreter(value: str) -> Optional[str]:
    """``value`` as a bare interpreter path, or None if it is not one.

    The only thing this function lets through is a plain executable path:
    the session venv's Python. Anything that could smuggle a pip flag in
    with the interpreter -- a ``--user``, a ``--target``, a ``-m``, a
    whitespace-separated extra argument -- is refused so that the command
    builder below can never emit an install outside the session venv, no
    matter what an override passes in.
    """
    value = (value or "").strip()
    if not value:
        return None
    if " " in value or "\t" in value:          # anything but one word
        return None
    if value.startswith("-"):                  # a flag, not a path
        return None
    return value


def python_tools_install_command(tool: Tool, *, python: str = "") -> str:
    """The exact command that puts *tool* into the session venv.

    ``tool`` is a ``py``-group tool (a Python package DELFIN needs). The
    command is pinned to the session venv's interpreter and names the
    tool's modules as packages, with no ``--user`` and no ``--target``:
    either would move the install outside the only place it is offered
    into.

    ``python`` is only ever a bare interpreter path for testing; anything
    that is not one is refused and the session venv stands in, so an
    override can never become a way around the no-``--user``/no-``--target``
    rule.

    Pure: no interpreter is run to build the string.
    """
    return " ".join(shlex.quote(a)
                    for a in python_tools_install_argv(tool, python=python))


def python_tools_install_argv(tool: Tool, *, python: str = "") -> List[str]:
    """:func:`python_tools_install_command` as an argv list, [] if none.

    What :func:`_install_python_tools` runs. Kept as a list so an
    interpreter path with a space stays one argument; the string form
    quotes it, which the bash gate reads back to the same path.
    """
    if not tool or tool.group != "py":
        return []
    packages = [_pip_package(m) for m in (tool.modules or ())]
    if not packages:
        return []
    py = _plain_interpreter(python) or session_python()
    return [py, "-m", "pip", "install", *packages]


def _pip_package(module: str) -> str:
    """The pip distribution name for an installed module name.

    pytest's dist name equals its module name; the test gate's time-out
    plugin ships as ``pytest-timeout`` while importing as
    ``pytest_timeout``. Only the pair the catalog declares matters, so a
    tiny map keeps them in one place.
    """
    return "pytest-timeout" if module == "pytest_timeout" else module


def present(tool: Tool) -> bool:
    """Whether *tool* is installed where DELFIN looks. Found, nothing run."""
    if tool.group == "bio":
        from delfin.tools.bio import environments
        return environments.present(tool.name)
    if tool.group == "ketcher":
        from delfin.dashboard import ketcher

        return bool(ketcher.stored_version())
    if tool.own_env:
        python = _own_python(tool)
        return bool(python) and _own_env_has(tool, python)
    if tool.modules:
        return any(_module_present(module) for module in tool.modules)
    import sysconfig

    scripts = sysconfig.get_path("scripts")
    if scripts and os.access(os.path.join(scripts, _probe_name(tool)), os.X_OK):
        return True
    from delfin import qm_health

    return bool(qm_health.check_tool(_probe_name(tool), depth="present").present)


def installed() -> List[str]:
    return [tool.name for tool in TOOLS if present(tool)]


def update(requested: Optional[Iterable[str]] = None, *,
           on_line: Optional[Callable[[str], None]] = None,
           timeout: Optional[float] = None) -> Dict[str, object]:
    """Update the named tools, or every tool that is installed.

    Only what is there when nothing is named: an update that installed forty
    tools nobody had asked for would be an install.
    """
    wanted = list(requested) if requested else installed()
    if not wanted:
        return {"ok": True, "results": []}
    return install(wanted, on_line=on_line, timeout=timeout, update=True)


def _imports(module: str, timeout: float = 300.0, python: Optional[str] = None) -> Tuple[bool, str]:
    """Whether *module* imports in a fresh interpreter -- found, not guessed."""
    env = None
    if python:
        # Another environment, maybe another Python version: none of this
        # interpreter's paths may decide what imports there.
        env = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"}
        env["PYTHONNOUSERSITE"] = "1"
    try:
        done = subprocess.run([python or sys.executable, "-c", f"import {module}"],
                              capture_output=True, text=True, timeout=timeout, env=env)
    except subprocess.TimeoutExpired:
        return False, f"importing it did not finish in {timeout:.0f} s"
    said = (done.stderr or "").strip().splitlines()
    return done.returncode == 0, (said[-1] if said else "")


def _checked(tool: Tool, ok: bool, action: str, status: str,
             lines: Optional[List[str]] = None) -> Dict[str, object]:
    return {"group": tool.group, "tools": [tool.name], "ok": ok, "action": action,
            "status": status, "lines": list(lines or [])}


def _repair_one(tool: Tool, named: bool, *, on_line, timeout) -> Optional[Dict[str, object]]:
    def reinstall(why: str) -> Dict[str, object]:
        _say(on_line, f"{tool.label}: {why}; installing it again")
        outcome = install([tool.name], on_line=on_line, timeout=timeout, update=True)
        lines = [line for result in outcome["results"] for line in result["lines"]]
        ok = bool(outcome["ok"]) and present(tool)
        return _checked(tool, ok, "reinstalled", why, lines)

    if tool.group == 'bio':
        from delfin.tools.bio import environments
        if not present(tool):
            return reinstall('not installed') if named else None
        item = environments.recipe(tool.name)
        try:
            if item.modules:
                environments.ensure_python(item.name, item.version)
            else:
                from delfin import qm_runtime
                found = qm_runtime.resolve_tool(item.commands[0])
                environments.check_binary(item, found.requested_name if found else item.commands[0])
            return _checked(tool, True, 'checked', 'Version/import or binary check passed; scientific reference run pending')
        except (ValueError, ImportError, OSError, subprocess.TimeoutExpired) as exc:
            return reinstall(str(exc)) if named else _checked(tool, False, '', str(exc))

    if tool.group == "ketcher":
        if present(tool):
            return _checked(tool, True, "checked", f"{tool.label} is installed")
        return reinstall("not installed") if named else None

    if tool.own_env:
        python = _own_python(tool)
        if not python or not _own_env_has(tool, python):
            return reinstall("not installed") if named else None
        ok, why = _imports(tool.modules[0], python=python)
        if ok:
            return _checked(tool, True, "checked", f"{tool.label} imports in {python}")
        return reinstall(f"{tool.modules[0]} does not import in {python}" + (f" ({why})" if why else ""))

    if tool.modules:
        found = [module for module in tool.modules if _module_present(module)]
        if not found:
            return reinstall("not installed") if named else None
        ok, why = _imports(found[0])
        if ok:
            return _checked(tool, True, "checked", f"{tool.label} imports")
        return reinstall(f"{found[0]} does not import" + (f" ({why})" if why else ""))

    from delfin import qm_health

    probe = _probe_name(tool)
    health = qm_health.check_tool(probe, depth="answer")
    if not health.present and health.level != "fail":
        return reinstall("not installed") if named else None
    if health.repair:
        _say(on_line, f"{tool.label}: {health.why}; "
                      f"{qm_health.REPAIRS.get(health.repair, health.repair)}")
        answer = qm_health.repair_tool(probe, health.repair, on_line=on_line,
                                       timeout=timeout or 1800.0)
        return _checked(tool, bool(answer.get("ok")), "repaired",
                        str(answer.get("status") or ""), answer.get("lines"))
    if health.healthy or health.level in ("ok", "warn"):
        return _checked(tool, True, "checked", health.why or f"{tool.label} works")
    if tool.licensed and not named:
        return _checked(tool, False, "", f"{tool.label}: {health.why}. It is licensed, so it "
                                         f"is only reinstalled when named ({tool.name}).")
    return reinstall(health.why or "it does not work")


def repair(requested: Optional[Iterable[str]] = None, *,
           on_line: Optional[Callable[[str], None]] = None,
           timeout: Optional[float] = None) -> Dict[str, object]:
    """Check each tool and put right what does not work.

    The checks and repairs of the programs are qm_health's -- a link into a
    deleted environment repointed, an xtb that cannot optimise replaced -- and
    each is proven afterwards there. A Python package that is present and does
    not import is reinstalled. A tool that is simply not installed is left
    alone unless it was named: repairing is not installing everything.
    """
    grouped = plan(requested) if requested else None
    scope = [tool for tools in grouped.values() for tool in tools] if grouped else list(TOOLS)
    results: List[Dict[str, object]] = []
    for tool in scope:
        outcome = _repair_one(tool, grouped is not None, on_line=on_line, timeout=timeout)
        if outcome is not None:
            results.append(outcome)
    return {"ok": all(result["ok"] for result in results), "results": results}


# ---- Command line ------------------------------------------------------------

def _print_plan(grouped: Dict[str, List[Tool]]) -> None:
    for group, tools in grouped.items():
        print(f"{group}: {' '.join(tool.name for tool in tools)}")


def _orca_list_line() -> str:
    """What ``--list`` says about ORCA: found where DELFIN looks, or not found.

    ORCA is licensed and is never installed by DELFIN, so this only reports
    ``delfin.qm_runtime.find_orca_dir`` -- the same answer ``delfin doctor``
    and the shell installer use. A lookup that cannot run says so instead of
    claiming ORCA is absent.
    """
    try:
        from delfin.qm_runtime import find_orca_dir

        where = find_orca_dir()
    except Exception as exc:  # fail closed: say what could not be checked
        return f"ORCA not checked ({exc}); it is licensed and never installed"
    if where:
        return f"ORCA found at {where} (licensed, never installed)"
    return "ORCA not found (licensed, never installed)"


def main(argv: Optional[List[str]] = None) -> int:
    import argparse

    parser = argparse.ArgumentParser(prog="python -m delfin.installer",
                                     description="List and install what DELFIN uses.")
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--list", action="store_true", help="every installable tool, by group")
    action.add_argument("--plan", metavar="TOOLS", help="the groups the named tools fall into")
    action.add_argument("--profile", choices=PROFILES, help="the tools a profile installs")
    action.add_argument("--install", nargs="+", metavar="TOOL", help="install these tools")
    action.add_argument("--update", nargs="*", metavar="TOOL",
                        help="update these tools, or every installed one")
    action.add_argument("--repair", nargs="*", metavar="TOOL",
                        help="check these tools, or every installed one, and fix what is broken")
    action.add_argument("--status", action="store_true", help="which tools are installed")
    parser.add_argument("--force", action="store_true", help="fetch Ketcher again even if it is there")
    args = parser.parse_args(argv)

    if args.list:
        for group in GROUPS:
            print(f"{group}: {' '.join(names(group))}")
        licensed = [tool.name for tool in TOOLS if tool.licensed]
        if licensed:
            print(f"licensed, installed only when named: {' '.join(licensed)}")
        unpackaged = [tool.name for tool in TOOLS if tool.unpackaged]
        if unpackaged:
            print(f"no package to install, only looked for: {' '.join(unpackaged)}")
        print(_orca_list_line())
        return 0
    if args.status:
        for tool in TOOLS:
            state = "installed" if present(tool) else "missing  "
            print(f"{state}  {tool.group:<9} {tool.name}", flush=True)
        return 0
    try:
        if args.profile:
            _print_plan(plan(profile(args.profile)))
            return 0
        if args.plan is not None:
            _print_plan(plan(args.plan.replace(",", " ").split()))
            return 0
        if args.update is not None:
            outcome = update(args.update, on_line=print)
        elif args.repair is not None:
            outcome = repair(args.repair, on_line=print)
        else:
            outcome = install(args.install, on_line=print, force=args.force)
    except UnknownTool as exc:
        print(f"unknown tool: {exc.args[0]} (see --list)", file=sys.stderr)
        return 2
    if not outcome["results"]:
        print("[delfin-install] nothing to do", flush=True)
    for result in outcome["results"]:
        mark = "ok    " if result["ok"] else "FAILED"
        said = f" ({result['action']}: {result['status']})" if result.get("action") else ""
        if result.get("missing"):
            said += f" (missing: {' '.join(result['missing'])})"
        print(f"[delfin-install] {mark} {result['group']}: {' '.join(result['tools'])}{said}", flush=True)
    return 0 if outcome["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
