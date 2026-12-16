"""Install a tool the first time the dashboard needs it.

A converter (rxembed, MeCoBi, ...) or the MLIP a CONTROL names for GOAT runs
from an environment of its own that :mod:`delfin.installer` builds. The
dashboard used to stop with "install it with python -m delfin.installer
--install ..."; now a constructor button and SUBMIT JOB install what is
missing first and then go on.

A licensed tool (the MACE and UMA MLIP plugins) is never installed on the fly:
its licence has to be read and accepted by the person, so for it the answer is
the command to run, as before.

Nothing here imports ipywidgets; the tabs call it from their background
threads and show the lines it reports.
"""

from __future__ import annotations

import os
import threading
from typing import Callable, Dict, Iterable, List, Optional, Tuple

from delfin.common.control_validator import SMILES_CONVERTER_ALIASES

#: ``smiles_converter=`` value -> installer tool. QUICK, NORMAL and MANTA
#: are part of DELFIN itself.
CONVERTER_TOOLS: Dict[str, str] = {
    "ARCHITECTOR": "architector",
    "MOLSIMPLIFY": "molsimplify",
    "MACE": "epic_mace",
    "RXEMBED": "rxembed",
    "MOLASSEMBLER": "molassembler",
    "METALLOGEN": "metallogen",
    "MECOBI": "mecobi",
}

#: The constructor buttons' keys (:mod:`delfin.common.external_builders`).
BUILDER_TOOLS: Dict[str, str] = {
    "architector": "architector",
    "molsimplify": "molsimplify",
    "mace": "epic_mace",
    "rxembed": "rxembed",
    "molassembler": "molassembler",
    "metallogen": "metallogen",
    "mecobi": "mecobi",
}

#: ``global_opt_method=mlip:<plugin>`` -> installer tool.
MLIP_TOOLS: Dict[str, str] = {
    "aimnet2": "orca_mlips",
    "orb": "orca_mlips",
    "mace": "orca_mlips_mace",
    "uma": "orca_mlips_uma",
}

_PRESENT: Dict[str, bool] = {}
_LOCK = threading.Lock()


def _tool(name: str):
    from delfin import installer

    tool = installer.find(name)
    if tool is None:
        raise ValueError(f"{name!r} is not a tool the installer knows")
    return tool


def _python_override(builder: Optional[str]) -> bool:
    """A builder whose ``DELFIN_<TOOL>_PYTHON`` is set runs from there."""
    if not builder:
        return False
    from delfin.common.external_builders import TOOLS

    info = TOOLS.get(builder) or {}
    return bool((os.environ.get(info.get("python_env", "")) or "").strip())


def is_present(name: str) -> bool:
    """Whether installer tool *name* is installed. A yes is kept; a no is
    asked again, so an install made meanwhile is seen."""
    if _PRESENT.get(name):
        return True
    from delfin import installer

    found = bool(installer.present(_tool(name)))
    if found:
        _PRESENT[name] = True
    return found


def converter_tool(value: str) -> Optional[str]:
    """The installer tool behind ``smiles_converter=<value>``, or None."""
    mode = str(value or "").strip().upper()
    mode = SMILES_CONVERTER_ALIASES.get(mode, mode)
    return CONVERTER_TOOLS.get(mode)


def mlip_tool(method: str) -> Optional[str]:
    """The installer tool behind ``global_opt_method=<method>``, or None."""
    value = str(method or "").strip().lower()
    if not value.startswith("mlip:"):
        return None
    return MLIP_TOOLS.get(value.split(":", 1)[1])


def needed_for_control(control_text: str, *, input_is_smiles: bool) -> List[str]:
    """The installer tools a job with this CONTROL runs: the SMILES converter
    (only when the input is a SMILES) and the GOAT MLIP."""
    from delfin.dashboard import goat_method

    needed: List[str] = []
    if input_is_smiles:
        for raw in goat_method._values(control_text or "", "smiles_converter")[-1:]:
            tool = converter_tool(raw)
            if tool:
                needed.append(tool)
    method, _raw = goat_method.read_method(control_text or "")
    tool = mlip_tool(method)
    if tool and tool not in needed:
        needed.append(tool)
    return needed


def missing(names: Iterable[str], *, builder: Optional[str] = None) -> List[str]:
    """The tools of *names* that are not installed (a builder with its own
    ``DELFIN_<TOOL>_PYTHON`` counts as there)."""
    if _python_override(builder):
        return []
    return [name for name in dict.fromkeys(names) if not is_present(name)]


def licence_note(name: str) -> str:
    tool = _tool(name)
    return (f"{tool.label} is licensed and is installed only when you ask for it, after "
            f"reading its licence: python -m delfin.installer --install {tool.name}")


def ensure(names: Iterable[str], *, on_line: Optional[Callable[[str], None]] = None,
           builder: Optional[str] = None) -> Tuple[bool, str]:
    """Install what of *names* is missing; ``(ok, message)``.

    ``ok`` is true when everything is there afterwards. A licensed tool is not
    installed: the message names the command. Installs run one at a time.

    With automatic installs switched off (``DELFIN_AUTO_INSTALL_QM_TOOLS=0``,
    which the test suite sets) nothing is installed and nothing is refused:
    the build or the job runs as it did before, and a tool that is missing
    says so itself.
    """
    from delfin.dashboard.gfn_optimize import auto_install_allowed

    if not auto_install_allowed():
        return True, ""
    todo = missing(names, builder=builder)
    if not todo:
        return True, ""
    licensed = [name for name in todo if _tool(name).licensed]
    if licensed:
        return False, " ".join(licence_note(name) for name in licensed)
    from delfin import installer

    with _LOCK:
        todo = missing(todo, builder=builder)
        if not todo:
            return True, ""
        labels = ", ".join(_tool(name).label for name in todo)
        if on_line:
            on_line(f"Installing {labels} (first use; this takes a few minutes) ...")
        try:
            outcome = installer.install(todo, on_line=on_line)
        except Exception as exc:  # noqa: BLE001 - shown to the person, never raised into a widget
            return False, f"Installing {labels} failed: {type(exc).__name__}: {exc}"
    still = [name for name in todo if not is_present(name)]
    if still or not outcome.get("ok"):
        names_left = ", ".join(_tool(name).label for name in still) or labels
        return False, (f"Installing {names_left} did not finish; "
                       f"python -m delfin.installer --install {' '.join(still or todo)} "
                       f"shows why.")
    return True, f"Installed {labels}."


def missing_note(control_text: str, *, input_is_smiles: bool = True) -> str:
    """One short line for a CONTROL whose tools are not all installed, else ''."""
    todo = missing(needed_for_control(control_text, input_is_smiles=input_is_smiles))
    if not todo:
        return ""
    parts = []
    for name in todo:
        tool = _tool(name)
        if tool.licensed:
            parts.append(f"{tool.label}: not installed (licensed; "
                         f"python -m delfin.installer --install {tool.name})")
        else:
            from delfin.dashboard.gfn_optimize import auto_install_allowed

            parts.append(f"{tool.label}: not installed, SUBMIT installs it first"
                         if auto_install_allowed() else
                         f"{tool.label}: not installed "
                         f"(python -m delfin.installer --install {tool.name})")
    return "; ".join(parts)
