"""The chemistry stack as one doctor row: present, absent, or partly broken.

Extracted from ``delfin/agent/doctor.py`` (its size budget is a ratchet:
no agent module may grow; the split moved here, not added there). The
doctor renders :func:`rows` verbatim.

Since 1.5.0 a bare ``pip install delfin-complat`` is the agent only: the
chemistry stack lives in the ``[chem]`` extra. The per-package rows this
check used to emit answered "is rdkit importable" and left a person to
work out that the answer is "install the ``[chem]`` extra". Absent is now
reported as one NOT-INSTALLED row carrying the single command that fixes
it; anything missing while the stack is otherwise present (a broken
wheel, a version conflict) keeps its per-package row, because then the
extra command would reinstall what is already there.
"""

from __future__ import annotations

import importlib

#: The extra that carries the chemistry stack, and the command that installs
#: it. ``[full]`` is the whole thing. ``delfin.main.CHEM_EXTRA_HINT`` spells
#: the same command; a test holds the two to each other.
CHEM_INSTALL_COMMAND = 'pip install "delfin-complat[chem]"'

#: What "the chemistry stack" probes as: import names, not distributions.
CHEM_EXTRA_MODULES: tuple[str, ...] = ("rdkit", "openbabel", "numpy")

PASS = "PASS"
WARN = "WARN"


def rows(_PYTHON_DEPS: tuple[str, ...], row) -> list[dict]:
    """Probe every stack module; return the doctor rows.

    ``row`` is ``doctor._row`` passed in, so this module imports nothing
    from the doctor (the doctor imports this one) and the row schema stays
    the doctor's single definition.
    """
    out: list[dict] = []
    missing: list[str] = []
    broken: list[dict] = []
    for mod in tuple(_PYTHON_DEPS) + CHEM_EXTRA_MODULES:
        try:
            importlib.import_module(mod)
        except ModuleNotFoundError as exc:
            if (exc.name or "").split(".")[0] == mod:
                missing.append(mod)
            else:
                broken.append(row(f"python: {mod}", WARN,
                                  f"not importable ({type(exc).__name__}: "
                                  f"{exc})", f"pip install {mod}  (or via conda)"))
        except Exception as exc:
            broken.append(row(f"python: {mod}", WARN,
                              f"not importable ({type(exc).__name__})",
                              f"pip install {mod}  (or via conda)"))
    if missing:
        present = [m for m in _PYTHON_DEPS if m not in missing]
        detail = ("not installed (missing: " + ", ".join(sorted(set(missing)))
                  + ") — this is an agent-only install")
        if present:
            detail = ("partly installed (missing: "
                      + ", ".join(sorted(set(missing))) + ")")
        out.append(row("chemistry stack", WARN, detail,
                       f"{CHEM_INSTALL_COMMAND}  (or `pip install \"delfin-complat"
                       f"[full]\"` for the office extras too)",
                       command=CHEM_INSTALL_COMMAND))
    else:
        out.append(row("chemistry stack", PASS,
                       f"installed ({', '.join(CHEM_EXTRA_MODULES)})"))
    out.extend(broken)
    return out
