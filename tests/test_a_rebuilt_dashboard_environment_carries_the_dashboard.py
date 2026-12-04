"""The Settings tab's two installers give back the environment the dashboard
needs, not a smaller one.

1.5.0 moved the chemistry stack out of the core requirements into ``[chem]``,
and ``[full]`` kept it whole. The two buttons that rewrite the environment
DELFIN itself runs in (``pip install -e .`` and ``Rebuild .venv``) still asked
for ``[agent,docs]``: after a rebuild, the dashboard's own start imports would
find no rdkit, no ipywidgets and no voila, and a person who pressed a button in
the dashboard would be left with a broken dashboard.

What is measured, and why it is the PRODUCT that keeps it:

The start closure is read from the CODE (``delfin/dashboard`` and the modules it
imports at module level, leaves included), not from this machine: which
top-level third-party modules a dashboard start needs is a property of the
source. Each is then mapped to the distribution that provides it, and the
distributions are resolved against the extras the installer names in
``pyproject.toml``. So the assertion is "the extras the button passes install
what a start imports", which is exactly what broke.

The buttons are pressed, not read: ``create_tab`` builds the real Settings tab,
the ``pip install -e .`` handler runs ``runtime_setup.run_pip_install_editable``
with only ``subprocess.run`` captured, and ``Rebuild .venv`` writes the shell
script it would launch. Reading the source would pass for a version where the
button called something else entirely.
"""

from __future__ import annotations

import ast
import re
import sys
import tomllib
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]

#: The dashboard's start modules: ``create_dashboard``'s own imports and the
#: per-tab modules it imports eagerly (delfin/dashboard/__init__.py:142-176).
#: ``tab_remote_archive`` is deliberately absent there and here: it loads
#: lazily, when its tab is first opened.
START = ["delfin.dashboard"] + [
    "delfin.dashboard." + name for name in (
        "agent_window", "constants", "context", "helpers", "molecule_viewer",
        "tab_defaults", "tab_schedule", "tab_agent", "tab_agent_activity",
        "tab_archive_statistics", "tab_home", "tab_office",
        "tab_calculations_browser", "tab_literature", "tab_settings",
        "tab_job_status", "tab_orca_builder", "tab_recalc", "tab_submit",
        "tab_tools", "backend_local", "backend_slurm")]

#: import name -> (the distribution that provides it, a distribution the
#: extras name that requires it or None). Explicit rather than
#: ``importlib.metadata.packages_distributions()``, which reports what this
#: machine has installed; a test that asked the host would pass or fail by
#: what is installed rather than by what DELFIN declares. The second element
#: is a declared dependency of an entry the extras do name, so an environment
#: built from them has it: ``ipykernel`` requires ``ipython>=7.23.1``.
PROVIDER = {
    "IPython": ("ipython", "ipykernel"),
    "ipywidgets": ("ipywidgets", None),
    "numpy": ("numpy", None),
    "openbabel": ("openbabel-wheel", None),
    "psutil": ("psutil", None),
    "rdkit": ("rdkit", None),
    "stk": ("stk", None),
}


def _module_file(dotted: str) -> Path | None:
    for candidate in (REPO / (dotted.replace(".", "/") + ".py"),
                      REPO / dotted.replace(".", "/") / "__init__.py"):
        if candidate.is_file():
            return candidate
    return None


def _imports_of(path: Path, dotted: str) -> list[str]:
    """Module-level imports, including the ones inside try / if / with.

    A guarded import is still an import the module needs when it succeeds,
    which is the case a complete install must support.
    """
    tree = ast.parse(path.read_text(encoding="utf-8"))
    parts = dotted.split(".")
    if dotted.endswith(".__init__"):
        parts = parts[:-1]
    found: list[str] = []

    def walk(nodes) -> None:
        for node in nodes:
            if isinstance(node, ast.Import):
                found.extend(alias.name for alias in node.names)
            elif isinstance(node, ast.ImportFrom) and node.module:
                if node.level:
                    base = parts[: len(parts) - node.level]
                    found.append(".".join(base + [node.module]))
                    found.extend(".".join(base + [a.name]) for a in node.names)
                else:
                    found.append(node.module)
            elif isinstance(node, (ast.Try, ast.If, ast.With)):
                walk(node.body)
                walk(getattr(node, "orelse", []) or [])
                walk(getattr(node, "finalbody", []) or [])
                for handler in (getattr(node, "handlers", []) or []):
                    walk(handler.body)

    walk(tree.body)
    return found


def start_closure() -> tuple[set[str], dict[str, set[str]]]:
    """(delfin modules reached, third-party top -> the modules importing it)."""
    seen: set[str] = set()
    third: dict[str, set[str]] = {}
    queue = list(START)
    while queue:
        dotted = queue.pop(0)
        if dotted in seen:
            continue
        seen.add(dotted)
        path = _module_file(dotted)
        if path is None:
            continue
        for imported in _imports_of(path, dotted):
            top = imported.split(".")[0]
            if top == "delfin":
                if imported not in seen:
                    queue.append(imported)
            elif top and top not in sys.stdlib_module_names:
                third.setdefault(top, set()).add(dotted)
    return seen, third


def _project() -> dict:
    return tomllib.loads((REPO / "pyproject.toml").read_text(encoding="utf-8"))["project"]


def _name(requirement: str) -> str:
    return re.split(r"[<>=!~\[; ]", requirement, maxsplit=1)[0].lower().replace("_", "-")


def _resolved(extras: list[str]) -> set[str]:
    """The distribution names the given extras install: the core
    requirements plus the named extras, by name."""
    project = _project()
    optional = project["optional-dependencies"]
    unknown = [e for e in extras if e not in optional]
    assert not unknown, f"the installer asks for extras that do not exist: {unknown}"
    requirements = list(project["dependencies"])
    for extra in extras:
        requirements += list(optional[extra])
    return {_name(r) for r in requirements}


def _missing(installed: set[str]) -> list[str]:
    """Start-closure imports no named distribution provides."""
    _seen, third = start_closure()
    missing = []
    for module in sorted(third):
        distribution, pulled_in_by = PROVIDER[module]
        if distribution in installed:
            continue
        if pulled_in_by and pulled_in_by in installed:
            continue
        missing.append(f"{module} (distribution {distribution}, from {sorted(third[module])[0]})")
    return missing


def _walk(widget):
    yield widget
    for child in getattr(widget, "children", ()) or ():
        yield from _walk(child)


def _button(tab, description: str):
    import ipywidgets as widgets

    for widget in _walk(tab):
        if isinstance(widget, widgets.Button) and widget.description == description:
            return widget
    raise AssertionError(f"the Settings tab has no {description!r} button")


@pytest.fixture
def settings_tab(tmp_path, monkeypatch):
    """The real Settings tab, on a temporary HOME and a temporary repository, so
    nothing of the developer's settings or checkout takes part."""
    from pathlib import Path as _Path

    from delfin.dashboard import tab_settings
    from delfin.dashboard.context import DashboardContext

    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    (tmp_path / "home").mkdir()
    for name in ("calc", "archive", "office", "ws", "repo"):
        (tmp_path / name).mkdir()
    ctx = DashboardContext(
        calc_dir=_Path(tmp_path / "calc"),
        archive_dir=_Path(tmp_path / "archive"),
        office_dir=_Path(tmp_path / "office"),
        agent_dir=_Path(tmp_path / "ws"),
        repo_dir=_Path(tmp_path / "repo"),
    )
    ctx.run_js = lambda *a, **k: None
    ctx.agent_workspace = str(tmp_path / "ws")
    tab, _refs = tab_settings.create_tab(ctx)
    return tab


# ---------------------------------------------------------------------------
# What a dashboard start imports (source-derived)
# ---------------------------------------------------------------------------

def test_the_start_closure_is_the_one_a_dashboard_start_really_has():
    """The closure walk itself, before it is used as a promise.

    It has to reach the tabs and find the stack, or every assertion below it
    would be vacuously true.
    """
    seen, third = start_closure()
    assert "delfin.dashboard.tab_settings" in seen
    assert len(seen) > 100, (
        f"only {len(seen)} modules reached; the walk is not following the "
        "dashboard's own imports")
    assert {"rdkit", "ipywidgets", "numpy"} <= set(third), sorted(third)


def test_every_start_import_is_classified():
    """A new third-party import at start fails here until it is given a
    provider -- that is the input which makes the coverage assertion below
    able to fail for a reason nobody chose."""
    _seen, third = start_closure()
    unclassified = sorted(set(third) - set(PROVIDER))
    assert not unclassified, (
        f"the dashboard start now imports {unclassified}; name the distribution "
        "each comes from in PROVIDER, then the installer's extras are held to it")


# ---------------------------------------------------------------------------
# The extras the two buttons pass, held to that closure
# ---------------------------------------------------------------------------

def _installer_extras_from_pip_button(settings_tab, monkeypatch) -> list[str]:
    from delfin import runtime_setup

    captured: list[list[str]] = []

    class Done:
        returncode = 0
        stdout = ""

    def fake_run(argv, *args, **kwargs):
        captured.append(list(argv))
        return Done()

    monkeypatch.setattr(runtime_setup.subprocess, "run", fake_run)
    _button(settings_tab, "pip install -e .").click()
    assert captured, "the pip install button ran no installer"
    argv = captured[0]
    assert argv[1:4] == ["-m", "pip", "install"], argv
    target = [a for a in argv if a.startswith(".") or "[full" in a or "[agent" in a]
    assert target, argv
    return sorted(set(re.findall(r"\[([a-z,]+)\]", target[-1])[0].split(",")))


def _installer_extras_from_rebuild_button(settings_tab, monkeypatch, tmp_path) -> list[str]:
    from delfin import runtime_setup

    class NotStarted:
        def __init__(self, *args, **kwargs):
            self.pid = 0

    # A repository of its own, so the script is written under tmp_path and the
    # test leaves nothing in the checkout.
    repo = tmp_path / "repo"
    repo.mkdir(exist_ok=True)
    monkeypatch.setattr(runtime_setup.subprocess, "Popen", NotStarted)
    _button(settings_tab, "Rebuild .venv").click()
    script = (repo / ".venv_rebuild.sh").read_text(encoding="utf-8")
    line = next((ln for ln in script.splitlines()
                 if "pip install -e" in ln and "[" in ln), "")
    assert line, script[-800:]
    return sorted(set(re.findall(r"\[([a-z,]+)\]", line)[0].split(",")))


@pytest.mark.parametrize("button", ["pip install -e .", "Rebuild .venv"])
def test_the_installers_extras_install_what_a_dashboard_start_imports(
        settings_tab, monkeypatch, tmp_path, button):
    if button == "pip install -e .":
        extras = _installer_extras_from_pip_button(settings_tab, monkeypatch)
    else:
        extras = _installer_extras_from_rebuild_button(settings_tab, monkeypatch, tmp_path)

    installed = _resolved(extras)
    missing = _missing(installed)
    assert not missing, (
        f"the {button!r} button installs {extras}, which does not bring "
        f"{missing}; a rebuilt venv would start a dashboard that cannot import "
        "them")
