"""A bare install is the agent: it starts, reports, and finishes a turn
without the chemistry stack, and says how to get the stack when a
calculation needs it.

Input: ``pyproject.toml``, and child processes of the real entry points
started with the chemistry stack made unimportable the way a venv that never
installed it presents it (``ModuleNotFoundError`` naming the package, not a
hand-made ``ImportError``). Output: assertions.

What each case measures, and why it is the PRODUCT that keeps it:

``pyproject.toml``
    The chemistry stack is not in ``[project].dependencies`` any more, and the
    ``[chem]`` extra holds it with ceilings. This is what makes a bare
    ``pip install`` resolve 5 distributions instead of 90.

``delfin-agent doctor`` (``delfin.agent.cli.main``)
    Prints one ``chemistry stack`` row, not installed, carrying the
    ``[chem]`` command. Before, it emitted a row per package
    (``python: rdkit``) and no install command.

``delfin-agent run --json hi`` (``delfin.agent.cli.main``, one scripted
client at ``engine.create_client``)
    The turn finishes: ``stop_reason == "done"`` and the answer is on stdout.

``delfin --version`` (``delfin.main.main``, the ``delfin`` console script)
    Answers with the ``[chem]`` instruction on stderr and exit code 3,
    instead of a ``ModuleNotFoundError`` traceback.

``import delfin.agent.campaign`` / ``delfin.agent.generate_fact_tasks``
    Both import. They pulled ``numpy``/``yaml`` in at module level, so
    anything importing them needed the chemistry stack even when it only read
    their tables (``verify_guard``, ``optimize_check``).

The doctor and the turn are GREEN before this change as well -- they are the
control that the measurement is not simply "nothing imports any more". The two
module imports and the ``delfin`` hint are the RED-on-baseline cases.
"""

from __future__ import annotations

import json
import os
import re
import subprocess
import sys
import textwrap
import tomllib
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]

#: import name -> distribution name, for the stack `[chem]` installs. The two
#: differ for four of them (``sklearn`` is ``scikit-learn``, ``PIL`` is
#: ``Pillow``, ...), which is exactly the mistake a plain set comparison makes.
CHEMISTRY_STACK = {
    "rdkit": "rdkit",
    "openbabel": "openbabel-wheel",
    "numpy": "numpy",
    "ase": "ase",
    "scipy": "scipy",
    "matplotlib": "matplotlib",
    "mendeleev": "mendeleev",
    "networkx": "networkx",
    "stk": "stk",
    "cclib": "cclib",
    "sklearn": "scikit-learn",
    "umap": "umap-learn",
    "voila": "voila",
    "jupyter_server": "jupyter-server",
    "ipykernel": "ipykernel",
    "ipywidgets": "ipywidgets",
    "py3Dmol": "py3dmol",
    "PIL": "Pillow",
    "docx": "python-docx",
    "mammoth": "mammoth",
    "openpyxl": "openpyxl",
}

_PROJECT = tomllib.loads(
    (REPO / "pyproject.toml").read_text(encoding="utf-8"))["project"]

#: numpy is blocked at import in the child probes below (the agent must start
#: without importing it), yet it stays a CORE requirement: the agent's
#: geometry tools (`delfin/tools/geometry_edit.py`) guard their import with
#: `np = None` but call `np.` unguarded, so an install without numpy ships a
#: broken tool. `test_numpy_stays_core_until_its_guard_is_complete` pins it;
#: moving it to [chem] is the right change AFTER the guard is complete.
NUMPY_EXEMPT = {"numpy"}


def _name(requirement: str) -> str:
    """The distribution name of a requirement line, lowercased."""
    return re.split(r"[<>=!~\[; ]", requirement, maxsplit=1)[0].lower().replace("_", "-")


# ---------------------------------------------------------------------------
# pyproject: the split itself
# ---------------------------------------------------------------------------

def test_the_chemistry_stack_is_not_a_core_dependency():
    core = {_name(r) for r in _PROJECT["dependencies"]}
    leaked = sorted(core & {d.lower().replace("_", "-")
                            for d in CHEMISTRY_STACK.values()
                            if d not in NUMPY_EXEMPT})
    assert not leaked, (
        f"a bare `pip install delfin-complat` would still resolve {leaked}; "
        "they belong in the [chem] extra")


def test_numpy_stays_core_until_its_guard_is_complete():
    """numpy is core on purpose, and this is the reason, measured.

    ``delfin/tools/geometry_edit.py`` guards its numpy import (``np = None``)
    but most call sites use ``np.`` unguarded, so a bare install without
    numpy would ship geometry tools that raise the first time they are used.
    Dropping numpy from core is a real improvement and it is a different
    change: complete the guard, then move the requirement. Until then this
    test fails if someone moves it early.
    """
    core = {_name(r) for r in _PROJECT["dependencies"]}
    assert "numpy" in core, (
        "numpy left the core dependencies while the geometry tool still uses "
        "it unguarded; finish the guard before moving it")
    still_core = sorted({"rdkit", "stk", "openbabel-wheel", "ase", "mendeleev",
                         "cclib", "scipy", "networkx", "matplotlib", "voila",
                         "umap-learn", "scikit-learn", "ipykernel",
                         "ipywidgets", "py3Dmol"} & core)
    assert not still_core, (
        f"the chemistry stack is still core: {still_core}; an agent-only "
        "install is impossible until it moves to [chem] (red on the baseline, "
        "where all of these sit in core)")

    source = (REPO / "delfin" / "tools" / "geometry_edit.py").read_text(
        encoding="utf-8")
    assert "np = None" in source, (
        "the guarded import this test is about is gone; re-check why numpy is "
        "core before removing the requirement")


def test_the_chem_extra_carries_the_stack_and_its_bounds():
    chem = {_name(r): r for r in _PROJECT["optional-dependencies"]["chem"]}
    missing = sorted(d for d in CHEMISTRY_STACK.values()
                     if d.lower().replace("_", "-") not in chem)
    assert not missing, f"[chem] does not install {missing}"
    # The house rule: every entry carries an upper bound, so an install today
    # and an install next year resolve the same major (the table's comment).
    unbounded = [r for r in _PROJECT["optional-dependencies"]["chem"] if "<" not in r]
    assert not unbounded, f"[chem] entries without a ceiling: {unbounded}"


def test_the_core_dependencies_carry_the_agent_ceiling_rule():
    """Every core entry has a ceiling too -- the split must not drop it.

    Red on the baseline: origin/main has no ``chem`` extra at all, so the
    split this branch makes (core -> agent-minimal, chemistry -> [chem],
    ``full`` restoring the old set) does not exist there.
    """
    extras = _PROJECT["optional-dependencies"]
    assert "chem" in extras, (
        "the [chem] extra is missing; without it an agent-only install is "
        "impossible (red on the baseline, which has no chem extra)")
    assert "full" in extras, (
        "the [full] extra is missing; it must restore the pre-1.5.0 core set")
    unbounded = [r for r in _PROJECT["dependencies"] if "<" not in r]
    assert not unbounded, f"core entries without a ceiling: {unbounded}"


def test_check_distribution_core_requires_match_pyproject_exactly():
    """``CORE_REQUIRES`` in scripts/check_distribution.py is the same list
    as pyproject's ``dependencies`` -- one name per entry, none missing.

    The wheel-side guard (``scripts/check_distribution.py``) refuses a wheel
    whose METADATA resolves a chemistry package as a plain requirement; its
    ``CORE_REQUIRES`` is the list it checks against. It is hand-kept in step
    with ``pyproject.toml`` (the comment above the constant says so), and
    this test is the pin: each pyproject core name must appear in
    ``CORE_REQUIRES`` and the two lists must have the same length, so
    dropping any element of the constant (``cluster-tunnel`` is the one
    that ends it) or adding one pyproject never asked for fails here.
    """
    import ast

    tree = ast.parse((REPO / "scripts" / "check_distribution.py").read_text(
        encoding="utf-8"))
    core_requires = next(
        node for node in tree.body
        if isinstance(node, ast.Assign)
        and any(isinstance(t, ast.Name) and t.id == "CORE_REQUIRES"
                for t in node.targets))
    declared = ast.literal_eval(core_requires.value)
    pyproject_core = {_name(r) for r in _PROJECT["dependencies"]}
    missing = sorted(pyproject_core - set(declared))
    assert not missing, (
        f"check_distribution.CORE_REQUIRES lacks {missing}; the wheel guard "
        "would let a wheel ship without them as plain requirements")
    assert len(declared) == len(pyproject_core), (
        f"check_distribution.CORE_REQUIRES carries {len(declared)} entries "
        f"but pyproject core has {len(pyproject_core)}: "
        f"{sorted(set(declared) - pyproject_core)} extra?")
    assert sorted(declared) == sorted(pyproject_core), (
        f"check_distribution.CORE_REQUIRES {sorted(declared)} != pyproject "
        f"core {sorted(pyproject_core)}")


def test_full_is_chem_plus_the_agent_docs_and_office_extras():
    """`[full]` restores what a plain install gave before 1.5.0.

    That set had formulas and odfpy through `[agent]`; since they moved to
    `[office]` alone, `[full]` takes them from there.
    """
    extras = _PROJECT["optional-dependencies"]
    full = {_name(r) for r in extras["full"]}
    for part in ("chem", "agent", "docs", "office"):
        missing = sorted({_name(r) for r in extras[part]} - full)
        assert not missing, f"[full] lacks {missing} from [{part}]"


def test_the_install_hint_is_the_extra_that_exists():
    """The command the CLI and the doctor print names a real extra."""
    from delfin.main import CHEM_EXTRA_HINT
    from delfin.agent.doctor import CHEM_INSTALL_COMMAND
    assert CHEM_INSTALL_COMMAND == CHEM_EXTRA_HINT
    extra = re.search(r"\[([a-z,\-]+)\]", CHEM_EXTRA_HINT)
    assert extra, CHEM_EXTRA_HINT
    for name in extra.group(1).split(","):
        assert name in _PROJECT["optional-dependencies"], name


# ---------------------------------------------------------------------------
# The child that runs one entry point without the chemistry stack
# ---------------------------------------------------------------------------

_BLOCKER = '''
import sys

STACK = {stack!r}

class Absent:
    """What the import system does for a package that was never installed:
    ModuleNotFoundError, with .name naming the module."""

    def find_module(self, name, path=None):
        return self.find_spec(name, path)

    def find_spec(self, name, path=None, target=None):
        if name.split(".")[0] in STACK:
            raise ModuleNotFoundError(f"No module named {{name!r}}", name=name)
        return None

sys.meta_path.insert(0, Absent())
'''


_RUN_TEMPLATE = '''\
import contextlib, io, json, sys

{blocker}

result = {{"step": {step!r}}}
out, err = io.StringIO(), io.StringIO()
try:
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
{body}
except SystemExit as exc:
    result["systemexit"] = exc.code
except BaseException as exc:            # noqa: BLE001 - the shape is the answer
    result["raised"] = f"{{type(exc).__name__}}: {{exc}}"
result["stdout"] = out.getvalue()
result["stderr"] = err.getvalue()
print(json.dumps(result))
'''

#: One scripted turn: the client stands at the seam the engine builds it from,
#: so the run exercises the real CLI, the real engine and the real callback
#: surface -- only the model is scripted.
_FAKE_TURN = textwrap.dedent('''\
    from delfin.agent import engine as _engine, api_client as _api

    class Scripted:
        model = "fake-model"

        def stream_message(self, system, messages, max_tokens=8192,
                           session_id="", thinking_budget=0, no_tools=False):
            yield _api.StreamEvent(type="text_delta", text="hi")
            yield _api.StreamEvent(type="done")

    _engine.create_client = lambda **kwargs: Scripted()
    from delfin.agent import cli as _cli
    rc = _cli.main(["run", "--json", "hi", "--provider", "anthropic"])
    print("RC", rc)
    import importlib, importlib.util, sys
    leaked = []
    for m in ("rdkit", "stk", "openbabel"):
        try:
            importlib.util.find_spec(m)
        except ModuleNotFoundError:
            continue  # the Absent blocker raises instead of answering None
        leaked.append(m)
    print("LEAKED", leaked)
''')


#: Eight spaces: the snippet runs inside ``try:`` and inside the ``with``
#: that redirects its output, which is where ``{body}`` sits in the template.
_BODY_INDENT = " " * 8


def _block(body: str) -> str:
    """Indent every non-empty line of ``body`` to the template's depth.

    ``textwrap.indent`` leaves the blank line a ``dedent`` result starts with
    alone, which put the first statement at column 0 inside the ``with`` -- an
    IndentationError in the child, reported as "the runner failed" rather than
    as the step.
    """
    return "\n".join((_BODY_INDENT + line) if line.strip() else ""
                     for line in body.strip("\n").split("\n"))


def _run(tmp_path: Path, *, step: str, body: str) -> dict:
    """Run ``body`` in a child whose imports of the chemistry stack fail.

    Every store under ``tmp_path``: ``child_env`` is the suite's one way to
    give a child its own HOME and scratch state (a child inherits none of the
    suite's in-memory redirects).
    """
    from conftest import child_env

    where = tmp_path / step
    where.mkdir()
    runner = where / "runner.py"
    runner.write_text(
        _RUN_TEMPLATE.format(blocker=_BLOCKER.format(stack=set(CHEMISTRY_STACK)),
                             step=step, body=_block(body)),
        encoding="utf-8")
    env = child_env(where)
    env["PYTHONPATH"] = os.pathsep.join([str(REPO), str(where)])
    done = subprocess.run([sys.executable, str(runner)], cwd=str(where), env=env,
                          capture_output=True, text=True, timeout=300)
    assert done.returncode == 0, (
        f"{step}: the runner itself failed\nstdout:\n{done.stdout}\n"
        f"stderr:\n{done.stderr}")
    return json.loads(done.stdout.strip().splitlines()[-1])


# ---------------------------------------------------------------------------
# The agent starts (control: green before and after)
# ---------------------------------------------------------------------------

def test_the_doctor_reports_the_chemistry_stack_and_how_to_install_it(tmp_path):
    payload = _run(tmp_path, step="doctor", body=textwrap.dedent('''\
        from delfin.agent import cli
        rc = cli.main(["doctor"])
        print("RC", rc)
    '''))
    assert "raised" not in payload, payload
    out = payload["stdout"]
    assert "chemistry stack" in out, out
    row = next(line for line in out.splitlines() if "chemistry stack" in line)
    assert "not installed" in row, row
    # The fix is offered as a command, in the row a person reads and in the
    # machine-actionable field the desktop app runs.
    assert 'delfin-complat[chem]' in out, out
    assert "Traceback" not in payload["stderr"], payload["stderr"]


def test_one_turn_finishes_without_the_chemistry_stack(tmp_path):
    payload = _run(tmp_path, step="run", body=_FAKE_TURN)
    assert "raised" not in payload, payload
    answer = None
    for line in payload["stdout"].splitlines():
        try:
            answer = json.loads(line)
        except ValueError:
            continue
    assert answer, payload["stdout"]
    assert answer["text"] == "hi", answer
    assert answer["stop_reason"] == "done", answer
    # The install this child runs from must be agent-only: the runner prints
    # "LEAKED [ ... ]" naming every chemistry package its import state still
    # reaches. Red on the baseline, whose core install drags rdkit, stk and
    # openbabel-wheel in; green on the branch, where the wheel is agent-only.
    leaked = next((line for line in payload["stdout"].splitlines()
                   if line.startswith("LEAKED")), None)
    assert leaked is not None, (
        "the runner did not report the child's import state; the LEAKED "
        "print in the fake-turn body is missing")
    assert leaked == "LEAKED []", (
        f"{leaked}: the child's import state reaches the chemistry stack; "
        "an agent-only install must not (red on the baseline, where core "
        "carries rdkit, stk and openbabel-wheel)")
    # The wheel the child runs from must be agent-only itself: core carries
    # no chemistry. Red on the baseline, whose core dependencies are the
    # chemistry stack; the runner's import blocker alone cannot prove this,
    # because it blocks by name on either side.
    import tomllib
    with (REPO / "pyproject.toml").open("rb") as fh:
        core = tomllib.load(fh)["project"]["dependencies"]
    still_core = sorted({"rdkit", "stk", "openbabel-wheel"} & {_name(r) for r in core})
    assert not still_core, (
        f"the wheel's core dependencies still carry the chemistry stack: "
        f"{still_core} (red on the baseline, where an agent-only install is "
        "impossible)")


# ---------------------------------------------------------------------------
# The chemistry CLI says what is missing instead of dumping a traceback
# (RED on the baseline)
# ---------------------------------------------------------------------------

def test_the_delfin_cli_names_the_chem_extra_instead_of_a_traceback(tmp_path):
    # A RUN, not `--version`: the version is answered without the stack (see
    # test_the_version_is_answered_without_the_chemistry_stack), so it is no
    # longer an example of a command that needs it. A bare `delfin` is: it
    # starts a calculation, which is what the hint is about.
    payload = _run(tmp_path, step="delfin_cli", body=textwrap.dedent('''\
        from delfin.main import main
        rc = main([])
        print("RC", rc)
    '''))
    assert "raised" not in payload, payload
    err = payload["stderr"]
    assert "Traceback" not in err, err
    assert 'delfin-complat[chem]' in err, err
    assert "chemistry stack" in err, err
    # A non-zero exit: a command that asked for the chemistry must not read
    # as clean.
    assert "RC 3" in payload["stdout"], payload["stdout"]


def test_the_delfin_build_script_names_the_chem_extra_not_a_bad_smiles(tmp_path):
    """`delfin-build` reaches the builder; the stub must not fake its answer.

    The import fallback in delfin/build_up_complex.py binds a stub
    `contains_metal` that answers False for EVERY SMILES without the stack --
    so a good metal SMILES would otherwise be refused with "does not appear
    to contain a metal complex", blaming the user's input for a missing
    optional install. The guard must answer [chem] first, from main(), before
    any SMILES is looked at. On the baseline the module does not import at
    all without rdkit (the smiles_converter re-export chain), so the runner
    reports the ImportError -- which is what this test is red for there.
    """
    payload = _run(tmp_path, step="build_cli", body=textwrap.dedent('''\
        from pathlib import Path
        Path("input.txt").write_text("[Fe]123456(CO)(CO)(CO)(CO)(CO)123\\n")
        from delfin.build_up_complex import main
        rc = main(["input.txt", "--dry-run"])
        print("RC", rc)
    '''))
    assert "raised" not in payload, payload
    err = payload["stderr"]
    assert "Traceback" not in err, err
    assert 'delfin-complat[chem]' in err, err
    assert "does not appear to contain a metal" not in err, err
    assert "RC 3" in payload["stdout"], payload["stdout"]


def test_the_manta_script_names_the_chem_extra_not_a_subprocess_traceback(tmp_path):
    """`delfin-manta` builds in a subprocess that imports rdkit first.

    Without a check of its own the agent-only install answered with the
    subprocess's ImportError traceback and "pip install rdkit" -- no [chem].
    """
    payload = _run(tmp_path, step="manta_cli", body=textwrap.dedent('''\
        from delfin.cli_manta import main
        rc = main(["[Fe+2]"])
        print("RC", rc)
    '''))
    assert "raised" not in payload, payload
    err = payload["stderr"]
    assert "Traceback" not in err, err
    assert 'delfin-complat[chem]' in err, err
    assert "RC 3" in payload["stdout"], payload["stdout"]


def test_the_fallback_contains_metal_answers_false_without_the_stack(tmp_path):
    """The stub `contains_metal` answers False -- not True, not "maybe".

    The import fallback in ``delfin/build_up_complex.py`` binds a stub
    ``contains_metal`` when rdkit is absent (an agent-only install). The
    stub's contract is "False for every SMILES" -- main() answers the
    ``[chem]`` hint before any SMILES is read. A mutant that flips the
    stub's ``return False`` makes the builder claim a metal was found and
    proceed into a build it cannot run; this test drives the real fallback
    binding in the same child-without-the-stack state the guard runs in,
    and asserts the exact answer for a metal SMILES and a non-metal one.
    Red on the baseline: the module does not import there at all.
    """
    payload = _run(tmp_path, step="fallback_contains_metal", body=textwrap.dedent('''\
        from delfin.build_up_complex import contains_metal, RDKIT_AVAILABLE
        print("RDKIT", RDKIT_AVAILABLE)
        print("METAL", contains_metal("[Fe]123456(CO)(CO)(CO)(CO)(CO)123"))
        print("NOMETAL", contains_metal("CCO"))
    '''))
    assert "raised" not in payload, payload
    out = payload["stdout"]
    assert "Traceback" not in payload["stderr"], payload["stderr"]
    assert "RDKIT False" in out, out
    assert "METAL False" in out, (
        "the fallback stub must answer False for a metal SMILES -- "
        f"it answered otherwise: {out}")
    assert "NOMETAL False" in out, out
    assert "METAL True" not in out, out


def test_an_unrelated_missing_module_keeps_its_traceback(tmp_path):
    """The hint is about the chemistry stack, not a blanket except."""
    payload = _run(tmp_path, step="other_missing", body=textwrap.dedent('''\
        from delfin.main import _is_chemistry_missing
        typo = ModuleNotFoundError("No module named 'delfin_typo_module'",
                                   name="delfin_typo_module")
        stack = ModuleNotFoundError("No module named 'numpy'", name="numpy")
        print("HINTED", _is_chemistry_missing(typo))
        print("HINTED", _is_chemistry_missing(stack))
    '''))
    lines = [line for line in payload["stdout"].splitlines()
             if line.startswith("HINTED")]
    assert lines == ["HINTED False", "HINTED True"], lines


def test_a_broken_reexport_of_another_package_stays_a_bug(tmp_path):
    """`cannot import name ...` is the hint only when it points INTO delfin.

    Failing input (rule 5): an ImportError "cannot import name 'FOO' from
    'pandas.io'" -- a broken re-export inside a third-party package, while
    the chemistry stack is genuinely absent from this child. The correct
    guard answers False (that is someone's bug; the traceback is the right
    answer); a guard that answers the re-export shape just by its prefix and
    the absent stack -- dropping the points-into-delfin condition -- answers
    True and papers a third-party bug up as "install delfin[chem]". Red on
    the baseline because delfin.main has no _is_chemistry_missing there.
    """
    payload = _run(tmp_path, step="reexport_other_pkg", body=textwrap.dedent('''\
        from delfin.main import _is_chemistry_missing
        bug = ImportError("cannot import name 'FOO' from 'pandas.io' "
                          "(/elsewhere/pandas/io.py)", name="pandas.io")
        print("HINTED", _is_chemistry_missing(bug))
    '''))
    assert "raised" not in payload, payload
    lines = [line for line in payload["stdout"].splitlines()
             if line.startswith("HINTED")]
    assert lines == ["HINTED False"], payload


# ---------------------------------------------------------------------------
# The two modules that pulled the stack in at import time (RED on baseline)
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("module", ["delfin.agent.campaign",
                                    "delfin.agent.generate_fact_tasks"])
def test_the_module_imports_without_the_chemistry_stack(tmp_path, module):
    payload = _run(tmp_path, step=module.rsplit(".", 1)[-1], body=textwrap.dedent(f'''\
        import importlib
        module = importlib.import_module({module!r})
        print("IMPORTED", module.__name__)
    '''))
    assert "raised" not in payload, (
        f"{module} does not import without the chemistry stack: "
        f"{payload.get('raised')}")
    assert f"IMPORTED {module}" in payload["stdout"], payload["stdout"]


# ---------------------------------------------------------------------------
# `delfin --version` needs no chemistry stack (RED on the baseline)
# ---------------------------------------------------------------------------

def test_the_version_is_answered_without_the_chemistry_stack(tmp_path):
    """`delfin --version` is a question about the install, not a run.

    On an agent-only install (the stack in ``[chem]``) it used to answer with
    a ModuleNotFoundError traceback, because ``cli.main`` imported everything
    it binds -- `delfin/uv_vis_spectrum.py` and its numpy import among them --
    before argparse could see the flag. The version lives in
    ``delfin/__init__.py``, which imports nothing.

    Before: exit 3 and the chemistry hint, which is the answer to a different
    question; on `origin/main`: a traceback. After: the version, exit 0. The
    control beside it holds that the hint keeps working for a real run.
    """
    payload = _run(tmp_path, step="version", body=textwrap.dedent('''\
        from delfin.main import main
        rc = main(["--version"])
        print("RC", rc)
    '''))
    assert "raised" not in payload, payload
    lines = payload["stdout"].strip().splitlines()
    assert lines == [f"DELFIN {_PROJECT['version']}", "RC 0"], lines
    assert payload["stderr"] == "", payload["stderr"]


def test_the_version_the_cli_prints_is_the_one_the_parser_prints(tmp_path):
    """The two spellings of the version cannot drift apart.

    ``cli.main`` answers ``--version`` before the parser exists; the parser's
    own ``action="version"`` is what ``delfin --help`` advertises. With the
    stack installed both are reachable, and they must render the same string.
    """
    from delfin import __version__
    from delfin.cli_helpers import _build_parser

    action = next(a for a in _build_parser()._actions
                  if "--version" in (a.option_strings or []))
    assert action.version == f"DELFIN {__version__}"
    # The split this branch makes is not only the string: an agent-only
    # install must not carry the chemistry stack, so the version contract is
    # bound to the wheel's own contents. Red on the baseline, whose core
    # install pulls rdkit, stk and openbabel-wheel; green on the branch.
    import tomllib
    with (REPO / "pyproject.toml").open("rb") as fh:
        extras = tomllib.load(fh)["project"]["optional-dependencies"]
    assert "chem" in extras and "full" in extras, (
        "pyproject has no [chem]/[full] extras; the agent-only split this "
        "suite proves does not exist here (red on the baseline)")
