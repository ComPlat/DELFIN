"""run_tests refuses a stack it cannot run, instead of guessing pytest.

Audit 2026-12-12, item 21. ``stack_tests._detect`` walked to the workspace
root and answered ``pytest`` for anything it did not recognise, so a
Makefile / CMakeLists.txt / pom.xml / build.gradle / C# project -- and a
bare ``x.c`` -- was answered with "run the pytest suite at the workspace
root". That is not a refusal and not a result: it runs ANOTHER project's
suite and reports its numbers as this target's, which a model then cites.

Two layers, and this file holds each to what it can actually carry:

* ``stack_tests.plan`` recognises the stack and names the marker;
  ``stack_tests.refusal_for`` builds the ``unsupported`` answer. Both are
  exercised through ``test_runner.run_tests`` -- the funnel that
  ``branch_ops.run_tests`` and every direct caller pass through -- which
  returns the refusal unrun, with no ``summary`` and no ``exit_code``.
* The ``run_tests`` TOOL dispatch lives in ``delfin/agent/api_client.py``,
  a protected file. It already routes a recognised unsupported target away
  from pytest (no suite of this workspace runs), but until the operator
  applies the patch recorded in scratch/PR.md it answers through its bash
  route and reports a missing command instead of the refusal. Those cases
  assert what is true on this branch -- recognised, named, and no pytest --
  and scratch/PR.md carries the exact patch that turns the same route into
  the refusal, with the assertion to add for it.

Every mis-route case pins the runners it could reach -- the bash call the
non-pytest groups use and the pytest subprocess in test_runner -- so "a
runner ran" cannot pass silently.

The control cases are green on the base as well: a Python workspace stays
pytest, a cargo crate beside a Makefile stays cargo, and a non-path target
(``-k``-style) stays pytest. They are the evidence that the refusal did
not become "refuse everything".
"""

from __future__ import annotations

import json
import re
from pathlib import Path

import pytest

from delfin.agent import api_client as A
from delfin.agent import branch_ops as BO
from delfin.agent import test_runner as TR


@pytest.fixture
def ws(tmp_path, monkeypatch):
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    (tmp_path / "home").mkdir()
    d = tmp_path / "ws"

    def write(rel: str, text: str = "") -> None:
        p = d / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(text)

    # One directory per stack run_tests cannot run.
    write("cproj/Makefile", "all:\n\t@echo hi\n")
    write("cproj/src/main.c", "int main(void){return 0;}\n")
    write("cm/build/CMakeLists.txt", "project(x)\n")
    write("jvm/pom.xml", "<project/>\n")
    write("jvm/src/main/java/A.java", "class A {}\n")
    write("gr/build.gradle", "\n")
    write("cs/App.csproj", "<Project/>\n")
    write("bare/x.c", "int main(void){return 0;}\n")
    # A Python repo whose extension folder is a Makefile project: the
    # audit's mis-route -- the walk climbed to the root's pyproject.toml.
    write("py/pyproject.toml", "[project]\nname='py'\n")
    write("py/test_ok.py", "def test_ok():\n    assert True\n")
    write("py/native/Makefile", "all:\n\t@echo hi\n")
    write("py/native/mod.c", "int f(void){return 1;}\n")
    # A supported stack in a workspace that also ships a Makefile.
    write("rs/Cargo.toml", '[package]\nname = "rs"\n')
    write("rs/src/lib.rs", "\n")
    return d


def _no_pytest_ran(monkeypatch, *, allow_bash: bool = False) -> list:
    """Pin the pytest SUBPROCESS; return the runs attempted (must stay []).

    Only a real pytest invocation is pinned -- the ``import pytest`` probe
    test_runner makes first is a different question ("is pytest installed")
    and is answered by the host, so it must not be mistaken for a run.

    ``allow_bash`` is for the tool-dispatch cases: that route may still
    reach the bash tool (it runs the group's command), but it must never
    start pytest -- the guess this file exists to remove.
    """
    attempts: list = []
    ex = A._doc_executor
    real = ex.execute
    real_popen = TR.subprocess.Popen

    def fake(name, arguments, permissions=None):
        if name in ("bash", "bash_background"):
            attempts.append(("bash", arguments.get("command")))
            if allow_bash:
                return json.dumps({"exit_code": 1, "command": "",
                                   "stdout": "", "stderr": "should not run"})
        return real(name, arguments, permissions)

    def no_pytest_run(argv, *a, **kw):
        attempts.append(("pytest", list(argv)))
        raise AssertionError("pytest was started for an unsupported stack")

    def popen(argv, *a, **kw):
        joined = argv if isinstance(argv, str) else " ".join(map(str, argv))
        if "pytest" in joined and "import pytest" not in joined:
            attempts.append(("pytest", joined))
            raise AssertionError("pytest was started for an unsupported stack")
        return real_popen(argv, *a, **kw)

    monkeypatch.setitem(vars(ex), "execute", fake)
    monkeypatch.setattr(TR.subprocess, "run", no_pytest_run)
    monkeypatch.setattr(TR.subprocess, "Popen", popen)
    return attempts


def _call(ws: Path, target: str) -> dict:
    perms = A.KitToolPermissions(mode="default", workspace=str(ws))
    return json.loads(A._doc_executor.execute(
        "run_tests", {"target": target}, perms))


# (target, the stack named, the marker named)
UNSUPPORTED = [
    ("cproj", "make", "Makefile"),
    ("cm/build", "cmake", "CMakeLists.txt"),
    ("jvm", "maven", "pom.xml"),
    ("gr", "gradle", "build.gradle"),
    ("cs", "dotnet", "*.csproj"),
    ("bare/x.c", "native", "*.c"),
    ("py/native", "make", "Makefile"),
    ("py/native/mod.c", "make", "Makefile"),
]


# --- the funnel: test_runner.run_tests (branch_ops and any direct caller) ---

@pytest.mark.parametrize("target,stack,marker", UNSUPPORTED)
def test_the_funnel_never_answers_an_unsupported_stack_with_pytest(
        ws, monkeypatch, target, stack, marker):
    attempts = _no_pytest_ran(monkeypatch)
    r = TR.run_tests(ws, target=target)
    assert r["status"] == "unsupported", r
    assert r["framework"] == "unsupported", r
    assert r["stack"] == stack, r
    assert marker in r["note"], r
    # Nothing ran, so nothing can be read out of it as a result.
    assert "summary" not in r and "exit_code" not in r, r
    assert "Nothing ran" in r["note"], r
    assert not re.search(r"\b\d+ passed\b", r["note"]), r
    assert attempts == [], attempts


def test_a_mixed_target_is_refused_whole_rather_than_half_run(ws, monkeypatch):
    """One unsupported group refuses the WHOLE call, not just its own share.

    ``py/`` is a runnable pytest package and ``py/native`` is a Make project.
    Running the pytest half and answering with its counts would report a
    partial run as the target's result, so the call must refuse and name the
    Make group. The input that makes this fail is a proposal to run the
    supported groups anyway -- it would return ``status="passed"`` here.
    """
    attempts = _no_pytest_ran(monkeypatch)
    r = TR.run_tests(ws, target="py/ py/native")
    assert r["status"] == "unsupported", r
    assert "make" in r["note"], r
    assert "summary" not in r and "exit_code" not in r, r
    assert attempts == [], attempts


def test_the_branch_runner_refuses_an_unsupported_target(ws):
    """branch_ops.run_tests is the product entry point that runs a branch's
    tests through the funnel; it must carry the refusal, not a pytest run."""
    r = BO.run_tests(ws, ["cproj"], timeout_s=30)
    assert r["status"] == "unsupported", r
    assert r["passed"] == 0 and r["failed"] == 0, r


# --- the tool dispatch (protected file; see scratch/PR.md for the patch) ----

@pytest.mark.parametrize("target,stack,marker", UNSUPPORTED)
def test_plan_reports_no_run_tests_stack_as_pytest(ws, target, stack, marker):
    """The audit's own criterion, stated literally: item 21's ``M``.

    "gene-a1 ``m_stacktests.py``: no non-Python stack reports
    ``framework=pytest``." This is the assertion that criterion names, on
    the function it names, for each of the six stacks -- so a future change
    can regress detection without the dispatch test above noticing (that
    one only sees what the dispatch does with the answer).
    """
    from delfin.agent import stack_tests as st
    groups = st.plan(ws, target)
    assert [g.framework for g in groups] == ["unsupported:" + stack], groups
    assert [g.stack for g in groups] == [stack], groups
    assert marker in [g.marker for g in groups], groups
    assert not any(g.framework == "pytest" for g in groups), groups


@pytest.mark.parametrize("target,stack,marker", UNSUPPORTED)
def test_the_tool_dispatch_never_answers_an_unsupported_stack_with_a_result(
        ws, monkeypatch, target, stack, marker):
    """The PROTECTED dispatch route, driven through the real tool dispatch.

    ``delfin/agent/api_client.py`` is not this package's to edit, so the
    dispatch still routes an ``unsupported:*`` group into
    ``_run_stack_tests``, whose command is empty and whose bash call is
    refused. The answer is therefore an ERROR on this branch, not the clean
    ``status: unsupported``; ``scratch/PR.md`` carries the operator patch
    that makes the two routes agree.

    What this test pins is the part that must hold either way, asserted on
    the PARSED answer rather than on substrings: ``stack in r`` was
    satisfied by the error's own prose and would pass for any text
    mentioning "make". No bash fake is installed -- a fake that returns a
    canned ``exit_code`` makes the dispatch produce a run result a refused
    command never produces (measured: with a2's fake, ``status: failed``
    with ``exit_code: 1``; with the real route, no ``exit_code`` at all).
    """
    attempts: list = []
    real_popen = TR.subprocess.Popen
    real_run = TR.subprocess.run

    def no_pytest_run(argv, *a, **kw):
        joined = argv if isinstance(argv, str) else " ".join(map(str, argv))
        if "pytest" in joined and "import pytest" not in joined:
            attempts.append(("pytest", joined))
            raise AssertionError("pytest was started for an unsupported stack")
        return real_run(argv, *a, **kw)

    def popen(argv, *a, **kw):
        joined = argv if isinstance(argv, str) else " ".join(map(str, argv))
        if "pytest" in joined and "import pytest" not in joined:
            attempts.append(("pytest", joined))
            raise AssertionError("pytest was started for an unsupported stack")
        return real_popen(argv, *a, **kw)

    monkeypatch.setattr(TR.subprocess, "run", no_pytest_run)
    monkeypatch.setattr(TR.subprocess, "Popen", popen)

    raw = A._doc_executor.execute(
        "run_tests", {"target": target},
        A.KitToolPermissions(mode="default", workspace=str(ws)))
    r = json.loads(raw)
    assert r["framework"] != "pytest", r
    assert str(r["framework"]).endswith(stack), r
    # Nothing ran: no count, no exit code, no summary a model could cite.
    assert "exit_code" not in r and "summary" not in r, r
    assert r["status"] == "error", r
    assert not any(a[0] == "pytest" for a in attempts), attempts


# --- controls: green on the base too -------------------------------------

def test_a_made_up_test_id_is_still_pytests(ws):
    """Control: a non-path target is not a stack, and stays pytest."""
    from delfin.agent import stack_tests as st
    assert st.plan(ws, "-k something")[0].framework == "pytest"


def test_a_python_workspace_is_still_pytests(ws):
    """Control: the refusal did not become 'refuse everything'.

    Detection only -- the suite's own execution is pinned elsewhere in this
    repository; here the question is which runner the target is given.
    """
    from delfin.agent import stack_tests as st
    groups = st.plan(ws, "py")
    assert [g.framework for g in groups] == ["pytest"], groups
    assert st.plan(ws, "py/test_ok.py")[0].framework == "pytest"


def test_a_supported_stack_beside_a_makefile_is_still_its_own(ws, monkeypatch):
    """Control: a workspace that ships a Makefile does not stop cargo."""
    ex = A._doc_executor
    real = ex.execute
    seen: list = []

    def fake(name, arguments, permissions=None):
        if name == "bash":
            seen.append(dict(arguments))
            return json.dumps({"exit_code": 0, "command": arguments["command"],
                               "stdout": "test result: ok. 3 passed; 0 failed;"
                                         " 0 ignored;", "stderr": ""})
        return real(name, arguments, permissions)

    monkeypatch.setitem(vars(ex), "execute", fake)
    r = _call(ws, "rs")
    assert r["framework"] == "cargo", r
    assert r["status"] == "ok" and r["summary"]["passed"] == 3, r
    assert [c["command"] for c in seen] == ["cargo test --offline"], seen


def test_a_refusal_is_never_counted_as_a_run_that_executed():
    """verify_commands.EXECUTED decides whether a claim was corroborated; an
    unsupported answer ran nothing and must not enter it."""
    from delfin.agent import verify_commands as vc
    assert vc.run_outcome("run_tests", json.dumps({
        "status": "unsupported", "framework": "unsupported",
        "stack": "make", "note": "nothing ran"})) == "unknown"
    assert "unknown" not in vc.EXECUTED
