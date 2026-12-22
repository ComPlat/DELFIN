"""The land gate runs each repository's tests with THAT repository's interpreter.

Measured 2026-12-11 on a run of another repository (its tests import pyarrow
and torch from its own environment): ``land.PYCI`` was one interpreter for every
run, so its tests were collected on the gate's own -- pytest exited 4 at
collection, and the gate reported ``notred: pytest exited 4``, ``mutant: pytest
exited 4`` and "fails only once merged with current main" as findings about the
branch. The same tests were green in the right environment (18 and 59 passed).

The interpreter is now a property of the RUN: chosen once where the run is
started (``mcp_server.h_start``, which ``wave start`` on the command line and
the ``wave_start`` MCP tool both reach) and recorded as
``state["test_python"]``; read by every land path through ``gate_python``. A run
that records none keeps ``land.PYCI``, so a DELFIN run behaves exactly as before.

None of these tests needs a cage, a network or a real pytest: the fake
interpreter is a REAL executable script that records its own argv, and the gate
paths are driven through the product entry points (``wave start`` on the command
line, ``wave_start``'s handler, ``land.test_duty``).
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

from delfin.agent import cli_swarm
from delfin.agent.cli import build_parser
from delfin.agent.swarm import land, mcp_server, wave

RUN = "run-interp"
TID = "tid-interp"
BASE_PRODUCT = "LIMIT = 1\n\n\ndef doubled(value):\n    return value * 2\n"
NEW_TEST = ("from delfin.mod import doubled\n\n\n"
            "def test_the_new_module_doubles():\n    assert doubled(2) == 4\n")

_JUNIT = ('<?xml version="1.0"?><testsuites><testsuite name="p" tests="1">'
          '<testcase classname="tests.test_new" name="test_the_new_module_doubles"/>'
          '</testsuite></testsuites>')


def _fake_interpreter(path: Path) -> Path:
    """A REAL executable that records its argv and answers as the gate's python.

    ``-c "import pytest"`` exits 0 (so ``gate_python.refusal`` accepts it), and
    any other call writes the JUnit report an ``--junitxml=`` argument names and
    exits 0. Every argv is appended to ``<path>.argv.jsonl``, one JSON list per
    line, so a test reads what the gate actually ran -- no mock stands in for
    the interpreter, which is the claim under test.
    """
    log = _argv_log(path)
    prog = (
        "import sys, json, pathlib\n"
        "args = sys.argv[1:]\n"
        f"log = {str(log)!r}\n"
        "with open(log, 'a') as fh:\n"
        "    fh.write(json.dumps(args) + '\\n')\n"
        "if args[:2] == ['-c', 'import pytest']:\n"
        "    sys.exit(0)\n"
        "for a in args:\n"
        "    if a.startswith('--junitxml='):\n"
        "        p = pathlib.Path(a.split('=', 1)[1])\n"
        "        p.parent.mkdir(parents=True, exist_ok=True)\n"
        f"        p.write_text({_JUNIT!r})\n"
        "sys.exit(0)\n")
    path.write_text(f"#!{sys.executable}\n{prog}", encoding="utf-8")
    path.chmod(0o755)
    return path


def _argv_log(path: Path) -> Path:
    return path.with_suffix(path.suffix + ".argv.jsonl")


def _recorded(path: Path) -> list[list[str]]:
    log = _argv_log(path)
    if not log.exists():
        return []
    return [json.loads(line) for line in log.read_text().splitlines() if line.strip()]


def _git(repo: Path, *args) -> str:
    return subprocess.run(["git", *args], cwd=repo, check=True, capture_output=True,
                          text=True).stdout.strip()


@pytest.fixture
def planted(tmp_path, monkeypatch):
    """A wave root of the test's own and a planted repository to start a run in."""
    env = {"GIT_AUTHOR_NAME": "person", "GIT_AUTHOR_EMAIL": "person@example.org",
           "GIT_COMMITTER_NAME": "person", "GIT_COMMITTER_EMAIL": "person@example.org",
           "GIT_CONFIG_GLOBAL": str(tmp_path / "gitconfig"), "HOME": str(tmp_path)}
    for k, v in env.items():
        monkeypatch.setenv(k, v)
    root = tmp_path / "waves"
    root.mkdir()
    repo = tmp_path / "repo"
    repo.mkdir()
    _git(repo, "init", "-q", "-b", "main")
    (repo / "delfin").mkdir()
    (repo / "delfin" / "__init__.py").write_text("")
    (repo / "delfin" / "mod.py").write_text(BASE_PRODUCT)
    _git(repo, "add", "-A")
    _git(repo, "commit", "-qm", "base")
    _git(repo, "update-ref", "refs/remotes/origin/main", "HEAD")
    cfg = dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0,
               max_load_per_core=1e9)
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    monkeypatch.setattr(wave, "root", lambda: root)
    monkeypatch.setattr(wave, "_state_path", lambda r: root / r / "state.json")
    monkeypatch.setattr(wave, "alive", lambda pid: False)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    # The member sessions are not this file's question: ``h_start``'s own
    # recording of the run's state is, and it runs before any member starts.
    monkeypatch.setattr(wave, "start", lambda run, tasks, repo, **kw:
                        {"started": [TID], "waiting": []})
    return {"root": root, "repo": repo}


def _state(root: Path) -> dict:
    return json.loads((root / RUN / "state.json").read_text())


def _branch(planted, *, change: bool = True) -> str:
    """Commit the bundle's change in the planted repo; return its base SHA."""
    repo = planted["repo"]
    (repo / "tests").mkdir(exist_ok=True)
    (repo / "tests" / "test_new.py").write_text(NEW_TEST)
    if change:
        (repo / "delfin" / "mod.py").write_text(
            BASE_PRODUCT.replace("value * 2", "value + value"))
    _git(repo, "add", "-A")
    _git(repo, "commit", "-qm", "the bundle's change")
    return _git(repo, "rev-parse", "origin/main")


def _recorded_run(root: Path, interpreter: str) -> None:
    (root / RUN).mkdir(parents=True, exist_ok=True)
    (root / RUN / "state.json").write_text(
        json.dumps({"test_python": interpreter, "agents": {}}))


# -- where the run is started ---------------------------------------------------------

def test_the_command_line_start_records_the_interpreter_the_run_was_given(planted):
    """``wave start --test-python`` puts the choice in the run's own state.

    Failing input: a start that names an interpreter and a state that does not
    carry it -- the base's ``h_start`` has no such parameter and writes none.
    """
    fake = _fake_interpreter(planted["root"] / "py")
    tasks = planted["root"] / "tasks.json"
    tasks.write_text(json.dumps([{"id": TID, "brief": "do it"}]))
    args = build_parser().parse_args(
        ["swarm", "wave", "start", RUN, str(tasks), "--repo", str(planted["repo"]),
         "--no-stages", "--test-python", str(fake)])
    cli_swarm.run_args(args)
    assert _state(planted["root"]).get("test_python") == str(fake), (
        f"the run recorded {_state(planted['root']).get('test_python')!r}: the "
        "interpreter it was started with is not the one its tests will run on")


def test_a_run_started_without_the_field_keeps_the_gates_own(planted):
    """The CONTROL case: a plain start records no choice. Passes on both trees.

    What it protects on this branch: a start that writes a default into the
    state anyway would make "the run recorded it" indistinguishable from "the
    gate's own", and every run would look as if a person had chosen.
    """
    tasks = planted["root"] / "tasks.json"
    tasks.write_text(json.dumps([{"id": TID, "brief": "do it"}]))
    args = build_parser().parse_args(
        ["swarm", "wave", "start", RUN, str(tasks), "--repo", str(planted["repo"]),
         "--no-stages"])
    cli_swarm.run_args(args)
    assert "test_python" not in _state(planted["root"]), (
        "a run started with no interpreter recorded one anyway")


def test_the_wave_start_tool_accepts_the_interpreter_and_records_it(planted, capsys):
    """The MCP ``wave_start`` tool and its handler carry the choice too.

    Failing input: a ``wave_start`` tool whose schema has no such parameter --
    an orchestrator would have no way to name a run's interpreter at all.
    """
    src = Path(mcp_server.__file__).read_text()
    assert "def wave_start(run: str, tasks: list, repo: str, stages: bool = True," \
           "\n                   parallel: int = 0, priority: int = 0, " \
           "test_python: str = \"\")" in src, (
        "the wave_start tool does not accept test_python: an orchestrator cannot "
        "name the interpreter a run's tests need")
    fake = _fake_interpreter(planted["root"] / "py")
    mcp_server.h_start(RUN, [{"id": TID, "brief": "do it"}], str(planted["repo"]),
                       False, 0, 0, str(fake))
    capsys.readouterr()
    assert _state(planted["root"]).get("test_python") == str(fake), (
        "the tool's handler did not record the interpreter it was given")


# -- where the run's tests are measured -----------------------------------------------

def test_the_duty_calls_the_interpreter_the_run_recorded(planted, monkeypatch):
    """``land.test_duty`` runs the selection with the RUN's interpreter.

    Failing input: a run whose state names a different interpreter and a duty
    that calls ``land.PYCI`` anyway -- the base does exactly that, which is the
    measured defect (a collection failure laid at the branch's door).
    """
    fake = _fake_interpreter(planted["root"] / "py")
    _recorded_run(planted["root"], str(fake))
    sha = _branch(planted)

    seen: list[list[str]] = []

    def uncaged(cmd, tree, **kw):
        """Run the argv the gate built, for real: the fake records and answers."""
        seen.append(list(cmd))
        return subprocess.run(cmd, cwd=str(tree), capture_output=True, text=True,
                              timeout=60)

    monkeypatch.setattr(land, "run_branch_code", uncaged)
    land.test_duty(Path(planted["repo"]), "origin/main", run=RUN, tid=TID,
                   resolved={"sha": sha, "why": ""})
    pytest_args = [c for c in seen if c[1:3] == ["-m", "pytest"]]
    assert pytest_args, f"the duty ran no pytest at all (argv seen: {seen})"
    assert all(c[0] == str(fake) for c in pytest_args), (
        f"the duty ran pytest on {sorted({c[0] for c in pytest_args})}, not on the "
        f"run's interpreter {str(fake)!r}")
    # ... and the interpreter really executed that argv: the fake logged it.
    ran = [c for c in _recorded(fake) if c[:2] == ["-m", "pytest"]]
    assert ran, (f"the run's interpreter never received the pytest argv: "
                 f"{_recorded(fake)}")


def test_a_missing_interpreter_is_reported_and_never_replaced(planted, monkeypatch):
    """A run whose interpreter does not exist is NOT MEASURED, and it is named.

    Failing input: a run recording a path that does not exist while
    ``land.PYCI`` is a working interpreter. The base calls ``land.PYCI``; the
    change must refuse rather than quietly measure on another interpreter.
    """
    missing = str(planted["root"] / "no-such-python")
    _recorded_run(planted["root"], missing)
    sha = _branch(planted)

    class Answered:
        returncode, stdout, stderr = 0, "", ""

    called: list[list[str]] = []
    monkeypatch.setattr(land, "run_branch_code",
                        lambda cmd, tree, **kw: (called.append(list(cmd)), Answered())[1])
    got = land.test_duty(Path(planted["repo"]), "origin/main", run=RUN, tid=TID,
                         resolved={"sha": sha, "why": ""})
    assert got["ok"] is False, f"a run with no interpreter was measured green: {got}"
    assert missing in got["why"], (
        f"the refusal does not name the missing interpreter {missing!r}: {got['why']!r}")
    assert called == [], (
        f"the duty ran something anyway ({called}): a missing interpreter was "
        "replaced by another one instead of being reported")


def test_an_interpreter_without_pytest_is_refused_too(planted, tmp_path):
    """An interpreter that EXISTS but cannot import pytest is refused by name.

    Failing input: a check that accepts any executable file -- ``/bin/true``
    would then be a valid interpreter and every test would "pass" because
    nothing ran. The stand-in is a shell script: no pytest, no cage, no network.
    """
    from delfin.agent.swarm import gate_python
    no_pytest = tmp_path / "py-no-pytest"
    no_pytest.write_text("#!/bin/sh\nexit 1\n")
    no_pytest.chmod(0o755)
    why = gate_python.refusal(str(no_pytest))
    assert why, "an interpreter that cannot import pytest was accepted"
    assert "pytest" in why and str(no_pytest) in why, why
    # And the run's path refuses it rather than measuring on another one.
    _recorded_run(planted["root"], str(no_pytest))
    assert str(no_pytest) in gate_python.resolved(RUN)[1]


def test_no_land_path_reads_the_gate_interpreter_directly():
    """One helper, one place: every path asks ``gate_python``, none reads ``PYCI``.

    The package names five call sites (``proof_refusal``, ``test_duty``,
    ``check``, ``landcheck``'s caged pytest, ``patch_coverage``). A sixth one
    added later that reads the module constant would be invisible to every test
    above and would go on measuring a foreign repository on the gate's own
    interpreter -- the measured defect, one path at a time.

    Failing input: any of those five spelling ``PYCI``/``PYOPI`` instead of
    asking ``gate_python`` -- which is what all five do on the base.
    """
    import ast
    from pathlib import Path
    root = Path(land.__file__).parent
    offenders: list[str] = []
    for name in ("land.py", "landcheck.py", "patch_coverage.py"):
        src = (root / name).read_text()
        tree = ast.parse(src)
        # ``land.py`` DEFINES the constants; a use there is what is looked for,
        # so the definition's own assignment is skipped by line, not by name.
        defines = set()
        for node in tree.body:
            if isinstance(node, ast.Assign):
                for t in node.targets:
                    if isinstance(t, ast.Name) and t.id in {"PYCI", "PYOPI"}:
                        defines.add(node.lineno)
        for node in ast.walk(tree):
            if (isinstance(node, ast.Name) and node.id in {"PYCI", "PYOPI"}
                    and isinstance(node.ctx, ast.Load)
                    and node.lineno not in defines):
                offenders.append(f"{name}:{node.lineno} reads {node.id}")
    assert offenders == [], (
        "a land path reads the gate's own interpreter instead of the run's: "
        + "; ".join(offenders))


# -- the land-pcov verb: a sixth call site the first pass left behind -------
#
# The package's own scan test reads the three land modules; the
# ``swarm wave land-pcov`` VERB lives in cli_swarm.py and reaches the
# measurement through ``patch_coverage.measure``. It had the run in hand
# (``args.run`` for its state and its records) and still called ``measure``
# without it -- so a run that recorded its own interpreter was measured for
# coverage on the gate's. RED ON THE BASE for that named reason: with the
# field recorded, the coverage argv carries land.PYCI.

_PCOV_REPORT = {"files": {
    "delfin/mod.py": {"missing_lines": [4]},
    "tests/test_new.py": {"missing_lines": []}}}


def _pcov_cage():
    """A stand-in for the caged coverage run that records argv and answers.

    The ``coverage json`` step (the one carrying ``-o``) writes a fixed
    machine-readable report; every call's argv is kept. This measures
    DELFIN's wiring -- WHO the gate asked -- never this host's cage.
    """
    seen: list[list[str]] = []

    class Answered:
        returncode, stdout, stderr = 0, "", ""

    def fake(cmd, tree, *, env=None, timeout=1800, write=()):
        cmd = [str(c) for c in cmd]
        seen.append(cmd)
        if "-o" in cmd:
            Path(cmd[cmd.index("-o") + 1]).write_text(json.dumps(_PCOV_REPORT))
        return Answered()

    fake.seen = seen
    return fake


def _pcov_run(planted, interpreter: str | None) -> None:
    """The run's state: a member worktree, and optionally the interpreter."""
    (planted["root"] / RUN).mkdir(parents=True, exist_ok=True)
    st = {"agents": {TID: {"worktree": str(planted["repo"]),
                           "task": {"id": TID, "base": "origin/main"}}}}
    if interpreter is not None:
        st["test_python"] = str(interpreter)
    (planted["root"] / RUN / "state.json").write_text(json.dumps(st))


def _land_pcov(capsys, monkeypatch, planted):
    """`delfin-agent swarm wave land-pcov RUN MEMBER` -- the product entry.

    The default interpreter is resolved WITHOUT importing ``gate_python``:
    on the base (no such module) the gate's own interpreter is ``land.PYCI``,
    which is what the base calls. That way both tests below reach the verb's
    actual behaviour on either tree -- the gap test fails for the argv it
    names, the control passes on both -- instead of failing on an import.
    """
    fake = _pcov_cage()
    monkeypatch.setattr(land, "run_branch_code", fake)
    try:
        from delfin.agent.swarm import gate_python
        default = gate_python.for_run(RUN)
    except ImportError:
        default = str(land.PYCI)
    args = build_parser().parse_args(["swarm", "wave", "land-pcov", RUN, TID])
    code = cli_swarm.run_args(args)
    out = capsys.readouterr().out
    return {"code": code, "out": out, "seen": fake.seen,
            "pytest_argv": [c for c in fake.seen
                            if "pytest" in " ".join(c) or "coverage" in " ".join(c)],
            "default": default}


def test_the_land_pcov_verb_measures_on_the_runs_interpreter(planted, capsys,
                                                             monkeypatch):
    """RED ON THE BASE for its named reason: a run that recorded its own
    interpreter was STILL measured for patch coverage on the gate's -- the
    verb passed no ``run`` to ``patch_coverage.measure``.

    Failing input (what the base does): the coverage argv carries
    ``land.PYCI`` although the run's state names a different interpreter.
    Green here: every caged coverage call carries the recorded one.
    """
    fake_py = _fake_interpreter(planted["root"] / "pcov-py")
    _pcov_run(planted, str(fake_py))
    _branch(planted)
    got = _land_pcov(capsys, monkeypatch, planted)
    assert got["pytest_argv"], f"no coverage call ran at all: {got['seen']}"
    wrong = [c for c in got["pytest_argv"] if c[0] != str(fake_py)]
    assert not wrong, (
        f"the coverage step ran on {[c[0] for c in wrong]}, not on the run's "
        f"interpreter {str(fake_py)!r} -- the verb dropped the run")


def test_the_land_pcov_verb_without_the_field_keeps_the_gates_own(
        planted, capsys, monkeypatch):
    """CONTROL, green on both trees: a run that records no interpreter is
    measured on ``land.PYCI`` exactly as before -- the default is unchanged.

    Failing input: a verb that refused a field-less run, or one that wrote a
    default into the state (making 'recorded' indistinguishable from 'the
    gate's own'); the state carries no ``test_python`` here either way.
    """
    _pcov_run(planted, None)
    _branch(planted)
    got = _land_pcov(capsys, monkeypatch, planted)
    assert got["pytest_argv"], f"no coverage call ran at all: {got['seen']}"
    assert all(c[0] == got["default"] for c in got["pytest_argv"]), (
        f"a field-less run measured on {sorted({c[0] for c in got['pytest_argv']})}, "
        f"not on the gate's own {got['default']!r}")
    st = json.loads((planted["root"] / RUN / "state.json").read_text())
    assert "test_python" not in st, "the verb wrote a default into the state"


def test_a_broken_interpreter_refuses_the_proof_and_the_check(planted, monkeypatch):
    """The refusal guards answer, never fall through to a proof or a pass.

    Failing input: a run whose recorded interpreter does not exist, asked of
    ``land.proof_refusal`` (the proof table's gate) and ``land.check`` (the
    branch gate) -- both carry ``if unusable: return`` at their interpreter
    seam. Negate that branch and a broken interpreter reads as "no refusal":
    ``proof_refusal`` would grant proof for a table never measured, and
    ``check`` would pass a branch whose tests never ran. This is the mutant
    the duty measured surviving at land.py:1121 and land.py:2535.
    """
    missing = str(planted["root"] / "no-such-python")
    _recorded_run(planted["root"], missing)
    sha = _branch(planted)
    # ``check`` refuses on the commit identity before it reaches the
    # interpreter seam; the planted commits carry the base's own author, so
    # the configured identity is pinned to the same here.
    monkeypatch.setattr(land, "_swarm_settings",
                        lambda: {"git_identity": {"email": "person@example.org"}})
    # ``proof_refusal`` needs a decision table to refuse FOR; the refusal at
    # the interpreter seam must come before any table is examined.
    pr = planted["repo"] / "scratch" / "PR.md"
    pr.parent.mkdir(parents=True, exist_ok=True)
    pr.write_text("| package | test | real run |\n|---|---|---|\n"
                  "| pkg | tests/test_new.py | probe-1 |\n")
    got = land.proof_refusal(planted["repo"], "origin/main", run=RUN, tid=TID)
    assert missing in got, (
        f"proof_refusal did not name the broken interpreter: {got!r}")
    ok, why = land.check(planted["repo"], "origin/main", run=RUN, tid=TID)
    assert ok is False and missing in why, (
        f"check passed a branch whose interpreter was missing: ok={ok} {why!r}")

def test_a_broken_recorded_interpreter_is_refused_by_every_gate_path(planted, tmp_path):
    """Every gate path refuses a run whose recorded interpreter is broken.

    Failing input: the five seam guards the duty's mutation run measured
    surviving (gate_python.refusal's empty-name and not-executable probes,
    gate_python.require's raise, and runner's refusal and raise) -- negated,
    a broken interpreter reads as usable and is used instead of refused,
    or the refusal is swallowed and the caller measures on nothing. Each
    guard is driven here with the SAME broken interpreter, and each
    assertion names the sentence the guard must produce: drop it, and the
    assertion fails.
    """
    from delfin.agent.swarm import gate_python, proof_steps

    # 1. refusal's empty-name probe: an interpreter that is not there.
    assert gate_python.refusal("") == "the run names no test interpreter"
    # 2. refusal's executable-file probe: a path that exists but is not
    #    executable, and one that does not exist at all.
    not_exec = tmp_path / "py-not-exec"
    not_exec.write_text("#!/bin/sh\nexit 0\n")
    not_exec.chmod(0o644)
    assert gate_python.refusal(str(not_exec)) != "", "a non-executable interpreter was accepted"
    assert "not an executable file" in gate_python.refusal(str(not_exec))
    missing = str(planted["root"] / "no-such-python")
    assert "not an executable file" in gate_python.refusal(missing)
    assert gate_python.refusal("definitely-not-on-path-xyz") == (
        f"the run's test interpreter definitely-not-on-path-xyz is not on PATH")
    # 3. refusal's probe result: an interpreter that cannot import pytest.
    no_pytest = tmp_path / "py-no-pytest"
    no_pytest.write_text("#!/bin/sh\nexit 1\n")
    no_pytest.chmod(0o755)
    assert "pytest" in gate_python.refusal(str(no_pytest))
    # 4. require raises with the interpreter's name in the sentence.
    _recorded_run(planted["root"], str(no_pytest))
    with pytest.raises(gate_python.InterpreterUnavailable) as exc:
        gate_python.require(RUN)
    assert str(no_pytest) in str(exc.value)
    # 5. runner refuses through the same seam: the caged pytest call is
    #    never made, and the raise names the interpreter. ``runner`` returns
    #    the closure that runs one duty's pytest; the refusal sits inside it.
    called = []
    pytest_dir = proof_steps.runner(planted["root"], RUN,
                                    lambda py, tree, tests, tag, **kw:
                                    called.append(py))
    with pytest.raises(gate_python.InterpreterUnavailable) as exc:
        pytest_dir(Path(planted["repo"]), ["tests/test_new.py"], "t1",
                   limit=300.0)
    assert str(no_pytest) in str(exc.value)
    assert called == [], (
        f"runner caged a pytest run anyway ({called}): a broken interpreter "
        "was used instead of refused")


# -- a run that records none: the per-repository mapping is what is checked and run --
#
# ``land_routes.test_python`` maps a repository to its own interpreter
# (``agent.swarm.test_python_by_repo``). A run that records no interpreter of
# its own must be measured on THAT answer by every gate path, and the refusal
# must be asked of the interpreter the path then runs -- not of ``land.PYCI``.


def _mapped_run(planted, monkeypatch, interpreter: Path) -> None:
    """A run with no recorded interpreter whose repository the mapping names."""
    (planted["root"] / RUN).mkdir(parents=True, exist_ok=True)
    st = {"repo": str(planted["repo"]),
          "agents": {TID: {"worktree": str(planted["repo"]),
                           "task": {"id": TID, "base": "origin/main"}}}}
    (planted["root"] / RUN / "state.json").write_text(json.dumps(st))
    monkeypatch.setitem(land._S, "test_python_by_repo",
                        {str(planted["repo"]): str(interpreter)})


def test_a_mapped_repository_is_measured_for_coverage_on_its_interpreter(
        planted, capsys, monkeypatch):
    """Failing input: a run that records no interpreter, in a repository the
    operator's mapping names. Coverage must run on the mapped interpreter, as
    it did before ``gate_python`` existed -- not on ``land.PYCI``."""
    fake_py = _fake_interpreter(planted["root"] / "mapped-py")
    _mapped_run(planted, monkeypatch, fake_py)
    _branch(planted)
    got = _land_pcov(capsys, monkeypatch, planted)
    assert got["pytest_argv"], f"no coverage call ran at all: {got['seen']}"
    wrong = [c[0] for c in got["pytest_argv"] if c[0] != str(fake_py)]
    assert not wrong, (f"coverage ran on {wrong}, not on the mapped "
                       f"interpreter {str(fake_py)!r}")


def test_a_broken_mapped_interpreter_is_refused_not_run(planted, tmp_path,
                                                         monkeypatch):
    """Failing input: the mapping names an interpreter without pytest and the
    run records none. ``check`` must refuse it by name ("not run"), never run
    it and report the result as the branch's -- the refusal is asked of the
    interpreter the path runs, not of ``land.PYCI``."""
    no_pytest = tmp_path / "mapped-no-pytest"
    no_pytest.write_text("#!/bin/sh\nexit 1\n")
    no_pytest.chmod(0o755)
    _mapped_run(planted, monkeypatch, no_pytest)
    _branch(planted)
    monkeypatch.setattr(land, "_swarm_settings",
                        lambda: {"git_identity": {"email": "person@example.org"}})
    ran: list[str] = []
    monkeypatch.setattr(land, "_pytest_run",
                        lambda py, wt, group, **kw: (ran.append(str(py)), (True, "ok"))[1])
    ok, why = land.check(planted["repo"], "origin/main", run=RUN, tid=TID)
    assert str(no_pytest) not in ran, f"the broken mapped interpreter was run: {ran}"
    assert ok is False and str(no_pytest) in why and "not run" in why, (ok, why)
