"""A repository's land tests get the variables configured for it, and no other's do.

A project's tests may need a variable naming a tool (the path of a binary the
project drives). The cage the land gate runs a branch's tests in passes an
allow-list of variables (``branch_cage.scrub_env``) and hides every home
directory and /tmp, so such a test could not be run green by the gate. A
global change (the variable in the harness's environment, the tool on PATH)
would also reach DELFIN's own land tests, whose optional-tool checks then
differ from CI.

``agent.swarm.test_env_by_repo`` maps a repository path to ``{"prefix":
"SQC_", "env": {VAR: value}}``. ``land.test_cage(wt, run)`` resolves the
repository the harness owns for the run (never the one the member's worktree
names) the way ``test_python`` does (``land_routes._by_repo``), and answers
the variables (set by bwrap for the command alone) and the resolved paths to
bind read-only. Every land-test pytest call on ``test_python(wt, run)`` passes
them on. Anything else in the setting refuses before anything runs.

The behaviour cases drive ``land.test_duty`` or ``land.run_branch_code``
through the REAL cage, and the variable is asserted inside the caged command
itself; on a host where no cage can be built they assert the refusal instead.
"""
from __future__ import annotations

import ast
import os
import socket
import subprocess
import sys
from pathlib import Path

import pytest

from delfin.agent.swarm import branch_cage, land

_SEES = ("import os\n\n\n"
         "def test_the_variable_is_set():\n"
         "    assert os.environ.get('SQC_MODE') == 'fast'\n")
_READS = ("import os\n\n\n"
          "def test_the_named_file_is_readable():\n"
          "    with open(os.environ['SQC_TBLITE']) as fh:\n"
          "        assert fh.read() == '#!/bin/sh\\necho tool\\n'\n")
_BLIND = ("import os\n\n\n"
          "def test_no_variable_of_another_repository():\n"
          "    assert 'SQC_MODE' not in os.environ\n"
          "    assert 'SQC_TBLITE' not in os.environ\n")

#: Whether this host can build the cage. Where it cannot, the behaviour cases
#: assert the other half of the contract instead of skipping: the gate
#: refuses (``CageUnavailable``) and runs nothing.
_CAGE = branch_cage.available()[0]


def _git(*args, cwd):
    r = subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout.strip()


def _member(tmp_path: Path, name: str, test: str) -> dict:
    """A repository and a member's linked worktree of it adding ``test``."""
    repo = tmp_path / name
    repo.mkdir()
    _git("init", "-q", "-b", "main", cwd=repo)
    (repo / "README").write_text("a project\n")
    _git("add", "README", cwd=repo)
    _git("commit", "-qm", "base", cwd=repo)
    base = _git("rev-parse", "HEAD", cwd=repo)
    wt = tmp_path / f"{name}-member"
    _git("worktree", "add", "-q", "-b", "wave/w1/p1", str(wt), "main", cwd=repo)
    (wt / "tests").mkdir()
    (wt / "tests" / "test_env.py").write_text(test)
    _git("add", "tests/test_env.py", cwd=wt)
    _git("commit", "-qm", "add a test", cwd=wt)
    _RUNS[name] = {"repo": str(repo)}
    return {"repo": repo, "wt": wt, "base": base, "run": name}


#: The runs' states the fixture serves: run name -> {"repo": path}.
_RUNS: dict = {}


@pytest.fixture
def setup(tmp_path, monkeypatch):
    from delfin.agent.swarm import wave
    _RUNS.clear()
    monkeypatch.setattr(wave, "load_state", lambda run: dict(_RUNS.get(run, {})))
    for k, v in {"GIT_AUTHOR_NAME": "person", "GIT_AUTHOR_EMAIL": "person@example.org",
                 "GIT_COMMITTER_NAME": "person",
                 "GIT_COMMITTER_EMAIL": "person@example.org",
                 "GIT_CONFIG_GLOBAL": str(tmp_path / "gitconfig")}.items():
        monkeypatch.setenv(k, v)
    monkeypatch.setattr(land, "PYCI", sys.executable)
    monkeypatch.setitem(land._S, "test_python_by_repo", {})
    monkeypatch.setitem(land._S, "test_env_by_repo", {})
    tool = tmp_path / "tools" / "tblite"
    tool.parent.mkdir()
    tool.write_text("#!/bin/sh\necho tool\n")
    tool.chmod(0o755)
    return {"tmp": tmp_path, "tool": tool}


def _configure(monkeypatch, repo: Path, env: dict, prefix: str = "SQC_") -> None:
    monkeypatch.setitem(land._S, "test_env_by_repo",
                        {str(repo): {"prefix": prefix, "env": env}})


def _duty(m: dict) -> dict:
    return land.test_duty(m["wt"], "main", run=m["run"], resolved={"sha": m["base"]})


def _ok_or_refused(run) -> None:
    """``run()`` must give a green duty where a cage can be built, and refuse
    with ``CageUnavailable`` where none can."""
    if not _CAGE:
        with pytest.raises(branch_cage.CageUnavailable):
            run()
        return
    got = run()
    assert got["ok"] is True and got["own"] == [], got


def _cage(m: dict) -> dict:
    return land.test_cage(m["wt"], m["run"])


# -- (1), (2), (4): the variable reaches the configured repository alone ----


def test_the_configured_repository_sees_its_variable_in_the_cage(setup, monkeypatch):
    m = _member(setup["tmp"], "project", _SEES)
    _configure(monkeypatch, m["repo"], {"SQC_MODE": "fast"})
    _ok_or_refused(lambda: _duty(m))


def test_another_repository_does_not_see_it(setup, monkeypatch):
    configured = _member(setup["tmp"], "project", _SEES)
    other = _member(setup["tmp"], "delfin", _BLIND)
    _configure(monkeypatch, configured["repo"],
               {"SQC_MODE": "fast", "SQC_TBLITE": str(setup["tool"])})
    # Not even through the harness's own environment.
    monkeypatch.setenv("SQC_MODE", "fast")
    assert _cage(other) == {}
    assert _cage(configured)["setenv"]["SQC_MODE"] == "fast"
    _ok_or_refused(lambda: _duty(other))


def test_an_absolute_path_value_is_readable_in_the_cage(setup, monkeypatch):
    m = _member(setup["tmp"], "project", _READS)
    _configure(monkeypatch, m["repo"], {"SQC_TBLITE": str(setup["tool"])})
    _ok_or_refused(lambda: _duty(m))


# -- F1: the repository is the run's, not the one the worktree names --------


def test_a_worktree_that_names_the_configured_repository_gets_nothing(setup, monkeypatch):
    """A DELFIN member rewrites its gitdir's ``commondir`` to the configured
    repository's ``.git``: git in the worktree then answers that repository,
    the run's state does not."""
    sqc = _member(setup["tmp"], "sqc", _SEES)
    delfin = _member(setup["tmp"], "delfin", _BLIND)
    _configure(monkeypatch, sqc["repo"], {"SQC_MODE": "fast"})
    monkeypatch.setitem(land._S, "test_python_by_repo",
                        {str(sqc["repo"]): "/opt/sqc/bin/python"})
    gitdir = Path(_git("rev-parse", "--absolute-git-dir", cwd=delfin["wt"]))
    (gitdir / "commondir").write_text(str(sqc["repo"] / ".git") + "\n")
    assert _cage(delfin) == {}
    assert land.test_python(delfin["wt"], delfin["run"]) == land.PYCI
    # No run named: no fallback to what the worktree names, a refusal.
    for call in (land.test_cage, land.test_python):
        with pytest.raises(branch_cage.CageUnavailable, match="cannot be told"):
            call(delfin["wt"], "")
    # The run's own repository still gets its configuration.
    assert land.test_cage(delfin["wt"], sqc["run"])["setenv"] == {"SQC_MODE": "fast"}


def test_a_run_whose_state_names_no_repository_is_refused(setup, monkeypatch):
    from delfin.agent.swarm import landcheck
    m = _member(setup["tmp"], "project", _SEES)
    _configure(monkeypatch, m["repo"], {"SQC_MODE": "fast"})
    with pytest.raises(ValueError, match="names no repository"):
        landcheck.operator_repo("ghost", m["wt"], strict=True)
    with pytest.raises(branch_cage.CageUnavailable, match="names no repository"):
        land.test_cage(m["wt"], "ghost")
    monkeypatch.setitem(land._S, "test_python_by_repo", {str(m["repo"]): sys.executable})
    with pytest.raises(branch_cage.CageUnavailable, match="names no repository"):
        land.test_python(m["wt"], "ghost")


def test_the_run_is_a_required_argument_of_every_resolver():
    import inspect

    from delfin.agent.swarm import landcheck, land_routes, patch_coverage
    for fn in (land_routes._by_repo, land_routes.test_python, land_routes.test_cage,
               patch_coverage.measure, landcheck._measure):
        p = inspect.signature(fn).parameters["run"]
        assert p.default is inspect.Parameter.empty, fn.__qualname__


# -- (3), F3, F4: what the setting may not say -------------------------------


@pytest.mark.parametrize("name", [
    "PATH", "PYTHONPATH", "LD_PRELOAD", "HOME", "XDG_CONFIG_HOME", "GIT_DIR",
    "BASH_ENV", "ENV", "PYTEST_ADDOPTS", "GCONV_PATH", "OTHER_TOOL",
    "SQC_API_KEY", "SQC_TOKEN", "SQC_SECRET", "SQC_PASSWORD", "SQC_", "sqc_x", "SQC-X",
    "SQC_AUTH", "SQC_CREDENTIALS", "SQC_PASS", "SQC_PASSWD", "SQC_COOKIE",
])
def test_a_name_without_the_prefix_or_naming_a_credential_is_refused(
        setup, monkeypatch, name):
    m = _member(setup["tmp"], "project", _SEES)
    _configure(monkeypatch, m["repo"], {"SQC_MODE": "fast", name: "x"})
    with pytest.raises(branch_cage.CageUnavailable, match="test_env_by_repo"):
        _cage(m)
    # Before anything runs: the duty raises rather than running the tests.
    with pytest.raises(branch_cage.CageUnavailable):
        _duty(m)


@pytest.mark.parametrize("prefix", [
    "PYTHON_", "PYTEST_", "LD_", "GIT_", "XDG_", "DELFIN_", "SSL_", "GLIBC_",
    "HTTP_", "LC_", "sqc_", "SQC", "S_", "_SQC_", "", None, 3,
])
def test_a_reserved_or_malformed_prefix_is_refused(setup, monkeypatch, prefix):
    m = _member(setup["tmp"], "project", _SEES)
    name = (prefix + "MODE") if isinstance(prefix, str) else "SQC_MODE"
    _configure(monkeypatch, m["repo"], {name: "fast"}, prefix=prefix)
    with pytest.raises(branch_cage.CageUnavailable, match="test_env_by_repo"):
        _cage(m)


@pytest.mark.parametrize("value", [
    3, None, "", "a\0b", "bin/tblite", "~/tblite", "./tblite", "../tblite",
    "/nonexistent/path/to/a/tool",
])
def test_a_value_that_is_not_a_usable_string_is_refused(setup, monkeypatch, value):
    m = _member(setup["tmp"], "project", _SEES)
    _configure(monkeypatch, m["repo"], {"SQC_MODE": value})
    with pytest.raises(branch_cage.CageUnavailable, match="test_env_by_repo"):
        _cage(m)


@pytest.mark.parametrize("shape", ["top-list", "entry-flat", "entry-no-prefix",
                                   "env-list", "env-empty"])
def test_a_setting_of_the_wrong_shape_is_refused(setup, monkeypatch, shape):
    m = _member(setup["tmp"], "project", _SEES)
    repo = str(m["repo"])
    setting = {"top-list": [repo],
               "entry-flat": {repo: {"SQC_MODE": "fast"}},
               "entry-no-prefix": {repo: {"env": {"SQC_MODE": "fast"}}},
               "env-list": {repo: {"prefix": "SQC_", "env": ["SQC_MODE"]}},
               "env-empty": {repo: {"prefix": "SQC_", "env": {}}}}[shape]
    monkeypatch.setitem(land._S, "test_env_by_repo", setting)
    with pytest.raises(branch_cage.CageUnavailable, match="test_env_by_repo"):
        _cage(m)


def test_the_variable_is_not_in_the_environment_of_bwrap_or_its_wrappers(
        setup, monkeypatch):
    m = _member(setup["tmp"], "project", _SEES)
    _configure(monkeypatch, m["repo"], {"SQC_MODE": "fast"})
    seen = {}

    class Stop(Exception):
        pass

    def spy(argv, *, env=None, **_):
        seen["argv"], seen["env"] = list(argv), dict(env or {})
        raise Stop

    from delfin.agent import contained_run
    monkeypatch.setattr(contained_run, "run", spy)
    # Only the launch is under test, not the cage: no bubblewrap is needed.
    monkeypatch.setattr(branch_cage, "available", lambda: (True, ""))
    monkeypatch.setattr(branch_cage, "_bwrap", lambda: "/usr/bin/bwrap")
    with pytest.raises(Stop):
        land.run_branch_code(["true"], m["wt"], **_cage(m))
    assert "SQC_MODE" not in seen["env"]
    i = seen["argv"].index("--setenv")
    assert seen["argv"][i:i + 3] == ["--setenv", "SQC_MODE", "fast"]


# -- F2: what a path value may name, and what it is bound as -----------------


def _fake_home(tmp_path: Path, monkeypatch) -> Path:
    home = tmp_path / "home"
    (home / ".ssh").mkdir(parents=True)
    (home / ".ssh" / "id_ed25519").write_text("PRIVATE-KEY\n")
    (home / ".delfin").mkdir()
    (home / ".delfin" / "notes.txt").write_text("private\n")
    monkeypatch.setattr(branch_cage, "hidden_homes", lambda: [str(home)])
    return home


@pytest.mark.parametrize("target", [
    ".ssh/id_ed25519", ".ssh", ".delfin/notes.txt", ".delfin", "", "..",
])
def test_a_path_the_cage_hides_is_refused(setup, monkeypatch, target):
    home = _fake_home(setup["tmp"], monkeypatch)
    m = _member(setup["tmp"], "project", _SEES)
    _configure(monkeypatch, m["repo"], {"SQC_TOOL": str(home / target) if target
                                        else str(home)})
    with pytest.raises(branch_cage.CageUnavailable, match="hides"):
        _cage(m)


def test_a_path_in_a_hidden_data_root_is_refused(setup, monkeypatch):
    """A data root (``cage_roots.hidden_roots``: here one the person's
    settings add) is never handed to branch code as a test variable."""
    from delfin.agent import cage_roots
    data = setup["tmp"] / "held-out"
    (data / "gate").mkdir(parents=True)
    monkeypatch.setattr(cage_roots, "configured",
                        lambda key="hidden_roots": [str(data)] if key == "hidden_roots" else [])
    m = _member(setup["tmp"], "project", _SEES)
    _configure(monkeypatch, m["repo"], {"SQC_TOOL": str(data / "gate")})
    with pytest.raises(branch_cage.CageUnavailable, match="hides"):
        _cage(m)


def test_a_socket_is_refused(setup, monkeypatch):
    m = _member(setup["tmp"], "project", _SEES)
    path = setup["tmp"] / "svc.sock"
    srv = socket.socket(socket.AF_UNIX)
    try:
        srv.bind(str(path))
        _configure(monkeypatch, m["repo"], {"SQC_SOCK": str(path)})
        with pytest.raises(branch_cage.CageUnavailable, match="neither a file"):
            _cage(m)
    finally:
        srv.close()


def _listen(path: Path) -> socket.socket:
    srv = socket.socket(socket.AF_UNIX)
    srv.bind(str(path))
    srv.listen(1)
    return srv


def test_a_directory_holding_a_socket_below_it_is_refused(setup, monkeypatch):
    """A directory bind brings everything below it, and ``connect()`` works
    through a read-only bind: a host socket in a subdirectory would be a way
    out of the cage."""
    m = _member(setup["tmp"], "project", _SEES)
    tools = setup["tmp"] / "tools"
    (tools / "run" / "deep").mkdir(parents=True)
    _configure(monkeypatch, m["repo"], {"SQC_DIR": str(tools)})
    assert _cage(m)["read"] == [str(tools)]       # clean: accepted
    srv = _listen(tools / "run" / "deep" / "s")
    try:
        with pytest.raises(branch_cage.CageUnavailable, match="socket, fifo or device"):
            _cage(m)
    finally:
        srv.close()
    (tools / "run" / "deep" / "s").unlink()
    os.mkfifo(tools / "run" / "pipe")
    with pytest.raises(branch_cage.CageUnavailable, match="socket, fifo or device"):
        _cage(m)


def test_a_program_whose_bound_prefix_holds_a_socket_is_refused(setup, monkeypatch):
    m = _member(setup["tmp"], "project", _SEES)
    env = setup["tmp"] / "env"
    (env / "bin").mkdir(parents=True)
    (env / "conda-meta").mkdir()
    (env / "var").mkdir()
    prog = env / "bin" / "tool"
    prog.write_text("#!/bin/sh\n")
    prog.chmod(0o755)
    _configure(monkeypatch, m["repo"], {"SQC_TOOL": str(prog)})
    assert _cage(m)["setenv"] == {"SQC_TOOL": str(prog)}
    srv = _listen(env / "var" / "svc")
    try:
        with pytest.raises(branch_cage.CageUnavailable, match="socket, fifo or device"):
            _cage(m)
    finally:
        srv.close()


def test_the_walk_fails_closed_past_its_limits(tmp_path):
    (tmp_path / "a" / "b" / "c").mkdir(parents=True)
    for i in range(5):
        (tmp_path / f"f{i}").write_text("x")
    assert branch_cage.special_file_in(str(tmp_path)) == ""
    assert "larger" in branch_cage.special_file_in(str(tmp_path), max_entries=3)
    assert "larger" in branch_cage.special_file_in(str(tmp_path), max_depth=2)


@pytest.mark.parametrize("rel", [
    ".local/share/keyrings", ".mozilla", ".config/google-chrome", ".config/chromium",
    ".cache/huggingface/token", ".bash_history", ".zsh_history", ".gnupg",
])
def test_browser_profiles_keyrings_and_histories_are_masked(setup, monkeypatch, rel):
    """Masked by the branch cage (``masked_paths``), so neither bound nor
    named by a variable. The sandbox's own list stays as it is: the person's
    bypass cage reads these on purpose."""
    home = _fake_home(setup["tmp"], monkeypatch)
    target = home / rel
    target.parent.mkdir(parents=True, exist_ok=True)
    if rel.endswith(("token", "history")):
        target.write_text("private\n")
    else:
        target.mkdir()
    assert any(str(target) == m or str(target).startswith(m + "/")
               for m in branch_cage.masked_paths([str(home)]))
    m = _member(setup["tmp"], "project", _SEES)
    _configure(monkeypatch, m["repo"], {"SQC_X": str(target)})
    with pytest.raises(branch_cage.CageUnavailable, match="hides"):
        _cage(m)


def test_the_cage_binds_nothing_under_a_mask(setup, monkeypatch):
    """A read path under a masked directory would stay readable: the masks
    cover only what lies under a bind. ``argv`` skips such a bind."""
    monkeypatch.setattr(branch_cage, "_bwrap", lambda: "/usr/bin/bwrap")  # argv only
    home = _fake_home(setup["tmp"], monkeypatch)
    key = str(home / ".ssh" / "id_ed25519")
    wt = setup["tmp"] / "tree"
    (wt / "h").mkdir(parents=True)
    args = branch_cage.argv(["true"], worktree=wt, home=str(wt / "h"),
                            read=[key, str(setup["tool"])], env={"PATH": "/usr/bin"})
    assert key not in args
    assert str(setup["tool"]) in args


def test_a_link_swapped_after_the_check_does_not_redirect_the_bind(setup, monkeypatch):
    m = _member(setup["tmp"], "project", _SEES)
    good, other = setup["tmp"] / "tools" / "good.txt", setup["tmp"] / "other.txt"
    good.write_text("good\n")
    other.write_text("other\n")
    link = setup["tmp"] / "tools" / "current"
    link.symlink_to(good)
    _configure(monkeypatch, m["repo"], {"SQC_DATA": str(link)})
    cage = _cage(m)
    link.unlink()
    link.symlink_to(other)
    assert cage["setenv"]["SQC_DATA"] == cage["read"][0] == str(good)
    cmd = [sys.executable, "-c", "import os; print(open(os.environ['SQC_DATA']).read())"]
    if not _CAGE:
        with pytest.raises(branch_cage.CageUnavailable):
            land.run_branch_code(cmd, m["wt"], **cage)
        return
    r = land.run_branch_code(cmd, m["wt"], **cage)
    assert r.stdout.strip() == "good", (r.stdout, r.stderr)


# -- every call site --------------------------------------------------------


def test_every_land_test_on_the_repository_interpreter_gets_its_variables():
    """Every caller in ``delfin/`` of ``test_python`` names the run and sits in
    a statement that also passes ``test_cage(wt, run)``; every ``test_cage``
    call names the run; every ``patch_coverage.measure`` call passes ``run=``.
    A pytest run on the repository's interpreter without its variables, or
    resolved without the run, is the defect."""
    pkg = Path(land.__file__).resolve().parents[2]
    seen = {"test_python": 0, "test_cage": 0, "measure": 0}
    for path in sorted(pkg.rglob("*.py")):
        src = path.read_text(errors="replace")
        if not any(w in src for w in ("test_python(", "test_cage(", "patch_coverage")):
            continue
        tree = ast.parse(src)
        parent = {c: p for p in ast.walk(tree) for c in ast.iter_child_nodes(p)}
        for node in ast.walk(tree):
            if not isinstance(node, ast.Call):
                continue
            fname = getattr(node.func, "id", "") or getattr(node.func, "attr", "")
            where = f"{path.relative_to(pkg)}:{node.lineno}"
            if fname == "measure" and getattr(node.func, "value", None) is not None \
                    and getattr(node.func.value, "id", "") in ("patch_coverage", "pc"):
                assert any(k.arg == "run" for k in node.keywords), f"{where} names no run"
                seen["measure"] += 1
            if fname not in ("test_python", "test_cage"):
                continue
            assert len(node.args) == 2 and getattr(node.args[1], "id", "") == "run", \
                f"{where} resolves without the run"
            seen[fname] += 1
            if fname == "test_cage":
                continue
            up = node
            while not isinstance(parent[up], ast.stmt):
                up = parent[up]
            stmt = parent[up]
            scope = up if isinstance(stmt, ast.For) and up is stmt.iter else stmt
            seg = ast.get_source_segment(src, scope) or ""
            assert "test_cage(wt, run)" in seg, f"{where} runs without test_cage"
    assert seen["test_python"] >= 7 and seen["test_cage"] >= 7 and seen["measure"] >= 2, seen
