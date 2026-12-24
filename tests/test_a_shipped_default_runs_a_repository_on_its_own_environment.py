"""A repository's own environment as a SHIPPED default -- no operator setting.

``agent.swarm.test_python_by_repo`` already routes a repository's tests to its
own interpreter, but it maps ABSOLUTE paths, so it ships empty (a default
written as a path is one host's home directory committed as another person's
configuration). The sqc project's waves therefore each opened with an operator
writing that setting before the land gate or a real-run probe could measure
the project on the interpreter its own tests import.

The shipped default added here (:mod:`delfin.agent.swarm.repo_python`) names
an ENVIRONMENT per repository NAME (``sqc`` -> ``sqc``) and resolves the path
from the host's conda/mamba layout, so nothing in the code holds a path. The
environments below are throwaway directories under ``tmp_path`` whose
``bin/python`` is a wrapper around this interpreter -- reached through
``MAMBA_ROOT_PREFIX``, the same variable a real micromamba install sets -- so
no test depends on what this machine has installed and none skips.

Driven through the product entry points that decide the interpreter:
``land.test_python`` / ``land.test_duty`` (the land gate's own test phase) and
``realrun.probe_python`` (the resolver ``_one`` calls per probe), with the
cage replaced by a plain subprocess exactly as
``test_a_foreign_repository_is_tested_on_its_own_interpreter`` does -- the
interpreter CHOICE is what is under test here.

Red on the base for the reason each test names: the base has no shipped
table, so the project's environment is never consulted and every answer is
``land.PYCI`` (which cannot import the project-only module; the duty then
refuses the verdict). The control test -- a repository NO entry names --
passes on both, because the unchanged fallback is part of what ships.
"""
from __future__ import annotations

import os
import stat
import subprocess
import sys
from pathlib import Path

import pytest

from delfin.agent.swarm import land, realrun, wave

_TEST = ("import project_only_lib\n\n\n"
         "def test_the_project_module_imports():\n"
         "    assert project_only_lib.VALUE == 42\n")


def _git(*args, cwd) -> str:
    # A CI runner has no git identity: name one here, or commit fails.
    r = subprocess.run(["git", "-c", "user.name=t", "-c", "user.email=t@t",
                        "-c", "commit.gpgsign=false", *args],
                       cwd=str(cwd), capture_output=True, text=True,
                       check=True)
    return r.stdout.strip()


def _env_python(root: Path, env_name: str, module: str = "",
                under: Path | None = None) -> Path:
    """A throwaway conda-style environment *env_name* under *root*/envs.

    ``bin/python`` is a wrapper around THIS interpreter that puts the
    environment's own ``site`` directory on PYTHONPATH, so ``module`` imports
    under that interpreter and under no other. ``under`` places the prefix
    EXACTLY there instead of the ``envs`` layout, for the cases that need an
    environment outside a directory called ``envs``.
    """
    prefix = Path(under) if under is not None else root / "envs" / env_name
    (prefix / "bin").mkdir(parents=True)
    if module:
        site = prefix / "site"
        site.mkdir()
        (site / f"{module}.py").write_text("VALUE = 42\n")
    py = prefix / "bin" / "python"
    py.write_text("#!/bin/sh\n"
                  f'PYTHONPATH="{prefix / "site"}${{PYTHONPATH:+:$PYTHONPATH}}" '
                  f'exec "{sys.executable}" "$@"\n')
    py.chmod(py.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    return py


@pytest.fixture
def world(tmp_path, monkeypatch):
    """A repository CHECKED OUT AS ``sqc``, and its environment, neither set
    up by any operator: the shipped default is all there is."""
    mamba = tmp_path / "mamba"
    project_py = _env_python(mamba, "sqc", module="project_only_lib")
    repo = tmp_path / "sqc"
    (repo / "tests").mkdir(parents=True)
    _git("init", "-q", "--template=", "-b", "main", cwd=repo)
    (repo / "README").write_text("the project\n")
    _git("add", "README", cwd=repo)
    _git("commit", "-qm", "base", cwd=repo)
    base = _git("rev-parse", "HEAD", cwd=repo)
    wt = tmp_path / "member"
    _git("worktree", "add", "-q", "-b", "wave/w1/p1", str(wt), "main", cwd=repo)
    (wt / "tests").mkdir(exist_ok=True)
    (wt / "tests" / "test_project.py").write_text(_TEST)
    _git("add", "tests/test_project.py", cwd=wt)
    _git("commit", "-qm", "add a test", cwd=wt)

    # The host layout the resolver reads: a mamba root under tmp_path, no
    # CONDA_ENVS_PATH, and an ACTIVE environment that is NOT sqc and sits
    # under tmp_path too -- so the shipped name can only be found through the
    # mamba root, and no environment this machine really has can leak into
    # any answer below (the active prefix's parent/envs candidate is a tmp
    # directory that holds none).
    monkeypatch.setenv("MAMBA_ROOT_PREFIX", str(mamba))
    monkeypatch.setenv("CONDA_ENVS_PATH", "")
    monkeypatch.setenv("CONDA_PREFIX", str(tmp_path / "noactive"))
    monkeypatch.setattr(land, "_S", {"test_python_by_repo": {},
                                     "test_env_by_repo": {}})
    monkeypatch.setattr(land, "PYCI", sys.executable)
    monkeypatch.setattr(wave, "load_state",
                        lambda run: {"own": {"repo": str(repo)}}.get(run, {}))

    def uncaged(cmd, tree, *, env=None, timeout=1800, write=()):
        return subprocess.run(list(cmd), cwd=str(tree), capture_output=True,
                              text=True, timeout=timeout,
                              env={**os.environ, **(env or {})})

    monkeypatch.setattr(land, "run_branch_code", uncaged)
    return {"repo": repo, "wt": wt, "base": base, "mamba": mamba,
            "project_py": project_py, "tmp": tmp_path}


def _shipped():
    """The shipped table, imported where asserted -- not at module level: on
    the base that import IS the red this suite names, and a module-level
    ImportError would stop every other case from running there."""
    from delfin.agent.swarm import repo_python
    return repo_python


def test_the_shipped_default_names_environments_and_no_paths():
    """``sqc`` -> environment ``sqc``, DELFIN -> ``delfin-ci``, and no value
    is a path (table only -- no host involved)."""
    rp = _shipped()
    table = rp.DEFAULT_ENV_BY_REPO
    assert table["sqc"] == "sqc"
    assert rp.env_name_for("DELFIN") == "delfin-ci"    # name, not path: host-free
    assert rp.env_name_for("sqc") == "sqc"
    assert not any("/" in str(v) for v in table.values()), table


def test_the_sqc_checkout_resolves_to_its_environment_with_no_setting(world):
    """Red on the base: with nothing written, the base answers land.PYCI."""
    assert land.test_python(world["wt"], "own") == str(world["project_py"])


def test_the_land_duty_measures_the_project_on_its_own_environment(world):
    """The lander's own test phase runs the branch on the project's python.

    Red on the base: there the tests run on PYCI, which cannot import
    ``project_only_lib``, so no verdict is had and ``ok`` is False.
    """
    got = land.test_duty(world["wt"], "main", run="own",
                         resolved={"sha": world["base"]})
    assert got["tests"] == ["tests/test_project.py"], got
    assert got["ok"] is True and got["own"] == [], got


def test_a_probe_of_the_repository_sees_its_interpreter_first_on_path(world):
    """``realrun.probe_python`` (called per probe by ``_one``) resolves it.

    Red on the base: the base returns "" -- no interpreter of its own --
    so the probe's PATH keeps PYCI's directory at the front, not the
    project environment's.
    """
    python, cage = realrun.probe_python(world["wt"], "own")
    assert python == str(world["project_py"]), python
    assert cage == {}
    path = realrun._probe_env(Path("/code"), python)["PATH"]
    assert path.split(os.pathsep)[0] == str(world["project_py"].parent)


def test_a_configured_environment_name_wins_over_the_shipped_one(world,
                                                                  monkeypatch):
    """``test_python_env_by_repo`` is the configuration knob: same NAME-based
    style, no host paths, and it switches which environment resolves."""
    other_py = _env_python(world["mamba"], "sqc-alt")   # no project module
    monkeypatch.setitem(land._S, "test_python_env_by_repo", {"sqc": "sqc-alt"})
    assert land.test_python(world["wt"], "own") == str(other_py)
    got = land.test_duty(world["wt"], "main", run="own",
                         resolved={"sha": world["base"]})
    assert got["ok"] is False, "the alt env cannot import the module: " + str(got)
    # Red on the base at the first assert: the base ignores the knob (it does
    # not exist) and answers PYCI.
    assert realrun.probe_python(world["wt"], "own")[0] == str(other_py)


def test_an_uninstalled_environment_falls_back_and_a_named_path_still_wins(
        world, monkeypatch):
    """A shipped name that is not installed costs nothing; the operator's
    path map keeps precedence over the default.

    Red on the base at the FIRST assert: there the environment is never
    consulted, so nothing resolves before the fallback to show falling back
    from.
    """
    assert land.test_python(world["wt"], "own") == str(world["project_py"])
    monkeypatch.setenv("MAMBA_ROOT_PREFIX", str(world["tmp"] / "nowhere"))
    assert land.test_python(world["wt"], "own") == land.PYCI
    monkeypatch.setitem(land._S, "test_python_by_repo",
                        {str(world["repo"]): str(world["project_py"])})
    assert land.test_python(world["wt"], "own") == str(world["project_py"])
    # With the environment NOT installed, the mapped path is still the answer:
    # the default may only fill the gap the mapping left, never outrank it.
    monkeypatch.setenv("MAMBA_ROOT_PREFIX", str(world["tmp"] / "nowhere"))
    assert land.test_python(world["wt"], "own") == str(world["project_py"])


def test_a_non_executable_interpreter_is_not_handed_out(world):
    """A half-installed env whose ``bin/python`` cannot execute is skipped,
    and the fallback stands rather than a path that fails to launch.

    Red on the base at the first assert (the env is never found to strip).
    """
    py = world["project_py"]
    assert land.test_python(world["wt"], "own") == str(py)
    py.chmod(py.stat().st_mode
             & ~(stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH))
    assert land.test_python(world["wt"], "own") == land.PYCI


def test_a_repository_no_entry_names_is_answered_unchanged(world, monkeypatch):
    """CONTROL, green on the base and on the branch: a repository NO entry
    names keeps land.PYCI, gets nothing on its probe, and git is asked
    nothing (an installed environment elsewhere must not leak into it)."""
    def no_git(*a, **k):
        raise AssertionError("git was asked for a repository no entry names")

    monkeypatch.setattr(land, "git", no_git)
    other = world["tmp"] / "plainrepo"
    (other / "tests").mkdir(parents=True)
    _git("init", "-q", "--template=", "-b", "main", cwd=other)
    (other / "tests" / "test_project.py").write_text(_TEST)
    _git("add", "-A", cwd=other)
    _git("commit", "-qm", "base", cwd=other)
    monkeypatch.setattr(wave, "load_state",
                        lambda run: {"own": {"repo": str(other)}}.get(run, {}))
    assert land.test_python(other, "own") == land.PYCI
    python, cage = realrun.probe_python(other, "own")
    assert python == "" and cage == {}
    assert realrun._probe_env(Path("/code"), python)["PATH"] == \
        os.environ.get("PATH", "/usr/bin:/bin")


def test_the_sibling_guess_needs_an_envs_directory(world, monkeypatch,
                                                   tmp_path):
    """A plain directory holding a ``sqc`` subdirectory next to the active
    prefix is NOT treated as an envs directory -- only a directory actually
    NAMED ``envs`` contributes its siblings.

    Red on the base: nothing resolves there, so there is no guess to refuse.
    """
    monkeypatch.setenv("MAMBA_ROOT_PREFIX", "")
    monkeypatch.setenv("CONDA_ENVS_PATH", "")
    _env_python(world["tmp"], "noactive", under=tmp_path / "flat" / "noactive")
    decoy = _env_python(world["tmp"], "sqc", under=tmp_path / "flat" / "sqc")
    monkeypatch.setenv("CONDA_PREFIX", str(tmp_path / "flat" / "noactive"))
    got = land.test_python(world["wt"], "own")
    assert got == land.PYCI, f"sibling guess ran outside an envs dir: {got}"
    # ...and the same layout under a directory NAMED envs does resolve, so the
    # refusal is the name check, not the guess being dead code.
    _env_python(world["tmp"], "noactive", under=tmp_path / "envs" / "noactive")
    _env_python(world["tmp"], "sqc", under=tmp_path / "envs" / "sqc")
    monkeypatch.setenv("CONDA_PREFIX", str(tmp_path / "envs" / "noactive"))
    assert land.test_python(world["wt"], "own") != land.PYCI


def test_a_misconfigured_environment_setting_is_refused(world, monkeypatch):
    """A broken ``test_python_env_by_repo`` raises -- it never silently keeps
    running the repository on the wrong interpreter.

    Red on the base: the base has no knob, so nothing raises and the answer
    stays PYCI for all three broken forms (not a mapping / non-string value /
    a value holding a path separator).
    """
    for broken in ("not-a-mapping", {"sqc": 42}, {"sqc": "runs/sqc"}):
        monkeypatch.setitem(land._S, "test_python_env_by_repo", broken)
        with pytest.raises(ValueError):
            land.test_python(world["wt"], "own")


def test_the_active_environment_of_its_own_name_resolves_directly(world,
                                                                  monkeypatch):
    """Running INSIDE the environment resolves through the active prefix even
    when no root variable is set -- and, placed OUTSIDE any directory called
    ``envs``, nothing else on the host could answer for it.

    Red on the base (nothing resolves at all there).
    """
    monkeypatch.setenv("MAMBA_ROOT_PREFIX", "")
    monkeypatch.setenv("CONDA_ENVS_PATH", "")
    flat = _env_python(world["tmp"], "sqc",
                       under=world["tmp"] / "flat" / "sqc")
    monkeypatch.setenv("CONDA_PREFIX", str(world["tmp"] / "flat" / "sqc"))
    assert land.test_python(world["wt"], "own") == str(flat)


def test_an_installed_neighbour_of_the_active_environment_resolves(world,
                                                                   monkeypatch):
    """The usual layout: DELFIN runs in one environment, sqc is INSTALLED
    BESIDE it -- found through the active prefix's ``envs`` directory.

    Red on the base, and with the active-parent candidate removed nothing is
    found here (both fall back to PYCI).
    """
    monkeypatch.setenv("MAMBA_ROOT_PREFIX", "")
    monkeypatch.setenv("CONDA_ENVS_PATH", "")
    _env_python(world["mamba"], "noactive")      # the ACTIVE env, runnable
    monkeypatch.setenv("CONDA_PREFIX",
                       str(world["mamba"] / "envs" / "noactive"))
    assert land.test_python(world["wt"], "own") == str(world["project_py"])


def test_an_unset_layout_variable_never_resolves_relative(world, monkeypatch,
                                                          tmp_path):
    """An empty layout variable contributes NO candidate -- the resolver does
    not search the current directory, where any checked-out tree could plant
    a ``sqc/bin/python``.

    Red on the base at the first assert (there the environment never resolves
    at all, so a planted decoy could not be refused from it).
    """
    assert land.test_python(world["wt"], "own") == str(world["project_py"])
    _env_python(tmp_path / "cwddecoy", "sqc")
    monkeypatch.chdir(tmp_path / "cwddecoy" / "envs")
    monkeypatch.setenv("CONDA_ENVS_PATH", "")
    assert land.test_python(world["wt"], "own") == str(world["project_py"])


def test_the_same_program_under_two_names_is_the_fallback_answer(world,
                                                                 monkeypatch):
    """An environment whose ``bin/python`` IS the running interpreter answers
    ``land.PYCI`` -- not a second spelling of the same program, which every
    caller's ``== land.PYCI`` check would otherwise miss.

    Red on the base at the first assert: the base never resolves the wrapper
    environment either, so the identity rule below has nothing to apply to.
    """
    assert land.test_python(world["wt"], "own") == str(world["project_py"])
    two = world["tmp"] / "twoenv"
    same = two / "envs" / "sqc" / "bin"
    same.mkdir(parents=True)
    os.symlink(sys.executable, same / "python")
    monkeypatch.setenv("MAMBA_ROOT_PREFIX", str(two))
    monkeypatch.setattr(land, "PYCI", str(Path(sys.executable).resolve()))
    assert land.test_python(world["wt"], "own") == land.PYCI


def test_a_directory_two_layout_variables_name_is_offered_once(tmp_path):
    """The candidate list holds each prefix once -- a duplicate is not an
    error but is what makes a miscounted search possible."""
    rp = _shipped()
    m = tmp_path / "m"
    got = rp.env_prefixes("sqc", environ={
        "CONDA_ENVS_PATH": str(m / "envs"), "MAMBA_ROOT_PREFIX": str(m),
        "CONDA_PREFIX": "", "PATH": os.environ.get("PATH", "")})
    as_str = [str(p) for p in got]
    assert as_str.count(str(m / "envs" / "sqc")) == 1, as_str


def test_an_empty_name_never_resolves_the_base_install(tmp_path):
    """``python_for_env("")`` is ``""`` even when a layout variable points at
    a directory that carries a ``bin/python`` -- a conda BASE install, which
    is an interpreter but nobody's named environment.

    Red on the base: there is no resolver to refuse the base.
    """
    rp = _shipped()
    base = tmp_path / "base"                     # a conda BASE install
    (base / "bin").mkdir(parents=True)
    binp = base / "bin" / "python"
    binp.write_text("#!/bin/sh\nexec \"" + sys.executable + "\" \"$@\"\n")
    binp.chmod(binp.stat().st_mode | 0o755)
    assert rp.python_for_env("", environ={
        "CONDA_ENVS_PATH": str(base), "CONDA_PREFIX": "", "PATH": ""}) == ""
