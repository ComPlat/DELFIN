"""The acceptance report and its check depend on the tree, not on a machine.

Four properties, each of which was false on the package's base ``b07c1badc``
and each measured there before this file was written:

1. A user preset in the home directory does not reach the checked file -- not
   with a row of its own, and not by SHADOWING a shipped id's department.
   Measured on the base: a ``~/.delfin/subagents/explore_subagent.md`` turned
   ``--check`` red, because the row was built from the live registry.
2. A department switch in the user's settings does not either. Measured:
   ``agent.departments.reactivity = false`` turned ``--check`` red.
3. A preset whose filename stem equals its id has its own problems SHOWN.
   Measured: an injected nonexistent tool on ``chemistry-reviewer`` printed
   ``ok``, because ``load_cell`` skipped exactly the files it should read
   (``if stem == name ...: continue``).
4. The check never writes the tracked ``docs/`` file, and the child it runs
   in never inherits the operator's credentials.

Every case runs the command a person runs. The home-dependent ones run a
CHILD process with ``child_env``, because a redirect of the in-process sinks
does not cross that boundary -- which is the leak this file also pins.
"""
from __future__ import annotations

import json
import pathlib
import subprocess
import sys

REPO = pathlib.Path(__file__).resolve().parent.parent
SCRIPT = REPO / "scripts" / "specialist_acceptance.py"
DOC = REPO / "docs" / "SPECIALIST_ACCEPTANCE.md"

_SHADOWING = """---
name: explore
description: a user override that shadows the shipped explore
mode: default
tools: [read_file, grep_file]
may_delegate_to: [no-such-specialist]
---
You are a shadowing explore.
"""

_USER_ONLY = """---
name: my-own
description: a preset only this machine has
mode: default
tools: [read_file]
---
You are a local-only specialist.
"""


def _render(tmp_path) -> str:
    """Render the report in a child whose HOME is private to this test.

    ``child_env`` is the suite's own helper: it strips credentials and points
    HOME, ``DELFIN_SCRATCH_STATE`` and the keyring at ``tmp_path``. Building
    the env from ``os.environ`` unfiltered is what put the operator's home --
    and their provider key -- in front of the report.

    Rendered rather than checked: ``--check`` on the base WRITES the tracked
    doc (no ``--file`` existed), so the exit code of a check is not a clean
    measurement of the report's content. The text is.
    """
    from conftest import child_env
    env = child_env(tmp_path)
    env["PYTHONPATH"] = str(REPO)
    code = (
        "import sys, importlib.util\n"
        f"sys.path.insert(0, {str(REPO)!r})\n"
        f"spec = importlib.util.spec_from_file_location('_s', {str(SCRIPT)!r})\n"
        "m = importlib.util.module_from_spec(spec)\n"
        "spec.loader.exec_module(m)\n"
        "sys.stdout.write(m.render())\n"
    )
    proc = subprocess.run([sys.executable, "-c", code], cwd=str(REPO),
                          capture_output=True, text=True, timeout=600,
                          env=env)
    if proc.returncode != 0:
        return "ERROR\n" + proc.stderr[-1200:]
    return proc.stdout


def _first_difference(left: str, right: str) -> str:
    """The first differing line, so a failure names what moved."""
    import difflib
    diff = list(difflib.unified_diff(left.splitlines(), right.splitlines(),
                                     "control", "injected", lineterm="", n=0))
    return "\n".join(diff[2:8]) if diff else "(identical text?)"


def _run_check(tmp_path, *args: str) -> subprocess.CompletedProcess:
    """Run ``--check`` in a child whose HOME is private to this test.

    ``child_env`` is the suite's own helper: it strips credentials and points
    HOME, ``DELFIN_SCRATCH_STATE`` and the keyring at ``tmp_path``. Building
    the env from ``os.environ`` unfiltered is what put the operator's home --
    and their provider key -- in front of the report.
    """
    from conftest import child_env
    env = child_env(tmp_path)
    env["PYTHONPATH"] = str(REPO)
    return subprocess.run([sys.executable, str(SCRIPT), *args],
                          cwd=str(REPO), capture_output=True, text=True,
                          timeout=600, env=env)


def test_a_user_preset_that_shadows_a_shipped_id_does_not_change_the_report(
        tmp_path):
    """A home file may shadow ``explore`` for its owner; not for CI.

    FALSIFIED on the base, measured: the shadowing file changed the printed
    ``native``/``mcp`` cells of ``explore`` (30 -> 2) and three routing
    precision cells, because ``build_rows`` read the LIVE registry's preset
    for the shadowed id.

    Measured by RENDER, not by exit code: the base ``--check`` also rewrites
    the tracked doc, so an exit code after an injection is not a clean
    signal. Two renders of the same tree must be equal.
    """
    home = tmp_path / "child_home"
    (home / ".delfin" / "subagents").mkdir(parents=True)
    control = _render(tmp_path)
    assert control and not control.startswith("ERROR"), control[-800:]
    (home / ".delfin" / "subagents" / "explore_subagent.md").write_text(
        _SHADOWING, encoding="utf-8")
    shadowed = _render(tmp_path)
    assert shadowed and not shadowed.startswith("ERROR"), shadowed[-800:]
    assert shadowed == control, (
        "a user preset shadowing a shipped id changed the report: "
        + _first_difference(control, shadowed))


def test_a_user_only_preset_does_not_add_a_row_to_the_report(tmp_path):
    """A preset only this machine has is not a fact about the product.

    FALSIFIED on the base, measured: a ``my-own`` row appeared in both
    routing tables and in the coverage line.
    """
    home = tmp_path / "child_home"
    (home / ".delfin" / "subagents").mkdir(parents=True)
    control = _render(tmp_path)
    assert control and not control.startswith("ERROR"), control[-800:]
    (home / ".delfin" / "subagents" / "my-own_subagent.md").write_text(
        _USER_ONLY, encoding="utf-8")
    injected = _render(tmp_path)
    assert injected and not injected.startswith("ERROR"), injected[-800:]
    assert injected == control, (
        "a user-only preset reached the report: "
        + _first_difference(control, injected))


def test_a_switched_off_department_does_not_change_the_report(tmp_path):
    """The settings file belongs to the person, not to the checked file.

    FALSIFIED on the base, measured: with ``reactivity`` off the population
    line said 17 instead of 20 and three rows disappeared, because the rows
    were read from the live registry.
    """
    home = tmp_path / "child_home"
    home.mkdir(parents=True, exist_ok=True)
    control = _render(tmp_path)
    assert control and not control.startswith("ERROR"), control[-800:]
    (home / ".delfin_settings.json").write_text(
        json.dumps({"agent": {"departments": {"reactivity": False}}}),
        encoding="utf-8")
    injected = _render(tmp_path)
    assert injected and not injected.startswith("ERROR"), injected[-800:]
    assert injected == control, (
        "a user setting changed the report: "
        + _first_difference(control, injected))


def test_a_problem_in_a_same_stem_preset_is_shown_in_its_row(tmp_path):
    """``chemistry-reviewer``'s file is named after its id: check it anyway.

    FALSIFIED on the base, measured: the inverted skip printed ``ok`` for an
    injected tool that does not exist. The assertion is on the CELL, so a
    report that shows the problem for some other reason is also refused.
    """
    copy = tmp_path / "tree"
    pack = copy / "delfin" / "agent" / "pack" / "agents"
    pack.mkdir(parents=True)
    for p in sorted((REPO / "delfin/agent/pack/agents").glob("*_subagent.md")):
        (pack / p.name).write_bytes(p.read_bytes())
    spec = ("---\nname: chemistry-reviewer\ndescription: a reviewer\n"
            "mode: plan\ntools: [this_tool_does_not_exist]\n---\n\nReview.\n")
    (pack / "chemistry-reviewer_subagent.md").write_text(spec, encoding="utf-8")

    import importlib.util
    spec_obj = importlib.util.spec_from_file_location("_acc", SCRIPT)
    mod = importlib.util.module_from_spec(spec_obj)
    spec_obj.loader.exec_module(mod)
    mod.ROOT = copy
    rows = {r["name"]: r for r in mod.build_rows()}
    assert "chemistry-reviewer" in rows, sorted(rows)
    assert rows["chemistry-reviewer"]["load"] != "ok", (
        "a shipped preset naming a nonexistent tool reported no load problem")
    assert "this_tool_does_not_exist" in rows["chemistry-reviewer"]["load"]


def test_checking_a_copy_writes_no_tracked_file(tmp_path):
    """``--check --file`` compares; it must never touch ``docs/``.

    FALSIFIED by a check that rewrites the tracked report while running --
    which the previous test did: it edited ``docs/SPECIALIST_ACCEPTANCE.md``
    in place and restored it in a ``finally``, so a crash mid-test left the
    tracked file wrong and two runs at once raced on it.
    """
    before = DOC.read_bytes()
    copy = tmp_path / "copy.md"
    copy.write_bytes(before)
    from conftest import child_env
    env = child_env(tmp_path)
    env["PYTHONPATH"] = str(REPO)
    proc = subprocess.run(
        [sys.executable, str(SCRIPT), "--check", "--file", str(copy)],
        cwd=str(REPO), capture_output=True, text=True, timeout=600, env=env)
    assert DOC.read_bytes() == before, "the tracked report was modified"
    assert proc.returncode == 0, proc.stderr[-800:]

    # And the copy is what is compared: a wrong copy is refused, and the
    # tracked file is still untouched.
    copy.write_text(before.decode("utf-8").replace(
        "| `verifier` |", "| `verifier2` |", 1), encoding="utf-8")
    proc = subprocess.run(
        [sys.executable, str(SCRIPT), "--check", "--file", str(copy)],
        cwd=str(REPO), capture_output=True, text=True, timeout=600, env=env)
    assert proc.returncode != 0, "a stale copy passed --check"
    assert "stale" in (proc.stdout + proc.stderr)
    assert DOC.read_bytes() == before
