"""The built system prompt and tools[] are pinned byte for byte, per surface.

Why this file exists
--------------------
Token-budget ratchets (``test_tool_schema_budget.py``) measure the SIZE of
the prompt and schema block; a deleted prompt rule or a quietly reworded
tool description moves the totals by nothing worth noticing and lands
unseen — and volatile text sitting in a stable position silently costs
the prefix cache every turn. These tests pin the FULL built text instead:
``tests/fixtures/prompt_surface/<surface>/`` holds the system prompt and
the advertised tool array each product surface sends, rendered by
``delfin.agent.prompt_surface`` from the real product builders
(``PromptLoader.build_system_prompt``, ``api_client.advertisable_tools``,
``subagents``' preset assembly) under a fixed fake environment.

The primary test drives the product entry point — the documented regen
command ``python -m delfin.agent.prompt_surface --write`` — as a child
process with a fake HOME (the ``child_env`` fixture), and byte-compares
every rendered file with the committed fixture. Deleting one prompt rule
from the pack, editing one tool description, or adding a volatile field
to the build makes the rendered bytes differ: the test goes red and the
regeneration diff shows the change in review.

Red on the baseline, for the named reason: on ``origin/main`` neither
``delfin/agent/prompt_surface`` nor ``tests/fixtures/prompt_surface``
exists — every test here that drives them fails at the import of the
missing module or the missing fixture. ``prompt_surface`` is imported
inside the test functions for exactly that reason: the control test
(:func:`test_two_builds_of_one_prompt_are_identical`) uses only the
prompt builder that already exists on the base and passes on both, so a
module-level import could not sit above it.
"""

from __future__ import annotations

import copy
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from conftest import child_env  # noqa: F401 — the fixture is requested by name

ROOT = Path(__file__).resolve().parents[1]
FIXTURES = ROOT / "tests" / "fixtures" / "prompt_surface"

#: The surfaces pinned; mirrors prompt_surface.surface_specs() names.
SURFACES = ["repl", "dashboard", "swarm-member", "subagent"]


# ---------------------------------------------------------------------------
# helpers (fixed fake environment for the child process)
# ---------------------------------------------------------------------------

def _surface(name: str):
    """The surface spec of one name (the product iterates surface_specs())."""
    from delfin.agent import prompt_surface as PS
    return next(s for s in PS.surface_specs() if s.name == name)


def _fake_env(tmp_path: Path) -> dict:
    """The child_env env plus a private DELFIN_STATE — the fixed fake env.

    HOME is already redirected by the helper; DELFIN_STATE moves the
    outcome-history / briefing store (whose default path binds at import
    time in the child, hence the subprocess boundary) into the same tmp
    tree, so no host state can reach the render.
    """
    state = tmp_path / "fake_delfin_state"
    state.mkdir(exist_ok=True)
    env = child_env(tmp_path)
    env["DELFIN_STATE"] = str(state)
    return env


def _run_surface_cli(env: dict, mode: str, target: Path) -> subprocess.CompletedProcess:
    """One ``python -m delfin.agent.prompt_surface`` child process."""
    return subprocess.run(
        [sys.executable, "-m", "delfin.agent.prompt_surface", mode, str(target)],
        cwd=str(ROOT), env=env, capture_output=True, text=True, timeout=300)


@pytest.fixture
def pinned_env(monkeypatch):
    """Pin the fake environment in-process and restore it afterwards.

    ``_pin_fake_environment`` rebinds ``project_memory._FENCE_KEY`` and
    ``knowledge.dt``; registering both with monkeypatch first restores the
    random key and the live clock for every later test in the worker.
    """
    from delfin.agent import knowledge, project_memory
    from delfin.agent import prompt_surface as PS

    monkeypatch.setattr(project_memory, "_FENCE_KEY", project_memory._FENCE_KEY)
    monkeypatch.setattr(knowledge, "dt", knowledge.dt)
    PS._pin_fake_environment()
    return PS


# ---------------------------------------------------------------------------
# the pin: rendered bytes == committed bytes, for every surface
# ---------------------------------------------------------------------------

def test_the_built_prompt_and_tools_match_the_committed_snapshots(tmp_path):
    """Regen from the product builders == fixtures, byte for byte.

    This is the acceptance test: a deleted prompt rule (pack edit), a
    reworded tool description, or a new volatile field each change the
    rendered bytes and make this red — the regeneration diff then shows
    exactly what moved. Driven through the documented command, not a
    helper, so what the reviewer can rerun is what is asserted.

    Red on origin/main: the regen child process fails there — the module
    does not exist — and its nonzero exit trips the first assertion.
    """
    env = _fake_env(tmp_path)
    rendered = tmp_path / "rendered"
    proc = _run_surface_cli(env, "--write", rendered)
    assert proc.returncode == 0, (
        "regen command failed (red on origin/main for the named reason: "
        f"no module delfin.agent.prompt_surface)\n{proc.stderr[-2000:]}")
    for surface in SURFACES:
        for fname in ("prompt.txt", "tools.json"):
            fresh = rendered / surface / fname
            committed = FIXTURES / surface / fname
            assert fresh.is_file(), f"regen wrote no {surface}/{fname}"
            assert committed.is_file(), (
                f"fixture tests/fixtures/prompt_surface/{surface}/{fname} "
                "is not committed (red on origin/main for the named "
                "reason: the fixture directory does not exist there)")
            a, b = fresh.read_bytes(), committed.read_bytes()
            if a != b:
                # One human-readable delta for the failure message, then fail.
                la = a.decode("utf-8", "replace").splitlines()
                lb = b.decode("utf-8", "replace").splitlines()
                first = next((i for i, (x, y) in enumerate(zip(la, lb))
                              if x != y), min(len(la), len(lb)))
                snippet = (f"first difference at line {first + 1}: "
                           f"fresh={la[first:first + 2]!r} "
                           f"committed={lb[first:first + 2]!r}")
                assert False, (
                    f"{surface}/{fname} drifted from the committed "
                    f"snapshot ({len(a)} vs {len(b)} bytes); {snippet}")


def test_the_check_mode_passes_on_the_committed_snapshots(tmp_path):
    """``--check`` (the CI-side entry point) exits 0 on the committed set.

    Red on origin/main: the child process fails there — no such module —
    so returncode is nonzero.
    """
    env = _fake_env(tmp_path)
    proc = _run_surface_cli(env, "--check", FIXTURES)
    assert proc.returncode == 0, proc.stderr[-2000:]


def test_check_mode_fails_closed_on_a_missing_fixture_set(tmp_path):
    """A check against an empty dir reports drift — never an empty pass.

    The fail-open pattern (guard cannot run -> report clean) is what this
    pins out: the child must exit nonzero AND name the missing files.

    Red on origin/main: the child fails there with a different message,
    so the "fixture missing" assertion trips.
    """
    env = _fake_env(tmp_path)
    empty = tmp_path / "empty_fixtures"
    empty.mkdir()
    proc = _run_surface_cli(env, "--check", empty)
    assert proc.returncode != 0
    assert "fixture missing" in proc.stderr


# ---------------------------------------------------------------------------
# the comparison CAN fail: named falsifiers through the product builders
# ---------------------------------------------------------------------------

def test_check_mode_fails_on_one_changed_byte(tmp_path):
    """``--check`` byte-compares: one altered byte in a copy exits nonzero."""
    env = _fake_env(tmp_path)
    copy_root = tmp_path / "fixtures"
    shutil.copytree(FIXTURES, copy_root)
    victim = copy_root / "subagent" / "prompt.txt"
    victim.write_bytes(victim.read_bytes() + b" ")
    proc = _run_surface_cli(env, "--check", copy_root)
    assert proc.returncode != 0
    assert "subagent/prompt.txt: built text differs" in proc.stderr


def test_deleting_one_prompt_rule_makes_the_snapshot_red(tmp_path, pinned_env):
    """Drop one line from honesty_addendum.md -> the built prompt differs.

    Acceptance criterion "deleting one prompt rule turns the test red",
    demonstrated through the real builder on a copied pack — the same
    path the primary test takes in CI, where the pack is the shipped one.
    The input that would make THIS test fail is a builder that ignores
    the pack text; that is the defect it hunts.
    """
    PS = pinned_env
    surface = _surface("repl")
    baseline = PS.build_prompt(surface)
    assert baseline == (FIXTURES / "repl/prompt.txt").read_text(
        encoding="utf-8"), "in-process build no longer matches the fixture"

    alt = tmp_path / "alt_repo"
    shutil.copytree(ROOT / "delfin" / "agent" / "pack", alt / "pack")
    shutil.copytree(ROOT / "delfin" / "agent" / "pack_lite", alt / "pack_lite")
    honesty = alt / "pack" / "shared" / "honesty_addendum.md"
    lines = honesty.read_text(encoding="utf-8").splitlines(keepends=True)
    # Remove the first non-empty rule line.
    victim = next(i for i, ln in enumerate(lines) if ln.strip())
    honesty.write_text("".join(lines[:victim] + lines[victim + 1:]),
                       encoding="utf-8")

    loader = PS.make_loader(alt)
    mutated = PS.build_prompt(surface, loader=loader)
    assert mutated != baseline, (
        "deleting a prompt rule changed nothing — the pin does not read "
        "the pack text it claims to pin")


def test_editing_one_tool_description_makes_the_snapshot_red():
    """Reword one tool description -> the built tools[] differs."""
    from delfin.agent import prompt_surface as PS
    from delfin.agent.api_client import _DOC_TOOLS_OPENAI

    surface = _surface("repl")
    committed = (FIXTURES / "repl/tools.json").read_text(encoding="utf-8")
    assert PS.build_tools(surface) == committed, (
        "in-process tools build no longer matches the fixture")

    catalogue = copy.deepcopy(_DOC_TOOLS_OPENAI)
    victim = catalogue[0]
    victim["function"]["description"] = (
        victim["function"].get("description", "") + " (edited in a review)")
    mutated = PS.build_tools(surface, catalogue=catalogue)
    assert mutated != committed, (
        "editing a tool description changed nothing — the pin does not "
        "read the tool text it claims to pin")


def test_adding_a_volatile_field_makes_the_snapshot_red(pinned_env):
    """A timestamp riding in live_state changes the built prompt.

    Acceptance criterion "adding a volatile field (a timestamp) turns the
    test red": the snapshot's contract is that the pinned build carries
    no volatile material, so ANY volatile input reaching the builder must
    change the bytes — a build that dropped live_state entirely would
    pass a prompt-for-prompt equality check while the product leaked the
    field into every turn; this pins both halves.
    """
    PS = pinned_env
    surface = _surface("repl")
    with_stamp = PS.build_prompt(
        surface, live_state="timestamp: 2026-01-01T12:00:00Z")
    committed = (FIXTURES / "repl/prompt.txt").read_text(encoding="utf-8")
    assert with_stamp != committed, (
        "a volatile timestamp did not reach the built prompt — either "
        "live_state is dropped (a real bug) or the pin is not comparing "
        "the bytes")
    assert "2026-01-01T12:00:00Z" in with_stamp


def test_check_reports_a_surface_that_cannot_render(monkeypatch, tmp_path, pinned_env):
    """A surface whose render raises is reported as drift, never skipped.

    The fail-closed claim covers the guard's own failure path: a render
    that blows up must become a drift line naming the failure, not a
    silent pass. Driven with a surface spec naming a preset that does not
    exist — the REAL render path fails on it (build_subagent_prompt
    refuses an unregistered preset); only the spec list is swapped.
    """
    PS = pinned_env

    def broken_specs():
        return [PS.Surface(name="ghost", kind="preset",
                           preset="no-such-preset")]

    monkeypatch.setattr(PS, "surface_specs", broken_specs)
    fixtures = tmp_path / "fixtures"
    fixtures.mkdir()
    problems = PS.check_fixtures(fixtures)
    assert len(problems) == 1, (
        f"a surface that cannot render must report drift, got {problems!r}")
    assert "render failed" in problems[0]
    assert "no-such-preset" in problems[0]


# ---------------------------------------------------------------------------
# the surfaces really are the four product surfaces
# ---------------------------------------------------------------------------

def test_every_surface_is_distinct_and_its_tools_match_its_role():
    """The four prompts are pairwise different; each role's array is its own.

    Kills the mutant that renders one surface four times: the dashboard
    array carries its execution allow-list, the delegate's array is
    narrowed by its preset's tools (a read-only preset ships no bash),
    and no two prompts are byte-identical.
    """
    prompts = {s: (FIXTURES / s / "prompt.txt").read_text(encoding="utf-8")
               for s in SURFACES}
    names = sorted(prompts)
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            assert prompts[names[i]] != prompts[names[j]], (
                f"surfaces {names[i]} and {names[j]} are byte-identical — "
                "the render ignores what makes them different product "
                "surfaces")

    def shipped(surface):
        data = json.loads((FIXTURES / surface / "tools.json").read_text())
        return {t["function"]["name"] for t in data["tools"]}

    dash, sub = shipped("dashboard"), shipped("subagent")
    assert dash != sub
    assert "bash" not in sub, (
        "the read-only delegate ships bash — the preset's tool narrowing "
        "is not reaching the advertised surface")
    # The deferred listing is real content, not decoration: it names tools
    # the role can still execute through describe_native_tool.
    repl = json.loads((FIXTURES / "repl/tools.json").read_text())
    assert repl["deferred_listing"], "empty deferred listing in the repl snapshot"


# ---------------------------------------------------------------------------
# the snapshots carry no personal or site data
# ---------------------------------------------------------------------------

def test_the_snapshots_carry_no_home_path_user_name_or_key():
    """Acceptance: no host path, account name, or key-looking text landed.

    Red on origin/main: the snapshot directory does not exist there, and
    a scan over nothing is a vacuous pass — the file-existence assertion
    below is what makes the scan mean something (and what keeps it
    honest if the fixtures are ever deleted instead of cleaned).
    """
    import getpass
    import os

    files = [p for p in sorted(FIXTURES.rglob("*")) if p.is_file()]
    assert len(files) == len(SURFACES) * 2, (
        f"expected {len(SURFACES) * 2} snapshots under "
        "tests/fixtures/prompt_surface/, found "
        f"{len(files)} (red on origin/main: none are committed there)")

    needles = [str(Path.home()), os.path.expanduser("~"), getpass.getuser()]
    patterns = [
        r"/home/[a-z0-9_.-]+",        # unix home paths
        r"/Users/[a-z0-9_.-]+",       # macOS homes
        r"BEGIN [A-Z ]*PRIVATE KEY",  # keys
        r"sk-[A-Za-z0-9]{20,}",
        r"ghp_[A-Za-z0-9]{20,}",
        r"AKIA[0-9A-Z]{16}",
    ]
    for path in sorted(FIXTURES.rglob("*")):
        if not path.is_file():
            continue
        text = path.read_text(encoding="utf-8")
        for needle in needles:
            if needle and needle != "/" and needle in text:
                assert False, f"{path.name} embeds host value {needle!r}"
        for pat in patterns:
            m = re.search(pat, text)
            assert m is None, f"{path.name} matches {pat}: {m.group(0)!r}"


# ---------------------------------------------------------------------------
# control: passes on origin/main AND here (builders that already exist)
# ---------------------------------------------------------------------------

def test_two_builds_of_one_prompt_are_identical():
    """Control. The product prompt builder is deterministic in-process.

    Uses only ``PromptLoader.build_system_prompt`` with fixed arguments
    (all present on origin/main) and no fixture, so it passes on the
    base and here: it is the premise the snapshot rests on (build twice,
    same bytes) and it fails if composition ever grows a per-build
    random or volatile part.
    """
    from delfin.agent.prompt_loader import PromptLoader

    loader = PromptLoader()
    kwargs = dict(role_id="solo_agent", mode_id="solo", task_text="",
                  permission_mode="default")
    first = loader.build_system_prompt(**kwargs)
    second = loader.build_system_prompt(**kwargs)
    assert first and first == second, (
        "two builds of the same prompt differ — byte-pinning cannot rest "
        "on this builder")


def test_build_tools_refuses_an_unregistered_subagent_preset():
    """A preset surface that names no registered preset fails closed.

    ``surface_context`` raises ``KeyError`` naming the missing preset; if
    that raise is dropped the path falls through to ``preset.tools`` on
    ``None`` — a bare ``AttributeError`` that does not say which preset or
    why. Red on origin/main: ``delfin.agent.prompt_surface`` does not exist
    there.
    """
    from delfin.agent import prompt_surface as PS

    surface = PS.Surface(name="ghost", kind="preset", preset="no-such-preset")
    with pytest.raises(KeyError, match="no-such-preset"):
        PS.build_tools(surface)
