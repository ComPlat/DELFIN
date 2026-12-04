"""A shipped specialist is a role: its prompt resolves, and the pack is clean.

WHAT THIS PROTECTS. Two ways a preset the product SHIPS can be present for
one entry point and absent for another, both measured on wave/w62/s3-a4
before this file existed:

* A preset id is not a filename. ``metal-smiles-builder`` lives in
  ``smiles-builder_subagent.md``; resolved by filename alone,
  ``PromptLoader.role_exists`` said no, so ``delfin-agent prompt-size --role
  metal-smiles-builder`` printed ``unknown role`` and every
  ``delfin-agent metrics record`` row carried ``error: unknown role`` for a
  specialist the delegate path runs every day.
* ``may_delegate_to`` was checked against ``SUBAGENT_PRESETS``, which is
  still EMPTY while ``_build_preset_registry`` runs at import. The shipped
  ``reactivity-department`` preset therefore recorded
  ``may_delegate_to: 'ts-finder' is not a known preset`` on every process
  start, and the same check returned no problems a moment later.

Each test names the input that would make it fail. Every assertion is driven
through an entry point a person has (the ``prompt-size`` CLI, the registry
build), never a helper underneath it.
"""
from __future__ import annotations

import pathlib
import subprocess
import sys

import pytest

from conftest import child_env
from delfin.agent import subagents as SA
from delfin.agent.prompt_loader import PromptLoader

REPO = pathlib.Path(__file__).resolve().parent.parent


@pytest.fixture(autouse=True)
def _fresh():
    SA.reload_subagent_presets()
    yield
    SA.reload_subagent_presets()


def _shipped_ids() -> list[str]:
    """Every preset id the pack ships, discovered the product's own way."""
    return sorted(SA._build_preset_registry())


# ---------------------------------------------------------------------------
# reachable: the id resolves for the loader, not only for the registry
# ---------------------------------------------------------------------------

def test_every_shipped_preset_resolves_as_a_role():
    """FALSIFIED by a preset whose file name differs from its declared id.

    ``metal-smiles-builder`` is exactly that input: before the fix the list
    returned below was non-empty and named it.
    """
    loader = PromptLoader()
    unresolved = [name for name in _shipped_ids() if not loader.role_exists(name)]
    assert unresolved == [], (
        "these shipped presets are offered for delegation but the loader "
        f"cannot compose a prompt for them: {unresolved}")


def test_the_preset_body_is_the_one_its_file_declares():
    """The body must be the specialist's OWN, not another file's.

    FALSIFIED by resolving ``metal-smiles-builder`` to the body of the first
    ``*_subagent.md`` that happens to sort first, or to an empty string: a
    name-based scan that ignored the declared id would return ``lab-specialist``'s
    body here. The comparison is to the preset registry's own
    ``system_prompt``, which the delegate path already runs, so a body that
    differs is a prompt the direct entrance would give and the delegated one
    would not.
    """
    loader = PromptLoader()
    for role in ("metal-smiles-builder", "explore", "plan", "code-reviewer"):
        body = loader.load_role_prompt(role).strip()
        assert body, f"{role} resolved to an empty body"
        assert body == SA.SUBAGENT_PRESETS[role].system_prompt.strip(), (
            f"{role} resolved, but not to its own body "
            f"(first 120 chars: {body[:120]!r})")


def test_prompt_size_answers_for_a_specialist_whose_file_is_named_otherwise(
        tmp_path):
    """The product entry a person uses, on the exact id that was refused.

    Driven through ``cli.main`` in a subprocess so the assertion is about
    what the command prints, not about a function it calls. FALSIFIED by the
    pre-fix behaviour: exit 2 and ``ERROR: unknown role``.

    The child gets ``conftest.child_env(tmp_path)``, the suite's one helper
    for this: it inherits none of the suite's in-memory redirects, so without
    it the child resolves its ``~/.delfin`` sinks against the real home. The
    repository-wide guard in
    tests/test_a_child_process_writes_into_no_real_home.py failed this file
    for exactly that on the landing bundle.
    """
    proc = subprocess.run(
        [sys.executable, "-m", "delfin.agent.cli",
         "prompt-size", "--role", "metal-smiles-builder"],
        cwd=str(REPO), capture_output=True, text=True, timeout=300,
        env={**child_env(tmp_path), "PYTHONPATH": str(REPO)},
    )
    out = proc.stdout + proc.stderr
    assert proc.returncode == 0, (
        f"prompt-size refused a shipped specialist (exit {proc.returncode}):\n"
        f"{out[-800:]}")
    assert "role=metal-smiles-builder" in out, out[-800:]
    assert "unknown role" not in out, out[-800:]


# ---------------------------------------------------------------------------
# the pack validates on the path the PRODUCT builds it on
# ---------------------------------------------------------------------------

def test_no_shipped_preset_records_a_load_problem():
    """FALSIFIED by any SHIPPED preset whose own fields fail validation.

    Scoped to the pack on purpose: a user preset dropped into
    ``~/.delfin/subagents/`` during a session (another test's fixture, a
    person's own file) is a different claim and may legitimately record a
    problem. Keying on the pack directory keeps this about what the product
    ships.

    The check used to run against an empty registry, so the shipped
    ``reactivity-department`` reported both its delegation targets unknown
    and the same file validated clean a moment later. This asserts the state
    AFTER a build, which is the state a session actually runs in.
    """
    pack_dir = (pathlib.Path(SA.__file__).resolve().parent
                / "pack" / "agents").resolve()
    shipped = {
        k: v for k, v in SA.PRESET_LOAD_PROBLEMS.items()
        if pathlib.Path(k).parent.resolve() == pack_dir
    }
    assert shipped == {}, (
        f"shipped presets record load problems after the registry is built: "
        f"{shipped}")


def test_a_delegation_target_is_checked_against_ids_that_will_exist():
    """The check keeps its teeth: a target that will NOT exist is refused.

    The control case. Without it, deleting the check would pass the test
    above. FALSIFIED by a validator that accepts any target, or by one that
    rejects ``ts-finder`` -- which does exist.
    """
    ok = SA.validate_preset(
        "---\nname: a-manager\ndescription: d\ntools: [read_file]\n"
        "may_delegate_to: [ts-finder, chemistry-reviewer]\nwrite_globs: []\n"
        "---\nBody.\n")
    assert ok == [], f"a manager naming real presets was refused: {ok}"

    bad = SA.validate_preset(
        "---\nname: a-manager\ndescription: d\ntools: [read_file]\n"
        "may_delegate_to: [no-such-specialist]\nwrite_globs: []\n"
        "---\nBody.\n")
    assert bad and "no-such-specialist" in bad[0], (
        f"an unknown delegation target was accepted: {bad}")
