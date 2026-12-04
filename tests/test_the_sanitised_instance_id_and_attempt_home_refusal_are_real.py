"""The guards whose mutations survived: each mutation turns a test red.

Three guards were added with the safe_git and checkout-path fixes, and each
had no test that failed when the guard was removed. This file is that test,
per guard:

1. ``task_id_for`` sanitises a raw instance id. Removing the sanitisation
   (returning the id verbatim) must turn ``test_task_id_for_never_carries_a
  _path_component`` red.
2. ``checkout_path_for`` refuses a path that resolves outside the workspace.
   Removing the refusal (returning the path anyway) must turn
   ``test_checkout_path_for_refuses_a_workspace_escape`` red.
3. The setup refuses to run without ``DELFIN_PUBLIC_BENCH_ATTEMPT_HOME``.
   Removing the refusal (running with the operator's home) must turn
   ``test_setup_refuses_without_an_attempt_home`` red.

Each test names the mutation it catches: when the guard is deleted, the
test fails, and the failure says which guard went missing.
"""

from __future__ import annotations

import os
from pathlib import Path

import pytest

from delfin.agent.bench_public.issue_patch_suite import (
    checkout_name_for,
    checkout_path_for,
    task_id_for,
)
from delfin.agent.pack.benchmark.setup.public_issue_patch import (
    ATTEMPT_HOME_ENV,
    main as setup_main,
)


def test_task_id_for_never_carries_a_path_component():
    """GUARD: ``task_id_for`` sanitises the raw instance id.

    Mutation caught: returning ``instance.instance_id`` verbatim instead of
    sanitising it. The raw id is data from a dataset file; when it is
    ``../ESCAPED``, the unsanitised form is a path with a parent component
    and the checkout escapes the workspace. The sanitised form carries no
    slash, so ``workspace / task_id_for(instance)`` cannot leave the
    workspace no matter what the instance id says.
    """
    escaped = task_id_for(_instance("../ESCAPED_CHECKOUT"))
    assert "/" not in escaped, (
        "task_id_for returned a path component; the mutation that skips "
        "sanitisation lets ../ESCAPED_CHECKOUT reach the checkout path: "
        f"{escaped!r}"
    )
    assert not escaped.startswith("."), (
        "task_id_for returned a hidden or relative name"
    )
    # The same sanitisation holds for a name with a backslash, a NUL, or a
    # drive-letter form on any platform: the id is data, not a path.
    for hostile in ("a\\b", "..\\..\\windows", "id\x00admin", "……/…"):
        out = task_id_for(_instance(hostile))
        assert "/" not in out and "\\" not in out and "\x00" not in out, (
            f"task_id_for({hostile!r}) -> {out!r}: a path component survived"
        )


def test_checkout_name_for_rebuilds_a_travelled_task_id():
    """GUARD: a ``task_id`` a hand-written map carries is accepted only when
    this suite issued it (the ``public_issue_`` prefix) AND it is one path
    component; anything else is rebuilt from the instance id.

    Mutation caught: trusting ``entry["task_id"]`` verbatim. A map row
    carrying ``task_id = ../../srv/shots`` would then build the checkout
    path from it directly.
    """
    travelled = checkout_name_for(
        {"task_id": "../../srv/shots", "instance_id": "clean-id"})
    assert travelled.startswith("public_issue_"), (
        f"a travelled task_id came back verbatim: {travelled!r}"
    )
    assert "/" not in travelled, (
        f"a travelled task_id reached the checkout name: {travelled!r}"
    )


def test_checkout_path_for_refuses_a_workspace_escape():
    """GUARD: ``checkout_path_for`` refuses, not clamps, an escaping path.

    Mutation caught: returning the path (or silently re-pointing it) when
    the resolved parent is not the workspace. The refusal is the contract:
    the caller gets ``ValueError``, so a disagreeing workspace and entry
    stop the run instead of placing a checkout somewhere the acceptance
    script does not look.
    """
    ws = Path(os.getcwd())
    # Route 1: a travelled task_id with a slash is REBUILT, not trusted --
    # the name that reaches the path is sanitised, so the checkout stays put.
    rebuilt = checkout_path_for(ws, {"task_id": "public_issue_../ESCAPED",
                                     "instance_id": "clean"})
    assert rebuilt.parent == ws, (
        f"a travelled task_id escaped: {rebuilt!r}"
    )
    # Route 2: the refusal itself, reached by simulating the mutation of
    # the FIRST guard. ``checkout_name_for`` sanitises every route it owns,
    # so the path refusal is defence-in-depth: when the sanitisation is
    # mutated away (the mutation item 4 names), ``checkout_path_for`` is
    # what still refuses. Monkeypatching the name builder to return the
    # travelled name is exactly that mutation, observed from the outside.
    # (pytest comes from the module-level import; no second import here,
    # which is what ruff F811 would flag.)
    from delfin.agent.bench_public import issue_patch_suite as suite
    monkeypatch = pytest.MonkeyPatch()
    monkeypatch.setattr(suite, "checkout_name_for",
                        lambda entry: "../ESCAPED")
    with pytest.raises(ValueError) as exc:
        checkout_path_for(ws, {"task_id": "public_issue_ok",
                               "instance_id": "clean"})
    assert "outside the workspace" in str(exc.value) or "not one directory name" in str(exc.value), (
        f"the refusal does not name the reason: {exc.value!r}"
    )
    monkeypatch.undo()


def test_setup_refuses_without_an_attempt_home(tmp_path, monkeypatch):
    """GUARD: the setup answers ``unmeasured`` when the attempt home is unset.

    Mutation caught: dropping the ``ATTEMPT_HOME_ENV`` check so the setup
    runs in the operator's home and writes the container settings there.
    The refusal has to be the setup's own answer (exit 3, reason names the
    missing home), not a crash and not a run.
    """
    monkeypatch.delenv(ATTEMPT_HOME_ENV, raising=False)
    workspace = tmp_path / "ws"
    workspace.mkdir()
    (workspace / "instances.jsonl").write_text(
        '{"instance_id": "guard-1", "repo": "r", "base_commit": "c",'
        ' "problem_statement": "s"}\n',
        encoding="utf-8")
    # Exit 3 is the documented "unmeasured" answer; a run would exit 0.
    rc = setup_main([str(workspace)])
    assert rc == 3, (
        f"the setup ran (rc={rc}) with no attempt home set: the guard that "
        "keeps the operator's home clean is gone"
    )


def _instance(raw: str):
    from delfin.agent.bench_public.issue_patch_suite import Instance
    return Instance(instance_id=raw, repo="r", base_commit="c",
                    problem_statement="s")
