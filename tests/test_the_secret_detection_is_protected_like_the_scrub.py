"""The secret detection is protected wherever the scrub is.

``delfin/agent/output_guard.py`` holds the secret search the land gate's
credential pass calls (``secret_in``/``redact_secret``) and the scrub
redacts with; ``secret_shapes.py`` and ``secret_fold.py`` are the token
shapes and the text folding that search reads. ``scrub.py`` was guarded in
both places a change to the frame is stopped before it is made -- as a write
scope a swarm spec may not claim (``swarm.spec.PROTECTED_GLOBS``) and as a
path an agent's own edit needs an explicit confirm for
(``api_client._DEFAULT_PATH_PROTECTED_GLOBS``) -- and the detection it
depends on was in neither: a swarm member could own ``output_guard.py`` and
an agent in acceptEdits could rewrite it with no dialog, which changes what
"a secret" means for the scrub and for the gate that judges the branch.

Measured on origin/main 89b226394 before this change: a spec owning
``delfin/agent/output_guard.py`` validated, and ``edit_file`` on it in
acceptEdits wrote the file. Both are refused now; an ordinary file beside it
is still owned and edited, so the refusal is about the path, not the tool.
"""
from __future__ import annotations

import json

import pytest

from delfin.agent import api_client as A
from delfin.agent.swarm.spec import PROTECTED_GLOBS, SpecError, validate_spec

DETECTION = ("delfin/agent/output_guard.py", "delfin/agent/secret_shapes.py",
             "delfin/agent/secret_fold.py")


def _spec(owned):
    return {"goal": "g", "packages": [{"name": "A", "owned": list(owned)}]}


@pytest.mark.parametrize("path", DETECTION)
def test_both_lists_name_the_detection(path):
    assert path in PROTECTED_GLOBS
    assert path in A._DEFAULT_PATH_PROTECTED_GLOBS


@pytest.mark.parametrize("owned", DETECTION)
def test_a_swarm_spec_owning_the_detection_is_refused(owned):
    with pytest.raises(SpecError, match="protected"):
        validate_spec(_spec([owned]))


def test_a_swarm_spec_owning_an_ordinary_file_beside_it_still_validates():
    validate_spec(_spec(["delfin/agent/output_style_notes.py"]))


@pytest.fixture
def ws(tmp_path):
    root = tmp_path / "ws"
    (root / "delfin" / "agent").mkdir(parents=True)
    for rel in (*DETECTION, "delfin/agent/plain.py"):
        (root / rel).write_text("MARK = 1\n")
    return root


def _edit(ws, rel, mode):
    """``edit_file`` through the executor's own dispatch (the permission
    gate included), after the read baseline an edit needs."""
    perms = A.KitToolPermissions(workspace=str(ws), mode=mode,
                                 confirm_callback=None)
    ex = A._DocToolExecutor()
    assert "MARK = 1" in ex.execute("read_file", {"path": rel}, perms)
    return ex.execute("edit_file", {"path": rel, "old_string": "MARK = 1",
                                    "new_string": "MARK = 2"}, perms)


@pytest.mark.parametrize("mode", ["acceptEdits", "bypassPermissions"])
@pytest.mark.parametrize("rel", DETECTION)
def test_an_agent_edit_of_the_detection_is_refused_without_a_confirm(ws, rel, mode):
    out = _edit(ws, rel, mode)
    assert (ws / rel).read_text() == "MARK = 1\n", out
    assert "safety layer" in json.loads(out)["error"], out


@pytest.mark.parametrize("mode", ["acceptEdits", "bypassPermissions"])
def test_the_ordinary_file_beside_it_is_still_edited(ws, mode):
    out = _edit(ws, "delfin/agent/plain.py", mode)
    assert (ws / "delfin/agent/plain.py").read_text() == "MARK = 2\n", out
