"""A watch-file entry that is not a JSON object is not a crash at a turn start.

Input: ``agent_watched_jobs.json`` (per workspace) and ``watched_jobs.json``
(the shared file) holding a ``jobs`` mapping whose value for one id is a
string or a number rather than an object: a file sitting in a model-writable
workspace and edited by hand or by a model.
Output: ``load_watched`` drops that value, and ``check_agent_jobs`` /
``check_once`` return the same answer as for an empty watch list -- never
``AttributeError``. The valid sibling entry is kept and still read.

What was wrong: ``load_watched`` checked only that ``jobs`` itself is a dict
(never its values), so a string under a job id reached
``_kind(j, e or {})`` in ``check_agent_jobs`` and ``info.get(...)`` in
``check_once``, raising ``AttributeError: 'str' object has no attribute
'get'``. ``run_loop`` calls ``check_once()`` with no try, so one bad value
killed the daemon, and the turn start crashed on the same entry.
"""

from __future__ import annotations

import json
import os

import pytest

from delfin.agent import job_monitor as jm


@pytest.fixture
def workspace(tmp_path):
    ws = tmp_path / "ws"
    (ws / ".delfin").mkdir(parents=True)
    return ws


def _write(path, payload):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload), encoding="utf-8")


@pytest.mark.parametrize("bad_value", ["x", 77, [1, 2], None])
def test_check_agent_jobs_does_not_raise_on_a_non_object_entry(
        workspace, bad_value):
    _write(jm._agent_watch_path(workspace), {"jobs": {"abc": bad_value}})

    assert jm.check_agent_jobs(workspace, run_fn=lambda cmd: "",
                               fetch_fn=lambda url: {}) == []


@pytest.mark.parametrize("bad_value", ["junk", 5])
def test_check_once_does_not_raise_on_a_non_object_entry(tmp_path, bad_value):
    path = tmp_path / "watched_jobs.json"
    _write(path, {"jobs": {"77": bad_value}})

    assert jm.check_once(path, run_fn=lambda cmd: "") == []


def test_a_valid_sibling_entry_is_kept_beside_a_bad_one(workspace):
    jobs = {
        "12345": {"kind": "slurm", "description": "the healthy one",
                  "folder": "", "added_at": 9e12, "last_state": ""},
        "abc": "not an object",
    }
    _write(jm._agent_watch_path(workspace), {"jobs": jobs})

    kept = jm.load_watched(jm._agent_watch_path(workspace))["jobs"]
    assert set(kept) == {"12345"}
    assert kept["12345"]["description"] == "the healthy one"


def test_a_healthy_watch_file_is_unchanged(workspace):
    """Control: a jobs mapping of objects is returned as it always was."""
    jobs = {"77": {"kind": "slurm", "description": "x", "folder": "",
                   "added_at": 0.0, "last_state": ""}}
    path = jm._agent_watch_path(workspace)
    _write(path, {"jobs": jobs})

    assert jm.load_watched(path)["jobs"] == jobs
    assert os.path.exists(path)
