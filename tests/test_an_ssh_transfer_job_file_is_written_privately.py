"""SSH transfer job files are written privately, through the one writer.

``ssh_transfer_jobs._write_json_atomic`` used the fixed ``<name>.tmp``
sibling, created under the process umask with no chmod: a job file naming
the remote host and user landed group/world-readable on a default umask,
and two writers of one job shared the temp name -- rename it into place
while another writer holds it and a half-written status file becomes the
live one. The copy now goes through ``state_file.write_json_atomic``,
which creates a unique mkstemp temporary at mode 0600 before a byte is
written. What the job file CONTAINS did not change: indent 2, sorted
keys, no trailing newline (pinned as the control below).
"""

from __future__ import annotations

import ast
import json
import os
import stat
from pathlib import Path

import pytest

MODULE_SRC = (Path(__file__).resolve().parents[1]
              / "delfin" / "ssh_transfer_jobs.py")


@pytest.fixture(scope="module")
def ssh_module():
    import importlib.util
    spec = importlib.util.spec_from_file_location("delfin_ssh_transfer_jobs",
                                                  MODULE_SRC)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _create_job(ssh_module, tmp_path):
    return ssh_module.create_download_job(
        ["out.log"], "cluster.example.org", "alice", "/remote/archive", 22,
        tmp_path / "calc", jobs_dir=tmp_path / "jobs")


# --- the real bugs ----------------------------------------------------------

def test_a_transfer_job_file_is_created_private(ssh_module, tmp_path):
    """umask 0: job and status files must still be 0600, and the bytes
    must be exactly what the old writer produced.

    On main the writer took the umask's mode (0666 observed), so a job
    file naming the remote host and user was world-readable -- the mode
    assertions below are RED there. The byte assertions are the control
    (they hold on both trees: only mode and temp name changed) and they
    pin the delegation's arguments: a mutant that drops sort_keys, the
    indent, adds a trailing newline, or drops ensure_ascii (raw UTF-8
    bytes landing in a file the ssh runner later shells out from) each
    fails here. They sit inside this red test, not in a green-on-base
    one, so every test in this file measures the change.
    """
    old = os.umask(0o000)
    try:
        job = ssh_module.create_download_job(
            ["out.log"], "cluster.example.org", "alice", "/remote/archív",
            22, tmp_path / "calc", jobs_dir=tmp_path / "jobs")
    finally:
        os.umask(old)
    assert stat.S_IMODE(Path(job["job_path"]).stat().st_mode) == 0o600
    assert stat.S_IMODE(Path(job["status_path"]).stat().st_mode) == 0o600
    raw = Path(job["job_path"]).read_bytes()
    assert all(b < 128 for b in raw), (
        "raw non-ASCII bytes landed in the job file: ensure_ascii was "
        "dropped from the delegation -- the ssh runner expects escapes")
    text = raw.decode("ascii")
    assert "\\u" in text
    assert not text.endswith("\n")
    assert text == json.dumps(json.loads(text), indent=2, sort_keys=True)
    jobs = ssh_module.list_transfer_jobs(jobs_dir=tmp_path / "jobs", limit=5)
    assert len(jobs) == 1
    assert jobs[0]["job_id"] == job["job_id"]
    assert jobs[0]["status"] == "queued"
    assert jobs[0]["remote_path"] == "/remote/archív"


def test_job_creation_reaches_the_one_writer(ssh_module, tmp_path,
                                             monkeypatch):
    """The product path create_download_job -> _write_json_atomic ->
    state_file.write_json_atomic is what writes the two files.

    On main the module has no such binding, so the patch itself fails --
    the copy answered on its own there.
    """
    calls: list = []

    def spy(path, payload, **kw):
        calls.append((Path(path), kw))
        from delfin.agent.state_file import write_json_atomic as real
        return real(path, payload, **kw)

    monkeypatch.setattr(ssh_module, "write_json_atomic", spy)
    job = _create_job(ssh_module, tmp_path)
    written = {c[0].name for c in calls}
    assert Path(job["job_path"]).name in written
    assert Path(job["status_path"]).name in written
    assert Path(job["job_path"]).exists()  # the real write still happened


def test_the_job_writer_delegates_to_the_owner():
    """_write_json_atomic's body is a call to the owner, not its own tmp.

    Red on main, where the body builds with_suffix('.tmp') itself. This is
    the anti-reintroduction pin: the mechanism may not move back.
    """
    tree = ast.parse(MODULE_SRC.read_text(encoding="utf-8"))
    fn = next(n for n in tree.body
              if isinstance(n, ast.FunctionDef)
              and n.name == "_write_json_atomic")
    attrs: set[str] = set()
    called: set[str] = set()
    for sub in ast.walk(fn):
        if isinstance(sub, ast.Call):
            f = sub.func
            if isinstance(f, ast.Attribute):
                attrs.add(f.attr)
                called.add(f.attr)
            elif isinstance(f, ast.Name):
                called.add(f.id)
    assert "write_json_atomic" in called, "the copy is back: no delegation"
    assert "with_suffix" not in attrs and "with_name" not in attrs, \
        "a self-made temp name is a fork of the owner's mechanism"
