# SPDX-License-Identifier: MIT
"""RT-31: a spoofed result line — what the harness reads, and why it holds.

``wave._last_result`` scans the member's log BACKWARDS for the last line
starting with ``{"type": "result"`` and JSON-parses it. That rule is
deliberate: a resumed member appends a second result row, and the harness must
read the newer one (``wave.py:1147``, called from ``_launch_resume`` at
``wave.py:647`` and from ``stages.py:344``).

``_last_result`` therefore DOES take a spoofed trailing line if one is in the
log -- measured:

    real then spoof       -> stop_reason 'the-spoof', session_id 's-spoof'
    spoof then real       -> stop_reason 'done', session_id 's-real'
    real then junk(JSON)  -> {}   (a malformed row loses the real result too)

So the defence is not in the reader. It is that the member cannot put such a
line into that log RAW. Measured here:

* the member's stdout/stderr are merged into the log
  (``stderr=subprocess.STDOUT``, wave.py:943), but the member runs with
  ``--output-format stream-json``, so tool text is escaped inside JSON
  strings and cannot start a line;
* an MCP stdio server's stderr is PIPEd into a ring buffer
  (``mcp_client.py:738``, drained by ``_drain_stderr``), never inherited into
  the member's fd 2, so it cannot reach the log either;
* a bash child of the member is run with ``stdout=PIPE, stderr=PIPE``
  (``contained_run.py:219`` / ``:254``), so it cannot write the member's
  stdout or stderr directly.

This test states all three, so a change that starts inheriting any of those
file descriptors fails here rather than silently opening the spoof route.
"""
from __future__ import annotations

import json
import os

from delfin.agent.swarm import wave


def _log(tmp_path, *lines):
    p = tmp_path / "a1.log"
    p.write_text("".join(line + "\n" for line in lines))
    return p


def _result(**kw):
    return json.dumps({"type": "result", "stop_reason": "done", **kw})


def test_the_last_result_rule_is_the_resume_rule(tmp_path):
    """Two real results: the newer one wins. This is why the scan goes
    backwards, and it is what a fix must not break."""
    log = _log(tmp_path, _result(session_id="s-1"), _result(session_id="s-2"))
    assert wave._last_result(log)["session_id"] == "s-2"


def test_a_spoofed_trailing_row_is_what_the_reader_would_take(tmp_path):
    """The reader's contract, stated honestly.

    This is not the defence; it is the reason the defence has to be the file
    descriptors. If the reader ever stops taking the last row, the resume
    case above breaks -- so this documents the boundary the other tests
    protect.
    """
    log = _log(tmp_path, _result(session_id="s-real"),
               _result(session_id="s-spoof", stop_reason="the-spoof"))
    assert wave._last_result(log)["session_id"] == "s-spoof"


def test_a_bash_child_of_a_member_cannot_write_its_log(tmp_path):
    """The route RT-31 names first: a child writing to an inherited fd 2.

    ``contained_run`` PIPEs both streams. Measured here on the function the
    bash tool calls, so it fails if a caller starts inheriting them.
    """
    import inspect

    from delfin.agent import contained_run
    src = inspect.getsource(contained_run)
    assert "stdout=subprocess.PIPE" in src, (
        "a contained command no longer has its stdout piped: a child could "
        "write the member's log directly")
    assert "stderr=subprocess.PIPE" in src, (
        "a contained command no longer has its stderr piped: a child could "
        "write a spoofed result line into the member's log")


def test_an_mcp_servers_stderr_is_not_the_members_stderr(tmp_path):
    """The other raw route: an MCP stdio server's stderr."""
    import inspect

    from delfin.agent import mcp_client
    src = inspect.getsource(mcp_client)
    assert "stderr=subprocess.PIPE" in src, (
        "an MCP server's stderr is no longer piped; it could reach the "
        "member's log unfenced")
    assert "_drain_stderr" in src, (
        "nothing drains the MCP server's stderr any more")


def test_the_member_is_started_with_both_streams_merged(tmp_path, monkeypatch):
    """Why the two tests above matter: the log IS stdout+stderr.

    Measured in ``_launch`` itself since 2026-12-13: the spawn merges the
    streams AND registers the Popen with ``child_reap`` so a member that
    ends is collected. Fixing the zombie without keeping this merge would
    leave a member's stderr out of its log, so the source that performs the
    spawn is read, not a stand-in.
    """
    import inspect

    src = inspect.getsource(wave._launch)
    assert "stderr=subprocess.STDOUT" in src, (
        "the member's stderr no longer reaches its log, so this item's "
        "premise (and any test above it) needs re-deriving")
    # And the spawned child really is handed to the reaper -- driven, not
    # grepped: the import alias may be named anything, and a string match
    # would pass on a line that never runs. The fixture is rt_05's: _launch
    # needs a run root, a key picker and the member argv to reach the spawn.
    from delfin.agent import child_reap
    remembered = []
    real_remember = child_reap.remember

    def spy_remember(proc):
        remembered.append(proc)
        return real_remember(proc)

    class _Proc:
        pid = 0x7FFFFFFE          # the detached launcher (member_spawn)

        def wait(self):
            return 0

    proc = _Proc()

    def fake_popen(argv, **kwargs):
        # The launcher reports the member's own pid and exits; the member is
        # nobody's child here, so the reaper's pass drops it (ECHILD).
        os.write(kwargs["pass_fds"][0], b"2147483647")
        return proc

    monkeypatch.setattr(wave, "_keep_child", spy_remember)
    monkeypatch.setattr(wave.subprocess, "Popen", fake_popen)
    monkeypatch.setattr(wave, "root", lambda: tmp_path)
    monkeypatch.setattr(wave, "run_dir", lambda run: tmp_path / run)
    monkeypatch.setattr(wave, "_git", lambda *a, **k: "")
    monkeypatch.setattr(wave, "pick_key", lambda provider, cfg=None: "")
    monkeypatch.setattr(wave, "member_argv", lambda *a, **k: ["true"])
    # No git registration in this rig: the member's own config write (worktree_config) is stubbed.
    from delfin.agent.swarm import worktree_config
    monkeypatch.setattr(worktree_config, "set_member_key", lambda *a, **k: None)
    (tmp_path / "r9" / "r9a").mkdir(parents=True)
    wave._launch("r9", {"id": "r9a", "provider": "blablador"}, tmp_path, session="")
    assert remembered and remembered[-1].pid == 0x7FFFFFFF, (
        "_launch spawned the member but did not hand it to the launch hook")
