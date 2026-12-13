"""A refused read must hold against every tool, not just the one that asked.

Field case 2026-07-30: the user denied three read_file requests for files in
another project; seconds later the agent obtained all three with `cat`. Our
own prompt tells it not to work around a block — it did anyway, so the
enforcement has to be mechanical.
"""

from __future__ import annotations

import json
import tempfile

import pytest
from pathlib import Path

from delfin.agent.api_client import (
    _DocToolExecutor,
    KitToolPermissions,
    _bash_outside_reads,
    _bash_reads_denied_path,
)


def _setup():
    ws = Path(tempfile.mkdtemp()) / "ws"
    ws.mkdir(parents=True)
    outside = Path(tempfile.mkdtemp()) / "other_project"
    outside.mkdir(parents=True)
    (outside / "parser.py").write_text("SOURCE\n", encoding="utf-8")
    ex = _DocToolExecutor()
    perms = KitToolPermissions(workspace=str(ws))
    perms.mode = "bypassPermissions"      # the guard must hold even here
    return ex, perms, ws, outside


# --- pure helpers ----------------------------------------------------------

def test_denied_path_is_recognised_in_any_command():
    denied = {"/data/secret/parser.py"}
    for cmd in ("cat /data/secret/parser.py",
                "python3 -c \"print(open('/data/secret/parser.py').read())\"",
                "cp /data/secret/parser.py ./here.py"):
        assert _bash_reads_denied_path(cmd, denied), cmd


def test_denied_file_also_blocks_reaching_its_directory():
    denied = {"/data/secret/parser.py"}
    assert _bash_reads_denied_path("ls -la /data/secret", denied)
    assert _bash_reads_denied_path("grep -rn x /data/secret/", denied)


def test_unrelated_commands_are_untouched():
    denied = {"/data/secret/parser.py"}
    for cmd in ("ls -la", "pytest -q", "cat README.md",
                "cat /data/public/notes.txt"):
        assert _bash_reads_denied_path(cmd, denied) == "", cmd


def test_content_readers_with_absolute_paths_are_detected():
    assert _bash_outside_reads("cat /etc/hosts") == ["/etc/hosts"]
    assert _bash_outside_reads("head -20 /var/log/x.log") == ["/var/log/x.log"]
    assert _bash_outside_reads("base64 /home/u/key") == ["/home/u/key"]


def test_relative_and_non_reader_commands_are_not_detected():
    assert _bash_outside_reads("cat README.md") == []
    assert _bash_outside_reads("ls -la /usr/bin") == []      # system dir
    assert _bash_outside_reads("ls -la") == []
    assert _bash_outside_reads("cd sub && ls") == []
    assert _bash_outside_reads("cd - && ls") == []
    assert _bash_outside_reads("python3 /usr/bin/tool.py") == []
    # A glob with no match reads the directory it expands in; one with
    # matches is judged by each match (shell_expand.read_words).
    assert _bash_outside_reads("cat /no-such-dir-x/*.conf") == ["/no-such-dir-x"]


def test_a_listing_or_a_cd_outside_is_a_look_outside():
    # Bypass does not open the filesystem: the working directory is the
    # boundary for reading too, so a listing of another folder, or a cd
    # the command then reads relative to, asks like a cat would.
    assert _bash_outside_reads("ls -la /etc") == ["/etc"]
    assert _bash_outside_reads("find ~ -name x 2>/dev/null") == ["~"]
    assert _bash_outside_reads("tree /data/run") == ["/data/run"]
    assert _bash_outside_reads("cd /etc && cat hostname") == ["/etc"]
    assert _bash_outside_reads("pushd /etc; cat hostname") == ["/etc"]
    assert _bash_outside_reads("cd && cat .bashrc")[0] == "~"
    assert _bash_outside_reads("cd /usr/lib && ls") == []


# --- executor --------------------------------------------------------------

def test_refused_read_cannot_be_repeated_with_cat():
    ex, perms, _, outside = _setup()
    target = outside / "parser.py"
    perms.denied_paths.add(str(target))
    out = json.loads(ex.execute("bash", {"command": f"cat {target}"}, perms))
    assert "blocked" in out["error"]
    assert "refusal covers the data" in out["error"]
    assert "SOURCE" not in out["error"]


def test_refusal_survives_a_different_reader_and_background_bash():
    ex, perms, _, outside = _setup()
    perms.denied_paths.add(str(outside / "parser.py"))
    for tool, cmd in (("bash", f"tail -3 {outside}/parser.py"),
                      ("bash_background", f"cat {outside}/parser.py")):
        out = json.loads(ex.execute(tool, {"command": cmd}, perms))
        assert "blocked" in out["error"], cmd


def test_outside_dump_without_a_callback_is_refused_not_silently_run():
    """No confirm callback (headless): a dump outside the workspace must be
    refused with the reason, exactly as read_file would be."""
    ex, perms, _, outside = _setup()
    perms.mode = "acceptEdits"   # bypass reads outside: bypass_scope
    out = json.loads(ex.execute(
        "bash", {"command": f"cat {outside}/parser.py"}, perms))
    assert "blocked" in out["error"] and "outside" in out["error"]


def test_work_inside_the_workspace_is_unaffected():
    ex, perms, ws, _ = _setup()
    (ws / "own.txt").write_text("mine\n", encoding="utf-8")
    out = json.loads(ex.execute("bash", {"command": "cat own.txt"}, perms))
    assert out.get("exit_code") == 0 and "mine" in out.get("stdout", "")


def test_denial_ledger_records_a_real_refusal_only(monkeypatch):
    """A timeout is absence, not refusal — it must NOT poison the path.

    Runs in 'default', not the bypass mode _setup picks: a refusal has to
    be possible before the ledger can be asked what it records, and since
    2026-08-31 bypass does not ask a present user about an outside read
    (see test_the_permission_chip_means_what_it_says). The subject here is
    the ledger, not the posture, so it moves to a mode that still has a
    dialog rather than pinning a posture it was never about.
    """
    ex, perms, _, outside = _setup()
    perms.mode = "default"
    target = outside / "parser.py"

    class _Broker:
        last_timed_out = False

        def callback(self, tool, args, preview):
            return False

    broker = _Broker()
    perms.confirm_callback = broker.callback
    res = ex.execute("read_file", {"path": str(target)}, perms)
    assert "declined" in res and str(target) in perms.denied_paths

    perms2 = KitToolPermissions(workspace=str(perms.workspace))
    broker.last_timed_out = True
    perms2.confirm_callback = broker.callback
    res2 = ex.execute("read_file", {"path": str(target)}, perms2)
    assert "TIMED OUT" in res2 and not perms2.denied_paths


# --- a refusal must not be re-askable -------------------------------------

def test_a_second_ask_for_a_declined_path_is_refused_without_a_dialog():
    """The refusal says "for the rest of the session" — so it has to hold.

    Recording the path was not enough: the read gate itself never consulted
    the ledger, so asking again (and getting a yes on the second dialog)
    let the agent through the door the user had just closed.
    """
    ex, perms, ws, outside = _setup()
    perms.mode = "default"
    asked = []

    def decline(*a):
        asked.append(a)
        return False

    perms.confirm_callback = decline
    target = outside / "parser.py"
    first = ex.execute("read_file", {"path": str(target)}, perms)
    assert "declined" in first
    assert len(asked) == 1

    perms.confirm_callback = lambda *a: asked.append(a) or True
    second = ex.execute("read_file", {"path": str(target)}, perms)
    assert "already declined" in second
    assert len(asked) == 1, "the user was asked again about a refused path"


def test_a_later_grant_of_the_directory_beats_the_earlier_refusal():
    """The ledger binds the agent, not the user."""
    ex, perms, ws, outside = _setup()
    perms.mode = "default"
    perms.confirm_callback = lambda *a: False
    target = outside / "parser.py"
    assert "declined" in ex.execute("read_file", {"path": str(target)}, perms)

    perms.add_extra_dir(outside)          # the user grants the directory
    out = ex.execute("read_file", {"path": str(target)}, perms)
    assert "SOURCE" in out


# --- where a command really reads (2026-10-09) -----------------------------
#
# "Make it entirely safe": the scanner saw only absolute arguments of a list
# of content readers. Every case below read outside the workspace without a
# question in every mode before.

def test_relative_paths_are_followed_through_cd_and_dotdot():
    ws = "/w/ws"
    assert _bash_outside_reads("cat ../../x", ws) == ["/w/ws/../../x"]
    assert "/w/ws/sub/../../x" in _bash_outside_reads(
        "cd sub && cat ../../x", ws)
    # Without a starting directory relative paths stay uninspected.
    assert _bash_outside_reads("cat ../../x") == []


@pytest.mark.parametrize("cmd,expected", [
    ("cat $HOME/.bashrc", str(Path.home() / ".bashrc")),
    ("cat /no-such-dir-x/*.conf", "/no-such-dir-x"),
    ("wc -l < /data/x", "/data/x"),
    ("python ana.py /data/run.out", "/data/run.out"),
    ("cp /data/a .", "/data/a"),
    ("git -C /other/repo log", "/other/repo"),
    ("python x.py --input=/data/y", "/data/y"),
    ("dd if=/data/z of=y", "/data/z"),
])
def test_every_program_that_names_a_path_reads_it(cmd, expected):
    assert expected in _bash_outside_reads(cmd, "/w/ws")


@pytest.mark.parametrize("cmd", [
    "echo /etc/passwd", "python x.py > /out/log", "cat /proc/cpuinfo",
    "nproc", "/usr/bin/env python3 run.py",
    "ls /usr/lib", "wc -l /data/x",
])
def test_what_reads_nothing_outside_is_not_asked(cmd):
    assert [t for t in _bash_outside_reads(cmd, "/w/ws")
            if not t.startswith("/w/ws")] == []


def test_a_link_out_of_the_workspace_is_asked_where_it_points(tmp_path):
    ex, perms, ws, outside = _setup()
    perms.mode = "acceptEdits"   # bypass reads outside: bypass_scope
    (outside / "far.txt").write_text("FAR\n")
    (Path(perms.workspace) / "link").symlink_to(outside / "far.txt")
    out = json.loads(ex.execute("bash", {"command": "cat link"}, perms))
    assert "FAR" not in json.dumps(out)
    assert "error" in out


def test_quotes_and_nested_shells_are_read_as_the_shell_reads_them():
    from delfin.agent.api_client import _shell_segments
    # A ';' inside quotes does not end the command.
    assert _shell_segments('sh -c "echo x; exit 1"') == ['sh -c "echo x; exit 1"']
    assert _shell_segments("make 2>&1 | tail -3") == ["make 2>&1 ", " tail -3"]
    # No stray quote becomes part of a path.
    assert _bash_outside_reads(
        'GIT_SSH_COMMAND="ssh -F /dev/null" sh -c "echo x >&2; exit 128"',
        "/w/ws") == []
    # The command line inside sh -c / bash -c is judged too.
    assert _bash_outside_reads('bash -c "cat /etc/passwd"', "/w/ws") == ["/etc/passwd"]
    assert "/data/x" in _bash_outside_reads('sh -c "cd /data && cat x"', "/w/ws")


def test_tmp_is_not_a_way_around_the_read_question():
    """read_file asks for /tmp; the shell must too (CI caught the gap)."""
    assert _bash_outside_reads("cat /tmp/x", "/w/ws") == ["/tmp/x"]
