"""The remote ``python3 -c`` command is built once, byte-identically.

``delfin/remote_archive.py`` built the ``"python3 -c " + shlex.quote(script)
+ args`` command by hand in twelve functions, and most remote scripts repeated
the root-containment preamble.  A quoting slip in any one copy is a remote
command injection; a slip in one copy and not the others is exactly what the
family invites.  These tests pin, for every public caller, the exact command
text handed to ``_run_ssh_command`` (as a sha256 of the full string, measured
on the pre-deduplication tree) and the argv the remote shell will re-parse it
into, so a merge into one builder cannot change one byte.

The transport is the only fake: ``_run_ssh_command`` is replaced with a
capture, as the shipped tests already do.
"""

from __future__ import annotations

import hashlib
import json
import shlex

import pytest

from delfin import remote_archive

ROOT = "/remote/root"
HOST = "remote.invalid"
USER = "nobody"
PORT = 22

# Arguments that must survive shell quoting untouched: space, single quote,
# dollar, backticks, non-ASCII (EDGE); an embedded newline (MULTI); a leading
# dash (DASH); and the empty string.
EDGE = "sp ace'sq$dollar`tick`\u00fcber"
DASH = "-dash-first"
MULTI = "l1\nl2"

# sha256 of the exact remote_command string, measured on the untouched tree
# (branch base = origin/main 20a09bf1f) with scratch/gen_golden.py.
GOLDEN = {
    "build_remote_list_command.dash": "5b23e456de3c1595cdde26fff2c8ab1a0e78872b124154a0e2e06af6979a723c",
    "build_remote_list_command.edge": "1901d38a91f9df1185912da1c300ef3cf41a26f7cca87839d4328b557a0f16f4",
    "build_remote_list_command.empty": "0657b9a7559eceae21b3bde7294b717b884622e3bf7ae248e8b51dfa00e8334a",
    "build_remote_text_preview_command.dash": "b8a5c6d03427ad2d7b18f66540268cb893da5ca994c6a4dc9c69321750ce6fba",
    "build_remote_text_preview_command.edge": "6fdec8da52820a517d115bc8ea7295dae113f26adfca4be0d1ba011a5e0ff9db",
    "build_remote_text_preview_command.empty": "ada7861b3c3ed618d80d67ea7649df42cba0f35be61ec12d934a42a8e3069b4f",
    "line_col_from_remote_file_offset.edge": "3effb5fb7b770443521e36f142d8a5129008af6e1a587d9221fc44346d2d7ba1",
    "list_remote_entries.edge": "2673d0199bb2702ba1b287ab4ff1280df0501afbf90d8d1c40d7bc8029e2cf40",
    "list_remote_entries.empty": "0657b9a7559eceae21b3bde7294b717b884622e3bf7ae248e8b51dfa00e8334a",
    "list_remote_folder_files.dash": "63a5358dbc749d49ddb23da6d9b205195469ac7736b2ede32794e723deb61126",
    "list_remote_folder_files.edge": "5a3fb6dfa0887a9aae5015030b9aae7577ee8049d3a64eb1d5da52a78396c223",
    "read_remote_text_chunk.edge": "63d9eb525f3bb28b41f382237145b7ff9cb16782d3800ffab2c7e245ef2de600",
    "read_remote_text_preview.edge": "e20e4440098137d9cfe3bf196ef624abc91b663be30916214f890dc9e88353cf",
    "remote_copy.edge": "9132e9928a812b13bc8749955645afb6eace46d84694eca578bf024a68fc7792",
    "remote_delete.edge": "861e290c316a97c2b3c985d46900c9ee9a65f13bc2fc61513af3b9db7552ca1d",
    "remote_duplicate.dash": "595928a4f0f8c67e1f9b7b3e4ae71e68288230d52808c98fdedf39b7fc7ac0b3",
    "remote_duplicate.edge": "bcaa3fbf91865cde8c0353d5988740ac3e2f66af9011d9213853ddb0a1e4df89",
    "remote_mkdir.dash": "b345dcfb086d52633fee0914a7c840c06c3d038d9e945dfcc9f280c0dca884d0",
    "remote_mkdir.edge": "e4de9dca83e3f639ebec0936368c424e45310eca6808523f110b422bbe78f978",
    "remote_move.edge": "bf6365a9a80779e0a40bf8ef979cfa939c056b9a6d7517329fb0dcb0f2bb89de",
    "remote_rename.edge": "ecc956b78032b819854e8a80677f9119dac2c27cc8c5004db5ae10b32b99e625",
    "search_remote_file.dash": "ac70191d1943054bec233ab4cc8c74de387ca60a7015aa65c9ac66f9a17f796c",
    "search_remote_file.edge": "e7aba9e8d132e9c7c62e8c225cfe1ddac59b3a3fbf20d6ac4eababf155819547",
    "write_remote_text_file.dash": "76835414cc531a318ea825bf7eaf3e31d6a1272016c114526c59477868eef607",
    "write_remote_text_file.edge": "782a9c9c5a4887402ab9a42b8cf7fba5d9ccecdfe44cf2964df2681015d36f5d",
}

_LIST_JSON = '{"root_path":"/remote/root","relative_path":"","entries":[]}'
_PREV_JSON = '{"text":"hi","size":2,"truncated":false}'


@pytest.fixture
def ssh(monkeypatch):
    """Capture of _run_ssh_command; canned stdout is set per call."""

    class Capture:
        def __init__(self):
            self.commands = []
            self.stdout = _LIST_JSON

        def run(self, host, user, port, command):
            self.commands.append(command)
            return self.stdout

    cap = Capture()
    monkeypatch.setattr(remote_archive, "_run_ssh_command", cap.run)
    return cap


def _digest(command: str) -> str:
    return hashlib.sha256(command.encode("utf-8")).hexdigest()


# ---------------------------------------------------------------- command text

def _call(ssh, stdout, fn, *args, **kwargs):
    ssh.stdout = stdout
    before = len(ssh.commands)
    result = fn(*args, **kwargs)
    assert len(ssh.commands) == before + 1
    return ssh.commands[-1], result


def test_build_remote_list_command_bytes(ssh):
    for key, cmd in (
        ("edge", remote_archive.build_remote_list_command(ROOT, EDGE, "date_desc")),
        ("dash", remote_archive.build_remote_list_command(ROOT, DASH, "name")),
        ("empty", remote_archive.build_remote_list_command(ROOT, "", "name")),
    ):
        assert cmd.startswith("python3 -c ")
        assert _digest(cmd) == GOLDEN[f"build_remote_list_command.{key}"]


def test_build_remote_text_preview_command_bytes(ssh):
    for key, cmd in (
        ("edge", remote_archive.build_remote_text_preview_command(ROOT, EDGE, max_bytes=99)),
        ("dash", remote_archive.build_remote_text_preview_command(ROOT, DASH)),
        ("empty", remote_archive.build_remote_text_preview_command(ROOT, "")),
    ):
        assert cmd.startswith("python3 -c ")
        assert _digest(cmd) == GOLDEN[f"build_remote_text_preview_command.{key}"]


def test_list_remote_entries_bytes(ssh):
    cmd, payload = _call(
        ssh, '{"root_path":"/remote/root","relative_path":"x","entries":[]}',
        remote_archive.list_remote_entries, HOST, USER, ROOT, PORT, EDGE,
        sort_mode="date_asc")
    assert _digest(cmd) == GOLDEN["list_remote_entries.edge"]
    assert payload["relative_path"] == "x"
    cmd, _ = _call(ssh, _LIST_JSON, remote_archive.list_remote_entries,
                   HOST, USER, ROOT, PORT, "")
    assert _digest(cmd) == GOLDEN["list_remote_entries.empty"]


def test_read_remote_text_preview_bytes(ssh):
    cmd, payload = _call(ssh, _PREV_JSON, remote_archive.read_remote_text_preview,
                         HOST, USER, ROOT, PORT, EDGE)
    assert _digest(cmd) == GOLDEN["read_remote_text_preview.edge"]
    assert payload == {"text": "hi", "size": 2, "truncated": False}


def test_write_remote_text_file_bytes(ssh):
    cmd, ret = _call(ssh, "/remote/root/f\n", remote_archive.write_remote_text_file,
                     HOST, USER, ROOT, PORT, EDGE, "content \u00e4\n")
    assert _digest(cmd) == GOLDEN["write_remote_text_file.edge"]
    assert ret == "/remote/root/f"
    cmd, ret = _call(ssh, "/remote/root/-dash-first\n",
                     remote_archive.write_remote_text_file,
                     HOST, USER, ROOT, PORT, DASH, "")
    assert _digest(cmd) == GOLDEN["write_remote_text_file.dash"]


def test_read_remote_text_chunk_bytes(ssh):
    cmd, payload = _call(
        ssh, '{"text":"t","data_b64":"","size":9,"chunk_start":5,"chunk_end":5}',
        remote_archive.read_remote_text_chunk, HOST, USER, ROOT, PORT, EDGE,
        start_byte=5, chunk_bytes=100)
    assert _digest(cmd) == GOLDEN["read_remote_text_chunk.edge"]
    assert payload["chunk_start"] == 5


def test_search_remote_file_bytes(ssh):
    cmd, spans = _call(ssh, "[[0, 3]]", remote_archive.search_remote_file,
                       HOST, USER, ROOT, PORT, EDGE, MULTI, max_matches=7)
    assert _digest(cmd) == GOLDEN["search_remote_file.edge"]
    assert spans == [(0, 3)]
    cmd, spans = _call(ssh, "[]", remote_archive.search_remote_file,
                       HOST, USER, ROOT, PORT, DASH, EDGE)
    assert _digest(cmd) == GOLDEN["search_remote_file.dash"]
    assert spans == []


def test_search_remote_file_empty_query_never_touches_ssh(ssh):
    assert remote_archive.search_remote_file(HOST, USER, ROOT, PORT, EDGE, "") == []
    assert ssh.commands == []


def test_line_col_from_remote_file_offset_bytes(ssh):
    cmd, pos = _call(ssh, '{"line":3,"col":5}',
                     remote_archive.line_col_from_remote_file_offset,
                     HOST, USER, ROOT, PORT, EDGE, 42, chunk_bytes=8)
    assert _digest(cmd) == GOLDEN["line_col_from_remote_file_offset.edge"]
    assert pos == (3, 5)


def test_list_remote_folder_files_bytes(ssh):
    cmd, rows = _call(
        ssh, "[]", remote_archive.list_remote_folder_files,
        HOST, USER, ROOT, PORT, EDGE, MULTI, recursive=True,
        max_content_bytes=123, folder_relative_paths=[EDGE, DASH],
        include_current=True)
    assert _digest(cmd) == GOLDEN["list_remote_folder_files.edge"]
    assert rows == []
    cmd, rows = _call(ssh, "[]", remote_archive.list_remote_folder_files,
                      HOST, USER, ROOT, PORT, "", DASH)
    assert _digest(cmd) == GOLDEN["list_remote_folder_files.dash"]


def test_remote_mkdir_bytes(ssh):
    cmd, ret = _call(ssh, "OK\n", remote_archive.remote_mkdir,
                     HOST, USER, ROOT, PORT, EDGE, MULTI)
    assert _digest(cmd) == GOLDEN["remote_mkdir.edge"]
    assert ret is None
    cmd, ret = _call(ssh, "OK\n", remote_archive.remote_mkdir,
                     HOST, USER, ROOT, PORT, "", DASH)
    assert _digest(cmd) == GOLDEN["remote_mkdir.dash"]
    assert ret is None


def test_remote_rename_bytes(ssh):
    cmd, ret = _call(ssh, "OK\n", remote_archive.remote_rename,
                     HOST, USER, ROOT, PORT, EDGE, MULTI)
    assert _digest(cmd) == GOLDEN["remote_rename.edge"]
    assert ret is None


def test_remote_duplicate_bytes(ssh):
    cmd, ret = _call(ssh, "job_copy\n", remote_archive.remote_duplicate,
                     HOST, USER, ROOT, PORT, EDGE)
    assert _digest(cmd) == GOLDEN["remote_duplicate.edge"]
    assert ret == "job_copy"
    cmd, ret = _call(ssh, "job_copy2\n", remote_archive.remote_duplicate,
                     HOST, USER, ROOT, PORT, DASH)
    assert _digest(cmd) == GOLDEN["remote_duplicate.dash"]
    assert ret == "job_copy2"


def test_remote_copy_and_move_bytes(ssh):
    cmd, ret = _call(ssh, '{"done":[],"errors":[]}', remote_archive.remote_copy,
                     HOST, USER, ROOT, PORT, [EDGE, DASH], EDGE)
    assert _digest(cmd) == GOLDEN["remote_copy.edge"]
    assert ret == {"done": [], "errors": []}
    cmd, ret = _call(ssh, '{"done":["x"],"errors":[]}', remote_archive.remote_move,
                     HOST, USER, ROOT, PORT, [EDGE], "")
    assert _digest(cmd) == GOLDEN["remote_move.edge"]
    assert ret == {"done": ["x"], "errors": []}


def test_remote_delete_bytes(ssh):
    cmd, ret = _call(ssh, '{"deleted":[],"errors":[]}',
                     remote_archive.remote_delete, HOST, USER, ROOT, PORT,
                     [EDGE, DASH])
    assert _digest(cmd) == GOLDEN["remote_delete.edge"]
    assert ret == {"deleted": [], "errors": []}


# ------------------------------------------------------- quoting round-trip

@pytest.mark.parametrize("relative", [EDGE, DASH, ""])
def test_the_shell_reparses_the_arguments_untouched(relative):
    """What the remote python receives is exactly what the caller passed.

    shlex.split models the remote shell's word-splitting: if quoting were
    wrong for any of these values, the argv below would not match.
    """
    cmd = remote_archive.build_remote_list_command(ROOT, relative, "name")
    argv = shlex.split(cmd)
    assert argv[0] == "python3"
    assert argv[1] == "-c"
    # argv[2] is the script; the values after it are the arguments.
    assert argv[3:] == [ROOT, relative, "name"]


# ------------------------------------------------- validation before any SSH

def test_invalid_folder_names_raise_before_any_ssh_call(ssh):
    with pytest.raises(ValueError):
        remote_archive.remote_mkdir(HOST, USER, ROOT, PORT, "", "sub/dir")
    with pytest.raises(ValueError):
        remote_archive.remote_mkdir(HOST, USER, ROOT, PORT, "", "")
    with pytest.raises(ValueError):
        remote_archive.remote_mkdir(HOST, USER, ROOT, PORT, "", "nul\x00name")
    with pytest.raises(ValueError):
        remote_archive.remote_rename(HOST, USER, ROOT, PORT, "job1", "a/b")
    with pytest.raises(ValueError):
        remote_archive.remote_rename(HOST, USER, ROOT, PORT, "", "name")
    assert ssh.commands == []


def test_escape_and_root_paths_raise_before_any_ssh_call(ssh):
    with pytest.raises(ValueError):
        remote_archive.list_remote_entries(HOST, USER, ROOT, PORT, "../elsewhere")
    with pytest.raises(ValueError):
        remote_archive.write_remote_text_file(HOST, USER, ROOT, PORT, "", "x")
    with pytest.raises(ValueError):
        remote_archive.remote_delete(HOST, USER, ROOT, PORT, [])
    with pytest.raises(ValueError):
        remote_archive.remote_delete(HOST, USER, ROOT, PORT, [""])
    with pytest.raises(ValueError):
        remote_archive.remote_copy(HOST, USER, ROOT, PORT, [])
    with pytest.raises(ValueError):
        remote_archive.remote_copy(HOST, USER, ROOT, PORT, [""])
    assert ssh.commands == []


def test_invalid_sort_mode_raises_before_any_ssh_call(ssh):
    with pytest.raises(ValueError):
        remote_archive.build_remote_list_command(ROOT, "", "sideways")
    assert ssh.commands == []


# ------------------------------------------------------- the single builder

_ALL_CALLERS = (
    ("build_remote_list_command", lambda: remote_archive.build_remote_list_command(ROOT, EDGE)),
    ("build_remote_text_preview_command", lambda: remote_archive.build_remote_text_preview_command(ROOT, EDGE)),
    ("list_remote_entries", lambda: remote_archive.list_remote_entries(HOST, USER, ROOT, PORT, EDGE)),
    ("read_remote_text_preview", lambda: remote_archive.read_remote_text_preview(HOST, USER, ROOT, PORT, EDGE)),
    ("write_remote_text_file", lambda: remote_archive.write_remote_text_file(HOST, USER, ROOT, PORT, EDGE, "x")),
    ("read_remote_text_chunk", lambda: remote_archive.read_remote_text_chunk(HOST, USER, ROOT, PORT, EDGE)),
    ("search_remote_file", lambda: remote_archive.search_remote_file(HOST, USER, ROOT, PORT, EDGE, EDGE)),
    ("line_col_from_remote_file_offset", lambda: remote_archive.line_col_from_remote_file_offset(HOST, USER, ROOT, PORT, EDGE, 1)),
    ("list_remote_folder_files", lambda: remote_archive.list_remote_folder_files(HOST, USER, ROOT, PORT, EDGE, "*.out")),
    ("remote_mkdir", lambda: remote_archive.remote_mkdir(HOST, USER, ROOT, PORT, "", "new")),
    ("remote_rename", lambda: remote_archive.remote_rename(HOST, USER, ROOT, PORT, EDGE, "new")),
    ("remote_duplicate", lambda: remote_archive.remote_duplicate(HOST, USER, ROOT, PORT, EDGE)),
    ("remote_copy", lambda: remote_archive.remote_copy(HOST, USER, ROOT, PORT, [EDGE])),
    ("remote_move", lambda: remote_archive.remote_move(HOST, USER, ROOT, PORT, [EDGE])),
    ("remote_delete", lambda: remote_archive.remote_delete(HOST, USER, ROOT, PORT, [EDGE])),
)
_JSON_STDOUTS = ('{"root_path":"/remote/root","relative_path":"x","entries":[]}',
                 '{"text":"t","data_b64":"","size":1,"chunk_start":0,"chunk_end":1}',
                 '{"line":1,"col":1}', "[]", "[[0, 1]]", "{}", "OK\n")


def test_every_public_caller_builds_through_the_single_keeper(monkeypatch, ssh):
    """One builder in the module: patch it, and every caller's command changes.

    Red on origin/main: there is no ``_remote_python_command`` there — each
    of the thirteen functions assembles the ``python3 -c`` string in its own
    body, so patching a single point changes none of them.
    """
    keeper = getattr(remote_archive, "_remote_python_command", None)
    assert keeper is not None, (
        "delfin/remote_archive.py builds the remote python3 -c command by "
        "hand in every caller; the single keeper _remote_python_command "
        "does not exist, so no one point controls all thirteen command "
        "strings."
    )
    seen_scripts = []

    def keeper_stub(script, *args):
        seen_scripts.append(script)
        return "SENTINEL-COMMAND"

    monkeypatch.setattr(remote_archive, "_remote_python_command", keeper_stub)
    for name, call in _ALL_CALLERS:
        ssh.stdout = next(_cycle(_JSON_STDOUTS))
        before = len(ssh.commands)
        try:
            ret = call()
        except (json.JSONDecodeError, ValueError):
            ret = None
        # A pure builder RETURNS the command; a runner hands it to the
        # (captured) transport. Either way the sentinel must come back from
        # the keeper, never from a hand-built string in the caller's body.
        routed = ret == "SENTINEL-COMMAND" or (
            len(ssh.commands) > before
            and ssh.commands[-1] == "SENTINEL-COMMAND"
        )
        assert routed, (
            f"{name} does not route its command through "
            f"_remote_python_command"
        )
    assert len(seen_scripts) == len(_ALL_CALLERS)


def _cycle(values):
    i = 0
    while True:
        yield values[i % len(values)]
        i += 1
