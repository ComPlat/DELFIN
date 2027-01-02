"""The remote ``python3 -c`` command is built by one keeper, byte-identically.

``delfin/remote_archive.py`` built the ``"python3 -c " + shlex.quote(script)
+ args`` command by hand in twelve functions.  A quoting slip in one copy is a
remote command injection; a containment slip in one remote script writes
outside the archive root.  These tests pin, for every public caller, the exact
command text handed to ``_run_ssh_command`` (sha256 of the full string,
measured on the untouched base tree), the argv the remote shell re-parses it
into, the returned value, and the validation errors that must happen before
any SSH call.  A single delegation test names the keeper
``_remote_python_command``; it is RED on the base tree because every caller
still carries its own builder body.
"""

from __future__ import annotations

import hashlib
import json
import shlex
import subprocess

import pytest

from delfin import remote_archive

ROOT = "/remote/root"
ROOT_EDGE = "/remote/ro ot'sq$`\u00fcber"
HOST = "remote.invalid"
USER = "nobody"
PORT = 22
EDGE = "sp ace'sq$dollar`tick`\u00fcber"
DASH = "-dash-first"
MULTI = "first\nsecond"

# sha256 of the exact command string each public caller produces, measured on
# the untouched origin/main tree with scratch/gen_remote_cmds.py.
GOLDEN = {
    "chunk.dash": "13e315b4fc9f03695debe631f3c2f5c649c66e81ef07b2d69a67b0f55a732d53",
    "chunk.edge": "63d9eb525f3bb28b41f382237145b7ff9cb16782d3800ffab2c7e245ef2de600",
    "copy.edge": "9132e9928a812b13bc8749955645afb6eace46d84694eca578bf024a68fc7792",
    "copy.empty_target": "cc1be4b3d2734030ee3f467cb451a2c7ecfc4ccaf532ae6db54f82aa5d91bea3",
    "delete.edge": "861e290c316a97c2b3c985d46900c9ee9a65f13bc2fc61513af3b9db7552ca1d",
    "duplicate.dash": "595928a4f0f8c67e1f9b7b3e4ae71e68288230d52808c98fdedf39b7fc7ac0b3",
    "duplicate.edge": "bcaa3fbf91865cde8c0353d5988740ac3e2f66af9011d9213853ddb0a1e4df89",
    "entries.dash": "5b23e456de3c1595cdde26fff2c8ab1a0e78872b124154a0e2e06af6979a723c",
    "entries.edge": "2673d0199bb2702ba1b287ab4ff1280df0501afbf90d8d1c40d7bc8029e2cf40",
    "entries.empty": "0657b9a7559eceae21b3bde7294b717b884622e3bf7ae248e8b51dfa00e8334a",
    "entries.root_edge": "5e32ecfd5bcff312ec534c3e6b45937ab256b182f19c97e61b824c38d63ee757",
    "folder_files.dash": "742192ef38e4b9b89cdec1c45a6ab1a6d118af6a7b394805ca905118dc394bcc",
    "folder_files.edge": "5ea3b0002ef9cb49ebbf56d2a202d93826343315fd30a804e86e0d0bb7c73a98",
    "line_col.dash": "ae94e5ac9b5301e6e9ca575d9a0d5839e7e5583aab57232631b5126f845bbc73",
    "line_col.edge": "6bfaa675bc3aca8dd6266f46c8e20ec439102de7aa575bf39e6bf49fd5cdba8a",
    "list.dash": "5b23e456de3c1595cdde26fff2c8ab1a0e78872b124154a0e2e06af6979a723c",
    "list.edge": "1901d38a91f9df1185912da1c300ef3cf41a26f7cca87839d4328b557a0f16f4",
    "list.empty": "0657b9a7559eceae21b3bde7294b717b884622e3bf7ae248e8b51dfa00e8334a",
    "list.root_edge": "56f5ec5f4274f42fed47f881c3d8c8e1602c14099ae8eb0175e5b10452ded73e",
    "mkdir.dash": "b345dcfb086d52633fee0914a7c840c06c3d038d9e945dfcc9f280c0dca884d0",
    "mkdir.edge": "0101aa5e2877e6b26c5f14ecfa9d47854128a0a9d09d3a7e0004afacc131b517",
    "mkdir.name_edge": "d033bb0bf0d6842c44bcc9b7b998cf4172656251b862c02ff464a8f0d88d1512",
    "move.edge": "8467baf00a5c4d7d2e1349e5b2e09d7927a7ea78df49f414302f23bdff6900bf",
    "move.empty_target": "fadaac1fc1a5dc3c6b9a24fabb44ce545d2d542d26c3c4b225b1102ebbd15c72",
    "preview.dash": "b8a5c6d03427ad2d7b18f66540268cb893da5ca994c6a4dc9c69321750ce6fba",
    "preview.edge": "6fdec8da52820a517d115bc8ea7295dae113f26adfca4be0d1ba011a5e0ff9db",
    "preview.empty": "ada7861b3c3ed618d80d67ea7649df42cba0f35be61ec12d934a42a8e3069b4f",
    "preview.root_edge": "9e77f0a58dea1d89174ec1cf16c9389194fa1d3625d501e2a1b82095a8f1e55d",
    "preview_read.edge": "e20e4440098137d9cfe3bf196ef624abc91b663be30916214f890dc9e88353cf",
    "preview_read.empty": "ada7861b3c3ed618d80d67ea7649df42cba0f35be61ec12d934a42a8e3069b4f",
    "rename.dash": "104c83c15b1a38d266c59dca4215a71b4d419142ce90ce88b277ecb86400392b",
    "rename.edge": "7c5ccda5f84200a5eb0c2db26e31db9c30ba3dc2a89985b7c016ff12c284a7e1",
    "rename.name_edge": "74ac5b3cad81efc0250b4983b79376424ae553e66b321e48f51b4864e3ff70b9",
    "search.dash": "ac70191d1943054bec233ab4cc8c74de387ca60a7015aa65c9ac66f9a17f796c",
    "search.edge": "3e835875acb262fe6877479755b1e6172b0e802c0e50a12d24711381975e9858",
    "write.dash": "76835414cc531a318ea825bf7eaf3e31d6a1272016c114526c59477868eef607",
    "write.edge": "412f92114eaad60d6829eafa547332d715c97308cf013cdbabfd2b57e8319ea1",
}

ENTRY_JSON = '{"root_path":"/remote/root","relative_path":"x","entries":[]}'
PREVIEW_JSON = '{"text":"hi","size":2,"truncated":false}'
CHUNK_JSON = '{"text":"t","data_b64":"","size":9,"chunk_start":5,"chunk_end":5}'
LINE_JSON = '{"line":3,"col":5}'
FILES_JSON = '[{"folder_name":"f","relative_path":"f/a.out","content":"x","truncated":false}]'
COPY_JSON = '{"done":["a"],"errors":[]}'
DELETE_JSON = '{"deleted":["a"],"errors":[]}'


def _builder_cases():
    return {
        "list.edge": (lambda: remote_archive.build_remote_list_command(ROOT, EDGE, sort_mode="date_desc"), None),
        "list.dash": (lambda: remote_archive.build_remote_list_command(ROOT, DASH, sort_mode="name"), None),
        "list.empty": (lambda: remote_archive.build_remote_list_command(ROOT, "", sort_mode="name"), None),
        "list.root_edge": (lambda: remote_archive.build_remote_list_command(ROOT_EDGE, "", sort_mode="date_asc"), None),
        "preview.edge": (lambda: remote_archive.build_remote_text_preview_command(ROOT, EDGE, max_bytes=99), None),
        "preview.dash": (lambda: remote_archive.build_remote_text_preview_command(ROOT, DASH), None),
        "preview.empty": (lambda: remote_archive.build_remote_text_preview_command(ROOT, ""), None),
        "preview.root_edge": (lambda: remote_archive.build_remote_text_preview_command(ROOT_EDGE, EDGE, max_bytes=7), None),
    }


def _runner_cases():
    return {
        "entries.edge": (lambda: remote_archive.list_remote_entries(HOST, USER, ROOT, PORT, EDGE, sort_mode="date_asc"), ENTRY_JSON, {"root_path": "/remote/root", "relative_path": "x", "entries": []}),
        "entries.empty": (lambda: remote_archive.list_remote_entries(HOST, USER, ROOT, PORT, ""), ENTRY_JSON, {"root_path": "/remote/root", "relative_path": "x", "entries": []}),
        "entries.dash": (lambda: remote_archive.list_remote_entries(HOST, USER, ROOT, PORT, DASH), ENTRY_JSON, {"root_path": "/remote/root", "relative_path": "x", "entries": []}),
        "entries.root_edge": (lambda: remote_archive.list_remote_entries(HOST, USER, ROOT_EDGE, PORT, ""), ENTRY_JSON, {"root_path": "/remote/root", "relative_path": "x", "entries": []}),
        "preview_read.edge": (lambda: remote_archive.read_remote_text_preview(HOST, USER, ROOT, PORT, EDGE), PREVIEW_JSON, {"text": "hi", "size": 2, "truncated": False}),
        "preview_read.empty": (lambda: remote_archive.read_remote_text_preview(HOST, USER, ROOT, PORT, ""), PREVIEW_JSON, {"text": "hi", "size": 2, "truncated": False}),
        "write.edge": (lambda: remote_archive.write_remote_text_file(HOST, USER, ROOT, PORT, EDGE, "content \u00e4\nline2"), "/remote/root/written\n", "/remote/root/written"),
        "write.dash": (lambda: remote_archive.write_remote_text_file(HOST, USER, ROOT, PORT, DASH, ""), "/remote/root/-dash-first\n", "/remote/root/-dash-first"),
        "chunk.edge": (lambda: remote_archive.read_remote_text_chunk(HOST, USER, ROOT, PORT, EDGE, start_byte=5, chunk_bytes=100), CHUNK_JSON, {"text": "t", "data_b64": "", "size": 9, "chunk_start": 5, "chunk_end": 5}),
        "chunk.dash": (lambda: remote_archive.read_remote_text_chunk(HOST, USER, ROOT, PORT, DASH, start_byte=-3, chunk_bytes=1), CHUNK_JSON, {"text": "t", "data_b64": "", "size": 9, "chunk_start": 5, "chunk_end": 5}),
        "search.edge": (lambda: remote_archive.search_remote_file(HOST, USER, ROOT, PORT, EDGE, MULTI, max_matches=7), "[[0, 3], [5, 8]]", [(0, 3), (5, 8)]),
        "search.dash": (lambda: remote_archive.search_remote_file(HOST, USER, ROOT, PORT, DASH, EDGE), "[]", []),
        "line_col.edge": (lambda: remote_archive.line_col_from_remote_file_offset(HOST, USER, ROOT, PORT, EDGE, 42, chunk_bytes=8), LINE_JSON, (3, 5)),
        "line_col.dash": (lambda: remote_archive.line_col_from_remote_file_offset(HOST, USER, ROOT, PORT, DASH, -1, chunk_bytes=7), LINE_JSON, (3, 5)),
        "folder_files.edge": (lambda: remote_archive.list_remote_folder_files(HOST, USER, ROOT, PORT, EDGE, MULTI, recursive=True, max_content_bytes=123, folder_relative_paths=[EDGE, DASH], include_current=True), FILES_JSON, [{"folder_name": "f", "relative_path": "f/a.out", "content": "x", "truncated": False}]),
        "folder_files.dash": (lambda: remote_archive.list_remote_folder_files(HOST, USER, ROOT, PORT, "", DASH, recursive=False, max_content_bytes=5, folder_relative_paths=None, include_current=False), FILES_JSON, [{"folder_name": "f", "relative_path": "f/a.out", "content": "x", "truncated": False}]),
        "mkdir.edge": (lambda: remote_archive.remote_mkdir(HOST, USER, ROOT, PORT, EDGE, MULTI), "OK\n", None),
        "mkdir.dash": (lambda: remote_archive.remote_mkdir(HOST, USER, ROOT, PORT, "", DASH), "OK\n", None),
        "mkdir.name_edge": (lambda: remote_archive.remote_mkdir(HOST, USER, ROOT, PORT, "", EDGE), "OK\n", None),
        "rename.edge": (lambda: remote_archive.remote_rename(HOST, USER, ROOT, PORT, EDGE, MULTI), "OK\n", None),
        "rename.dash": (lambda: remote_archive.remote_rename(HOST, USER, ROOT, PORT, DASH, EDGE), "OK\n", None),
        "rename.name_edge": (lambda: remote_archive.remote_rename(HOST, USER, ROOT, PORT, EDGE, EDGE), "OK\n", None),
        "duplicate.edge": (lambda: remote_archive.remote_duplicate(HOST, USER, ROOT, PORT, EDGE), "job_copy\n", "job_copy"),
        "duplicate.dash": (lambda: remote_archive.remote_duplicate(HOST, USER, ROOT, PORT, DASH), "job_copy2\n", "job_copy2"),
        "copy.edge": (lambda: remote_archive.remote_copy(HOST, USER, ROOT, PORT, [EDGE, DASH], EDGE), COPY_JSON, {"done": ["a"], "errors": []}),
        "copy.empty_target": (lambda: remote_archive.remote_copy(HOST, USER, ROOT, PORT, [EDGE], ""), COPY_JSON, {"done": ["a"], "errors": []}),
        "move.edge": (lambda: remote_archive.remote_move(HOST, USER, ROOT, PORT, [EDGE], EDGE), COPY_JSON, {"done": ["a"], "errors": []}),
        "move.empty_target": (lambda: remote_archive.remote_move(HOST, USER, ROOT, PORT, [DASH], ""), COPY_JSON, {"done": ["a"], "errors": []}),
        "delete.edge": (lambda: remote_archive.remote_delete(HOST, USER, ROOT, PORT, [EDGE, DASH]), DELETE_JSON, {"deleted": ["a"], "errors": []}),
    }


def _sha(text):
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


@pytest.mark.parametrize("name", sorted(GOLDEN))
def test_public_caller_command_is_byte_identical(monkeypatch, name):
    """Each public caller produces the exact command measured on main."""
    calls = []
    current = [""]

    def fake_ssh(host, user, port, remote_command):
        calls.append((host, user, port, remote_command))
        return current[0]

    monkeypatch.setattr(remote_archive, "_run_ssh_command", fake_ssh)
    builders = _builder_cases()
    if name in builders:
        call, _ = builders[name]
        command = call()
        assert calls == [], f"{name} built a command but also ran SSH"
    else:
        call, stdout, _ = _runner_cases()[name]
        current[0] = stdout
        call()
        assert len(calls) == 1, f"{name} must run exactly one SSH command, got {len(calls)}"
        command = calls[0][3]
    assert _sha(command) == GOLDEN[name], (
        f"{name} changed the remote command string; expected sha256 {GOLDEN[name]}"
    )
    argv = shlex.split(command)
    assert argv[:2] == ["python3", "-c"]
    assert argv[2]


def test_public_callers_return_their_exact_measured_values(monkeypatch):
    """Every public caller keeps its return value with the pinned stdout."""
    calls = []
    current = [""]

    def fake_ssh(host, user, port, remote_command):
        calls.append(remote_command)
        return current[0]

    monkeypatch.setattr(remote_archive, "_run_ssh_command", fake_ssh)
    for name, (call, stdout, expected) in _runner_cases().items():
        calls.clear()
        current[0] = stdout
        assert call() == expected, f"{name} changed its returned value"


def test_edge_arguments_round_trip_through_the_remote_shell(monkeypatch):
    """Spaces, quotes, $, backticks, newline, leading dash and non-ASCII survive."""
    calls = []
    current = ["OK\n"]

    def fake_ssh(host, user, port, remote_command):
        calls.append(remote_command)
        return current[0]

    monkeypatch.setattr(remote_archive, "_run_ssh_command", fake_ssh)

    edge_cmd = remote_archive.build_remote_list_command(ROOT_EDGE, EDGE, sort_mode="date_desc")
    assert shlex.split(edge_cmd)[3:] == [ROOT_EDGE, EDGE, "date_desc"]

    remote_archive.remote_mkdir(HOST, USER, ROOT, PORT, EDGE, MULTI)
    assert shlex.split(calls[-1])[3:] == [ROOT, EDGE, MULTI]

    current[0] = COPY_JSON
    remote_archive.remote_copy(HOST, USER, ROOT, PORT, [EDGE, DASH], EDGE)
    assert shlex.split(calls[-1])[3:] == [ROOT, json.dumps([EDGE, DASH]), EDGE, "copy"]

    current[0] = DELETE_JSON
    remote_archive.remote_delete(HOST, USER, ROOT, PORT, [EDGE, DASH])
    assert shlex.split(calls[-1])[3:] == [ROOT, json.dumps([EDGE, DASH])]

    current[0] = "[]"
    remote_archive.search_remote_file(HOST, USER, ROOT, PORT, DASH, MULTI, max_matches=7)
    assert shlex.split(calls[-1])[3:] == [ROOT, DASH, MULTI, "7"]

@pytest.mark.parametrize(
    "function,args,message",
    [
        (remote_archive.remote_mkdir, (EDGE, "/"), "Invalid folder name."),
        (remote_archive.remote_mkdir, (EDGE, "a/b"), "Invalid folder name."),
        (remote_archive.remote_mkdir, (EDGE, "a\x00b"), "Invalid folder name."),
        (remote_archive.remote_mkdir, (EDGE, ""), "Invalid folder name."),
        (remote_archive.remote_rename, (EDGE, "/"), "Invalid name."),
        (remote_archive.remote_rename, (EDGE, "a/b"), "Invalid name."),
        (remote_archive.remote_rename, (EDGE, "a\x00b"), "Invalid name."),
        (remote_archive.remote_rename, (EDGE, ""), "Invalid name."),
        (remote_archive.remote_rename, ("", "ok"), "Cannot rename the root directory."),
    ],
)
def test_invalid_entry_name_raises_before_any_ssh_call(monkeypatch, function, args, message):
    """The ValueError is raised by validation before the remote command is built."""
    calls = []

    def fake_ssh(host, user, port, remote_command):
        calls.append(remote_command)
        return "OK\n"

    monkeypatch.setattr(remote_archive, "_run_ssh_command", fake_ssh)
    with pytest.raises(ValueError, match=message.replace(".", r"\.")):
        function(HOST, USER, ROOT, PORT, *args)
    assert calls == [], "an invalid name must never reach the SSH transport"


def test_the_remote_scripts_still_operate_inside_their_root(tmp_path, monkeypatch):
    """Run every well-formed remote script locally: same files, same errors.

    ``line_col_from_remote_file_offset`` is covered too: its script once
    contained a literal newline inside ``chunk.find(b"\n", idx)`` (an
    IndentationError on the remote host); the escape fix keeps the emitted
    script compilable, and the golden hashes pin that command text.
    """
    root = tmp_path / "root"
    (root / "job").mkdir(parents=True)
    (root / "job" / "a.txt").write_text("one\ntwo\nthree\n", encoding="utf-8")
    outside = tmp_path / "outside.txt"
    outside.write_text("secret", encoding="utf-8")
    (root / "link.txt").symlink_to(outside)

    def run_here(host, user, port, remote_command):
        result = subprocess.run(
            ["sh", "-c", remote_command],
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            check=False,
        )
        if result.returncode != 0:
            raise RuntimeError(result.stdout)
        return result.stdout

    monkeypatch.setattr(remote_archive, "_run_ssh_command", run_here)
    entries = remote_archive.list_remote_entries(HOST, USER, str(root), PORT, "job")
    assert [e["name"] for e in entries["entries"]] == ["a.txt"]
    preview = remote_archive.read_remote_text_preview(HOST, USER, str(root), PORT, "job/a.txt")
    assert preview["text"] == "one\ntwo\nthree\n"
    written = remote_archive.write_remote_text_file(
        HOST, USER, str(root), PORT, "job/b.txt", "written text"
    )
    assert written.endswith("job/b.txt")
    assert (root / "job" / "b.txt").read_text(encoding="utf-8") == "written text"
    chunk = remote_archive.read_remote_text_chunk(HOST, USER, str(root), PORT, "job/a.txt", 4, 3)
    assert chunk["text"] == "two"
    assert remote_archive.search_remote_file(HOST, USER, str(root), PORT, "job/a.txt", "two") == [(4, 7)]
    files = remote_archive.list_remote_folder_files(
        HOST, USER, str(root), PORT, "job", "*.txt", include_current=True
    )
    assert {f["relative_path"] for f in files} == {"job/a.txt", "job/b.txt"}
    remote_archive.remote_mkdir(HOST, USER, str(root), PORT, "job", "newdir")
    assert (root / "job" / "newdir").is_dir()
    remote_archive.remote_rename(HOST, USER, str(root), PORT, "job/b.txt", "c.txt")
    assert (root / "job" / "c.txt").is_file()
    duplicated = remote_archive.remote_duplicate(HOST, USER, str(root), PORT, "job/c.txt")
    assert duplicated == "c_copy.txt"
    remote_archive.remote_copy(HOST, USER, str(root), PORT, ["job/a.txt"], "job/newdir")
    assert (root / "job" / "newdir" / "a.txt").is_file()
    remote_archive.remote_move(HOST, USER, str(root), PORT, ["job/newdir/a.txt"], "job")
    assert (root / "job" / "a_2.txt").is_file()
    result = remote_archive.remote_delete(HOST, USER, str(root), PORT, ["job/a_2.txt"])
    assert result == {"deleted": ["job/a_2.txt"], "errors": []}
    # The line/col lookup: runs the FIXED script locally, so a literal
    # newline inside the emitted script (the base tree's defect) raises
    # here instead of dying as a remote SyntaxError.
    assert remote_archive.line_col_from_remote_file_offset(
        HOST, USER, str(root), PORT, "job/a.txt", 4, chunk_bytes=3) == (2, 1)
    assert remote_archive.line_col_from_remote_file_offset(
        HOST, USER, str(root), PORT, "job/a.txt", 0, chunk_bytes=3) == (1, 1)
    with pytest.raises(RuntimeError, match="escapes configured root"):
        remote_archive.read_remote_text_preview(HOST, USER, str(root), PORT, "link.txt")

def test_every_public_caller_builds_through_the_one_keeper(monkeypatch):
    """One builder in the module: patch it, and every caller's command changes.

    RED on origin/main: there is no ``_remote_python_command`` there - each
    of the thirteen public callers assembles the ``python3 -c`` string in its
    own body, so patching one point changes none of them.
    """
    keeper = getattr(remote_archive, "_remote_python_command", None)
    assert keeper is not None, (
        "delfin/remote_archive.py builds the remote python3 -c command by hand "
        "in every caller; the one keeper _remote_python_command does not exist"
    )
    seen_scripts = []

    def keeper_stub(script, *args):
        seen_scripts.append(script)
        return "SENTINEL-COMMAND"

    monkeypatch.setattr(remote_archive, "_remote_python_command", keeper_stub)
    calls = []
    current = [""]

    def fake_ssh(host, user, port, remote_command):
        calls.append(remote_command)
        return current[0]

    monkeypatch.setattr(remote_archive, "_run_ssh_command", fake_ssh)

    all_cases = []
    for name, (call, _) in _builder_cases().items():
        all_cases.append((name, call))
    for name, (call, stdout, _) in _runner_cases().items():
        all_cases.append((name, call, stdout))

    for item in all_cases:
        if len(item) == 2:
            name, call = item
            stdout = ""
        else:
            name, call, stdout = item
        calls.clear()
        current[0] = stdout
        try:
            result = call()
        except Exception:
            result = None
        routed = result == "SENTINEL-COMMAND" or (
            len(calls) == 1 and calls[0] == "SENTINEL-COMMAND"
        )
        assert routed, f"{name} does not route its command through _remote_python_command"
    assert len(seen_scripts) == len(all_cases)


def test_every_remote_script_goes_through_the_one_script_builder(monkeypatch):
    """The root-containment preamble is also built in one place.

    RED on origin/main: there is no ``_remote_script``; every script calls
    ``textwrap.dedent`` itself and embeds its own root-containment guard.
    """
    script_builder = getattr(remote_archive, "_remote_script", None)
    assert script_builder is not None, (
        "delfin/remote_archive.py repeats its remote root-containment guard "
        "inline in every script; _remote_script does not exist"
    )

    monkeypatch.setattr(remote_archive, "_remote_script", lambda template, *a, **k: "SENTINEL-SCRIPT")
    calls = []
    current = [""]

    def fake_ssh(host, user, port, remote_command):
        calls.append(remote_command)
        return current[0]

    monkeypatch.setattr(remote_archive, "_run_ssh_command", fake_ssh)

    all_cases = []
    for name, (call, _) in _builder_cases().items():
        all_cases.append((name, call, None))
    for name, (call, stdout, _) in _runner_cases().items():
        all_cases.append((name, call, stdout))

    for name, call, stdout in all_cases:
        calls.clear()
        if stdout is not None:
            current[0] = stdout
        try:
            result = call()
        except Exception:
            result = None
        command = result if isinstance(result, str) and result.startswith("python3 -c ") else (
            calls[-1] if calls else ""
        )
        assert "SENTINEL-SCRIPT" in command, (
            f"{name} builds its own script instead of using _remote_script"
        )

def test_the_dashboard_refresh_builds_its_command_through_the_keeper(tmp_path, monkeypatch):
    """The real Remote Archive tab reaches the keeper through its Refresh button.

    ``tab_remote_archive`` imports ``list_remote_entries`` at module load, so
    the tab calls the refactored path directly.  RED on origin/main: the two
    keepers do not exist there.
    """
    pytest.importorskip("ipywidgets")
    from delfin.dashboard import tab_remote_archive as remote
    from delfin.dashboard.context import DashboardContext

    assert getattr(remote_archive, "_remote_python_command", None) is not None
    assert getattr(remote_archive, "_remote_script", None) is not None

    for name in ("calc", "archive", "office"):
        (tmp_path / name).mkdir(exist_ok=True)
    monkeypatch.setattr(
        remote,
        "load_transfer_settings",
        lambda: {"host": HOST, "user": USER, "remote_path": ROOT, "port": PORT},
    )

    captured = []

    def fake_ssh(host, user, port, remote_command):
        captured.append(remote_command)
        return json.dumps({
            "root_path": ROOT,
            "relative_path": "",
            "entries": [{"name": "job_1", "relative_path": "job_1", "is_dir": True,
                         "size": 0, "mtime": 0.0, "suffix": ""}],
        })

    monkeypatch.setattr(remote_archive, "_run_ssh_command", fake_ssh)
    ctx = DashboardContext(
        calc_dir=tmp_path / "calc",
        archive_dir=tmp_path / "archive",
        office_dir=tmp_path / "office",
    )
    ctx.run_js = lambda *a, **k: None
    page, refs = remote.create_tab(ctx)
    refresh_btn = _find_refresh_button(page)
    refresh_btn.click()

    assert captured, "Refresh must make the listing SSH call"
    command = captured[-1]
    assert command.startswith("python3 -c ")
    assert "os.path.commonpath([target, root]) != root" in command
    assert "Remote path escapes configured root." in command
    assert any("job_1" in str(o) for o in refs["file_list"].options)
    # And the keeper is the one that produced it.
    monkeypatch.setattr(
        remote_archive,
        "_remote_python_command",
        lambda script, *args: "SENTINEL-FROM-KEEPER",
    )
    refresh_btn.click()
    assert captured[-1] == "SENTINEL-FROM-KEEPER"


def _find_refresh_button(page):
    """The tab's refresh button, found in the widget tree by its icon."""
    stack = [page]
    seen = set()
    while stack:
        node = stack.pop()
        if id(node) in seen:
            continue
        seen.add(id(node))
        if getattr(node, "description", "") == "\U0001f504":
            return node
        stack.extend(getattr(node, "children", ()) or ())
    raise AssertionError("the Remote Archive tab has no refresh button")

