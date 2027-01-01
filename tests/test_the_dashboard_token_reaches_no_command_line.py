"""The dashboard token never reaches a process's command line.

``delfin-voila --job --open-browser`` handed ``$BROWSER`` the URL
``...?token=<token>`` as an argument: on a shared login node every other
user reads ``/proc/<pid>/cmdline`` (``ps``) and with the token opens the
user's forwarded dashboard. The local launch (``cli_voila._open_browser_url``)
did the same. Both now go through ``browser_open``: a VS Code terminal gets
the request its own helper would send, over its private socket; everywhere
else the browser is given a 0600 redirect page.
"""
from __future__ import annotations

import json
import os
import socket
import stat
import threading

import pytest

from delfin import browser_open, cli_voila, dashboard_job

TOKEN = "tok-5ecret-8b1d"


@pytest.fixture
def started(monkeypatch):
    """Every process the code under test starts, by argv."""
    seen: list[list[str]] = []

    class _Proc:
        returncode = 0

        def __init__(self, argv, *a, **k):
            seen.append([str(x) for x in argv])

        def poll(self):
            return None

        def wait(self):
            return 0

        def terminate(self):
            pass

    monkeypatch.setattr(dashboard_job.subprocess, "Popen", _Proc)
    monkeypatch.setattr(browser_open.subprocess, "Popen", _Proc)
    return seen


def _no_token_in(argvs):
    return all(TOKEN not in arg for argv in argvs for arg in argv)


def test_connect_puts_the_token_in_no_argv(tmp_path, monkeypatch, started):
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("BROWSER", "/usr/bin/firefox")
    monkeypatch.delenv("VSCODE_IPC_HOOK_CLI", raising=False)
    dashboard_job.token_path("4711").write_text(TOKEN, encoding="utf-8")
    cur = {"job": "4711", "node": "n01", "left": "1:00:00", "state": "RUNNING"}
    monkeypatch.setattr(dashboard_job, "wait_until_served", lambda rec, runner=None: cur)
    monkeypatch.setattr(dashboard_job, "served_port", lambda c: ("http", 9001))
    monkeypatch.setattr(dashboard_job, "node_reachable", lambda node: True)
    monkeypatch.setattr(dashboard_job, "free_local_port", lambda p: 9002)
    monkeypatch.setattr(dashboard_job, "dashboard_path", lambda node: "/voila/render/x.ipynb")
    monkeypatch.setattr(dashboard_job.time, "sleep", lambda s: None)
    monkeypatch.setattr(dashboard_job, "_say", lambda *a, **k: None)

    assert dashboard_job.connect({"job": "4711"}, port=9001, open_browser=True) == 0

    browsers = [a for a in started if a[0] == "/usr/bin/firefox"]
    assert len(browsers) == 1, started
    assert _no_token_in(started), started
    page = browsers[0][1]
    assert page.startswith("file://")
    path = page[len("file://"):]
    assert stat.S_IMODE(os.stat(path).st_mode) == 0o600
    text = open(path, encoding="utf-8").read()
    assert f"?token={TOKEN}" in text


def test_the_local_launch_puts_the_token_in_no_argv(tmp_path, monkeypatch, started):
    monkeypatch.setenv("XDG_CACHE_HOME", str(tmp_path / "cache"))
    url = f"http://localhost:8866/voila/render/x.ipynb?token={TOKEN}"
    cli_voila._open_browser_url(url, {"BROWSER": "/usr/bin/firefox --new-tab"})
    assert started and _no_token_in(started), started
    assert started[0][:2] == ["/usr/bin/firefox", "--new-tab"]


def test_without_browser_the_fallback_puts_the_token_in_no_argv(tmp_path, monkeypatch, started):
    monkeypatch.setenv("XDG_CACHE_HOME", str(tmp_path / "cache"))
    cli_voila._open_browser_url(f"http://localhost:1/?token={TOKEN}", {})
    assert started and "webbrowser" in started[0] and _no_token_in(started)


def _ipc_server(sock_path: str, status: bytes, got: dict) -> threading.Thread:
    srv = socket.socket(socket.AF_UNIX, socket.SOCK_STREAM)
    srv.bind(sock_path)
    srv.listen(1)

    def serve():
        conn, _ = srv.accept()
        with conn:
            data = b""
            while b"\r\n\r\n" not in data:
                data += conn.recv(4096)
            head, body = data.split(b"\r\n\r\n", 1)
            length = int([ln.split(b":")[1] for ln in head.split(b"\r\n")
                          if ln.lower().startswith(b"content-length")][0])
            while len(body) < length:
                body += conn.recv(4096)
            got["head"], got["body"] = head, json.loads(body)
            conn.sendall(b"HTTP/1.1 " + status + b"\r\nContent-Type: application/json"
                         b"\r\nContent-Length: 2\r\n\r\n\"\"")
        srv.close()

    t = threading.Thread(target=serve, daemon=True)
    t.start()
    return t


def test_a_vscode_terminal_gets_the_request_its_helper_sends(tmp_path, started):
    sock_path = str(tmp_path / "vscode-ipc.sock")
    got: dict = {}
    t = _ipc_server(sock_path, b"200 OK", got)
    url = f"http://localhost:8866/?token={TOKEN}"
    try:
        assert browser_open.open_url(url, tmp_path / "p.html",
                                     {"VSCODE_IPC_HOOK_CLI": sock_path,
                                      "BROWSER": "/srv/browser.sh"}) is True
    finally:
        t.join(5)
    assert got["head"].startswith(b"POST / HTTP/1.1")
    assert got["body"] == {"type": "openExternal", "uris": [url]}
    assert started == []                       # no process at all
    assert not (tmp_path / "p.html").exists()


def test_a_refused_vscode_request_falls_back_to_the_page(tmp_path, started):
    url = f"http://localhost:8866/?token={TOKEN}"
    assert browser_open.open_url(url, tmp_path / "p.html",
                                 {"VSCODE_IPC_HOOK_CLI": str(tmp_path / "gone.sock"),
                                  "BROWSER": "/srv/browser.sh"}) is True
    assert started and _no_token_in(started)
    assert (tmp_path / "p.html").exists()


def test_the_page_is_not_written_through_a_link(tmp_path):
    victim = tmp_path / "victim"
    victim.write_text("keep", encoding="utf-8")
    page = tmp_path / "p.html"
    (tmp_path / "p.html.tmp").symlink_to(victim)
    browser_open.write_redirect_page("http://x/?token=a", page)
    assert victim.read_text(encoding="utf-8") == "keep"
    assert stat.S_IMODE(os.stat(page).st_mode) == 0o600


def test_a_vscode_error_answer_falls_back_to_the_page(tmp_path, started):
    sock_path = str(tmp_path / "vscode-ipc.sock")
    got: dict = {}
    t = _ipc_server(sock_path, b"500 Internal Server Error", got)
    url = f"http://localhost:8866/?token={TOKEN}"
    try:
        assert browser_open.open_url(url, tmp_path / "p.html",
                                     {"VSCODE_IPC_HOOK_CLI": sock_path,
                                      "BROWSER": "/srv/browser.sh"}) is True
    finally:
        t.join(5)
    assert got["body"]["uris"] == [url]
    assert started and _no_token_in(started)
    assert (tmp_path / "p.html").exists()


def test_a_socket_of_another_user_is_not_sent_the_token(tmp_path, monkeypatch, started):
    """A stale ``VSCODE_IPC_HOOK_CLI`` can name a path in a shared /tmp that
    another user has bound a listener to since. The token goes only to a
    socket whose owner, and whose listening peer, is this user."""
    sock_path = str(tmp_path / "vscode-ipc.sock")
    got: dict = {}
    t = _ipc_server(sock_path, b"200 OK", got)
    real_uid = os.getuid()
    monkeypatch.setattr(browser_open.os, "getuid", lambda: real_uid + 1)
    url = f"http://localhost:8866/?token={TOKEN}"
    try:
        assert browser_open.open_url(url, tmp_path / "p.html",
                                     {"VSCODE_IPC_HOOK_CLI": sock_path,
                                      "BROWSER": "/srv/browser.sh"}) is True
    finally:
        # Unblock the listener if nothing connected, so the thread ends.
        try:
            with socket.socket(socket.AF_UNIX, socket.SOCK_STREAM) as s:
                s.connect(sock_path)
                s.sendall(b"GET / HTTP/1.1\r\nContent-Length: 2\r\n\r\n\"\"")
        except OSError:
            pass
        t.join(5)
    assert TOKEN not in json.dumps(got.get("body", ""))
    assert started and _no_token_in(started)
    assert (tmp_path / "p.html").exists()
