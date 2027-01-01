"""Open a URL that carries a secret in the user's browser, off every command line.

The dashboard is opened at ``...?token=<token>``. Handed to ``$BROWSER`` as
an argument, the token sits in ``/proc/<pid>/cmdline`` of the browser (or of
its helper) for as long as that process lives, and on a shared login node
every other user reads it with ``ps``. The token otherwise travels only in
0600 files and the environment (``dashboard_job``, ``cli_voila``); this keeps
the browser step to the same rule:

* in a VS Code remote terminal (``VSCODE_IPC_HOOK_CLI`` names a socket) the
  request VS Code's own ``browser.sh`` helper makes -- ``POST /`` with
  ``{"type": "openExternal", "uris": [url]}`` to that socket -- is sent from
  here, so no process is started at all;
* everywhere else, and when that request fails, the URL is written into a
  0600 redirect page and the browser (``$BROWSER``, else
  ``python -m webbrowser``) is given the page's ``file://`` path.
"""
from __future__ import annotations

import html
import json
import os
import shlex
import socket
import stat
import struct
import subprocess
import sys
from pathlib import Path

#: Seconds the VS Code IPC request may take.
_IPC_TIMEOUT_S = 5.0


def _peer_is_this_user(sock: socket.socket, sock_path: str) -> bool:
    """True when the socket file and, where the system reports it, the
    process listening on it belong to this user; where it does not, the
    socket's directory must be this user's and writable by no one else. A stale
    ``VSCODE_IPC_HOOK_CLI`` can name a path in a shared /tmp that another
    user has bound a listener to since; that listener must not get the URL."""
    uid = os.getuid()
    st = os.lstat(sock_path)
    if not stat.S_ISSOCK(st.st_mode) or st.st_uid != uid:
        return False
    if hasattr(socket, "SO_PEERCRED"):
        fmt = "3i"
        creds = sock.getsockopt(socket.SOL_SOCKET, socket.SO_PEERCRED,
                                struct.calcsize(fmt))
        _pid, peer_uid, _gid = struct.unpack(fmt, creds)
        return peer_uid == uid
    # No peer credentials (macOS): only a directory of this user's that no
    # one else may write keeps another user from binding a listener there.
    d = os.stat(os.path.dirname(os.path.abspath(sock_path)))
    return d.st_uid == uid and not d.st_mode & (stat.S_IWGRP | stat.S_IWOTH)


def _vscode_open(url: str, sock_path: str) -> bool:
    """Ask the VS Code window behind *sock_path* to open *url*. True when it
    answered 200; never raises. Nothing is sent to a socket of another user."""
    try:
        body = json.dumps({"type": "openExternal", "uris": [url]}).encode("utf-8")
        request = (b"POST / HTTP/1.1\r\nHost: localhost\r\n"
                   b"Content-Type: application/json\r\nAccept: application/json\r\n"
                   + f"Content-Length: {len(body)}\r\n".encode("ascii")
                   + b"Connection: close\r\n\r\n" + body)
        with socket.socket(socket.AF_UNIX, socket.SOCK_STREAM) as sock:
            sock.settimeout(_IPC_TIMEOUT_S)
            sock.connect(sock_path)
            if not _peer_is_this_user(sock, sock_path):
                return False
            sock.sendall(request)
            first = sock.recv(64)
        return first.split(b"\r\n", 1)[0].split(b" ")[1:2] == [b"200"]
    except (OSError, IndexError, ValueError):
        return False


def write_redirect_page(url: str, page: Path) -> Path:
    """A page that sends the browser on to *url*, written 0600 (never through
    a link). Returns *page*."""
    page = Path(page)
    page.parent.mkdir(parents=True, mode=0o700, exist_ok=True)
    target = html.escape(url, quote=True)
    text = ("<!DOCTYPE html>\n<html><head><meta charset=\"utf-8\">"
            f"<meta http-equiv=\"refresh\" content=\"0;url={target}\">"
            "<title>DELFIN dashboard</title></head>"
            f"<body><a href=\"{target}\">Open the DELFIN dashboard</a></body></html>\n")
    tmp = page.with_name(page.name + ".tmp")
    try:
        tmp.unlink()
    except FileNotFoundError:
        pass
    fd = os.open(tmp, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW, 0o600)
    with os.fdopen(fd, "w", encoding="utf-8") as fh:
        fh.write(text)
    os.replace(tmp, page)
    return page


def open_url(url: str, page: Path, env: dict | None = None) -> bool:
    """Open *url* in the user's browser without putting it in any process's
    arguments. *page* is where the redirect page goes when one is needed (a
    private directory of the caller's). True when an opener was started or
    VS Code accepted the request; never raises."""
    env = dict(os.environ if env is None else env)
    hook = str(env.get("VSCODE_IPC_HOOK_CLI") or "").strip()
    if hook and _vscode_open(url, hook):
        return True
    try:
        target = write_redirect_page(url, page).resolve().as_uri()
    except OSError:
        return False
    browser = str(env.get("BROWSER") or "").strip()
    openers = [[sys.executable, "-m", "webbrowser", "-t", target]]
    try:
        if browser:
            openers.insert(0, [*shlex.split(browser), target])
    except ValueError:
        pass
    for opener in openers:
        try:
            subprocess.Popen(opener, env=env, stdout=subprocess.DEVNULL,
                             stderr=subprocess.DEVNULL)
            return True
        except OSError:
            continue
    return False
