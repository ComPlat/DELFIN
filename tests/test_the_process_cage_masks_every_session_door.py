"""The bubblewrap process cage masks every session door the socket guard denies.

``_session_doors`` is the list of sockets through which a command would
reach the user's sessions (screen, tmux, the SSH agent, the Docker daemon,
the X server, ...). Where no cage can be built, the socket guard denies
each of them. The cage kept a second, hand-written list that lacked the
Docker sockets, the X11 directory and ``~/.screen``: on the host where the
stronger cage works, a command could connect to the Docker daemon, a route
to the whole host. The cage now masks the one list, directories with an
empty tmpfs and sockets with /dev/null.
"""

from __future__ import annotations

import socket
import subprocess
import sys

import pytest

from delfin.agent import shell_sandbox


def _masked(opts: list[str]) -> set[str]:
    out = set()
    for i, o in enumerate(opts):
        if o == "--tmpfs":
            out.add(opts[i + 1])
        elif o == "--ro-bind" and opts[i + 1] == "/dev/null":
            out.add(opts[i + 2])
    return out


def test_every_existing_door_is_masked(tmp_path, monkeypatch):
    door_dir = tmp_path / "x11"
    door_dir.mkdir()
    door_sock = tmp_path / "docker.sock"
    srv = socket.socket(socket.AF_UNIX)
    srv.bind(str(door_sock))
    try:
        monkeypatch.setattr(shell_sandbox, "_session_doors",
                            lambda: [str(door_dir), str(door_sock),
                                     str(tmp_path / "absent")])
        masked = _masked(shell_sandbox._process_cage_options())
        assert str(door_dir) in masked
        assert str(door_sock) in masked
        assert str(tmp_path / "absent") not in masked
    finally:
        srv.close()


@pytest.mark.skipif(not shell_sandbox._process_cage_functional(),
                    reason="bwrap cannot build the process cage here")
def test_a_caged_command_cannot_connect_to_a_door_socket(tmp_path, monkeypatch):
    door_sock = tmp_path / "docker.sock"
    srv = socket.socket(socket.AF_UNIX)
    srv.bind(str(door_sock))
    srv.listen(1)
    try:
        monkeypatch.setattr(shell_sandbox, "_session_doors",
                            lambda: [str(door_sock)])
        monkeypatch.delenv("DELFIN_PROCESS_CAGE", raising=False)
        probe = ("import socket,sys\n"
                 "s=socket.socket(socket.AF_UNIX)\n"
                 "try:\n s.connect(sys.argv[1])\nexcept OSError:\n print('REFUSED')\n"
                 "else:\n print('CONNECTED')\n")
        argv = shell_sandbox._in_process_cage(
            [sys.executable, "-I", "-c", probe, str(door_sock)], tmp_path)
        assert argv[0] == "bwrap"
        r = subprocess.run(argv, capture_output=True, text=True, timeout=30)
        assert r.stdout.strip() == "REFUSED", (r.stdout, r.stderr)
    finally:
        srv.close()
