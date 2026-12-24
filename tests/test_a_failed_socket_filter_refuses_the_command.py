"""landlock_exec: a Unix-socket filter that exists but cannot be installed
refuses the command (exit 126), strict or not.

The non-strict route without the socket guard used to swallow a failed
``install_block_unix_filter`` and exec the command anyway, with the user's
Unix sockets reachable and ``started`` on the status pipe, although the
helper promises that any failure refuses. Only a platform with no filter
program at all lets a non-strict run go on (Landlock alone).

Each case runs in a child interpreter: the route under test ``exec``s.
"""
from __future__ import annotations

import subprocess
import sys
import textwrap
from pathlib import Path

import pytest

_SCRIPT = textwrap.dedent("""
    import sys
    from delfin.agent import landlock_exec as L

    supported, fails, strict, held, noload = (a == "1" for a in sys.argv[1:6])

    class FakeGuard:
        def available(self):
            return False
        def filter_supported(self):
            return supported
        def install_block_unix_filter(self, block_inet_datagrams=False):
            if fails or not supported:     # no program for this platform
                raise OSError(22, "seccomp refused by the kernel")

    def load():
        if noload:
            raise ImportError("socket_guard.py did not load")
        return FakeGuard()

    L._load_socket_guard = load
    L.apply = lambda *a, **k: None
    L.apply_tcp_connect = lambda *a, **k: None
    L.abi_version = lambda: 4
    net = "none" if held else "open"
    sys.exit(L._run_guarded([], [], [], ["/bin/sh", "-c", "echo RAN"], strict,
                            net_mode=net, netns=False))
""")


def _run(supported: bool, fails: bool, strict: bool, held: bool = False,
         noload: bool = False):
    args = ["1" if x else "0" for x in (supported, fails, strict, held, noload)]
    return subprocess.run([sys.executable, "-c", _SCRIPT, *args],
                          capture_output=True, text=True, timeout=60,
                          cwd=Path(__file__).resolve().parents[1])


@pytest.mark.parametrize("held", [False, True], ids=["unguarded", "held"])
def test_a_filter_that_fails_to_install_refuses_a_non_strict_run(held):
    out = _run(supported=True, fails=True, strict=False, held=held)
    assert out.returncode == 126, (out.stdout, out.stderr)
    assert "RAN" not in out.stdout
    assert "refused" in out.stderr


def test_a_strict_run_still_refuses_a_failed_filter():
    out = _run(supported=True, fails=True, strict=True)
    assert out.returncode == 126
    assert "RAN" not in out.stdout


def test_an_installed_filter_runs_the_command():
    out = _run(supported=True, fails=False, strict=False)
    assert out.returncode == 0, out.stderr
    assert "RAN" in out.stdout


def test_a_platform_without_a_filter_runs_a_non_strict_command_on_landlock():
    out = _run(supported=False, fails=False, strict=False)
    assert out.returncode == 0, out.stderr
    assert "RAN" in out.stdout


def test_a_platform_without_a_filter_refuses_a_strict_command():
    out = _run(supported=False, fails=False, strict=True)
    assert out.returncode == 126
    assert "RAN" not in out.stdout


def test_a_socket_guard_that_does_not_load_refuses_a_non_strict_run():
    out = _run(supported=True, fails=False, strict=False, noload=True)
    assert out.returncode == 126, (out.stdout, out.stderr)
    assert "RAN" not in out.stdout
