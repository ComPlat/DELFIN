"""Started by Windows itself, DELFIN answers; it does not end in a traceback.

Measured on Windows 11 with Python 3.13: ``delfin-agent chat`` ended in
``module 'os' has no attribute 'O_DIRECTORY'``, ``delfin doctor`` called a
missing ``resource`` module a broken ORCA, ``delfin --help > file`` ended in
a UnicodeEncodeError, and a fresh clone was modified before anyone touched it.
"""

from __future__ import annotations

import io
import subprocess
import sys
from collections import Counter
from pathlib import Path

import pytest

from delfin import native_windows

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def on_windows(monkeypatch):
    monkeypatch.setattr(native_windows, "is_native", lambda: True)


def _names_both_ways(text: str) -> bool:
    return "tools/windows-launcher/README.md" in text and "WSL" in text


@pytest.mark.parametrize("argv", [["chat"], ["-p", "hi"], ["doctor"],
                                  ["capabilities"]])
def test_the_agent_refuses_before_it_does_anything(on_windows, monkeypatch,
                                                   capsys, argv):
    from delfin.agent import cli

    def _started(*_a, **_k):
        raise AssertionError("the agent went on after the refusal")

    monkeypatch.setattr(cli, "guard_principles_or_exit", _started)
    assert cli.main(argv) == native_windows.REFUSED
    assert _names_both_ways(capsys.readouterr().err)


def _agent_command_that_raises(monkeypatch, exc):
    from delfin.agent import cli

    def _fail(_args):
        raise exc

    monkeypatch.setattr(cli, "cmd_credentials", _fail)
    return lambda: cli.main(["credentials", "list"])


def test_a_command_that_needs_posix_is_answered(on_windows, monkeypatch,
                                                capsys):
    run = _agent_command_that_raises(
        monkeypatch, ModuleNotFoundError("No module named 'fcntl'",
                                         name="fcntl"))
    assert run() == native_windows.REFUSED
    assert _names_both_ways(capsys.readouterr().err)


@pytest.mark.parametrize("exc", [
    ModuleNotFoundError("No module named 'delfin.typo'", name="delfin.typo"),
    AttributeError("'NoneType' object has no attribute 'x'")])
def test_a_real_bug_keeps_its_traceback(on_windows, monkeypatch, exc):
    with pytest.raises(type(exc)):
        _agent_command_that_raises(monkeypatch, exc)()


def test_on_linux_the_same_failure_is_a_bug(monkeypatch):
    monkeypatch.setattr(native_windows, "is_native", lambda: False)
    run = _agent_command_that_raises(
        monkeypatch, ModuleNotFoundError("No module named 'fcntl'",
                                         name="fcntl"))
    with pytest.raises(ModuleNotFoundError):
        run()


@pytest.mark.parametrize("argv", [[], ["status"], ["stop"]])
def test_the_dashboard_refuses(on_windows, capsys, argv):
    from delfin import cli_voila
    assert cli_voila.main(argv) == native_windows.REFUSED
    assert _names_both_ways(capsys.readouterr().err)


def test_doctor_calls_the_missing_isolation_missing_not_broken(on_windows):
    from delfin import doctor
    result = doctor.check_command_isolation()
    assert result.status == doctor.MISSING
    assert "do not start here" in result.detail


def test_the_tool_check_works_without_the_resource_module(tmp_path):
    from conftest import child_env
    code = ("import sys; sys.modules['resource'] = None\n"
            "from delfin import qm_health as q\n"
            "f = next(v for k, v in vars(q).items() if callable(v) and "
            "getattr(v, '__code__', None) and "
            "'stack_soft' in str(v.__code__.co_consts))\n"
            "assert f({})['stack_soft'] is None\n")
    subprocess.run([sys.executable, "-c", code], cwd=ROOT, check=True,
                   env=child_env(tmp_path) | {"PYTHONPATH": str(ROOT)},
                   timeout=60)


def test_help_can_be_written_in_a_windows_code_page(on_windows, monkeypatch):
    raw = io.BytesIO()
    out = io.TextIOWrapper(raw, encoding="cp1252")
    monkeypatch.setattr(sys, "stdout", out)
    native_windows.printable_output()
    print("a → b, cm⁻¹")
    out.flush()
    assert raw.getvalue().startswith(b"a ? b")


def test_a_stream_that_holds_everything_is_left_alone(on_windows, monkeypatch):
    out = io.TextIOWrapper(io.BytesIO(), encoding="utf-8")
    monkeypatch.setattr(sys, "stdout", out)
    native_windows.printable_output()
    assert out.errors == "strict"


def _git(*args: str) -> list[str]:
    done = subprocess.run(["git", "-C", str(ROOT), *args], text=True,
                          capture_output=True, timeout=60)
    if done.returncode:
        pytest.skip("not a git checkout")
    return done.stdout.splitlines()


def test_no_two_files_differ_only_in_case():
    seen = Counter(name.lower() for name in _git("ls-files"))
    assert [name for name, count in seen.items() if count > 1] == []


def test_shell_scripts_keep_unix_line_ends_in_a_windows_checkout():
    rows = _git("ls-files", "--eol", "*.sh", "*.sbatch")
    assert rows
    assert [r for r in rows if "eol=lf" not in r.split("\t")[0]] == []
