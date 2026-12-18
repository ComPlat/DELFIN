"""`delfin tools` is reachable from the real `delfin` entry point and is a thin
front end to delfin.installer.main.

The `delfin` console script is bound to ``delfin.main:main`` (pyproject.toml),
and ``delfin/main.py`` re-exports ``delfin.cli.main``; ``python -m delfin.main``
is the same entry point.  What is measured here:

* ``python -m delfin.main tools list`` and ``tools update --help`` run through
  the entry point in a subprocess with a temporary HOME and a stand-in
  ``delfin.installer.main`` (injected via sitecustomize on PYTHONPATH), so no
  tool is ever installed and no network is touched;
* the arguments reach ``delfin.installer.main`` unchanged for every verb;
* an unknown tool name gives the installer's own refusal;
* the ORCA line in ``--list`` says found or not found and never installed, and
  ORCA is not an installable name;
* delfin/cli_tools.py holds no install code of its own;
* both manuals list the command.

On origin/main there is no ``delfin/cli_tools.py``, no ``tools`` dispatch in
``delfin/cli.py`` and no ``__main__`` guard in ``delfin/main.py``, so each test
below fails there for the reason it names.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from conftest import child_env
from delfin.main import main as delfin_main

REPO = Path(__file__).resolve().parents[1]

#: A stand-in ``delfin.installer.main`` that records its argv and exits with a
#: chosen code, so the subprocess proves both the argument hand-off and that
#: the installer's exit code is the command's.
_SITECUSTOMIZE = """
import json, os
from delfin import installer

def _spy_main(argv=None):
    with open(os.environ["DELFIN_TOOLS_SPY"], "a", encoding="utf-8") as f:
        f.write(json.dumps(list(argv or [])) + "\\n")
    print("SPY " + " ".join(argv or []))
    return int(os.environ.get("DELFIN_TOOLS_SPY_RC", "0"))

installer.main = _spy_main
"""


def _run_entry(tmp_path: Path, *argv: str, spy_code: str = "0"):
    """Run ``python -m delfin.main *argv`` with a fake installer backend."""
    shim = tmp_path / "shim"
    shim.mkdir()
    (shim / "sitecustomize.py").write_text(_SITECUSTOMIZE, encoding="utf-8")
    spy = tmp_path / "spy.jsonl"
    # conftest's child_env gives the child a private HOME and scratch state,
    # so the child cannot touch any real ~/.delfin sink.
    env = child_env(tmp_path)
    env.update({
        "PATH": os.pathsep.join([str(Path(sys.executable).parent), "/usr/bin", "/bin"]),
        "PYTHONPATH": os.pathsep.join([str(REPO), str(shim)]),
        "DELFIN_TOOLS_SPY": str(spy),
        "DELFIN_TOOLS_SPY_RC": spy_code,
        "LANG": "C.UTF-8",
    })
    done = subprocess.run(
        [sys.executable, "-m", "delfin.main", *argv],
        capture_output=True, text=True, timeout=180, env=env, cwd=str(REPO),
    )
    calls = ([json.loads(line) for line in spy.read_text(encoding="utf-8").splitlines()]
             if spy.exists() else [])
    return done, calls


def test_tools_list_runs_through_the_entry_point_in_a_subprocess(tmp_path):
    """`python -m delfin.main tools list` reaches the installer with --list."""
    done, calls = _run_entry(tmp_path, "tools", "list", spy_code="7")

    assert done.returncode == 7, done.stderr
    assert calls == [["--list"]], (calls, done.stdout, done.stderr)
    assert "SPY --list" in done.stdout


def test_tools_update_help_reaches_the_installer_unchanged(tmp_path):
    """`delfin tools update --help` is the installer's own --update --help."""
    done, calls = _run_entry(tmp_path, "tools", "update", "--help")

    assert done.returncode == 0, done.stderr
    assert calls == [["--update", "--help"]], calls


def test_tools_update_help_is_the_installers_help_without_a_fake(tmp_path):
    """With the real installer, `tools update --help` prints the installer's usage."""
    env = child_env(tmp_path)
    env.update({
        "PATH": os.pathsep.join([str(Path(sys.executable).parent), "/usr/bin", "/bin"]),
        "PYTHONPATH": str(REPO), "LANG": "C.UTF-8",
    })
    done = subprocess.run(
        [sys.executable, "-m", "delfin.main", "tools", "update", "--help"],
        capture_output=True, text=True, timeout=180,
        env=env, cwd=str(REPO),
    )

    assert done.returncode == 0, done.stderr
    assert "python -m delfin.installer" in done.stdout
    assert "--update" in done.stdout


@pytest.mark.parametrize("argv, expected", [
    (["list"], ["--list"]),
    (["update"], ["--update"]),
    (["update", "xtb", "crest"], ["--update", "xtb", "crest"]),
    (["install", "xtb", "crest"], ["--install", "xtb", "crest"]),
    (["repair"], ["--repair"]),
    (["repair", "xtb"], ["--repair", "xtb"]),
    (["profile", "standard"], ["--profile", "standard"]),
    (["install", "xtb", "--force"], ["--install", "xtb", "--force"]),
])
def test_every_verb_hands_the_installers_own_arguments_on(monkeypatch, argv, expected):
    """The arguments reach delfin.installer.main unchanged (spy)."""
    from delfin import installer

    seen = []

    def spy(args):
        seen.append(list(args))
        return 3

    monkeypatch.setattr(installer, "main", spy)

    assert delfin_main(["tools", *argv]) == 3
    assert seen == [expected], seen


def test_an_unknown_tool_gives_the_installers_refusal(capsys):
    """`delfin tools install nope` exits 2 with the installer's own message."""
    rc = delfin_main(["tools", "install", "nope"])

    err = capsys.readouterr().err
    assert rc == 2, err
    assert "unknown tool: nope" in err, err


def test_orca_is_refused_as_an_install_target(capsys):
    """ORCA is licensed: naming it gets the installer's refusal, not a download."""
    rc = delfin_main(["tools", "install", "orca"])

    err = capsys.readouterr().err
    assert rc == 2, err
    assert "unknown tool: orca" in err, err


def test_no_verb_is_refused_before_the_installer(monkeypatch, capsys):
    """`delfin tools` with no verb exits 2 and never reaches the installer."""
    from delfin import installer

    called = []
    monkeypatch.setattr(installer, "main", lambda a: called.append(list(a)) or 0)
    with pytest.raises(SystemExit) as exited:
        delfin_main(["tools"])

    assert exited.value.code == 2
    assert called == []
    assert "list" in capsys.readouterr().err


def test_an_unknown_verb_is_refused_before_the_installer(monkeypatch, capsys):
    """`delfin tools uninstall` exits 2 and nothing reaches the installer."""
    from delfin import installer

    called = []
    monkeypatch.setattr(installer, "main", lambda a: called.append(list(a)) or 0)
    with pytest.raises(SystemExit) as exited:
        delfin_main(["tools", "uninstall"])

    assert exited.value.code == 2
    assert called == []
    assert "uninstall" in capsys.readouterr().err


def test_install_without_a_tool_name_is_refused_by_the_installer(capsys):
    """`delfin tools install` with no name: exit 2, the installer's own refusal."""
    with pytest.raises(SystemExit) as exited:
        delfin_main(["tools", "install"])

    assert exited.value.code == 2
    assert "--install" in capsys.readouterr().err


def test_the_tools_help_names_every_verb_and_the_orca_rule(capsys):
    """`delfin tools --help` lists the commands and says ORCA is never installed."""
    with pytest.raises(SystemExit) as exited:
        delfin_main(["tools", "--help"])

    out = capsys.readouterr().out
    assert exited.value.code == 0
    for word in ("list", "update", "install", "repair", "profile"):
        assert word in out, (word, out)
    assert "ORCA" in out and "never installed" in out, out


def test_no_install_code_lives_outside_the_installer():
    """delfin/cli_tools.py delegates and does not install anything itself."""
    path = REPO / "delfin" / "cli_tools.py"
    text = path.read_text(encoding="utf-8")

    assert "installer.main(" in text
    for forbidden in ("subprocess", "micromamba", "pip install", "urllib",
                      "requests", "os.system", "curl"):
        assert forbidden not in text, forbidden
    # The one list still lives in installer.py: no second copy of tool names.
    for name in ("packmol", "censo", "xtb", "crest", "ani2x"):
        assert name not in text, name


def test_the_manuals_list_the_tools_command():
    for rel in ("README.md", "docs/USER_MANUAL.md"):
        text = (REPO / rel).read_text(encoding="utf-8")
        for phrase in ("delfin tools list", "delfin tools update",
                       "delfin tools install", "delfin tools repair",
                       "delfin tools profile"):
            assert phrase in text, (rel, phrase)


def test_list_reports_orca_found_and_never_installed(monkeypatch, capsys):
    from delfin import installer, qm_runtime

    monkeypatch.setattr(qm_runtime, "find_orca_dir", lambda *a, **k: "/opt/orca_test_6_1_1")
    assert installer.main(["--list"]) == 0
    out = capsys.readouterr().out

    assert "ORCA found at /opt/orca_test_6_1_1" in out, out
    assert "never installed" in out, out


def test_list_reports_orca_not_found_and_never_installed(monkeypatch, capsys):
    from delfin import installer, qm_runtime

    monkeypatch.setattr(qm_runtime, "find_orca_dir", lambda *a, **k: "")
    assert installer.main(["--list"]) == 0
    out = capsys.readouterr().out

    assert "ORCA not found" in out, out
    assert "never installed" in out, out


def test_orca_is_not_an_installable_tool_name(monkeypatch, capsys):
    """Control: the installer never names ORCA as something it can install.

    RED on base for the ORCA line itself: there `--list` prints no ORCA line
    at all, so the output assertion fails on origin/main. On the branch
    `--list` reports ORCA not found and never installed, while the tool list
    still holds no ORCA entry.
    """
    from delfin import installer, qm_runtime

    assert installer.find("orca") is None
    assert "orca" not in [tool.name for tool in installer.TOOLS]
    monkeypatch.setattr(qm_runtime, "find_orca_dir", lambda *a, **k: "")
    assert installer.main(["--list"]) == 0
    out = capsys.readouterr().out
    assert "ORCA not found (licensed, never installed)" in out, out


def test_the_delfin_help_lists_the_tools_subcommand():
    """`delfin --help` names the subcommand in its Subcommands block."""
    from delfin.cli_helpers import _build_parser

    help_text = _build_parser().format_help()
    assert "tools" in help_text and "delfin tools --help" in help_text
