"""No test may read the host's ``~/.delfin/qm_tools`` as its tool root.

``qm_runtime.get_user_qm_tools_root()`` answers ``~/.delfin/qm_tools`` —
the copy the dashboard's install buttons write into. The resolver asks it
on every lookup: ``get_qm_tools_root`` prefers it as soon as its ``bin``
holds anything, and ``iter_qm_tools_bin_dirs`` searches it for every
tool. Measured 2026-12-12 on ``0b423a7f`` with a probe plugin over the
suites that consume tool resolution: 1054 tests asked the getter and 42
were handed the host's real home path. On a machine whose user had
installed xtb there those tests resolved that binary; on CI they
resolved the PATH copy; both runs were green, and neither said which
tool it had measured — a result that depends on the machine without
saying so.

The suite-side fix is the autouse fixture
``_the_host_qm_tools_root_stays_out_of_the_test`` in ``tests/conftest.py``:
inside a test the getter answers a per-test directory, a test that needs
tools asks for the ``qm_tools_root`` fixture and puts stubs there, and a
test that genuinely wants the host's copy says so with
``@pytest.mark.real_qm_tools_root``.

The first test here is the defect itself: on a tree without that fixture
the getter still answers the host's home, so it is red there.
"""

from __future__ import annotations

import os
import stat
import subprocess
import sys
from pathlib import Path

import pytest

from delfin import qm_runtime
from delfin.cli import main as cli_main

#: The tree this test file ships in. A child process inherits the
#: interpreter, and with it the ambient install's editable finder, which
#: resolves ``delfin`` to whatever checkout that install points at -- not to
#: the tree under test. Both are handed to the child explicitly.
_TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
_REPO_DIR = os.path.dirname(_TESTS_DIR)


def test_a_tool_in_the_host_root_cannot_change_what_a_test_resolves(monkeypatch,
                                                                   tmp_path):
    """THE FLIP, as the fixture takes it away.

    ``get_user_qm_tools_root()`` is searched before PATH, so a tool in the
    user's own copy outranks the one on PATH:
    ``delfin/dashboard/gfn_optimize._xtb_candidates`` asks
    ``find_tool_executable('xtb')`` first for exactly that reason. So on a
    tree without the fixture the SAME lookup answers differently
    depending on what the developer installed:

      * user copy empty          -> the PATH xtb is resolved
      * a version-answering stub in ``~/.delfin/qm_tools/bin`` -> the stub,
        and a test that wanted a real xtb gets one that computes nothing

    Reproduced here on purpose (the test moves HOME, so the fixture steps
    aside) and then measured against what the fixture actually leaves in
    place. Part (a) is the assertion that fails on the base, for the
    reason in the test's name; (b) and (c) say what the flip is, so the
    pair cannot quietly stop being the defect.

    Host-independent: the "developer's home" is supplied by the test, so
    this runs the same on CI (where no user tool root exists) and on a
    workstation that has installed everything.
    """
    from delfin.dashboard import gfn_optimize as gfn

    host_root = Path.home() / ".delfin" / "qm_tools"
    # (a) What the fixture hands this test is NOT the host's root --
    #     red on a tree without it, and on a tree where it covers only
    #     one of the two spellings.
    assert Path(qm_runtime.get_user_qm_tools_root()) != host_root, (
        "get_user_qm_tools_root() answered the host's real tool root: the "
        "result of any tool lookup in this test depends on what the "
        "developer installed there")
    assert host_root not in [p.parent for p in
                             qm_runtime.iter_qm_tools_bin_dirs()], (
        "the host's tool directory is still on the resolver's search path")

    # (b) The flip itself, in a home the test owns: empty copy -> the PATH
    #     xtb; one stub added -> the stub, with nothing else changed.
    fake_home = tmp_path / "a_developer_home"
    (fake_home / ".delfin" / "qm_tools" / "bin").mkdir(parents=True)
    monkeypatch.setenv("HOME", str(fake_home))
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: fake_home))
    for var in ("DELFIN_QM_TOOLS_ROOT", "DELFIN_QM_ROOT", "XTBPATH",
                "XTBHOME"):
        monkeypatch.delenv(var, raising=False)
    qm_runtime.clear_resolver_cache()
    try:
        before = qm_runtime.find_tool_executable("xtb")
        # Not inside the dev copy, whatever else the walk finds: the
        # machine's system dirs differ, and asserting PATH here would be
        # the same host dependence this test is about.
        assert fake_home not in Path(before or "/").parents, (
            f"an empty user copy resolved {before!r}, which is inside it")

        stub = fake_home / ".delfin" / "qm_tools" / "bin" / "xtb"
        stub.write_text("#!/bin/sh\necho 'xtb version 6.7.1 (stand-in)'\n"
                        "exit 0\n", encoding="utf-8")
        stub.chmod(stub.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP
                   | stat.S_IXOTH)
        qm_runtime.clear_resolver_cache()
        after = qm_runtime.find_tool_executable("xtb")
        assert after == str(stub.resolve()), (
            "the user copy is searched before PATH, so one file left in it "
            "decides what a test resolves -- that is the host dependence")
        # The dashboard asks through the same resolver, so the flip is
        # reachable from the product and not only from the getter.
        assert gfn._xtb_candidates()[0] == str(stub.resolve())
    finally:
        qm_runtime.clear_resolver_cache()
        monkeypatch.undo()
        qm_runtime.clear_resolver_cache()


def test_the_user_qm_tools_root_a_test_sees_is_not_the_host_home():
    """A plain test must not be handed the host's tool root to look in.

    Fails on a tree without the autouse fixture: the getter then answers
    ``Path.home()/.delfin/qm_tools``, and every candidate the resolver
    builds from it points at files the developer installed, not at
    anything the test created. Passes with the fixture: the answer lies
    in the test's own directory. The host path is only *compared* as a
    string — the test never reads it.
    """
    seen = qm_runtime.get_user_qm_tools_root()
    host_root = Path.home() / ".delfin" / "qm_tools"
    assert seen != host_root, (
        "get_user_qm_tools_root() answered the host's real tool root, so "
        "every tool lookup in this test searches whatever the developer "
        "installed there; the autouse fixture "
        "_the_host_qm_tools_root_stays_out_of_the_test is what prevents "
        "this (it may opt out only via @pytest.mark.real_qm_tools_root)")
    assert str(seen).startswith(str(Path(seen).anchor)), seen


def test_a_stub_in_the_tests_own_user_root_beats_the_host_search_order(
        qm_tools_root, capsys):
    """The product entry point switches roots when the test's root gains
    a tool — the host never decides which binary ``delfin qm_check`` names.

    Drives ``cli.main(["qm_check", "xtb"])`` (the same entry the CLI and
    the dashboard's checks reach) twice: once with the test's user root
    empty — an empty temp dir, the state the task named — and once after
    placing a stub there. The printed root and the resolved xtb must move
    with the *test's* root, not with the host's.
    """
    # Phase 1: the test's user root exists but bin/ holds nothing, so the
    # packaged copy is chosen — deterministic on every host (an empty
    # user bin is what makes get_qm_tools_root decline the user root).
    (qm_tools_root / "bin").rmdir()          # empty user root, not present
    qm_runtime.clear_resolver_cache()
    assert cli_main(["qm_check", "xtb"]) == 0
    out1 = capsys.readouterr().out
    (root_line,) = [l for l in out1.splitlines() if l.startswith("qm_tools root:")]
    chosen1 = root_line.split("qm_tools root:", 1)[1].strip()
    assert Path(chosen1) == qm_runtime.get_packaged_qm_tools_root()

    # Phase 2: the same environment, the same command — only the test's
    # own user root changed (xtb installed into it, as an install button
    # would). xtb is searched in the tool roots before PATH, so the stub
    # wins over any xtb the host has, on every machine.
    stub = qm_tools_root / "bin" / "xtb"
    stub.parent.mkdir(parents=True)
    stub.write_text("#!/bin/sh\necho stub\n", encoding="utf-8")
    stub.chmod(stub.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    qm_runtime.clear_resolver_cache()
    assert cli_main(["qm_check", "xtb"]) == 0
    out2 = capsys.readouterr().out
    (root_line2,) = [l for l in out2.splitlines() if l.startswith("qm_tools root:")]
    chosen2 = root_line2.split("qm_tools root:", 1)[1].strip()
    assert Path(chosen2) == qm_tools_root, (
        "installing a tool into the user root did not move the chosen "
        "root — the install-button bug (qm_runtime.get_qm_tools_root)")
    (xtb_line,) = [l for l in out2.splitlines() if l.startswith("xtb:")]
    assert str(stub.resolve()) in xtb_line, (
        f"qm_check resolved xtb from {xtb_line!r} although the test's own "
        "root holds it — the search order read the host, not the test")
    assert "[qm_tools]" in xtb_line


def test_an_explicit_root_setting_still_wins(monkeypatch, tmp_path):
    """CONTROL (passes with and without the fixture): an explicit
    DELFIN_QM_TOOLS_ROOT outranks both the per-test root and the host's —
    the documented precedence the fixture docstring promises not to
    change. Fails only if the autouse redirect grew teeth past an
    explicit choice."""
    chosen = tmp_path / "explicit_root"
    monkeypatch.setenv("DELFIN_QM_TOOLS_ROOT", str(chosen))
    assert qm_runtime.get_qm_tools_root() == chosen.expanduser().resolve()


@pytest.mark.real_qm_tools_root
def test_the_marker_is_the_named_way_back_to_the_host_root():
    """CONTROL (passes with and without the fixture): the opt-out means
    what it says — with @pytest.mark.real_qm_tools_root the getter
    answers the host path again. Only compared as a string, never read.
    Fails on the branch if the fixture ignores its marker.
    """
    assert qm_runtime.get_user_qm_tools_root() == (
        Path.home() / ".delfin" / "qm_tools")


def test_the_installer_route_lands_in_the_tests_own_root_not_the_hosts():
    """The same path has a second spelling, and it is the one left behind.

    ``runtime_setup.get_user_qm_tools_dir()`` (runtime_setup.py:500) is
    what ``stage_packaged_qm_tools()`` calls (runtime_setup.py:1193), so a
    person who presses Prepare (tab_settings.py:2170) copies into it. It
    carries the same ``Path.home() / ".delfin" / "qm_tools"`` formula in
    the second module, so a fixture that redirected only the resolver left
    this one answering the user's real copy -- a test driving the Prepare
    button wrote into the developer's tool root while claiming to be
    isolated. This test covers that call chain, not the settings tab's
    ``Installs into ...`` line (tab_settings.py:4345), which reads its own
    by-name import (tab_settings.py:26) and is not redirected: it is a
    display string that no test asserts on.

    Fails on any tree where only ``get_user_qm_tools_root`` is
    redirected, and on a tree with no fixture at all: the answer is the
    host path in both. The host path is only compared as a string.
    """
    from delfin import runtime_setup

    host_root = Path.home() / ".delfin" / "qm_tools"
    assert runtime_setup.get_user_qm_tools_dir() != host_root, (
        "the installer route still answers the host's real tool root, so "
        "the Prepare/Install buttons a test drives copy into the "
        "developer's own ~/.delfin/qm_tools")
    # An explicit target still wins: the installer tests all pass one, and
    # they must keep landing where they say they do.
    assert runtime_setup.get_user_qm_tools_dir("/tmp/qmt-explicit") == Path(
        "/tmp/qmt-explicit")


def test_a_plain_test_starts_with_no_root_env_from_another_test():
    """CONTROL (passes with and without the fixture): no test inherits a
    QM root variable another test or a login shell set.

    Not a proof of the fixture — it is green on the base too, because
    nothing sets these variables there. It is the guard against a leak
    coming back: ``delfin_env.sh`` exports DELFIN_QM_TOOLS_ROOT into every
    login shell on a workstation that installed tools, and a test that set
    it without monkeypatch would hand it to every test after it. Fails at
    that moment, which is what makes it worth keeping.
    """
    assert os.environ.get("DELFIN_QM_TOOLS_ROOT") is None

    assert os.environ.get("DELFIN_QM_ROOT") is None


@pytest.mark.real_qm_tools_root
def test_the_marker_does_not_keep_the_shells_root_variable():
    """CONTROL (passes with and without the fixture): the opt-out means "the
    host's home", not "whatever the shell exported".

    Measured green on ``origin/main``, where the fixture does not exist: on
    a tree with no fixture, nothing has set either root variable, so both
    assertions hold there too. It therefore cannot prove the fixture added
    anything — the proof tests are
    ``test_a_marked_test_does_not_read_a_root_the_shell_exported`` and the
    four others that fail on ``origin/main``.

    What this keeps is the ORDER inside the fixture: it clears the two root
    variables *before* it looks at the marker. A fixture that yielded first
    would hand this test the shell's ``DELFIN_QM_TOOLS_ROOT``, and
    ``get_qm_tools_root()`` reads that variable ahead of ``Path.home()``
    (``qm_runtime.py:176``) — so the one test allowed to answer the host's
    home would answer a login shell's directory instead.
    """
    assert os.environ.get("DELFIN_QM_TOOLS_ROOT") is None
    assert os.environ.get("DELFIN_QM_ROOT") is None


def test_a_marked_test_does_not_read_a_root_the_shell_exported(tmp_path):
    """A REAL RUN found this, the suite did not: the opt-out test inherited
    the shell's ``DELFIN_QM_TOOLS_ROOT``.

    ``delfin_env.sh`` exports ``DELFIN_QM_TOOLS_ROOT`` into every login
    shell on a workstation that installed tools
    (``tests/test_every_pi_account_finds_the_shared_qm_tools.py:59``), so a
    suite started from such a shell runs every test with it set. The
    fixture cleared the two root variables only on the unmarked path, and
    returned before that line when it saw
    ``@pytest.mark.real_qm_tools_root``.

    Run as a child pytest for the reason ``child_env`` exists: the suite's
    redirects are in-process attribute swaps, and this defect is what a
    *fresh* test process does with an environment it inherited. The child
    is handed a root of its own to inherit; the marked test must not keep
    it.

    Red on a tree whose fixture yields before clearing, and on a tree with
    no fixture; green here.
    """
    from conftest import child_env

    exported = tmp_path / "exported_root"
    (exported / "bin").mkdir(parents=True)
    env = child_env(tmp_path)
    env["DELFIN_QM_TOOLS_ROOT"] = str(exported)
    env["DELFIN_QM_ROOT"] = str(exported)
    # The child is this interpreter, so it also sees the ambient install's
    # editable finder, which resolves ``delfin`` to whatever checkout that
    # install points at. Measured on the land stage's real run: the child
    # imported a tree whose ``delfin.fixtures_store`` did not exist and died
    # in collection, so this test's verdict depended on the machine instead
    # of on the tree. Pinning the child to THIS tree is the shape
    # ``tests/test_a_proxy_in_the_environment_does_not_hide_egress.py`` uses.
    env["PYTHONPATH"] = os.pathsep.join(
        [_REPO_DIR, _TESTS_DIR]
        + ([os.environ["PYTHONPATH"]] if os.environ.get("PYTHONPATH") else []))

    done = subprocess.run(
        [sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider",
         "test_no_test_reads_the_host_qm_tools_root.py::"
         "test_the_marker_does_not_keep_the_shells_root_variable"],
        cwd=Path(__file__).parent, env=env, capture_output=True, text=True,
        timeout=300)
    assert done.returncode == 0, (
        "a test marked @pytest.mark.real_qm_tools_root inherited the QM tool "
        "root its shell exported\n" + done.stdout + done.stderr)
