"""Several installs of one program, each with the version read from it.

``find_tool("orca>=7")`` answers the first install whose version meets the
requirement; plain ``find_tool("orca")`` answers what it always did. The
version comes from the binary (ORCA prints ``Program Version 6.1.1`` when
asked with ``--version``), never from a directory name, and an install
whose output does not parse meets no requirement.
"""
from __future__ import annotations

import os
from pathlib import Path

import pytest

from delfin import qm_runtime, tool_versions
from delfin.tool_registry import (find_tool, tool_installs, tool_not_found_message,
                                  where_tool_is_looked_for)
from delfin.tool_versions import Requirement, read_version, split_requirement

# Lines of ORCA 6.1.1's own output (measured): the program's version and,
# further down, the libXC library's version, which must not be read.
ORCA_611_BANNER = """
                                 * O   R   C   A *
                         Program Version 6.1.1  -  RELEASE   -
 Your ORCA version has been built with support for libXC version: 7.0.0
[file orca_main/run.cpp, line 393]: Cannot open input file: --version
"""


def _script(path: Path, body: str, *, companion: bool = True) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("#!/bin/sh\n" + body)
    path.chmod(0o755)
    if companion:
        plot = path.parent / "orca_plot"
        plot.write_text("#!/bin/sh\nexit 0\n")
        plot.chmod(0o755)
    return path


@pytest.fixture
def two_orcas(tool_shadow, tmp_path, monkeypatch):
    """ORCA 6.1.1 as the registry's answer, ORCA 7.0.0 in $DELFIN_TOOL_ROOTS."""
    old = tool_shadow.fake_install("orca", "6.1.1", tmp_path / "orca_6_1_1")
    new = tool_shadow.fake_install("orca", "7.0.0", tmp_path / "orca_7_0_0")
    monkeypatch.setattr(qm_runtime, "discover_tool_installations", lambda name: [
        qm_runtime.ResolvedTool(name, "orca", str(old.resolve()), "PATH")])
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    monkeypatch.setenv("DELFIN_TOOL_ROOTS", str(tmp_path / "orca_7_0_0"))
    return old.resolve(), new.resolve()


# --- parsing and requirements ------------------------------------------------

def test_the_orca_banner_gives_the_program_version_not_libxcs():
    assert tool_versions._parse_orca(ORCA_611_BANNER) == (6, 1, 1)
    libxc_only = "Your ORCA version has been built with support for libXC version: 7.0.0\n"
    assert tool_versions._parse_orca(libxc_only) is None
    assert tool_versions._parse_orca("7.0.0\n") == (7, 0, 0)
    assert tool_versions._parse_orca("ORCA 7.0.0") == (7, 0, 0)
    assert tool_versions._parse_orca("This program requires the name of a parameterfile") is None
    assert tool_versions._parse_orca("") is None


def test_a_requirement_is_met_only_by_a_known_version():
    at_least_7 = Requirement(">=", (7,))
    assert at_least_7.met_by((7, 0, 0)) and at_least_7.met_by((7, 1))
    assert not at_least_7.met_by((6, 1, 1))
    assert not at_least_7.met_by(None)
    assert Requirement("==", (6, 1)).met_by((6, 1, 1))
    assert not Requirement("==", (6, 1)).met_by((6, 0, 1))
    assert Requirement("<", (7,)).met_by((6, 1, 1))
    assert not Requirement(">", (7,)).met_by((7, 0, 0))
    assert not Requirement("<=", (6,)).met_by((6, 1))


def test_a_requirement_is_written_in_the_name_or_given_as_min_version():
    assert split_requirement("orca>=7") == ("orca", Requirement(">=", (7,)))
    assert split_requirement("orca", 7) == ("orca", Requirement(">=", (7,)))
    assert split_requirement("orca", "7.0") == ("orca", Requirement(">=", (7, 0)))
    assert split_requirement("orca=6.1") == ("orca", Requirement("==", (6, 1)))
    assert split_requirement("dftb+") == ("dftb+", None)
    for bad in ("orca>=seven", "orca>=", ">=7"):
        with pytest.raises(ValueError):
            split_requirement(bad)
    with pytest.raises(ValueError):
        split_requirement("orca>=7", 7)
    with pytest.raises(ValueError):
        find_tool("orca>=7", scope="path")


# --- several installs --------------------------------------------------------

def test_a_version_requirement_picks_the_install_that_meets_it(two_orcas):
    old, new = two_orcas
    assert find_tool("orca>=7") == str(new)
    assert find_tool("orca", min_version=(7,)) == str(new)
    assert find_tool("orca", min_version=7) == str(new)
    assert find_tool("orca<7") == str(old)
    # The registry's own answer comes first when it meets the requirement.
    assert find_tool("orca>=6") == str(old)
    assert find_tool("orca>=8") is None
    assert [(i.path, i.version, i.source) for i in tool_installs("orca")] == [
        (str(old), (6, 1, 1), "PATH"), (str(new), (7, 0, 0), "env:DELFIN_TOOL_ROOTS")]


def test_the_settings_name_install_roots_too(tool_shadow, tmp_path, monkeypatch):
    new = tool_shadow.fake_install("orca", "7.0.0", tmp_path / "o7" / "bin")
    base = tool_shadow.fake_install("orca", "6.0.1", tmp_path / "o601")
    home = tmp_path / "home"
    home.mkdir()
    (home / ".delfin_settings.json").write_text(
        '{"runtime": {"tool_roots": ["%s"], "local": {"orca_base": "%s"}}}'
        % (tmp_path / "o7", tmp_path / "o601"))
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.delenv("DELFIN_TOOL_ROOTS", raising=False)
    monkeypatch.setattr(qm_runtime, "discover_tool_installations", lambda name: [])
    assert find_tool("orca>=7") == str(new.resolve())
    assert find_tool("orca==6.0") == str(base.resolve())
    assert [i.source for i in tool_installs("orca")] == [
        "settings:runtime.orca_base", "settings:runtime.tool_roots"]


def test_a_plain_lookup_does_not_see_the_extra_roots(tool_shadow, tmp_path, monkeypatch):
    """The ordinary answer is the same with and without a 7 in the roots."""
    before = find_tool("orca")
    tool_shadow.fake_install("orca", "7.0.0", tmp_path / "orca_7_0_0")
    monkeypatch.setenv("DELFIN_TOOL_ROOTS", str(tmp_path / "orca_7_0_0"))
    qm_runtime.clear_resolver_cache()
    assert find_tool("orca") == before
    assert str(tmp_path) not in (find_tool("orca") or "")


def test_a_stand_in_of_a_given_version(tool_shadow):
    exe = str(tool_shadow.stand_in("orca", version="7.0.0"))
    assert find_tool("orca") == exe
    assert find_tool("orca>=7") == exe
    assert find_tool("orca>=7.1") is None
    assert [(i.version, i.source) for i in tool_installs("orca")] == [((7, 0, 0), "stand-in")]
    tool_shadow.hide("orca")
    assert find_tool("orca>=7") is None and tool_installs("orca") == []


# --- the message -------------------------------------------------------------

def test_the_message_names_the_requirement_the_versions_and_the_places(two_orcas):
    old, new = two_orcas
    said = tool_not_found_message("orca>=8")
    assert said.startswith("orca>=8 not found")
    assert f"{old} (6.1.1, PATH)" in said and f"{new} (7.0.0, env:DELFIN_TOOL_ROOTS)" in said
    assert "$DELFIN_ORCA_BINARY" in said and "$DELFIN_TOOL_ROOTS" in said
    assert "settings runtime.tool_roots" in said and "settings runtime.orca_base" in said
    assert tool_not_found_message("orca", min_version=8) == said
    plain = where_tool_is_looked_for("orca")
    assert "$DELFIN_TOOL_ROOTS" not in plain
    assert where_tool_is_looked_for("orca>=8")[:len(plain)] == plain


def test_the_message_says_when_nothing_is_installed(tool_shadow):
    tool_shadow.hide("orca")
    said = tool_not_found_message("orca>=7")
    assert "no install of any version" in said and "looked in:" in said


# --- reading the version: unknown is unknown, and the read is harmless --------

def test_output_that_does_not_parse_is_an_unknown_version(tool_shadow, tmp_path, monkeypatch):
    odd = _script(tmp_path / "odd" / "orca",
                  "echo 'Your ORCA version has been built with support for libXC version: 7.0.0'\n")
    tool_shadow._set("orca", str(odd))
    assert read_version(str(odd), "orca") is None
    assert find_tool("orca>=0") is None
    assert "(unknown, stand-in)" in tool_not_found_message("orca>=7")


def test_a_program_without_a_companion_is_not_run(tool_shadow, tmp_path, monkeypatch):
    """/usr/bin/orca is a screen reader on many desktops: not started."""
    mark = tmp_path / "ran"
    lone = _script(tmp_path / "desk" / "orca", f"touch '{mark}'\necho 'Program Version 9.0.0'\n",
                   companion=False)
    monkeypatch.setattr(qm_runtime, "discover_tool_installations", lambda name: [])
    monkeypatch.setenv("HOME", str(tmp_path / "home"))  # no ORCA unpacked in ~
    monkeypatch.setenv("DELFIN_TOOL_ROOTS", str(lone.parent))
    assert [i.version for i in tool_installs("orca")] == [None]
    assert find_tool("orca>=7") is None
    assert not mark.exists()


def test_the_read_is_cached_per_file_and_redone_after_a_reinstall(tmp_path):
    tool_versions.clear_version_cache()
    count = tmp_path / "count"
    exe = _script(tmp_path / "o" / "orca",
                  f"echo x >> '{count}'\necho 'Program Version 6.1.1  -  RELEASE   -'\n")
    assert read_version(str(exe), "orca") == (6, 1, 1)
    assert read_version(str(exe), "orca") == (6, 1, 1)
    assert count.read_text().count("x") == 1
    exe.write_text(exe.read_text().replace("6.1.1", "7.0.0"))
    st = exe.stat()
    os.utime(exe, ns=(st.st_atime_ns, st.st_mtime_ns + 10**9))
    assert read_version(str(exe), "orca") == (7, 0, 0)
    assert count.read_text().count("x") == 2
    tool_versions.clear_version_cache()


def test_the_read_runs_in_an_empty_directory_with_stdin_closed(tmp_path, monkeypatch):
    """The program is started where it can open no input and leave nothing."""
    tool_versions.clear_version_cache()
    seen = tmp_path / "seen"
    exe = _script(tmp_path / "o" / "orca",
                  f"ls -A > '{seen}'\npwd >> '{seen}'\ncat >> '{seen}'\n"
                  "touch leftover.gbw\necho 'Program Version 6.1.1'\n")
    here = tmp_path / "caller"
    here.mkdir()
    monkeypatch.chdir(here)
    assert read_version(str(exe), "orca") == (6, 1, 1)
    lines = seen.read_text().splitlines()
    assert len(lines) == 1, lines  # empty directory listing, the pwd, nothing read from stdin
    workdir = Path(lines[0])
    assert workdir != here and not workdir.exists()
    assert list(here.iterdir()) == []
    tool_versions.clear_version_cache()


def test_the_read_does_not_wait_on_the_callers_stdin(tmp_path):
    """A caller whose stdin stays open (a dashboard, a terminal) is not
    handed to the program: an ORCA that reads its input does not block."""
    import subprocess
    import sys

    exe = _script(tmp_path / "o" / "orca", "cat >/dev/null\necho 'Program Version 6.1.1'\n")
    tree = str(Path(tool_versions.__file__).resolve().parents[1])
    code = ("import sys; from delfin import tool_versions as t; t.READ_TIMEOUT = 5; "
            "print(t.read_version(sys.argv[1], 'orca'))")
    child = subprocess.Popen([sys.executable, "-c", code, str(exe)], cwd=tree,
                             env={**os.environ, "PYTHONPATH": tree},
                             stdin=subprocess.PIPE, stdout=subprocess.PIPE)
    try:
        out = child.stdout.read().decode()
        child.wait(timeout=60)
    finally:
        child.stdin.close()
    assert out.strip() == "(6, 1, 1)", out


def test_a_timeout_is_unknown_and_asked_again(tmp_path, monkeypatch):
    tool_versions.clear_version_cache()
    count = tmp_path / "count"
    exe = _script(tmp_path / "o" / "orca", f"echo x >> '{count}'\nsleep 20\n")
    monkeypatch.setattr(tool_versions, "READ_TIMEOUT", 0.5)
    assert read_version(str(exe), "orca") is None
    assert read_version(str(exe), "orca") is None
    assert count.read_text().count("x") == 2
    tool_versions.clear_version_cache()


def test_a_program_without_a_reader_has_an_unknown_version(tool_shadow):
    exe = str(tool_shadow.stand_in("crest"))
    assert read_version(exe, "crest") is None
    assert find_tool("crest>=2") is None
    assert "cannot read a crest version" in tool_not_found_message("crest>=2")


# --- the host's own ORCA, where there is one ----------------------------------

def test_the_hosts_orca_says_its_version_and_leaves_nothing(tmp_path, monkeypatch):
    orca = find_tool("orca")
    if not orca or not qm_runtime.is_orca_dir(Path(orca).parent):
        pytest.skip("no ORCA on this host")
    tool_versions.clear_version_cache()
    monkeypatch.chdir(tmp_path)
    version = read_version(orca, "orca")
    assert version is not None and version[0] >= 4, version
    assert list(tmp_path.iterdir()) == []
    # A requirement the ordinary answer meets is answered by it.
    assert find_tool("orca", min_version=version) == orca
    assert find_tool("orca", min_version=version[0] + 100) is None
    tool_versions.clear_version_cache()
