"""The cluster-tunnel state dirs follow the home the process is using.

WHY THIS FILE EXISTS. ``delfin.remote.state_dirs`` creates ctun's config and
cache directories (``~/.config/cluster-tunnel``, ``~/.cache/cluster-tunnel``)
so that every cage masks them before anything can be planted in them. It is
reached on the ordinary tool path: ``_doc_executor.execute("read_file", ...)``
-> the permission gate -> ``sandbox.runtime_masked_dirs``
(``delfin/agent/sandbox.py:1326``) -> ``state_dirs``.

The directories were built from appdirs, which expands ``~`` through
``os.path.expanduser`` -- that is ``$HOME``, never ``Path.home()``. Every
other state sink of this product follows ``Path.home()``
(``state_paths.state_root`` and the whole ``USER_STATE_SINKS`` table), and the
suite redirects a home the way ``tests/conftest.py:_already_isolated`` does:
``monkeypatch.setattr(Path, "home", ...)``, leaving ``$HOME`` alone. About
forty test files do the same. For those, ``state_dirs`` returned the REAL
user's directories and then created them: measured 2026-12-07 in review, and
here -- on the base (``dbf6cfcd4``), driving the real dispatch with
``Path.home`` pointed at a scratch directory, created
``<real home>/.config/cluster-tunnel`` and ``<real home>/.cache/cluster-tunnel``.

SEMANTICS measured here, each through a real entry point:

* a process whose ``$HOME`` and ``Path.home`` agree (every real run) gets
  exactly what it got before -- the same two directories, unchanged;
* a process that moved its home gets them in the new home, and the real one
  is untouched;
* ``$XDG_CONFIG_HOME`` / ``$XDG_CACHE_HOME`` still decide, at call time;
* the two other doors that read the same list (the process cage's tmpfs
  options and the session's doors) follow the same home.

The real home is never written to or read for content here: the assertions
compare two fake homes the test owns, so the test proves the mapping without
depending on what the machine's own home contains.
"""

from __future__ import annotations

import os
from pathlib import Path

import pytest

from delfin.agent import sandbox
from delfin.agent.api_client import KitToolPermissions, _doc_executor

CTUN = "cluster-tunnel"


def _ctun_dirs(root: Path) -> set[str]:
    """The ctun directories that exist under ``root``."""
    try:
        return {str(p.resolve()) for p in root.rglob(CTUN) if p.is_dir()}
    except OSError:                                               # pragma: no cover
        return set()


@pytest.fixture()
def moved_home(tmp_path, monkeypatch):
    """A home the test owns, moved the way ``conftest`` moves one.

    ``$HOME`` and the XDG variables keep pointing at a second directory of
    the test's own, so the REAL home is never a candidate for anything the
    code under test builds -- and the assertion at the end can say that the
    directory ``$HOME`` names was left alone, which is the property a person
    cares about.
    """
    env_home = tmp_path / "env-home"
    env_home.mkdir()
    reported = tmp_path / "reported-home"
    reported.mkdir()
    monkeypatch.setenv("HOME", str(env_home))
    monkeypatch.delenv("XDG_CONFIG_HOME", raising=False)
    monkeypatch.delenv("XDG_CACHE_HOME", raising=False)
    monkeypatch.delenv("CTUN_CONFIG", raising=False)
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: reported))
    return env_home, reported


def test_a_moved_home_gets_ctuns_dirs_and_the_other_one_stays_clean(moved_home):
    """The defect: the directories landed in the home the process left behind.

    ``reported`` is where this process says its home is; ``env_home`` is what
    ctun's own layout is built from. On the base this created the two
    directories under ``env_home`` -- a home the process had stopped using,
    and, in the suite's own convention, the operator's real one.
    """
    env_home, reported = moved_home
    before = _ctun_dirs(env_home)

    from delfin.remote import state_dirs
    dirs = {str(Path(d).resolve()) for d in state_dirs()}

    assert _ctun_dirs(reported) == dirs, (
        f"the directories did not follow the process home: {dirs} vs "
        f"{_ctun_dirs(reported)}")
    assert {str(reported / ".config" / CTUN),
            str(reported / ".cache" / CTUN)} <= dirs, dirs
    assert _ctun_dirs(env_home) == before, (
        "the home the process left behind was written to: "
        f"{_ctun_dirs(env_home) - before}")


def test_the_real_dispatch_creates_nothing_in_the_home_it_left(moved_home,
                                                              tmp_path):
    """The path the review measured: a tool call, not a direct import.

    ``read_file`` is the cheapest call that reaches the cage list, and it is
    the call ``tests/test_the_tool_surface_is_exercised.py`` makes for every
    advertised tool before anything else.
    """
    env_home, reported = moved_home
    ws = tmp_path / "ws"
    ws.mkdir()
    (ws / "f.txt").write_text("one\n", encoding="utf-8")
    perms = KitToolPermissions(mode="default", workspace=str(ws),
                               confirm_callback=lambda *a: False)
    before = _ctun_dirs(env_home)

    out = str(_doc_executor.execute("read_file", {"path": "f.txt"}, perms))

    assert "one" in out, out
    assert _ctun_dirs(env_home) == before, (
        "a read created ctun's directories in the home the process left "
        f"behind: {_ctun_dirs(env_home) - before}")
    assert _ctun_dirs(reported), "they are created where the cage needs them"


def test_both_doors_that_read_the_list_follow_the_same_home(moved_home,
                                                            tmp_path):
    """The cage's masks and the session's doors are the same directories.

    ``_process_cage_options`` and ``_session_doors`` each resolve the list
    again at build time; a home moved between the two must not split them.
    """
    env_home, reported = moved_home
    from delfin.agent import api_client as A
    expected = {str(reported / ".config" / CTUN),
                str(reported / ".cache" / CTUN)}

    masked = {str(Path(d).resolve()) for d in sandbox.runtime_masked_dirs()
              if CTUN in d}
    opts = A._process_cage_options()
    tmpfs = {os.path.realpath(opts[i + 1]) for i, o in enumerate(opts)
             if o == "--tmpfs"}
    doors = {os.path.realpath(d) for d in A._session_doors() if CTUN in d}

    assert masked == expected, masked
    assert expected <= tmpfs, sorted(expected - tmpfs)
    assert doors == expected, doors
    assert _ctun_dirs(env_home) == set(), _ctun_dirs(env_home)


def test_the_xdg_variables_decide_at_call_time(tmp_path, monkeypatch):
    """Explicit XDG roots are followed: the control that holds on both trees.

    This is the behaviour the base already had (ctun asks appdirs at call
    time), kept here so a future change that re-anchors paths cannot quietly
    drop it -- and named as a control in scratch/PR.md, because it is green
    on the base.
    """
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))
    cfg = tmp_path / "xdg-config"
    cache = tmp_path / "xdg-cache"
    monkeypatch.setenv("XDG_CONFIG_HOME", str(cfg))
    monkeypatch.setenv("XDG_CACHE_HOME", str(cache))

    from delfin.remote import state_dirs
    dirs = {str(Path(d).resolve()) for d in state_dirs()}

    assert {str((cfg / CTUN).resolve()), str((cache / CTUN).resolve())} <= dirs, dirs


def test_a_moved_home_moves_the_xdg_roots_too(moved_home, tmp_path,
                                              monkeypatch):
    """The second anchor: with XDG roots set, the home still decides.

    appdirs is steered by two things, and ``$HOME`` is only the first.  With
    ``XDG_CONFIG_HOME`` and ``XDG_CACHE_HOME`` set to directories outside the
    home -- which is what a great many desktops do -- appdirs builds ctun's
    directories under those roots and never mentions ``$HOME`` at all, so a
    path built from them is inside neither home.  A process that moved its
    home then wrote into the USER'S XDG directories: the home it left behind,
    by another name.

    Input: both XDG roots set to the test's own scratch directories, and
    ``Path.home`` moved the way ``conftest`` moves it.
    Output: ctun's directories under the moved home's ``.config``/``.cache``;
    neither XDG root created.  On the base: both created under the XDG roots
    and nothing under the moved home.
    """
    env_home, reported = moved_home
    cfg = tmp_path / "xdg-config"
    cache = tmp_path / "xdg-cache"
    monkeypatch.setenv("XDG_CONFIG_HOME", str(cfg))
    monkeypatch.setenv("XDG_CACHE_HOME", str(cache))

    from delfin.remote import state_dirs
    dirs = {str(Path(d).resolve()) for d in state_dirs()}

    assert {str(reported / ".config" / CTUN),
            str(reported / ".cache" / CTUN)} <= dirs, dirs
    assert _ctun_dirs(cfg) == set(), (
        f"the user's XDG config root was written to: {_ctun_dirs(cfg)}")
    assert _ctun_dirs(cache) == set(), (
        f"the user's XDG cache root was written to: {_ctun_dirs(cache)}")


def test_an_ordinary_process_gets_exactly_what_it_got_before(tmp_path,
                                                              monkeypatch):
    """The control: when the two homes agree, the answer is unchanged.

    Every real run is this case. It has to stay byte-identical to the base
    answer, which is why the re-anchoring is the identity here rather than a
    second copy of ctun's layout.
    """
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.delenv("XDG_CONFIG_HOME", raising=False)
    monkeypatch.delenv("XDG_CACHE_HOME", raising=False)
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))

    from cluster_tunnel import paths as ctun_paths
    from delfin.remote import state_dirs

    dirs = [str(Path(d).resolve()) for d in state_dirs()]
    assert dirs[:2] == [str(ctun_paths.config_dir().resolve()),
                        str(ctun_paths.cache_dir().resolve())], dirs


@pytest.mark.parametrize("value", ["rel-config", "~/rel-config"])
def test_a_relative_xdg_root_is_not_moved_away_from_where_ctun_reads(
        moved_home, tmp_path, monkeypatch, value):
    """A relative XDG root names no place in any home: it is left where ctun reads.

    appdirs joins ``$XDG_CONFIG_HOME`` as it stands, ``~`` unexpanded, so a
    relative value puts ctun's config directory under whatever directory the
    process stands in -- and that is the directory ctun reads its
    ``config.yaml`` from, so it is the one the cage has to mask.  The XDG
    specification calls such a value invalid; it is not a home, so a moved
    home is no reason to move it.

    Input: ``Path.home`` moved, ``$XDG_CONFIG_HOME`` relative, the process
    standing in a scratch directory.  Output: ctun's own config directory,
    resolved where the process stands, is in the list -- as on main.  Before
    (the re-anchoring as first written): the relative root was taken as an
    anchor and the directory listed under the moved home's ``.config``
    instead, so the place ctun reads was neither created nor masked.
    The ``~/`` spelling is a control: it was never re-anchored (appdirs
    keeps the ``~`` literal), and it stays where ctun reads it.
    """
    env_home, reported = moved_home
    here = tmp_path / "cwd"
    here.mkdir()
    monkeypatch.chdir(here)
    monkeypatch.setenv("XDG_CONFIG_HOME", value)

    from cluster_tunnel import paths as ctun_paths
    from delfin.remote import state_dirs
    ctun_reads = str((here / ctun_paths.config_dir()).resolve())

    dirs = {str(Path(d).resolve()) for d in state_dirs()}

    assert ctun_reads in dirs, (ctun_reads, dirs)
    assert str(reported / ".config" / CTUN) not in dirs, dirs
    assert _ctun_dirs(env_home) == set(), _ctun_dirs(env_home)


def test_the_directories_made_for_a_moved_home_are_owner_only(moved_home):
    """ctun's directories hold its ssh config and control sockets: 0700.

    A control (the mode was already passed to ``mkdir``): created under the
    moved home, neither directory is readable by group or others.
    """
    _env_home, reported = moved_home
    from delfin.remote import state_dirs
    state_dirs()
    for leaf in (reported / ".config" / CTUN, reported / ".cache" / CTUN):
        assert leaf.is_dir(), leaf
        assert leaf.stat().st_mode & 0o077 == 0, oct(leaf.stat().st_mode)
