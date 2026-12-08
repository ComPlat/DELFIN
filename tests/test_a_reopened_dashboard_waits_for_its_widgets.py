"""A reopened dashboard waits for the state of all its widgets.

A session kept for four hours was reopened from the launcher and stayed at
"Loading widget..." for good. The kernel answered (15 MB for a fresh
dashboard, more after hours); the widget manager had given the answer four
seconds and fallen back to one request per model, thousands at once.

The bundles below are written here rather than read off this machine, so the
test says what DELFIN does on every version it claims to support instead of
what this host happens to have installed:

- the two shapes the timeout has shipped in -- ``setTimeout(...,4e3)``
  (jupyterlab_widgets 3.0.17) and ``const CONTROL_COMM_TIMEOUT = 4000;``
  with the name passed as the timer's delay (3.0.16). Both excerpts are cut
  from the shipped files, so they are the artifact and not a memory of it;
- the two orders Voila searches its lab extensions in -- the extra path
  first (0.5.13) and after the installed ones (0.5.11), where a copy under
  the extra path is written and never served.

Every test that states a guarantee drives ``cli_voila.main``: the launcher
is what has to keep the promise, and a helper that returns a directory
proves only that the helper returns a directory.
"""

from __future__ import annotations

import os
from pathlib import Path

import pytest

from delfin import cli_voila

# -- the bundles -----------------------------------------------------------

#: Minified, as jupyterlab_widgets 3.0.17 ships it (32.3281b05d23655ae8.js).
_MINIFIED_MANAGER = (
    'o.send({method:"request_states"},{})'
    ',setTimeout(()=>l("Control comm did not respond in time"),4e3)})),'
    'o.close()'
)

#: Minified, as Voila's own copy of the ipywidgets 8 manager ships it.
_MINIFIED_VOILA = (
    'r.send({method:"request_states"},{})'
    ',setTimeout((()=>i("Control comm did not respond in time")),4e3)})),'
    'r.close()'
)

#: As tsc writes it, the shape jupyterlab_widgets 3.0.16 ships
#: (static/packages_base-manager_lib_index_js.*.js in the 3.0.16 wheel).
#: The message is in single quotes there, and the constant is the delay.
_UNMINIFIED_MANAGER = """\
const CONTROL_COMM_TIMEOUT = 4000;
async function _loadFromKernel() {
    try {
        const comm = this._create_comm('jupyter.widget.control', undefined);
        await new Promise((resolve, reject) => {
            comm.on_msg((msg) => resolve(msg));
            comm.on_close(() => reject('Control comm was closed too early'));
            comm.send({ method: 'request_states' }, {});
            setTimeout(() => reject('Control comm did not respond in time'), CONTROL_COMM_TIMEOUT);
            initComm.close();
        });
    }
    catch (error) {
        return this._loadFromKernelModels();
    }
}
"""

_MANAGER = "@jupyter-widgets/jupyterlab-manager"
_VOILA8 = "@voila-dashboards/widgets-manager8"

_MANAGER_FILE = f"{_MANAGER}/static/32.3281b05d23655ae8.js"
_VOILA_FILE = f"{_VOILA8}/static/324.ee1c7d64c48a4b927622.js"
_TSC_FILE = f"{_MANAGER}/static/packages_base-manager_lib_index_js.13941b47.js"


def _install(share: Path, extension: str, name: str, text: str) -> Path:
    """One installed lab extension, as the packages lay it out."""
    static = share / extension / "static"
    static.mkdir(parents=True, exist_ok=True)
    (static.parent / "package.json").write_text(
        '{{"name": "{}", "version": "0.0.0"}}'.format(extension.split("/")[-1]),
        encoding="utf-8")
    js = static / name
    js.write_text(text, encoding="utf-8")
    return js


def _search(share: Path, *, extra_first: bool):
    """Voila's own search list, for one of the two orders it has shipped.

    The signature is the installed function's: ``get_voila_labextensions_path(
    extra_paths)``, where *extra_paths* is the list handed to
    ``VoilaConfiguration.extra_labextensions_path``. 0.5.13 prepends it to
    the installed directories, 0.5.11 appends it after them.

    A stand-in for the installed package, the way a test supplies a binary
    on PATH: the order is the thing under test, and installing a second
    Voila to get it would tie the test to a machine.
    """
    def resolve(extra_paths=None) -> list:
        extra = [str(path) for path in (extra_paths or [])]
        installed = str(share)
        return extra + [installed] if extra_first else [installed] + extra

    return resolve


@pytest.fixture
def launched(monkeypatch, tmp_path):
    """Run ``cli_voila.main([])`` and give back what it started.

    The launcher itself is real; only the server it would exec is captured,
    the way the launcher tests in test_cli_voila.py do it.
    """
    state = {"cmd": [], "env": {}}

    def run(_cmd, _env, check):
        class Result:
            returncode = 0

        return Result()

    class FakeProc:
        def wait(self):
            return 0

        def terminate(self):
            pass

    def popen(cmd, env=None, **_kwargs):
        state["cmd"] = list(cmd)
        state["env"] = env or {}
        return FakeProc()

    root = tmp_path / "home"
    package = tmp_path / "package"
    root.mkdir()
    package.mkdir()
    notebook = package / "delfin_dashboard.ipynb"
    notebook.write_text('{"cells": []}', encoding="utf-8")

    monkeypatch.setenv("DELFIN_VOILA_ROOT_DIR", str(root))
    # The launcher exports its lifeline to the server it starts; register
    # the names so monkeypatch removes them again after the test.
    for name in ("DELFIN_LIFELINE_PID", "DELFIN_LIFELINE_TICKS", "DELFIN_LAUNCH_CWD"):
        monkeypatch.setenv(name, "")
        monkeypatch.delenv(name)
    monkeypatch.setenv("XDG_CACHE_HOME", str(tmp_path / "cache"))
    monkeypatch.setenv("XDG_RUNTIME_DIR", str(tmp_path / "runtime"))
    monkeypatch.setattr(cli_voila, "_voila_is_available", lambda: True)
    monkeypatch.setattr(cli_voila, "_find_notebook", lambda: str(notebook))
    monkeypatch.setattr(cli_voila, "_prepare_voila_env",
                        lambda open_browser: {})
    monkeypatch.setattr(cli_voila, "_get_voila_static_root",
                        lambda: "/tmp/voila-static")
    monkeypatch.setattr(cli_voila, "_select_port", lambda port: port)
    monkeypatch.setattr(cli_voila, "_wait_for_port",
                        lambda host, port, timeout=10.0: False)
    monkeypatch.setattr(cli_voila.subprocess, "run", run)
    monkeypatch.setattr(cli_voila.subprocess, "Popen", popen)

    def launch(wait_dir: Path) -> dict:
        monkeypatch.setattr(cli_voila, "_private_runtime_dir",
                            lambda fits: str(wait_dir))
        try:
            cli_voila.main([])
        except SystemExit as exc:
            assert exc.code == 0
        return state

    return launch


def _flag(state: dict) -> list:
    prefix = "--VoilaConfiguration.extra_labextensions_path="
    return [arg for arg in state["cmd"] if arg.startswith(prefix)]


def _overlay_of(state: dict) -> Path:
    return Path(_flag(state)[0].split("=", 1)[1])


# -- the guarantee: the server is given a copy it really serves ------------

def test_the_launch_serves_a_manager_that_waits_longer(launched, monkeypatch,
                                                       tmp_path, capsys):
    """3.0.17, Voila 0.5.13's order: the chunk the page loads is patched and
    is the file the server hands the browser."""
    share = tmp_path / "share"
    _install(share, _MANAGER, Path(_MANAGER_FILE).name, _MINIFIED_MANAGER)
    _install(share, _VOILA8, Path(_VOILA_FILE).name, _MINIFIED_VOILA)
    monkeypatch.setattr("voila.utils.get_voila_labextensions_path",
                        _search(share, extra_first=True))
    runtime = tmp_path / "runtime"
    runtime.mkdir(mode=0o700)

    state = launched(runtime)

    assert _flag(state) == [
        "--VoilaConfiguration.extra_labextensions_path="
        + str(runtime / "voila-labextensions")]
    served = _overlay_of(state) / _MANAGER_FILE
    assert ",120000)" in served.read_text(encoding="utf-8")
    assert "Control comm did not respond in time" in served.read_text(
        encoding="utf-8")
    assert "waits only" not in capsys.readouterr().err


def test_the_tsc_bundle_waits_longer_too(launched, monkeypatch, tmp_path):
    """jupyterlab_widgets 3.0.16 ships the manager as tsc wrote it, with the
    timeout named and passed to the timer. The minified regex finds nothing
    there, so a launcher that reported success by patching Voila's own copy
    leaves the page on its 4 s."""
    share = tmp_path / "share"
    _install(share, _MANAGER, Path(_TSC_FILE).name, _UNMINIFIED_MANAGER)
    monkeypatch.setattr("voila.utils.get_voila_labextensions_path",
                        _search(share, extra_first=True))
    runtime = tmp_path / "runtime"
    runtime.mkdir(mode=0o700)

    state = launched(runtime)

    text = (_overlay_of(state) / _TSC_FILE).read_text(encoding="utf-8")
    assert "const CONTROL_COMM_TIMEOUT = 120000;" in text
    assert "CONTROL_COMM_TIMEOUT = 4000" not in text
    # The call site keeps the name: that is what makes the one edit enough.
    assert ", CONTROL_COMM_TIMEOUT);" in text


def test_a_voila_that_searches_the_copy_last_says_it_does_not_take_effect(
        launched, monkeypatch, tmp_path, capsys):
    """Voila 0.5.11 appends the extra path after the installed ones. The
    copy would be written and never served -- so the launch must not claim
    it, and must say why in words a person can act on."""
    share = tmp_path / "share"
    _install(share, _MANAGER, Path(_MANAGER_FILE).name, _MINIFIED_MANAGER)
    monkeypatch.setattr("voila.utils.get_voila_labextensions_path",
                        _search(share, extra_first=False))
    runtime = tmp_path / "runtime"
    runtime.mkdir(mode=0o700)

    state = launched(runtime)

    assert _flag(state) == []
    err = capsys.readouterr().err
    assert "after the installed ones" in err
    assert "Loading widget..." in err
    # And the copy is not left behind to be served by some later Voila.
    assert not list((runtime / "voila-labextensions").rglob("*.js"))


def test_patching_only_voilas_own_manager_is_not_reported_as_success(
        launched, monkeypatch, tmp_path, capsys):
    """The page takes its manager from jupyterlab_widgets. Patching Voila's
    copy instead changes nothing it loads."""
    share = tmp_path / "share"
    _install(share, _VOILA8, Path(_VOILA_FILE).name, _MINIFIED_VOILA)
    monkeypatch.setattr("voila.utils.get_voila_labextensions_path",
                        _search(share, extra_first=True))
    runtime = tmp_path / "runtime"
    runtime.mkdir(mode=0o700)

    state = launched(runtime)

    assert _flag(state) == []
    assert _MANAGER in capsys.readouterr().err


def test_a_manager_in_an_unknown_shape_is_named_not_guessed(
        launched, monkeypatch, tmp_path, capsys):
    """Neither shipped shape, and Voila's own copy patchable: the refusal
    names the manager the page loads instead of patching something else."""
    share = tmp_path / "share"
    _install(share, _MANAGER, Path(_MANAGER_FILE).name,
             _MINIFIED_MANAGER.replace("4e3", "4000"))
    _install(share, _VOILA8, Path(_VOILA_FILE).name, _MINIFIED_VOILA)
    monkeypatch.setattr("voila.utils.get_voila_labextensions_path",
                        _search(share, extra_first=True))
    runtime = tmp_path / "runtime"
    runtime.mkdir(mode=0o700)

    state = launched(runtime)

    assert _flag(state) == []
    assert _MANAGER in capsys.readouterr().err


def test_a_voila_that_cannot_be_asked_is_not_assumed_to_serve_the_copy(
        launched, monkeypatch, tmp_path, capsys):
    """A search order that cannot be read is a refusal with a reason, not a
    silently inert overlay."""
    def broken(extra_paths=None):
        raise ImportError("no voila here")

    monkeypatch.setattr("voila.utils.get_voila_labextensions_path", broken)
    runtime = tmp_path / "runtime"
    runtime.mkdir(mode=0o700)

    state = launched(runtime)

    assert _flag(state) == []
    assert "search path could not be read" in capsys.readouterr().err


# -- the overlay directory -------------------------------------------------

def test_a_directory_others_can_write_is_refused_out_loud(
        launched, monkeypatch, tmp_path, capsys):
    """The browser runs what is in the overlay directory: one another
    account can write would hand them the page. Refused -- and said, so a
    slow reopen is not mistaken for a working one.

    Windows has no POSIX mode bits: its per-user runtime directory is
    protected by an ACL instead, and the launcher applies no mode check
    there. That documented outcome is asserted rather than skipped.
    """
    share = tmp_path / "share"
    _install(share, _MANAGER, Path(_MANAGER_FILE).name, _MINIFIED_MANAGER)
    monkeypatch.setattr("voila.utils.get_voila_labextensions_path",
                        _search(share, extra_first=True))
    runtime = tmp_path / "runtime"
    runtime.mkdir(mode=0o700)
    open_dir = runtime / "voila-labextensions"
    open_dir.mkdir(mode=0o777)
    os.chmod(open_dir, 0o777)

    state = launched(runtime)

    if os.name == "nt":
        assert _flag(state), "an ACL-protected runtime dir is not refused"
        return
    assert _flag(state) == []
    assert "not this user's own directory" in capsys.readouterr().err
    assert not list(open_dir.rglob("*.js"))


def test_a_symlinked_overlay_is_refused_and_writes_nothing_through_it(
        launched, monkeypatch, tmp_path):
    """Someone else's directory reached through a link: the copy would be
    written into a tree that is not this user's."""
    share = tmp_path / "share"
    _install(share, _MANAGER, Path(_MANAGER_FILE).name, _MINIFIED_MANAGER)
    monkeypatch.setattr("voila.utils.get_voila_labextensions_path",
                        _search(share, extra_first=True))
    runtime = tmp_path / "runtime"
    runtime.mkdir(mode=0o700)
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir(mode=0o700)
    (runtime / "voila-labextensions").symlink_to(elsewhere,
                                                target_is_directory=True)

    state = launched(runtime)

    assert _flag(state) == []
    assert not list(elsewhere.rglob("*.js"))


def test_another_servers_leftover_file_is_not_served(launched, monkeypatch,
                                                     tmp_path):
    """One runtime directory is shared by every server of this user. A
    package.json left in the overlay would add an extension to the page,
    and an old chunk would shadow the installed one."""
    share = tmp_path / "share"
    _install(share, _MANAGER, Path(_MANAGER_FILE).name, _MINIFIED_MANAGER)
    monkeypatch.setattr("voila.utils.get_voila_labextensions_path",
                        _search(share, extra_first=True))
    runtime = tmp_path / "runtime"
    runtime.mkdir(mode=0o700)
    overlay = runtime / "voila-labextensions"
    overlay.mkdir(mode=0o700)
    stray = overlay / "@someone-else/extension/package.json"
    stray.parent.mkdir(parents=True)
    stray.write_text('{"name": "@someone-else/extension"}', encoding="utf-8")
    stale = overlay / _MANAGER / "static/9.stale.js"
    stale.parent.mkdir(parents=True)
    stale.write_text("old", encoding="utf-8")

    launched(runtime)

    assert not stray.exists()
    assert not stale.exists()
    assert sorted(p.name for p in overlay.rglob("*") if p.is_file()) == [
        Path(_MANAGER_FILE).name]


def test_the_write_does_not_follow_a_temporary_name_another_can_take(
        launched, monkeypatch, tmp_path):
    """The intermediate file used to have a fixed name. In a directory two
    servers share, one starting can then write through whatever is at that
    name -- a symlink another account planted included."""
    share = tmp_path / "share"
    _install(share, _MANAGER, Path(_MANAGER_FILE).name, _MINIFIED_MANAGER)
    monkeypatch.setattr("voila.utils.get_voila_labextensions_path",
                        _search(share, extra_first=True))
    runtime = tmp_path / "runtime"
    runtime.mkdir(mode=0o700)
    overlay = runtime / "voila-labextensions"
    overlay.mkdir(mode=0o700)
    outside = tmp_path / "outside"
    outside.write_text("untouched", encoding="utf-8")
    planted = overlay / (_MANAGER_FILE + ".tmp")
    planted.parent.mkdir(parents=True)
    planted.symlink_to(outside)

    launched(runtime)

    assert outside.read_text() == "untouched"


# -- the shapes that are left alone (control: green on both sides) ---------

@pytest.mark.parametrize("text", [
    "no timeout at all",
    _MINIFIED_MANAGER.replace("4e3", "5e3"),      # another release
    _MINIFIED_MANAGER * 2,                        # twice: not guessed at
    # A timer this module was never measured against: a bare `,4e3)` is
    # another wait, and shortening it would be a different change.
    'requestAnimationFrame(()=>i("later"),4e3),o.close()',
])
def test_a_bundle_that_is_not_the_expected_one_is_left_alone(
        launched, monkeypatch, tmp_path, text):
    share = tmp_path / "share"
    _install(share, _MANAGER, Path(_MANAGER_FILE).name, text)
    monkeypatch.setattr("voila.utils.get_voila_labextensions_path",
                        _search(share, extra_first=True))
    runtime = tmp_path / "runtime"
    runtime.mkdir(mode=0o700)

    state = launched(runtime)

    assert _flag(state) == []
    overlay = runtime / "voila-labextensions"
    assert not [p for p in overlay.rglob("*") if p.is_file()]


def test_a_named_constant_that_no_timer_uses_is_left_alone(tmp_path):
    """3.0.16 defines ``CONTROL_COMM_TIMEOUT`` and passes it to the timer.
    A bundle that only declares it is not that code."""
    from delfin.dashboard import widget_state_wait as wsw

    declared_only = _UNMINIFIED_MANAGER.replace(
        ", CONTROL_COMM_TIMEOUT);", ", 4000);")
    assert wsw.patched(declared_only) is None
    assert ",120000)" in wsw.patched(_MINIFIED_MANAGER)


def test_the_flag_is_assembled_where_the_server_is_started():
    """The flag reaches the command a person's launch runs: the launcher's
    own argv. A helper nothing calls would satisfy the tests above and
    change nothing anyone starts."""
    import inspect

    source = inspect.getsource(cli_voila.main)
    assert "*_widget_wait_args()," in source
