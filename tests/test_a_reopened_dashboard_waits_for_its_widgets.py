"""A reopened dashboard waits for the state of all its widgets.

Pi, 2026-12-04: a session kept for four hours was reopened from the
launcher and stayed at "Loading widget..." for good. The kernel answered
(15 MB for a fresh dashboard, more after hours); Voila's widget manager
had given the answer four seconds and fallen back to one request per
model, about 16 000 at once.
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

import pytest

from delfin.dashboard import widget_state_wait as wsw

_CHUNK = ('x.send({method:"request_states"},{}),setTimeout((()=>i('
          '"Control comm did not respond in time")),4e3)})),r.close()')
# jupyterlab_widgets 3.0.x writes it without the extra parentheses.
_LAB_CHUNK = ('o.send({method:"request_states"},{}),setTimeout(()=>l('
              '"Control comm did not respond in time"),4e3)}),o.close()')


def _install(base: Path, manager: str, text: str, name: str = "324.ab.js") -> Path:
    if "/" not in manager:
        manager = "@voila-dashboards/" + manager
    static = base / manager / "static"
    static.mkdir(parents=True)
    (static.parent / "package.json").write_text("{}")
    js = static / name
    js.write_text(text, encoding="utf-8")
    (static / "remoteEntry.cd.js").write_text("entry", encoding="utf-8")
    return js


def test_the_copy_waits_longer_and_the_installed_bundle_is_untouched(tmp_path):
    installed = tmp_path / "share"
    original = _install(installed, "widgets-manager8", _CHUNK)
    dest = tmp_path / "overlay"
    assert wsw.build_overlay(dest, paths=[str(installed)]) == str(dest)
    copy = dest / "@voila-dashboards/widgets-manager8/static/324.ab.js"
    assert copy.read_text() == _CHUNK.replace(",4e3)", f",{wsw.WAIT_MS})")
    assert original.read_text() == _CHUNK
    # Only the chunk: no package.json, so the extension list is Voila's own,
    # and no other file shadows the installed one.
    assert sorted(p.name for p in dest.rglob("*") if p.is_file()) == ["324.ab.js"]


def test_the_manager_the_page_loads_is_patched(tmp_path):
    """The page takes its widget manager from jupyterlab_widgets' lab
    extension (measured in the browser, Voila 0.5.13): that one must wait."""
    installed = tmp_path / "share"
    _install(installed, "@jupyter-widgets/jupyterlab-manager", _LAB_CHUNK, "32.ef.js")
    dest = tmp_path / "overlay"
    assert wsw.build_overlay(dest, paths=[str(installed)]) == str(dest)
    copy = dest / "@jupyter-widgets/jupyterlab-manager/static/32.ef.js"
    assert copy.read_text() == _LAB_CHUNK.replace(",4e3)", f",{wsw.WAIT_MS})")


def test_the_first_installed_copy_is_the_one_patched(tmp_path):
    """Voila serves the first file it finds along its paths: the overlay
    must be made from that one, or it would replace it with another
    version's code."""
    first = tmp_path / "user"
    second = tmp_path / "sys"
    _install(first, "widgets-manager8", _CHUNK + "/*first*/")
    _install(second, "widgets-manager8", _CHUNK + "/*second*/")
    dest = tmp_path / "overlay"
    wsw.build_overlay(dest, paths=[str(first), str(second)])
    text = (dest / "@voila-dashboards/widgets-manager8/static/324.ab.js").read_text()
    assert "/*first*/" in text and f",{wsw.WAIT_MS})" in text


@pytest.mark.parametrize("text", [
    "no timeout at all",
    _CHUNK.replace("4e3", "5e3"),          # another Voila: not guessed at
    _CHUNK + _CHUNK,                       # twice: not guessed at either
])
def test_a_bundle_that_is_not_the_expected_one_is_left_alone(tmp_path, text):
    installed = tmp_path / "share"
    _install(installed, "widgets-manager8", text)
    dest = tmp_path / "overlay"
    assert wsw.build_overlay(dest, paths=[str(installed)]) is None
    assert not dest.exists()


def test_the_ipywidgets_7_manager_is_not_touched(tmp_path):
    installed = tmp_path / "share"
    _install(installed, "widgets-manager7", _CHUNK)
    assert wsw.build_overlay(tmp_path / "overlay", paths=[str(installed)]) is None


def test_a_rebuild_keeps_an_identical_copy(tmp_path):
    installed = tmp_path / "share"
    _install(installed, "widgets-manager8", _CHUNK)
    dest = tmp_path / "overlay"
    wsw.build_overlay(dest, paths=[str(installed)])
    copy = dest / "@voila-dashboards/widgets-manager8/static/324.ab.js"
    before = copy.stat().st_mtime_ns
    wsw.build_overlay(dest, paths=[str(installed)])
    assert copy.stat().st_mtime_ns == before
    assert not list(dest.rglob("*.tmp"))


def test_the_installed_voila_has_the_timeout_this_changes():
    """Against the Voila that is installed: when an upgrade moves or
    renames the timeout, this says so instead of the overlay silently
    doing nothing."""
    pytest.importorskip("voila")
    found = {rel: p for rel, p in wsw._chunks(wsw._labextension_paths()).items()
             if "Control comm did not respond in time" in p.read_text("utf-8")}
    if not found:
        pytest.skip("no ipywidgets 8 widget manager bundle installed")
    assert any(rel.startswith("@jupyter-widgets/jupyterlab-manager/")
               for rel in found)
    for rel, path in found.items():
        assert wsw.patched(path.read_text("utf-8")) is not None, rel


@pytest.mark.skipif(sys.platform == "win32", reason="POSIX permissions")
def test_the_server_serves_the_copy_only_from_a_private_directory(tmp_path, monkeypatch):
    from delfin import cli_voila

    installed = tmp_path / "share"
    _install(installed, "widgets-manager8", _CHUNK)
    monkeypatch.setattr(wsw, "_labextension_paths", lambda: [str(installed)])
    private = tmp_path / "rt"
    private.mkdir(mode=0o700)
    monkeypatch.setattr(cli_voila, "_private_runtime_dir", lambda fits: str(private))
    args = cli_voila._widget_wait_args()
    assert args == ["--VoilaConfiguration.extra_labextensions_path="
                    + str(private / "voila-labextensions")]
    assert (private / "voila-labextensions").stat().st_mode & 0o077 == 0
    # No private directory: no copy, Voila's own timeout.
    monkeypatch.setattr(cli_voila, "_private_runtime_dir", lambda fits: None)
    assert cli_voila._widget_wait_args() == []


def test_the_dashboard_server_is_started_with_it():
    src = Path(sys.modules["delfin.dashboard.widget_state_wait"].__file__)
    cli = (src.parents[1] / "cli_voila.py").read_text(encoding="utf-8")
    assert "*_widget_wait_args()," in cli
