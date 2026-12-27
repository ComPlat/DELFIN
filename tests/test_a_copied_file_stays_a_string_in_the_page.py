"""The Copy buttons hand file content to the page as a string, never as markup.

Both the Calculations browser and the Remote Archive copy a file to the
clipboard by sending a script that holds the file text. That text was
written with ``json.dumps``, which leaves ``<`` and ``>`` alone: a file
whose text holds ``</script>`` closed the script element early wherever
the script is parsed as HTML, and what followed was read as markup. The
structure viewers already go through ``helpers.js_string_literal``; the
copy helpers now do too.

Driven through the real tabs on files in ``tmp_path``.
"""

from __future__ import annotations

import inspect
import json
import pathlib
import re

import pytest

from delfin.dashboard.context import DashboardContext

HOSTILE = "2\npre</script><img src=x onerror=alert(1)>&amp;\nH 0 0 0\nH 0 0 1\n"


def _ctx(tmp_path, scripts):
    for name in ("calc", "archive", "office", "home"):
        (tmp_path / name).mkdir(exist_ok=True)
    ctx = DashboardContext(calc_dir=tmp_path / "calc",
                           archive_dir=tmp_path / "archive",
                           office_dir=tmp_path / "office")
    ctx.run_js = lambda script, *a, **k: scripts.append(str(script))
    return ctx


def _copied_text(script):
    """The value the copy script assigns to ``text``, as the browser reads it."""
    match = re.search(r'const text=("(?:[^"\\]|\\.)*");', script)
    assert match, script[:200]
    return match.group(1)


def _assert_string_only(scripts):
    copies = [s for s in scripts if "const text=" in s]
    assert copies, "no copy script was sent"
    literal = _copied_text(copies[-1])
    for forbidden in ("<", ">", "&"):
        assert forbidden not in literal, literal
    # JSON string syntax is a subset of JavaScript's: this is what the page reads.
    assert json.loads(literal) == HOSTILE


def test_the_calculations_browser_copies_a_file_as_a_string(tmp_path, monkeypatch):
    pytest.importorskip("ipywidgets")
    from delfin.dashboard import tab_calculations_browser

    monkeypatch.setenv("DELFIN_VOILA_ROOT_DIR", str(tmp_path))
    monkeypatch.setattr(pathlib.Path, "home", lambda: tmp_path / "home")
    scripts = []
    ctx = _ctx(tmp_path, scripts)
    (tmp_path / "calc" / "evil.xyz").write_text(HOSTILE, encoding="utf-8")
    _tab, refs = tab_calculations_browser.create_tab(ctx)
    refs["calc_list_directory"]()
    label = next(o for o in refs["calc_file_list"].options if o.endswith("evil.xyz"))
    refs["calc_open_input"].value = label
    assert refs["sheet_state"]["file_content"] == HOSTILE
    scripts.clear()
    refs["calc_copy_btn"].click()
    _assert_string_only(scripts)


def test_the_remote_archive_copies_a_file_as_a_string(tmp_path, monkeypatch):
    pytest.importorskip("ipywidgets")
    from delfin.dashboard import tab_remote_archive as remote

    monkeypatch.setattr(
        remote, "load_transfer_settings",
        lambda: {"host": "remote.invalid", "user": "nobody",
                 "remote_path": str(tmp_path / "remote"), "port": 22})
    scripts = []
    ctx = _ctx(tmp_path, scripts)
    _page, refs = remote.create_tab(ctx)
    handler = refs["copy_btn"]._click_handlers.callbacks[0]
    # The tab's own state dict, as a remote file read would have filled it.
    inspect.getclosurevars(handler).nonlocals["state"]["file_content"] = HOSTILE
    scripts.clear()
    refs["copy_btn"].click()
    _assert_string_only(scripts)
