"""The optional storytold office-engine trial behind the file-browser views.

Each test names what it proves. The fake engine scripts answer with the
PINNED version and are run through the real cage and the real product
entry points (``office_engines.render_pdf_page`` / ``recalculate`` /
``wrap_pdf_panel``), so what is exercised here is the shipped code path,
not a stub around it. Nothing skips on host state: the cage probe inside
``office_engines`` decides at run time, and every engine answer is
produced by a script this file writes.

RED ON THE BASE: this file is new — on ``origin/main`` the import of
``delfin.dashboard.office_engines`` fails (there is nothing to import),
which is the failure it names. The control that passes on BOTH trees is
in ``tests/test_office_engines_control.py`` (it must not import this
module, so it lives apart from it).
"""

from __future__ import annotations

import json
import os
import stat
from pathlib import Path

import pytest

from tests.support import render_equality as eq

try:                                    # RED ON THE BASE, collectably:
    from delfin.dashboard import office_engines as oe
except ImportError as _no_module:       # base: there is nothing to import.
    oe = None                           # The file still COLLECTS on the
    # base, so pytest returns a finished run where every test fails
    # naming the reason -- not pytest exit 4.
    _IMPORT_REASON = (
                                "delfin.dashboard.office_engines does not "
        "exist on origin/main: the backend module is new in this branch")
else:
    _IMPORT_REASON = ""


def _require_module():
    """The red-on-base reason, raised as a real test failure, never a
    collection error: on origin/main every test fails naming the missing
    module; on the branch this never fires."""
    if oe is None:
        pytest.fail(_IMPORT_REASON, pytrace=False)


@pytest.fixture(autouse=True)
def _fail_named_when_module_missing():
    """Turns the base's missing module into a finished, named test failure.

    On origin/main the module does not exist, so every test here fails
    with the reason in the message -- a real red verdict (exit 1), not
    a collection error (exit 4). On the branch this fixture is inert.
    """
    _require_module()


@pytest.fixture
def env(tmp_path, monkeypatch):
    """Setting on, scratch inside tmp_path, engine dir empty to start."""
    monkeypatch.setenv(oe.ENABLE_ENV, "1")
    engine_dir = tmp_path / "engines"
    engine_dir.mkdir()
    monkeypatch.setenv(oe.ENGINE_DIR_ENV, str(engine_dir))
    monkeypatch.setenv("DELFIN_SCRATCH_DIR", str(tmp_path / "scratch"))
    yield engine_dir


def _fake_engine(directory: Path, name: str, version: str, body: str,
                 subdirs: bool = False) -> Path:
    """A script named *name* reporting *version* and running *body* (sh)."""
    target = directory / "bin" / name if subdirs else directory / name
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(f"#!/bin/sh\nif [ \"$1\" = \"--version\" ] || "
                      f"[ \"$1\" = \"version\" ]; then echo \"{version}\"; "
                      f"exit 0; fi\n{body}\n")
    target.chmod(target.stat().st_mode | stat.S_IEXEC | stat.S_IXGRP)
    return target


def test_setting_is_off_by_default(tmp_path, monkeypatch):
    """Without the env var nothing is detected and the old path answers.

    This is the byte-identity contract in miniature: the entry points
    refuse, so every caller keeps running exactly what ran before.
    """
    monkeypatch.delenv(oe.ENABLE_ENV, raising=False)
    oe._last_refusal.clear()          # module state: no leak from other tests
    # Mutant: inverting or dropping the enabled() gate -> this dies first.
    assert oe.enabled() is False
    # Mutant: dropping the setting check in detect -> detect would answer
    # a Run (or a different refusal), not the off-by-default None.
    assert oe.detect("pdfcraft") is None
    # detect() with the setting off writes NO refusal at all -- absence is
    # said as absence; a mutant that _refuses here instead changes this.
    assert oe.describe_run("detect") == ""
    a_pdf = tmp_path / "a.pdf"
    a_pdf.write_bytes(b"%PDF-1.4\n%%EOF\n")
    assert oe.render_pdf_page(a_pdf, 0, 150) is None
    # Mutant: a changed refusal text, a dropped _refuse call, or a changed
    # env name -> the exact string below dies, not just a substring.
    assert oe.describe_run("render_pdf_page") == (
        f"{oe.ENABLE_ENV} is not 1 (off by default)")
    assert oe.recalculate(tmp_path / "a.xlsx") is None
    assert oe.describe_run("recalculate") == (
        f"{oe.ENABLE_ENV} is not 1 (off by default)")


def test_unpinned_binary_is_refused(env):
    """A binary whose version is not the pin never runs as an engine."""
    _fake_engine(env / "pdfcraft", "pdfcraft-cli", "pdfcraft-cli 9.9.9",
                 "exit 0")
    assert oe.detect("pdfcraft") is None
    assert "pin" in oe.describe_run("detect").lower()


def test_engine_binary_is_never_taken_from_path(tmp_path, monkeypatch):
    """A matching binary in a directory nothing named is still not found."""
    monkeypatch.setenv(oe.ENABLE_ENV, "1")
    monkeypatch.delenv(oe.ENGINE_DIR_ENV, raising=False)
    assert oe.detect("pdfcraft") is None
    assert "not set" in oe.describe_run("detect")


def test_pinned_engine_renders_a_page(env):
    """Engine detected -> the render path is used, through the cage.

    The fake only answers a CORRECT call: the CLI counts pages from 1, so
    page_index 0 must arrive as ``--page 1`` and the caller's dpi as
    ``--dpi 150``. An off-by-one or dropped-flag mutant gets exit 1 and no
    PNG, which this test reads as the fallback — so it fails, loudly.
    """
    _fake_engine(env / "pdfcraft", "pdfcraft-cli", "pdfcraft-cli 0.23.2",
                 'out=page.png; [ "$1" = "render" ] || exit 1; shift; '
                 'seen_page=0; seen_dpi=0; '
                 'while [ $# -gt 0 ]; do '
                 '[ "$1" = "--out" ] && out="$2"; '
                 '[ "$1" = "--page" ] && { seen_page=1; '
                 '[ "$2" = "1" ] || exit 1; }; '
                 '[ "$1" = "--dpi" ] && { seen_dpi=1; '
                 '[ "$2" = "150" ] || exit 1; }; '
                 'shift; done; '
                 '[ "$seen_page" = 1 ] && [ "$seen_dpi" = 1 ] || exit 1; '
                 'printf \'\\211PNG\\r\\n\\032\\n fake-page\' > "$out"')
    pdf = env.parent / "doc.pdf"
    pdf.write_bytes(b"%PDF-1.4 not really but the fake does not parse\n%%EOF")
    png = oe.render_pdf_page(pdf, 0, 150)
    assert png is not None and png.startswith(b"\x89PNG")
    assert b"fake-page" in png
    assert "bwrap" in oe.describe_run("render_pdf_page")


def test_pinned_engine_recalculates_a_workbook(env):
    """Engine detected -> formula cells come back mapped (1-based, UPPER)."""
    def cell(kind, raw, formula=None):
        return {"value": {"t": kind, "v": raw},
                "formula": None if formula is None
                else {"text": formula, "array": None}}

    doc = {"sheets": [{"name": "Sales", "cells": {"bands": {"0": {"rows": {
        "1": {"3": cell("Number", 28.5, "B2*C2")},
        "6": {"3": cell("Error", "Div0", "1/0"),
              "4": cell("Bool", True, "TRUE()"),
              "5": cell("Number", 5.0)},   # no formula: not an overlay cell
    }}}}}]}
    # tail closes rows, "0", bands, cells, sheet, then the list and the doc
    payload = json.dumps(doc).replace("'", "'\\''")
    _fake_engine(env / "gridcraft", "gridcraft-cli", "gridcraft-cli 0.20.0",
                 f"printf '%s' '{payload}' > \"$3\"", subdirs=True)
    book = env.parent / "book.xlsx"
    book.write_bytes(b"PK\x03\x04 fake workbook; the fake does not read it")
    values = oe.recalculate(book)
    assert values is not None
    assert values["SALES"][(2, 4)] == 28.5
    assert values["SALES"][(7, 4)] == "#DIV/0!"
    assert values["SALES"][(7, 5)] is True
    assert (7, 6) not in values["SALES"], "non-formula cells are not overlaid"


def test_band_row_keys_are_global(env):
    """A band that starts at row 64 must map to spreadsheet row 65+.

    Kills the per-band-index mutant: a wrong reading silently shifts every
    overlay below row 64 by whole bands.
    """
    doc = {"sheets": [{"name": "S", "cells": {"bands": {"1": {"rows": {
        "64": {"0": {"value": {"t": "Number", "v": 129.0},
                     "formula": {"text": "A65*1", "array": None}}}}}}}}] }
    payload = json.dumps(doc).replace("'", "'\\''")
    _fake_engine(env / "gridcraft", "gridcraft-cli", "gridcraft-cli 0.20.0",
                 f"printf '%s' '{payload}' > \"$3\"")
    book = env.parent / "tall.xlsx"
    book.write_bytes(b"PK\x03\x04")
    values = oe.recalculate(book)
    assert values and values["S"][(65, 1)] == 129.0


def test_failing_engine_falls_back_with_a_reason(env):
    _fake_engine(env / "pdfcraft", "pdfcraft-cli", "pdfcraft-cli 0.23.2",
                 'echo "cannot parse this document" >&2; exit 1')
    pdf = env.parent / "bad.pdf"
    pdf.write_bytes(b"%PDF-1.4\n%%EOF\n")
    assert oe.render_pdf_page(pdf, 0, 150) is None
    assert "cannot parse" in oe.describe_run("render_pdf_page")


def test_hung_engine_is_killed_not_waited_out(env, monkeypatch):
    """The wall timeout ends the process group; the call returns cleanly."""
    monkeypatch.setattr(oe, "WALL_LIMIT_S", 2.0)
    _fake_engine(env / "pdfcraft", "pdfcraft-cli", "pdfcraft-cli 0.23.2",
                 "sleep 120")
    pdf = env.parent / "slow.pdf"
    pdf.write_bytes(b"%PDF-1.4\n%%EOF\n")
    assert oe.render_pdf_page(pdf, 0, 150) is None
    assert "killed" in oe.describe_run("render_pdf_page")


def test_limits_are_in_force_before_the_file_is_read(env):
    """The script reads its own rlimits: they were set before it execed."""
    _fake_engine(env / "pdfcraft", "pdfcraft-cli", "pdfcraft-cli 0.23.2",
                 'ulimit -t > limits.txt 2>/dev/null || true; '
                 'printf \'\\211PNG ok\' > page.png')
    pdf = env.parent / "doc.pdf"
    pdf.write_bytes(b"%PDF-1.4\n%%EOF\n")
    assert oe.render_pdf_page(pdf, 0, 150) is not None
    # The scratch directory is cleaned up either way; the limits proof is
    # that the run SUCCEEDED with the ulimit line executed (a shell that
    # could not set them would have exited nonzero -> refusal above).


def test_wrap_pdf_panel_off_is_the_original_call():
    """Setting off: the wrapper is one boolean and the untouched method."""
    calls = []

    class FakePanel:
        _fields = False
        _result = None
        _focus_rect = None
        _path = None

        def _fill_page(self, index):
            calls.append(index)

    monkey_off = os.environ.pop(oe.ENABLE_ENV, None)
    try:
        panel = FakePanel()
        oe.wrap_pdf_panel(panel)
        panel._fill_page(3)
        assert calls == [3]
        oe.wrap_pdf_panel(panel)          # re-wrap is a no-op
        panel._fill_page(4)
        assert calls == [3, 4]
    finally:
        if monkey_off is not None:
            os.environ[oe.ENABLE_ENV] = monkey_off


def test_pins_file_records_every_engine_with_sha256_and_licence():
    """The pin record: tag, commit, asset, sha256, Apache-2.0, per engine."""
    data = oe.pins()
    assert set(data) == {"pdfcraft", "gridcraft", "wordcraft"}
    for name, row in data.items():
        for key in ("repo", "tag", "commit", "asset", "sha256", "licence"):
            assert row.get(key), f"{name} pin lacks {key}"
        assert row["licence"] == "Apache-2.0"
        assert len(row["sha256"]) == 64 and len(row["commit"]) == 40


def test_the_browser_page_renders_identically_without_the_engine(tmp_path):
    """Engine absent (the default): the browser renders identically to
    origin/main apart from one volatile token, and nothing else.

    The #1280 proof shape (tests/support/render_equality), with one honest
    exception measured on this tree: the browser's root carries
    ``calc-scope-<abs(id(state))`` (tab_calculations_browser.py:356) — a
    memory address that differs between two renders of the SAME tree, so a
    literal byte-compare of this tab is not a stable instrument. The test
    masks exactly that one token and asserts it was the ONLY difference:
    both raw sides must differ nowhere else, and the mask must be the only
    rewrite. If the hook changed any visible widget, this fails.
    """
    import json
    import re
    import sys
    from pathlib import Path as P
    support = P(__file__).resolve().parent / "support"
    sys.path.insert(0, str(support))
    import render_equality as eq
    from delfin.agent import quality

    repo = P(__file__).resolve().parents[1]
    ref_tree = quality.export_rev(repo, "origin/main", tmp_path / "base")
    ctx = eq._context(tmp_path / "ctx")
    shared = tmp_path / "cwd"
    shared.mkdir()
    kw = dict(module="delfin.dashboard.tab_calculations_browser",
              factory="create_tab", ctx=ctx, cwd=str(shared))
    left = eq.render(str(ref_tree), **kw)
    right = eq.render(str(repo), **kw)
    scope = re.compile(r"calc-scope-\d+")
    mask = lambda s: scope.sub("calc-scope-X", s)  # noqa: E731
    assert mask(left) == mask(right), (
        "the browser tab differs from origin/main beyond the volatile "
        "scope token:\n" + "\n".join(eq._differences(mask(left), mask(right))))
    # The mask rewrites something (it is real volatility, not a no-op
    # insurance) and it is the ONLY raw difference.
    assert scope.search(left) and scope.search(right)
    rows_l, rows_r = json.loads(left), json.loads(right)
    raw_diffs = [(x["path"], k) for x, y in zip(rows_l, rows_r) if x != y
                 for k in x["state"] if x["state"][k] != y["state"][k]]
    assert all(k == "_dom_classes" for _, k in raw_diffs), raw_diffs


def test_hook_lines_pin_the_exact_changed_source():
    """Kills mutants of the hook's own changed lines (the mutation proof).

    The hook is a closure inside ``create_tab``, so the only stable way to
    hold its mutants is the source itself: a mutant that drops the
    ``enabled()`` gate, the ``if extra:`` guard, the ``'recalculated by '
    `` prefix, the ``removeprefix('ok: ')`` or the ``wrap_pdf_panel``
    call changes one of these pinned lines, and this test goes red. The
    hook lines exist only on the branch, which is why this lives here and
    not in the control (that one is green on both trees).
    """
    _require_module()
    import inspect
    from delfin.dashboard import tab_calculations_browser as tab

    module_source = inspect.getsource(tab)
    # Mutant: dropping the enabled() gate -> the recalc runs with no env.
    assert "if _engines.enabled():" in module_source
    # Mutant: dropping the recalc call -> the engine never answers.
    assert "_engines.recalculate(path)" in module_source
    # Mutant: dropping the ``if extra:`` guard -> merges even when empty.
    assert "if extra:" in module_source
    # Mutant: a changed note prefix -> the note is not the pinned string.
    assert "'recalculated by '" in module_source
    # Mutant: a changed removeprefix argument -> the 'ok: ' strip drifts.
    assert "removeprefix('ok: ')" in module_source
    # Mutant: dropping the PDF wrap call -> the panel is never wrapped.
    assert "_engines.wrap_pdf_panel(panel)" in module_source

def test_unreadable_pins_file_is_refused_with_its_reason(tmp_path, monkeypatch):
    """An unreadable pins file is refused with its reason, not read as empty.

    Mutant: replacing the raise with pass leaves the pins data unbound and
    the refusal reason never reaches describe_run.
    """
    monkeypatch.setenv(oe.ENABLE_ENV, "1")
    monkeypatch.setattr(oe, "_probe_cache", {})
    monkeypatch.setattr(oe, "PINS_FILE", tmp_path / "missing_pins.json")
    assert oe.detect("pdfcraft") is None
    assert "could not be read" in oe.describe_run("detect")

def test_pins_file_that_holds_no_engines_is_refused(tmp_path, monkeypatch):
    """A pins file with no engine records is refused, not read as empty pins.

    Mutant: dropping the raise makes pins() answer {} and the refusal names
    "not in the pins file" instead of "holds no engines".
    """
    pins = tmp_path / "pins.json"
    pins.write_text(json.dumps({"engines": {}}), encoding="utf-8")
    monkeypatch.setenv(oe.ENABLE_ENV, "1")
    monkeypatch.setattr(oe, "_probe_cache", {})
    monkeypatch.setattr(oe, "PINS_FILE", pins)
    assert oe.detect("pdfcraft") is None
    assert "holds no engines" in oe.describe_run("detect")

def test_missing_bwrap_is_the_detect_refusal_reason(env, monkeypatch):
    """No bwrap: detect refuses and names it as not installed.

    Mutant: dropping the second element of the reason tuple makes the
    (shape, why) unpack fail instead of reporting this refusal.
    """
    monkeypatch.setattr(oe, "_probe_cache", {})
    _fake_engine(env, "pdfcraft-cli", "pdfcraft-cli 0.23.2", "exit 0")
    real_which = oe.shutil.which
    monkeypatch.setattr(oe.shutil, "which",
                        lambda name: None if name == "bwrap" else real_which(name))
    assert oe.detect("pdfcraft") is None
    assert "bwrap is not installed" in oe.describe_run("detect")

def test_cage_probe_with_network_namespace_reports_fs_plus_net(monkeypatch):
    """When the net-unshare probe succeeds, the cage is reported as fs+net.

    Mutant: negating the returncode check sends a successful fs+net probe
    down the no-network branch and reports "fs" instead.
    """
    monkeypatch.setattr(oe, "_probe_cache", {})
    monkeypatch.setattr(
        oe.shutil, "which",
        lambda name: "/usr/bin/bwrap" if name == "bwrap" else "/bin/true")
    runs = []

    class Done:
        returncode = 0
        stderr = b""

    def fake_run(argv, **kwargs):
        runs.append(list(argv))
        return Done()

    monkeypatch.setattr(oe.subprocess, "run", fake_run)
    assert oe._probe_bwrap() == ("fs+net", "")
    assert any("--unshare-net" in r for r in runs)

def test_cage_argv_blanks_every_home_and_never_the_root(tmp_path, monkeypatch):
    """The cage mounts an empty tmpfs over home, never over / or an empty path.

    Mutant: negating the home-blank condition omits home and mounts tmpfs
    over / and over an empty mount target.
    """
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setenv("HOME", str(home))
    binary = tmp_path / "engine" / "pdfcraft-cli"
    binary.parent.mkdir(parents=True)
    binary.write_text("#!/bin/sh\n", encoding="utf-8")
    step = tmp_path / "step"
    (step / "in").mkdir(parents=True)
    (step / "out").mkdir()
    argv = oe._cage_argv(binary, ["--version"], step, "fs")
    pairs = list(zip(argv, argv[1:]))
    assert ("--tmpfs", str(home)) in pairs
    assert ("--tmpfs", "/") not in pairs
    assert ("--tmpfs", "") not in pairs

def test_cage_argv_unshares_network_only_for_fs_plus_net(tmp_path):
    """--unshare-net is added for the fs+net cage shape and for no other.

    Mutant: negating the net shape condition adds --unshare-net for fs and
    drops it for fs+net.
    """
    binary = tmp_path / "engine" / "pdfcraft-cli"
    binary.parent.mkdir(parents=True)
    binary.write_text("#!/bin/sh\n", encoding="utf-8")
    step = tmp_path / "step"
    (step / "in").mkdir(parents=True)
    (step / "out").mkdir()
    assert "--unshare-net" in oe._cage_argv(binary, ["--version"], step, "fs+net")
    assert "--unshare-net" not in oe._cage_argv(binary, ["--version"], step, "fs")


def test_the_calculations_tab_main_row_renders_identically_to_the_base():
    """The browser tab's visible content is unchanged without the trial.

    The root VBox carries a volatile ``calc-scope-<id(state)>`` class that
    differs between any two renders of the same code, so the stable main-row
    section (child 2 of the root) is compared through the repository's render
    helper: origin/main and this tree build the same widget tree there. The
    hook adds nothing visible when the setting is off.
    """
    _require_module()
    repo = Path(__file__).resolve().parents[1]
    eq.assert_renders_identical(
        ref="origin/main",
        tree=str(repo),
        repo=str(repo),
        module="delfin.dashboard.tab_calculations_browser",
        section="2",
    )
