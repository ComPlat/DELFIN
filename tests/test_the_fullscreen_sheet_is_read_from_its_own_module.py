"""The shared fullscreen sheet lives in one module, and tabs read IT.

The sheet, the script that moves a viewer's members into the body-level
overlay and back, and the three accessors around them live in
``delfin/dashboard/structure_viewer_fullscreen.py``, split out of
``molecule_viewer.py`` when that file passed 8,000 lines. The split left a
PEP-562 shim behind so the old import path kept serving the names; the
2026-12-19 log's follow-up is to drop it: every tab reads the names through
the shim, so the file a person opens to change the sheet is still the wrong
one, and a second name for one object is a second thing to keep in sync.

What this file pins now:

* the module OWNS the definitions and is unchanged by the rewiring -- the
  sheet and the bootstrap script are pinned by digest, so a change to them
  is a deliberate edit here, not a drift nobody noticed (the task's "a test
  pins the fullscreen sheet text");
* the four tabs import the accessors directly from the module -- a static
  read of each tab's import block, which is exactly what the rewiring is;
* ``molecule_viewer`` no longer answers the five names: the attribute error
  is the honest answer, and reading the real module is the only path left;
* the frame names (``parse_xyz_frames``, ``strip_xyz_header``) still ride
  the PEP-562 hook, and the module still loads BY PATH with no parent
  package -- the loader that made the shim lazy still works after it shrank.

Red on ``origin/main`` for the reasons named per test: the old path still
serves the five names there, and the tabs still import them from it.
"""

from __future__ import annotations

import ast
import hashlib
import py_compile
from pathlib import Path

import pytest

_ROOT = Path(__file__).resolve().parents[1]
_DASHBOARD = _ROOT / "delfin" / "dashboard"
_VIEWER_PATH = _DASHBOARD / "molecule_viewer.py"
_NEW_PATH = _DASHBOARD / "structure_viewer_fullscreen.py"

#: The names the section contributes, as the shim used to serve them.
_MOVED = (
    "STRUCTURE_VIEWER_FULLSCREEN_CSS",
    "STRUCTURE_VIEWER_FULLSCREEN_BOOTSTRAP_JS",
    "structure_viewer_fullscreen_css",
    "structure_viewer_fullscreen_bootstrap_js",
    "structure_viewer_fullscreen_kind_js",
)

#: The tabs that paint a fullscreen, by file.
_TABS = (
    "tab_submit.py",
    "tab_orca_builder.py",
    "tab_calculations_browser.py",
    "tab_remote_archive.py",
)

#: The sheet and the script, pinned. Recorded 2026-12-24 from the module as
#: it was when the shim was dropped -- the rewiring touched neither. A
#: deliberate sheet change updates these digests in the same commit that
#: changes the sheet, with the reason; an unnoticed edit fails here first.
_PINNED = {
    "STRUCTURE_VIEWER_FULLSCREEN_CSS": {
        "len": 24022,
        "sha256": "b0d6e851bed8e2c48ab9c2d86f2409f5239ad0f4a767f191ed30106fbbba552c",
    },
    "STRUCTURE_VIEWER_FULLSCREEN_BOOTSTRAP_JS": {
        "len": 9756,
        "sha256": "ce57b44d7b3204ac0d57ee2929782a5e1be5a6edc323923ba4573e7081efd28c",
    },
}


def test_the_section_is_defined_in_its_own_module():
    """The module exists, compiles, and carries all five names."""
    assert _NEW_PATH.is_file(), (
        "delfin/dashboard/structure_viewer_fullscreen.py is missing -- the "
        "fullscreen section was not moved out of molecule_viewer.py")
    py_compile.compile(str(_NEW_PATH), doraise=True)

    from delfin.dashboard import structure_viewer_fullscreen as section

    missing = [n for n in _MOVED if not hasattr(section, n)]
    assert missing == [], f"the new module does not define {missing}"
    assert isinstance(section.STRUCTURE_VIEWER_FULLSCREEN_CSS, str)
    assert isinstance(section.STRUCTURE_VIEWER_FULLSCREEN_BOOTSTRAP_JS, str)


def test_the_fullscreen_sheet_text_is_pinned():
    """The sheet and the script, by digest -- the task's text pin.

    Red on main? No -- this one is the CONTROL that passes on both trees,
    and it has to: the rewiring must not have touched a byte of the sheet,
    and after the rewiring this is the only guard that a later edit to the
    shared text is a decision. The digests are over the UTF-8 bytes of each
    string; a sheet change is a deliberate act, recorded by updating the
    digest beside its reason.
    """
    from delfin.dashboard import structure_viewer_fullscreen as section

    for name, want in _PINNED.items():
        text = getattr(section, name)
        got = hashlib.sha256(text.encode("utf-8")).hexdigest()
        assert len(text) == want["len"], (
            f"{name} is {len(text)} chars, pinned {want['len']} -- the shared "
            "sheet changed; update the pin in this commit, with the reason")
        assert got == want["sha256"], (
            f"{name} digest {got} != pinned {want['sha256']} -- the shared "
            "sheet changed; update the pin in this commit, with the reason")
    # The accessors hand out exactly those objects, not copies of them.
    assert section.structure_viewer_fullscreen_css() is \
        section.STRUCTURE_VIEWER_FULLSCREEN_CSS
    assert section.structure_viewer_fullscreen_bootstrap_js() is \
        section.STRUCTURE_VIEWER_FULLSCREEN_BOOTSTRAP_JS


def test_the_four_tabs_import_the_sheet_from_its_own_module():
    """Each tab's import block reads the module directly (RED on main).

    Read statically, the way the rewiring is: an AST pass over each tab
    finds a ``from .structure_viewer_fullscreen import`` carrying all three
    accessors, and NO ``molecule_viewer`` import that names them. On
    ``origin/main`` every tab imports the three names FROM molecule_viewer
    and none imports the module at all -- every tab fails the check there.
    """
    for tab in _TABS:
        tree = ast.parse((_DASHBOARD / tab).read_text(encoding="utf-8"))
        from_fullscreen: set[str] = set()
        from_viewer: set[str] = set()
        for node in ast.walk(tree):
            if isinstance(node, ast.ImportFrom):
                names = {a.name for a in node.names}
                if node.module and node.module.endswith(
                        "structure_viewer_fullscreen"):
                    from_fullscreen |= names
                elif node.module and node.module.endswith("molecule_viewer"):
                    from_viewer |= names
        need = {"structure_viewer_fullscreen_css",
                "structure_viewer_fullscreen_bootstrap_js",
                "structure_viewer_fullscreen_kind_js"}
        assert need <= from_fullscreen, (
            f"{tab} does not import {sorted(need - from_fullscreen)} from "
            "structure_viewer_fullscreen -- the tab still reads the old path")
        leaked = need & from_viewer
        assert not leaked, (
            f"{tab} still imports {sorted(leaked)} from molecule_viewer")


def test_molecule_viewer_no_longer_answers_the_fullscreen_names():
    """The shim is dropped (RED on main, where every name is served).

    ``getattr(molecule_viewer, name)`` must raise for all five: an old read
    that silently kept working would let a fifth tab be written against the
    wrong file, which is the state the 2026-12-19 follow-up closes. The
    error message names the module, and the real module still answers.
    """
    from delfin.dashboard import molecule_viewer as old
    from delfin.dashboard import structure_viewer_fullscreen as new

    for name in _MOVED:
        with pytest.raises(AttributeError) as caught:
            getattr(old, name)
        assert "has no attribute" in str(caught.value), name
        assert hasattr(new, name), (
            f"{name} vanished from its own module while being dropped from "
            "the old path -- the shim was dropped, not the section")


def test_the_frame_names_still_ride_the_lazy_hook():
    """The hook that REMAINS answers the frame names.

    ``parse_xyz_frames`` and ``strip_xyz_header`` moved to ``xyz_frames``
    and are served lazily for the same by-path reason; dropping the
    fullscreen arm must not drop the hook with them. An input that would
    make this fail: deleting the hook, which turns these two reads into
    AttributeErrors. Red on base for the arm that was NOT kept: the
    fullscreen names must be gone from molecule_viewer while the frame
    names stay -- on base the shim served both arms.
    """
    from delfin.dashboard import molecule_viewer as old
    from delfin.dashboard import xyz_frames

    assert old.parse_xyz_frames is xyz_frames.parse_xyz_frames
    assert old.strip_xyz_header is xyz_frames.strip_xyz_header
    assert not hasattr(old, "STRUCTURE_VIEWER_FULLSCREEN_CSS"), (
        "the frame arm survived but the fullscreen arm did not shrink -- "
        "the shim was dropped on 2026-12-19")


def test_the_by_path_load_still_works_after_the_shim_shrank():
    """The by-path loader the shim existed for (red on base, where the shim
    still served the fullscreen names by path too).

    ``tests/test_molecule_viewer_settings.py`` loads molecule_viewer by
    file with no parent package; a module-scope relative import raises
    there, which is why the remaining hook is a ``__getattr__`` and not a
    top-level import. After the shrink, the load must still succeed and the
    frame names still resolve -- while the fullscreen names refuse, exactly
    as they do through the normal import.
    """
    import importlib.util
    import sys

    spec = importlib.util.spec_from_file_location(
        "molecule_viewer_by_path__fullscreen_shim_dropped", _VIEWER_PATH)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    try:
        spec.loader.exec_module(module)
        assert callable(module.parse_xyz_frames)
        for name in _MOVED:
            with pytest.raises(AttributeError):
                getattr(module, name)
    finally:
        sys.modules.pop(spec.name, None)


def test_the_new_module_imports_nothing_from_the_one_it_came_out_of():
    """The split's binding rule, measured on the file (control, both trees).

    ``molecule_viewer`` answers the frame names lazily; the reverse is an
    import-time cycle, and an import-time cycle is what actually breaks an
    import. Checked on the AST so a deferred ``import`` inside a function --
    the standard way to break a cycle -- is not mistaken for a module-scope
    one.
    """
    tree = ast.parse(_NEW_PATH.read_text(encoding="utf-8"))
    offenders = []
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom):
            module = node.module or ""
            if module == "molecule_viewer" or module.endswith(
                    ".molecule_viewer"):
                offenders.append(f"line {node.lineno}: from {module} import ...")
        elif isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name == "molecule_viewer" or alias.name.endswith(
                        ".molecule_viewer"):
                    offenders.append(f"line {node.lineno}: import {alias.name}")
    assert offenders == [], (
        "structure_viewer_fullscreen.py imports molecule_viewer, which imports "
        f"it: {offenders}")


def test_the_declaration_a_tab_writes_is_unchanged():
    """The behaviour the tabs depend on, read from the owning module.

    ``structure_viewer_fullscreen_kind_js`` is the one accessor with logic
    in it, and every tab writes its declaration with it. Pinned as
    behaviour, not text, so an edit that quietly changed the JSON shape
    fails here even though the sheet is byte-identical. Red on base for
    where it is read from: the accessor answers ONLY from the owning
    module now -- on base molecule_viewer's shim served it too.
    """
    from delfin.dashboard import molecule_viewer as old
    from delfin.dashboard import structure_viewer_fullscreen as section

    assert not hasattr(old, "structure_viewer_fullscreen_kind_js"), (
        "molecule_viewer still serves the accessor -- the shim was dropped "
        "on 2026-12-19; tabs read the owning module")
    js = section.structure_viewer_fullscreen_kind_js(
        "turbomole", "turbomole-scope-", ["_turbomoleViewerByScope"])
    assert "__delfinFsKinds" in js
    assert '"turbomole"' in js
    assert '"turbomole-scope-"' in js
    assert '["_turbomoleViewerByScope"]' in js
