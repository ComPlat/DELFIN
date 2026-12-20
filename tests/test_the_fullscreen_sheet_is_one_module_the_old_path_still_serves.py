"""The shared fullscreen sheet lives in one module, and the old path serves it.

The sheet, the script that moves a viewer's members into the body-level overlay
and back, and the three accessors around them used to be defined inside
``delfin/dashboard/molecule_viewer.py``. That file had passed 8,000 lines with
the section contributing 785 of them, so the section is its own module now.

Two things have to hold for the split to be a split and not a fork, and this
file pins both:

* ``delfin/dashboard/structure_viewer_fullscreen.py`` OWNS the definitions.
  ``molecule_viewer`` must not still carry a second copy of the text -- a copy
  is how the two drift apart, which is the defect this section was consolidated
  out of in the first place.
* the OLD import path keeps working, and hands back the SAME objects. Every tab
  (``tab_submit``, ``tab_orca_builder``, ``tab_calculations_browser``,
  ``tab_remote_archive``), ``tests/editor_source.py`` and the doc reference in
  ``structure_editor.py`` read the names from ``molecule_viewer``, so a move
  that broke those reads would be a behaviour change, not a refactor.

Red on ``origin/main`` because the module this file imports does not exist
there: the split is what the test is about, and on the base there is nothing to
split.

Why the re-export is a module ``__getattr__`` and not ``from .x import y``:
``molecule_viewer`` is also loaded BY PATH with no package registered for it
(``tests/test_molecule_viewer_settings.py`` at collection time), where a
module-scope relative import raises "attempted relative import with no known
parent package" -- a collection error that aborts the whole session.
``test_the_old_path_still_loads_with_no_package_registered`` below is the half
of this file that protects that, and ``tests/test_molecule_viewer_loads_without
_a_package.py`` already pins it for the module as a whole.
"""

from __future__ import annotations

import ast
import py_compile
from pathlib import Path

import pytest

_ROOT = Path(__file__).resolve().parents[1]
_DASHBOARD = _ROOT / "delfin" / "dashboard"
_VIEWER_PATH = _DASHBOARD / "molecule_viewer.py"
_NEW_PATH = _DASHBOARD / "structure_viewer_fullscreen.py"

#: The names the section contributes, as the old path served them.
_MOVED = (
    "STRUCTURE_VIEWER_FULLSCREEN_CSS",
    "STRUCTURE_VIEWER_FULLSCREEN_BOOTSTRAP_JS",
    "structure_viewer_fullscreen_css",
    "structure_viewer_fullscreen_bootstrap_js",
    "structure_viewer_fullscreen_kind_js",
)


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


def test_the_old_import_path_serves_the_very_objects_the_new_module_holds():
    """One implementation, reached two ways -- not two implementations.

    Identity, not equality: a copy would satisfy ``==`` for two strings, and a
    copy is exactly what must not exist. This is the assertion that would fail
    if the section were duplicated rather than moved.
    """
    from delfin.dashboard import molecule_viewer as old
    from delfin.dashboard import structure_viewer_fullscreen as new

    for name in _MOVED:
        assert getattr(old, name) is getattr(new, name), (
            f"molecule_viewer.{name} and structure_viewer_fullscreen.{name} "
            "are different objects: the section is duplicated, not moved")


def test_the_old_path_no_longer_carries_the_text_of_its_own():
    """``molecule_viewer.py`` must not still define the sheet or the script.

    Read from the source rather than the module: an ``import`` of the names
    into it would leave both files holding the CSS, and the module attributes
    alone cannot tell an assignment from a re-export.
    """
    source = _VIEWER_PATH.read_text(encoding="utf-8")
    for definition in (
        "STRUCTURE_VIEWER_FULLSCREEN_CSS = ",
        "STRUCTURE_VIEWER_FULLSCREEN_BOOTSTRAP_JS = ",
        "def structure_viewer_fullscreen_css(",
        "def structure_viewer_fullscreen_bootstrap_js(",
        "def structure_viewer_fullscreen_kind_js(",
    ):
        assert definition not in source, (
            f"molecule_viewer.py still defines {definition!r}: the section was "
            "copied back into the file it was split out of")


def test_the_new_module_imports_nothing_from_the_one_it_came_out_of():
    """The split's binding rule, measured on the file.

    ``molecule_viewer`` imports from the extracted module; the reverse is an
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


def test_the_old_path_still_loads_with_no_package_registered():
    """The reason the re-export is lazy, pinned where it can fail.

    Loaded by path with no parent package, the way
    ``tests/test_molecule_viewer_settings.py`` loads it at collection time. A
    module-scope ``from . import structure_viewer_fullscreen`` passes every
    other test in this file and fails this one with ImportError.

    In-process rather than in a child: the spec name is not one that is already
    imported, so no state from the rest of the suite can satisfy it, and the
    property under test is the module's own scope rather than the interpreter's
    start-up.
    """
    import importlib.util
    import sys

    spec = importlib.util.spec_from_file_location(
        "molecule_viewer_by_path__fullscreen_split", _VIEWER_PATH)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    try:
        spec.loader.exec_module(module)
        # The re-export must still answer through an unparented module too.
        assert module.structure_viewer_fullscreen_css() == \
            module.STRUCTURE_VIEWER_FULLSCREEN_CSS
    finally:
        sys.modules.pop(spec.name, None)


def test_a_monkeypatch_on_the_old_path_still_bites_there(monkeypatch):
    """What a patch on the old path did before the move, it still does.

    Before the move, ``monkeypatch.setattr(molecule_viewer, name, fake)`` was
    seen by every lookup made THROUGH ``molecule_viewer``, and by nothing else:
    the tabs bind the functions at their own import time, so a later patch
    never reached them. That reach is unchanged -- and the value patched in is
    not silently ignored, which is the failure mode a re-export can introduce.
    """
    from delfin.dashboard import molecule_viewer as old
    from delfin.dashboard import structure_viewer_fullscreen as new

    assert old.structure_viewer_fullscreen_css is new.structure_viewer_fullscreen_css

    fake = lambda: "/* patched */"  # noqa: E731 - a stand-in for the sheet
    monkeypatch.setattr(old, "structure_viewer_fullscreen_css", fake)

    assert old.structure_viewer_fullscreen_css() == "/* patched */", (
        "a monkeypatch on the old path no longer bites there")
    # And it stays where it was put: the new module's own definition is intact.
    assert new.structure_viewer_fullscreen_css() != "/* patched */", (
        "a patch on the old path leaked into the new module")
    assert new.structure_viewer_fullscreen_css() is not fake


def test_the_declaration_a_tab_writes_is_unchanged():
    """The behaviour the tabs depend on, through the OLD path only.

    ``structure_viewer_fullscreen_kind_js`` is the one accessor with logic in
    it, and every tab writes its declaration with it. Pinned as behaviour
    rather than as text, so a move that quietly changed the JSON shape fails
    here even though the sheet is byte-identical.
    """
    from delfin.dashboard import molecule_viewer as old

    js = old.structure_viewer_fullscreen_kind_js(
        "turbomole", "turbomole-scope-", ["_turbomoleViewerByScope"])
    assert "__delfinFsKinds" in js
    assert '"turbomole"' in js
    assert '"turbomole-scope-"' in js
    assert '["_turbomoleViewerByScope"]' in js


def test_the_old_path_still_raises_for_a_name_it_never_served():
    """A name outside the moved set is still an AttributeError, not a lookup.

    The forwarder answers five names and must refuse every other one: the
    PEP 562 hook sits on the module the whole dashboard imports, so a hook that
    fell through to the next name would hand ``import_module`` a None it never
    had before the move. Before the move a missing attribute raised; that
    contract is what the ``raise AttributeError`` line keeps.
    """
    from delfin.dashboard import molecule_viewer as old

    with pytest.raises(AttributeError):
        getattr(old, "structure_viewer_fullscreen_not_a_moved_name")
    # And the refusal is the module's own message, not an unrelated failure
    # raised from inside the lookup.
    with pytest.raises(AttributeError) as caught:
        old.no_such_fullscreen_attribute
    assert "has no attribute" in str(caught.value)
