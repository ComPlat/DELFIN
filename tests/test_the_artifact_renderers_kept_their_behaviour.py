"""The artifact/molecule-card renderers kept their behaviour across the move.

FOUNDATION B4 split ``delfin/dashboard/tab_agent.py``: the block of artifact
and molecule-card renderers it held (its lines 5601-6169 and 6172-7102 on
origin/main) now lives VERBATIM in ``delfin/dashboard/molecule_cards.py`` and
``delfin/dashboard/chat_artifacts.py``; ``tab_agent`` re-imports every name so
the chat's module surface is unchanged.

Every test here is red on origin/main for the reason it names, except
:func:`test_the_chat_surface_still_exposes_every_renderer`, the CONTROL: on
main the 42 names are DEFINED in ``tab_agent``; on the branch it re-imports
them; the surface must be the same on both, so this one passes on both.

The checks:

* :func:`test_the_moved_block_ceiling_is_lower_than_main_s` reads the file
  and counts like the size ratchet does -- on main the count is 26693, above
  the new ceiling 25241.
* :func:`test_the_tab_agent_attributes_are_the_new_modules_objects` checks
  that every ``tab_agent.<name>`` is the new module's own object, not a copy.

That the moved definitions are verbatim was checked once, at review, by an
AST comparison against origin/main's ``tab_agent.py``; it is not frozen
here, so a later fix to a moved renderer needs no second copy to edit.
"""

from __future__ import annotations

import ast
import importlib.util
import inspect
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

#: Every object that left tab_agent.py (11 into molecule_cards, 31 into
#: chat_artifacts). Embedded on purpose: the control test must run on main,
#: where no fixture of it exists yet.
MOVED_NAMES = (
    "_smiles_line_html", "_render_molecule_svg_b64",
    "_render_molecule_to_png_b64", "_MOL3D_COUNTER", "_MOL3D_MAX_BYTES",
    "_MOL3D_MAX_FRAMES", "_xyz_frame_count", "_mol3d_card_html",
    "_mol3d_iso", "_mol3d_payload", "_render_xyz_summary",
    "_tool_param_html", "_show_molecule_card_html", "_sum_formula_html",
    "_formula_card_html", "_make_plot_card_html", "_view_image_card_html",
    "_ARTIFACT_DOWNLOAD_LIMIT", "_ARTIFACT_KEEPABLE", "_ARTIFACT_MIME",
    "_FILE_CREATING_TOOLS", "_is_file_creating", "_ANSWER_FILE_SUFFIXES",
    "_ANSWER_FILE_RE", "_session_agent_workspace", "_changed_workspace_files",
    "_files_named_in_answer", "_artifact_stamp", "_artifact_view_key",
    "_HELD_PREVIEW_SUFFIXES", "_format_bytes", "_artifact_download_html",
    "_artifact_card", "_render_pdf_preview", "_render_zip_listing",
    "_render_office_summary", "_render_artifact_inline", "_img_box",
    "_img_box_b64", "_xyz_skeleton_svg_html", "_render_artifact_body",
    "_render_eml_summary",
)

#: The two new modules by import name. Importing them is itself part of the
#: proof: on origin/main the import raises ModuleNotFoundError, which is the
#: stated red reason. The REAL package modules are used (not a flat file
#: load) because they do relative imports and because identity must be
#: checked against the objects tab_agent itself imported.
_NEW_MODULES = ("delfin.dashboard.molecule_cards",
                "delfin.dashboard.chat_artifacts")


def _load(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _live_mods():
    """Both new modules, imported as the package modules they are."""
    import importlib
    return [importlib.import_module(m) for m in _NEW_MODULES]


def _top_defs(mod) -> dict:
    """Top-level definitions of *mod* as name -> AST dump."""
    out: dict[str, str] = {}
    for node in ast.parse(inspect.getsource(mod)).body:
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            out[node.name] = ast.dump(node)
        elif isinstance(node, ast.Assign):
            for target in node.targets:
                if isinstance(target, ast.Name):
                    out[target.id] = ast.dump(node)
    return out


def _ratchet_lines() -> int:
    """tab_agent.py's body lines, counted exactly like the size ratchet."""
    ratchet = _load(ROOT / "tests"
                    / "test_no_agent_module_grows_past_its_budget.py",
                    "module_size_ratchet")
    text = (ROOT / "delfin/dashboard/tab_agent.py").read_text(
        encoding="utf-8")
    return ratchet._lines(text), ratchet.MODULE_LIMIT


# ---------------------------------------------------------------------------
# the control: green on main AND on the branch


def test_the_chat_surface_still_exposes_every_renderer():
    """CONTROL, green on both: tab_agent still exposes all 42 moved names.

    On main they are defined there; on the branch they are re-imported. The
    chat's callers (its render path at its ``_show_molecule_card_html`` and
    artifact-scan sites) reach them as ``tab_agent.<name>`` on either. This
    fails the moment the re-export renames or drops one.
    """
    from delfin.dashboard import tab_agent as T
    missing = [n for n in MOVED_NAMES if not hasattr(T, n)]
    assert not missing, f"tab_agent lost: {missing}"


# ---------------------------------------------------------------------------
# the acceptance ceiling, measured like the ratchet


def test_the_moved_block_ceiling_is_lower_than_main_s():
    """RED ON MAIN for the stated reason: main measures 26693 body lines,
    above this new ceiling of 25241.

    25241 = main's 26693 minus the moved block's 1452 lines plus the 14-line
    re-export that took its place (26693 - 1452 + 14 - 14). The ratchet's own
    line counter is used so this ceiling means exactly what
    ``tests/fixtures/module_size_budget.txt`` means.
    """
    lines, _limit = _ratchet_lines()
    assert lines <= 25241, (
        f"tab_agent.py has {lines} lines; moving the block out was meant to "
        f"bring it to 25241, the ceiling recorded in the budget fixture")


def test_the_two_new_modules_exist_under_the_unlisted_limit():
    """RED ON MAIN: the two new modules do not exist there at all.

    On the branch each must stay under the ratchet's MODULE_LIMIT (1500),
    the size a module may have without a row in the budget fixture -- the
    block was split into two halves precisely so neither needs a new row.
    """
    _lines, limit = _ratchet_lines()
    for mod in _live_mods():                      # raises on main: absent
        rel = Path(inspect.getsourcefile(mod)).relative_to(ROOT).as_posix()
        n = inspect.getsource(mod).lstrip("\n").count("\n")
        assert n < limit, f"{rel} has {n} body lines, >= the {limit} limit"


def test_the_tab_agent_attributes_are_the_new_modules_objects():
    """RED ON MAIN: the new modules do not exist there.

    ``tab_agent.<name>`` must BE the defining module's object -- the same
    object, not a re-executed copy (identity is what keeps a monkeypatch of
    ``molecule_cards._mol3d_iso`` effective for every caller).
    """
    from delfin.dashboard import tab_agent as T
    mods = _live_mods()                           # raises on main: absent
    broken = []
    for name in MOVED_NAMES:
        owner = next((m for m in mods if name in _top_defs(m)), None)
        assert owner is not None, f"{name} defined in neither new module"
        if getattr(T, name) is not getattr(owner, name):
            broken.append(name)
    assert not broken, f"tab_agent shadows a copy for: {broken}"
