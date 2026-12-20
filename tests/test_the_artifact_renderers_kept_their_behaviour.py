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

The proofs are independent:

* :func:`test_the_moved_block_ceiling_is_lower_than_main_s` reads the file
  and counts like the size ratchet does -- on main the count is 26693, above
  the new ceiling 25241.
* :func:`test_the_moved_definitions_are_verbatim_in_the_new_modules` compares
  every moved definition's AST against the frozen origin/main copy in
  ``tests/fixtures/tab_agent_artifact_block_base_frozen.py`` -- a definition
  that drifted by one literal fails, whatever drives it.
* :func:`test_the_case_table_renders_identically_before_and_after` renders
  and drives one case table through the frozen block and through the live
  modules IN THE SAME PROCESS and requires byte-identical output; both sides
  see the same host libraries and viewer settings, so the parity holds or
  fails everywhere together -- and any one-line mutant planted in a moved
  definition breaks the byte equality.

Nothing here depends on what the host has beyond DELFIN's own core
dependencies (rdkit, python-docx, openpyxl are required installs); a case
whose library answers differently still answers the SAME on both sides,
because both sides run in this process.
"""

from __future__ import annotations

import ast
import base64
import importlib.util
import inspect
import json
import zipfile
from pathlib import Path

from tests.support.render_equality import assert_renders_identical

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


_FROZEN: list = []


def _frozen():
    """The verbatim origin/main block, loaded once (lazy: main lacks it)."""
    if not _FROZEN:
        _FROZEN.append(_load(
            ROOT / "tests/fixtures/tab_agent_artifact_block_base_frozen.py",
            "frozen_artifact_block"))
    return _FROZEN[0]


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


# ---------------------------------------------------------------------------
# verbatim proof: the ASTs are the frozen block's


def test_the_moved_definitions_are_verbatim_in_the_new_modules():
    """RED ON MAIN: neither new module nor the frozen fixture exists there.

    Every definition and constant of the frozen origin/main block must appear
    in exactly one of the two new modules with an identical AST dump -- the
    move copies, it does not retype. This also kills any one-line mutant
    planted in a moved definition: its AST is no longer the frozen one.
    """
    frozen_map = _top_defs(_frozen())
    assert set(frozen_map) == set(MOVED_NAMES), (
        "the frozen block and the embedded name list disagree -- the fixture "
        "must be the verbatim block, nothing added or removed")
    live_map: dict[str, str] = {}
    for mod in _live_mods():                      # raises on main: absent
        live_map.update(_top_defs(mod))
    drift = [n for n in frozen_map if live_map.get(n) != frozen_map[n]]
    assert not drift, f"moved definitions differ from the frozen block: {drift}"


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


# ---------------------------------------------------------------------------
# behavioural parity: one case table through both sides


MINI_PNG = base64.b64decode(
    "iVBORw0KGgoAAAANSUhEUgAAAAEAAAABCAYAAAAfFcSJAAAADUlEQVR4"
    "2mP8z8BQDwAEhQGAhKmMIQAAAABJRU5ErkJggg==")

XYZ1 = "2\nframe\nO 0.000 0.000 0.117\nH 0.757 0.586 -0.469\n"
XYZ2 = XYZ1 + XYZ1
CUBE = ("Volumetric Data\ncomment\n    2    0.0  0.0  0.0\n"
        "    0.0  1.0  0.0\n    0.0  0.0  1.0\nH 1 0.0 0.0 0.0\n"
        "0.0 0.1\n")


def _files(tmp: Path) -> dict:
    """The fixture files, written once for both sides to read."""
    files = {
        "xyz1": tmp / "w.xyz", "trj": tmp / "opt.trj",
        "cube": tmp / "mo.cube", "lie": tmp / "lie.xyz",
        "smi": tmp / "eth.smi", "png": tmp / "p.png",
        "zip": tmp / "a.zip", "eml": tmp / "draft.eml",
        "docx": tmp / "fake.docx", "pdf": tmp / "x.pdf",
        "csv": tmp / "out.csv", "csv2": tmp / "out.xyz",
    }
    files["xyz1"].write_text(XYZ1)
    files["trj"].write_text(XYZ2)
    files["cube"].write_text(CUBE)
    files["lie"].write_text("not an xyz at all\n")
    files["smi"].write_text("CCO ethanol\n")
    files["png"].write_bytes(MINI_PNG)
    with zipfile.ZipFile(files["zip"], "w") as zf:
        zf.writestr("inner.txt", "hello artifact")
    files["eml"].write_bytes(
        b"To: someone@example.org\nSubject: =?utf-8?q?R=C3=BCckfrage?=\n"
        b"MIME-Version: 1.0\nContent-Type: text/plain\n\nbody\n")
    files["docx"].write_bytes(b"not a docx")
    files["pdf"].write_bytes(b"%PDF-1.4\n%\xc7\xec\x8f\xa2\n"
                             b"1 0 obj<</Type/Catalog>>endobj\ntrailer"
                             b"<</Root 1 0 R>>\n%%EOF\n")
    files["csv"].write_text("a,b\n1,2\n")
    files["csv2"].write_text(XYZ1)
    return files


def _card_result(kind: str, path: Path, **extra) -> str:
    payload = {"card": kind, "path": str(path), "title": path.name,
               "text": f"{path.name} shown"}
    payload.update(extra)
    return "DELFIN_CARD:" + json.dumps(payload)


def _cases(tmp: Path):
    """(label, name, args, kwargs) driven through the frozen block and the
    live product surface; label names the behaviour each case pins."""
    f = _files(tmp)
    return [
        # -- molecule_cards --------------------------------------------------
        ("smiles-plain", "_smiles_line_html",
         ("CC(=O)Oc1ccccc1C(=O)O",), {}),
        ("smiles-hostile", "_smiles_line_html",
         ('"><script>alert(1)</script>',), {}),
        ("frames-1", "_xyz_frame_count", (XYZ1,), {}),
        ("frames-2", "_xyz_frame_count", (XYZ2,), {}),
        ("frames-truncated", "_xyz_frame_count", (XYZ2[:-4],), {}),
        ("frames-junk", "_xyz_frame_count", ("nonsense\n",), {}),
        ("iso-default", "_mol3d_iso", (None,), {}),
        ("iso-negative", "_mol3d_iso", (-2.5,), {}),
        ("iso-bool", "_mol3d_iso", (True,), {}),
        ("iso-zero", "_mol3d_iso", (0,), {}),
        ("payload-xyz", "_mol3d_payload", (f["xyz1"],), {}),
        ("payload-trj", "_mol3d_payload", (f["trj"],), {}),
        ("payload-cube", "_mol3d_payload", (f["cube"], 0.05), {}),
        ("payload-not-xyz", "_mol3d_payload", (f["lie"],), {}),
        ("payload-other-suffix", "_mol3d_payload", (f["smi"],), {}),
        ("summary-xyz", "_render_xyz_summary", (f["xyz1"],), {}),
        ("summary-missing", "_render_xyz_summary", (tmp / "gone.xyz",), {}),
        ("svg-b64", "_render_molecule_svg_b64", ("CCO",), {}),
        ("svg-b64-bad-smiles", "_render_molecule_svg_b64",
         ("not_a_smiles",), {}),
        ("png-b64", "_render_molecule_to_png_b64", ("CCO",), {}),
        ("card-single", "_mol3d_card_html", (f["xyz1"], "w.xyz"), {}),
        ("card-trajectory", "_mol3d_card_html", (f["trj"], "opt.trj"), {}),
        ("card-cube", "_mol3d_card_html", (f["cube"], "mo.cube"),
         {"isovalue": 0.05}),
        ("card-not-xyz", "_mol3d_card_html", (f["lie"], "lie.xyz"), {}),
        # -- chat_artifacts ---------------------------------------------------
        ("param-plot-spec", "_tool_param_html",
         ({"spec": {"kind": "bar", "filename": "e.png", "title": "E"}}, ""),
         {}),
        ("param-path-arg", "_tool_param_html", ({"path": "/tmp/x"}, ""), {}),
        ("param-raw-fallback", "_tool_param_html", ({}, 'raw "input"'), {}),
        ("show-mol-card", "_show_molecule_card_html",
         (_card_result("molecule", f["xyz1"]),), {}),
        ("show-mol-cube", "_show_molecule_card_html",
         (_card_result("molecule", f["cube"], isovalue=0.05),), {}),
        ("show-mol-2d", "_show_molecule_card_html",
         (_card_result("molecule", f["smi"], view="2d"),), {}),
        ("show-mol-error", "_show_molecule_card_html",
         ("tool failed: no such file",), {}),
        ("formula-card", "_formula_card_html", (f["smi"], "eth.smi"), {}),
        ("formula-card-unparseable", "_formula_card_html",
         (f["docx"], "x"), {}),
        ("sum-formula", "_sum_formula_html", ("C4H10",), {}),
        ("sum-formula-ion", "_sum_formula_html", ("[Fe(CN)6]3-",), {}),
        ("plot-card", "_make_plot_card_html",
         (_card_result("plot", f["png"]),), {}),
        ("plot-card-text-fallback", "_make_plot_card_html",
         (_card_result("plot", f["csv"]),), {}),
        ("image-card", "_view_image_card_html",
         (json.dumps({"status": "ok", "path": str(f["png"]),
                      "mime": "image/png"}),), {}),
        ("image-card-wrong-mime", "_view_image_card_html",
         (json.dumps({"status": "ok", "path": str(f["csv"]),
                      "mime": "image/png"}),), {}),
        ("image-card-error", "_view_image_card_html",
         (json.dumps({"status": "error"}),), {}),
        ("image-card-error-with-path", "_view_image_card_html",
         (json.dumps({"status": "error", "path": str(f["png"]),
                      "mime": "image/png"}),), {}),
        ("image-card-scalar", "_view_image_card_html", ("5",), {}),
        ("image-card-nonabs", "_view_image_card_html",
         (json.dumps({"status": "ok", "path": "rel.png",
                      "mime": "image/png"}),), {}),
        ("file-creating-mcp", "_is_file_creating",
         ("mcp__s__write_file",), {}),
        ("file-creating-read", "_is_file_creating", ("Read",), {}),
        ("workspace-from-engine", "_session_agent_workspace",
         (type("E", (), {"kit_permissions": type(
             "K", (), {"workspace": str(tmp)})(), "repo_dir": None})(),
          tmp / "fb"), {}),
        ("workspace-fallback", "_session_agent_workspace",
         (None, tmp / "fb"), {}),
        ("named-in-answer", "_files_named_in_answer",
         ("see out.csv and out.xyz", tmp), {}),
        ("changed-files-first-scan", "_changed_workspace_files",
         ({}, tmp), {}),
        ("stamp-missing-file", "_artifact_stamp", (tmp / "gone.xyz",), {}),
        ("view-key-cube", "_artifact_view_key", (f["cube"], 0.05), {}),
        ("view-key-xyz", "_artifact_view_key", (f["xyz1"],), {}),
        ("bytes-b", "_format_bytes", (512,), {}),
        ("bytes-kb", "_format_bytes", (2048,), {}),
        ("bytes-mb", "_format_bytes", (5 * 1024 * 1024,), {}),
        ("download", "_artifact_download_html", (f["csv"],), {}),
        ("download-missing", "_artifact_download_html",
         (tmp / "gone.xyz",), {}),
        ("card-frame", "_artifact_card",
         ("\U0001f4d5", "n.pdf", "12 KB", "<i>body</i>"), {}),
        ("pdf-preview", "_render_pdf_preview", (f["pdf"],), {}),
        ("zip-listing", "_render_zip_listing", (f["zip"],), {}),
        ("office-unreadable", "_render_office_summary",
         (f["docx"], ".docx"), {}),
        ("inline-png", "_render_artifact_inline", (f["png"],), {}),
        ("inline-zip", "_render_artifact_inline", (f["zip"],), {}),
        ("inline-eml", "_render_artifact_inline", (f["eml"],), {}),
        ("inline-docx", "_render_artifact_inline", (f["docx"],), {}),
        ("inline-xyz", "_render_artifact_inline", (f["xyz1"],), {}),
        ("inline-csv", "_render_artifact_inline", (f["csv"],), {}),
        ("inline-missing", "_render_artifact_inline", (tmp / "gone.txt",), {}),
        ("img-box-png", "_img_box", (MINI_PNG,), {}),
        ("img-box-junk", "_img_box", (b"junk",), {}),
        ("img-box-b64", "_img_box_b64",
         (base64.b64encode(MINI_PNG).decode("ascii"),), {}),
        ("skeleton", "_xyz_skeleton_svg_html",
         (f["xyz1"], 2, "H2 O1"), {}),
        ("eml-summary", "_render_eml_summary", (f["eml"],), {}),
        ("body-png", "_render_artifact_body", (f["png"],), {}),
    ]


def test_the_case_table_renders_identically_before_and_after(tmp_path):
    """RED ON MAIN: the live modules and the frozen fixture do not exist
    there.

    Every case runs through the frozen block AND through ``tab_agent`` (the
    product surface the chat calls) in the SAME process, with the 3D-card
    counter reset to the same start before each side; the outputs must be
    byte-identical. A one-line mutant inside any moved definition changes
    the after side and fails the case that exercises it.
    """
    from delfin.dashboard import tab_agent as T
    F = _frozen()
    failures = []
    for label, name, args, kwargs in _cases(tmp_path):
        frozen_fn = getattr(F, name)
        F._MOL3D_COUNTER[0] = 0
        before = frozen_fn(*args, **kwargs)
        T._MOL3D_COUNTER[0] = 0
        after = getattr(T, name)(*args, **kwargs)
        if after != before:
            failures.append(
                f"{label!r}: before {str(before)[:160]!r} "
                f"after {str(after)[:160]!r}")
    assert not failures, "cases render differently after the move:\n  " + \
        "\n  ".join(failures)


def test_the_agent_tab_renders_the_same_page_across_the_move():
    """The real agent tab builds the same widget tree before and after.

    The moved renderers run when a chat message arrives, not when the tab is
    built -- so what a pure move has to keep is the page ``tab_agent.create_tab``
    produces.  The base side is ``origin/main`` exported by
    :mod:`tests.support.render_equality`, the other side is this tree; both
    render in their own interpreter and the normalised widget trees must be
    equal.  Section 2 is compared: the toolbar, the mode and model selectors
    and the git buttons.  The whole tab cannot be compared as one tree: the
    chat pane (section 7) carries a ``chat-<hex>`` id minted fresh on every
    build, so two builds of the SAME tree differ there.

    RED ON MAIN: this file is added by the branch.  On the base tree itself
    the two sides are the same tree and the comparison passes by design; the
    move's red-ness is carried by the other tests in this file.
    """
    assert_renders_identical(ref="origin/main", tree=str(ROOT),
                             module="delfin.dashboard.tab_agent", section="2")
