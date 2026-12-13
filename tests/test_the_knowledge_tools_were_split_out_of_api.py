"""The knowledge tools were moved out of ``delfin.api`` without changing it.

``delfin/api.py`` was 7,308 lines. The DELFIN-feature explainer, the ORCA
keyword/coverage lookup and the on-demand PDF reading moved, verbatim, into
``delfin/knowledge_api.py``. This file pins the move through the OLD import
path -- ``from delfin import api`` -- because that is the path every caller and
every existing test in the repository already uses.

What is pinned, and why each case can fail:

1. **The old path resolves to the object the new module defines.** If somebody
   re-implements a moved function inside ``api.py``, identity fails. A copy
   would pass an equality check, which is exactly the dual-implementation drift
   the repository's cleanup audit was about.

2. **The old path still answers, with real data, through real calls.** The
   catalog, the explainer, the ranker and the PDF reader are driven as a
   caller drives them. ``list_delfin_features()`` returning ``[]`` or a row
   without its keys would fail; the ranker returning nothing for a redox
   request would fail; the reader returning a different error shape would fail.

3. **The agent's own dispatch still reaches the moved code.** A tool call
   arrives at ``api_client._execute_orca_knowledge``, which does
   ``from delfin import api as _api`` and then ``_api.orca_explain(...)`` -- a
   module attribute lookup. That is the seam a monkeypatch on the old path
   uses, and it is asserted here through the dispatch, not an import.

4. **The public monkeypatch seam still bites.** Patching ``delfin.api.read_pdf``
   and then calling through the old path reaches the patch. This passes on both
   trees, and is here as the control that says what the move did NOT change.

5. **The private-helper seam does NOT survive the move, and this file says so
   rather than claiming otherwise.** A verbatim extraction cannot preserve
   ``monkeypatch.setattr("delfin.api._pdf_pages", ...)``: ``read_pdf`` now
   resolves its helpers in ``delfin.knowledge_api``'s globals. That is
   asserted as the measured post-move behaviour, with the new path shown to
   bite in its place. No in-repository caller patches a private helper of the
   moved section (checked: the only ``monkeypatch.setattr`` against
   ``delfin.api`` is ``_resolve_backend``, which stayed), so this is a
   documented property of the extraction, not a live break.

On ``origin/main`` this file is red because ``delfin.knowledge_api`` does not
exist there. That is the stated reason -- the split is what this file tests.

The new module is imported INSIDE the cases that need it (:func:`moved`), never
at module level. A module-level import makes the whole file uncollectable on
the base, and a harness that runs a node id (``file.py::test_x``) then gets
pytest's exit 4 -- "found no collectors" -- so the case is reported as never
run instead of as red. That is what this file measured on the land duty
(2026-12-13). Importing it per case keeps every case collectable on both trees
and makes each of these four fail on the base with the ImportError it names.
"""

from __future__ import annotations

import importlib

import pytest

from delfin import api


def moved():
    """``delfin.knowledge_api``, imported where it is used.

    Raises the ImportError on the base, which is this file's red there. Kept
    out of module scope so the other cases -- the ones that pass on both trees
    as controls -- still run and are still reported.
    """
    return importlib.import_module("delfin.knowledge_api")


MOVED = [
    "_DELFIN_FEATURES",
    "list_delfin_features",
    "orca_explain",
    "orca_check_input",
    "workflow_candidates",
    "explain_delfin_feature",
    "read_pdf",
    "search_pdf_local",
    "extract_pdf_section",
    "list_literature_files",
    "check_orca_manual_indexed",
    "index_new_pdf",
]


# ===========================================================================
# 1. The old path resolves to the object the new module defines
# ===========================================================================

def test_the_moved_section_lives_in_its_own_module():
    """The reason this file is red on the base: the module did not exist."""
    module = moved()
    assert module.__name__ == "delfin.knowledge_api"
    assert module is moved()


@pytest.mark.parametrize("name", MOVED)
def test_the_old_path_resolves_to_the_object_the_new_module_defines(name):
    """A copy would pass an equality check; identity is what a caller needs."""
    assert hasattr(api, name), f"delfin.api lost {name}"
    assert getattr(api, name) is getattr(moved(), name), (
        f"delfin.api.{name} is a copy, not the object delfin.knowledge_api "
        "defines -- a monkeypatch on one would not reach the other"
    )


def test_the_moved_section_reads_nothing_from_api():
    """The property that makes the move cycle-free and the re-export sound.

    Read with ``symtable``, which knows a function's own scope from an
    attribute lookup: every name the module reads as a global that is neither a
    builtin nor bound in the module would have to come from ``api.py``.
    """
    import builtins
    import inspect
    import symtable

    source = inspect.getsource(moved())
    table = symtable.symtable(source, "delfin/knowledge_api.py", "exec")

    def globals_read(tbl):
        out = {
            s.get_name() for s in tbl.get_symbols()
            if s.is_global() and s.is_referenced()
        }
        for child in tbl.get_children():
            out |= globals_read(child)
        return out

    bound = {s.get_name() for s in table.get_symbols()}
    from_api = sorted(
        n for n in globals_read(table)
        if not hasattr(builtins, n) and n not in bound
    )
    assert from_api == [], (
        f"delfin.knowledge_api reads these from delfin.api: {from_api}"
    )


# ===========================================================================
# 2. The old path still answers, with real data, through real calls
# ===========================================================================

def test_the_feature_catalog_answers_through_the_old_path():
    """A real call, not just an import: the catalog the agent reads."""
    rows = api.list_delfin_features()
    assert rows, "the feature catalog came back empty"
    assert {"name", "category", "summary"} <= set(rows[0])
    control = api.explain_delfin_feature("control")
    assert control["category"] == "config"


def test_the_feature_explainer_filters_by_category_through_the_old_path():
    config_only = api.list_delfin_features(category="config")
    assert config_only, "no feature is filed under 'config'"
    assert all(r["category"] == "config" for r in config_only)


def test_the_feature_explainer_refuses_an_unknown_name_through_the_old_path():
    """The documented miss shape, so a silent empty dict would fail here."""
    out = api.explain_delfin_feature("no-such-feature-anywhere")
    assert isinstance(out, dict)
    assert "available" in out or "error" in out, out


def test_the_keyword_lookup_answers_through_the_old_path():
    out = api.orca_explain("Opt")
    assert isinstance(out, dict)
    assert out, "orca_explain returned nothing for a real keyword"


def test_the_workflow_ranker_answers_through_the_old_path():
    ranked = api.workflow_candidates("redox potential of this Fe complex")
    assert ranked, "the ranker returned nothing for a redox request"
    assert ranked[0]["workflow"] == "redox"


def test_the_pdf_reader_refuses_a_missing_file_through_the_old_path(tmp_path):
    missing = tmp_path / "not-there.pdf"
    out = api.read_pdf(str(missing))
    assert out["error"] == "file not found"
    assert out["text"] == ""
    assert out["n_pages_total"] == 0


def test_the_pdf_reader_refuses_a_non_pdf_through_the_old_path(tmp_path):
    notpdf = tmp_path / "notes.txt"
    notpdf.write_text("plain text, not a pdf")
    out = api.read_pdf(str(notpdf))
    assert out["error"] == "not a PDF file"
    assert out["text"] == ""


def test_the_page_range_parser_is_reachable_through_the_old_path():
    """A pure helper of the moved section, driven through the old path."""
    assert api._parse_page_range("", 4) == [1, 2, 3, 4]
    assert api._parse_page_range("2-3", 4) == [2, 3]


def test_the_public_surface_still_lists_the_moved_tools():
    """``from delfin.api import *`` and the ``__all__`` contract."""
    for name in ("read_pdf", "orca_explain", "explain_delfin_feature",
                 "list_delfin_features", "workflow_candidates"):
        assert name in api.__all__, f"{name} dropped out of delfin.api.__all__"


# ===========================================================================
# 3. The agent's own dispatch still reaches the moved code
# ===========================================================================

def test_the_agent_dispatch_reaches_the_moved_lookup():
    """The product entry point: a tool call, not a direct function call.

    ``_execute_orca_knowledge`` is where the agent's tool dispatch lands for
    ``orca_explain``; it looks the function up on ``delfin.api`` each call.
    """
    import json

    from delfin.agent.api_client import _DocToolExecutor

    client = _DocToolExecutor.__new__(_DocToolExecutor)
    raw = client._execute_orca_knowledge("orca_explain", {"word": "Opt"})
    payload = json.loads(raw)
    assert "error" not in payload or payload.get("word"), payload


def test_the_agent_dispatch_refuses_a_missing_argument():
    """The control: the dispatch's own refusal still happens where it did."""
    import json

    from delfin.agent.api_client import _DocToolExecutor

    client = _DocToolExecutor.__new__(_DocToolExecutor)
    payload = json.loads(client._execute_orca_knowledge("orca_explain", {}))
    assert payload["error"] == "orca_explain needs a word"


# ===========================================================================
# 4. The public monkeypatch seam still bites (a control: true on both trees)
# ===========================================================================

def test_patching_read_pdf_on_the_old_path_still_bites(monkeypatch):
    """This passes on origin/main too: the move did not change this seam."""
    calls = []

    def fake(path, **kwargs):
        calls.append(path)
        return {"patched": True}

    monkeypatch.setattr(api, "read_pdf", fake)
    out = api.read_pdf("/nonexistent/whatever.pdf")
    assert out == {"patched": True}
    assert calls == ["/nonexistent/whatever.pdf"]


# ===========================================================================
# 5. The private-helper seam does not survive -- asserted as measured
# ===========================================================================

def test_the_private_helper_is_resolved_in_the_new_modules_globals(monkeypatch):
    """Where ``read_pdf`` resolves the helpers it calls.

    ``read_pdf`` calls ``_pdf_pages`` and ``_parse_page_range``. Both now live
    in ``delfin.knowledge_api``, so the call resolves through THAT module's
    globals. Patching ``delfin.api._pdf_pages`` therefore cannot reach it --
    the honest consequence of a verbatim extraction, measured rather than
    glossed. The new path bites in its place, which is what the second half
    asserts.
    """
    knowledge_api = moved()
    assert knowledge_api.read_pdf.__globals__ is vars(knowledge_api), (
        "read_pdf resolves globals somewhere other than its own module"
    )
    called = {
        n for n in knowledge_api.read_pdf.__code__.co_names
        if n in ("_pdf_pages", "_parse_page_range")
    }
    assert called == {"_pdf_pages", "_parse_page_range"}, (
        "read_pdf no longer calls both helpers through its own module"
    )

    # Patching the name on the OLD path no longer reaches the call site.
    old_calls = []
    monkeypatch.setattr(api, "_pdf_pages",
                        lambda p: (old_calls.append(p) or [{"page": 1,
                                                            "text": "x"}]))

    # Patching the name where it is now resolved does reach it.
    new_calls = []
    monkeypatch.setattr(
        knowledge_api, "_pdf_pages",
        lambda p: (new_calls.append(p) or [{"page": 1, "text": "hello"}]),
    )
    import tempfile
    import os
    d = tempfile.mkdtemp()
    pdf = os.path.join(d, "probe.pdf")
    with open(pdf, "wb") as fh:
        fh.write(b"%PDF-1.4 minimal\n")

    out = api.read_pdf(pdf)
    assert new_calls == [pdf], "patching the new path did not reach read_pdf"
    assert old_calls == [], (
        "delfin.api._pdf_pages unexpectedly reached read_pdf -- the section is "
        "no longer self-contained"
    )
    assert out["n_pages_total"] == 1
    assert out["error"] == ""
