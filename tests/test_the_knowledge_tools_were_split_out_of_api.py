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
import json
from contextlib import contextmanager

import pytest

from delfin import api


def moved():
    """``delfin.knowledge_api``, imported where it is used.

    Raises the ImportError on the base, which is this file's red there. Kept
    out of module scope so the other cases -- the ones that pass on both trees
    as controls -- still run and are still reported.
    """
    return importlib.import_module("delfin.knowledge_api")


def moved_module():
    """``delfin.knowledge_api`` -- the moved section's own module."""
    return moved()


def defined_in_the_new_module(name):
    """``delfin.api.<name>``, after proving the new module DEFINES it.

    This is the observable the split changes and nothing else: a wrapper, a
    copy or a re-export would answer identically, but only a moved definition
    makes the object report ``delfin.knowledge_api`` as where it lives. On the
    base the same name reports ``delfin.api``, so every case calling this is
    red there for the reason the file states -- not because a run failed.
    """
    obj = getattr(api, name)
    assert obj.__module__ == "delfin.knowledge_api", (
        f"delfin.api.{name} reports {obj.__module__!r} as its module, so the "
        f"moved section is not what answers; the split is what this asserts"
    )
    return obj


@contextmanager
def with_card_store(cards, calc_description):
    """``api.orca_check_input``, with the knowledge-card store supplied.

    All 340 shipped cards are v1 statements (no ``applies`` condition), so the
    card-matching branches they never reach are driven with cards of that
    shape. Only the store lookup is supplied; the call is the real public
    entry point and the answer is its real output.
    """
    import delfin.orca_knowledge as store

    real = store.cards
    store.cards = lambda **_kw: list(cards)
    try:
        yield api.orca_check_input(json.dumps(calc_description))
    finally:
        store.cards = real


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


# ===========================================================================
# 6. The moved code's own branches, asserted on their observable results
#
# A behaviour-preserving move cannot be proved by "the old path still works":
# that is true before the move and after it. It is proved by watching the
# moved lines behave, so that changing one fails a case here. Each case names
# the ``delfin/knowledge_api.py`` line it pins and the output that changes
# when that line does. Everything runs through the public functions the agent
# calls; the card store is supplied where the shipped store has no card of
# that shape (all 340 shipped cards are v1 statements).
# ===========================================================================

def test_the_suggestion_scorer_stops_at_the_first_disagreement():
    """``_prefix_score``: the ``a != b`` break (line 342).

    The score is capped at three, so a long agreement cannot separate "stop at
    the mismatch" from "count on through it". A disagreeing FIRST character
    can: continuing past it would still accumulate matches.
    """
    k = moved_module()
    assert k._prefix_score("tightscf", "tightscf") == 3
    assert k._prefix_score("t", "tightscf") == 1
    assert k._prefix_score("xtightscf", "tightscf") == 0, (
        "the scorer counted past a disagreeing first character"
    )
    assert k._prefix_score("", "tightscf") == 0


def test_the_suggestion_scorer_stops_counting_at_three():
    """``_prefix_score``: the ``n >= 3`` break (line 345).

    ``tightscf`` against itself agrees on eight characters. Without the break
    the score is eight; with it, three -- and a one-character agreement still
    scores one, which keeps the break a cap rather than a constant.
    """
    k = moved_module()
    assert k._prefix_score("tightscf", "tightscf") == 3, "the cap is gone"
    assert k._prefix_score("tightsc", "tightscf") == 3
    assert k._prefix_score("t", "tightscf") == 1, "the cap became a constant"


def test_a_near_miss_offers_the_five_best_keywords_once_each():
    """``orca_explain`` near-miss: ranking, five-entry cap, dedupe (312).

    ``TightSC`` resolves to no record, so the near-miss branch runs. The set
    and its order are both asserted: dropping the ``prefix > 0`` filter, the
    dedupe or the ``[:5]`` cap changes this list.
    """
    out = defined_in_the_new_module("orca_explain")("TightSC")
    assert out["found"] is False
    assert out["word"] == "TightSC"
    assert out["suggestions"] == [
        "TIGHT-NEB-TS", "tightopt", "TightPNO", "tightscf",
        "thr_printtsactiveatoms",
    ], out["suggestions"]


def test_a_near_miss_offers_nothing_when_no_keyword_shares_a_prefix():
    """``orca_explain`` near-miss: the ``prefix > 0`` test (line 312).

    ``1234567`` shares no leading character with any shipped keyword or alias,
    so nothing scores above zero and the list is empty. With the test removed
    the first five records come back instead.
    """
    out = defined_in_the_new_module("orca_explain")("1234567")
    assert out["found"] is False
    assert out["suggestions"] == [], out["suggestions"]


def test_a_json_array_is_refused_because_it_is_not_a_description():
    """``orca_check_input``: the ``dict`` refusal (line 386).

    ``[]`` is valid JSON and even truthy, but it names no calculation. Without
    the guard it reaches the empty-description branch and answers with a
    different refusal, so the error text is what separates the two.
    """
    out = defined_in_the_new_module("orca_check_input")("[]")
    assert out["ok"] is False
    assert out["error"] == "calc_description must be a JSON object", out["error"]
    assert out["findings"] == []
    assert out["relevant_cards"] == []


def test_a_description_that_names_no_calculation_is_refused():
    """``orca_check_input``: the ``described`` refusal (line 407).

    ``{}`` is an object that names no keyword, block, method or job. Answering
    ``ok: true`` here would certify an input nobody checked -- the defect this
    guard was written for, after a real run sent ``{}`` and was told it was
    fine.
    """
    out = defined_in_the_new_module("orca_check_input")("{}")
    assert out["ok"] is False
    assert out["error"].startswith("calc_description names no keyword"), out["error"]
    assert out["n_findings"] == 0


def test_an_invented_keyword_is_one_error_naming_the_word():
    """``_unknown_keywords``: the finding it builds (line 485).

    A name no shipped record defines comes back as exactly one error finding
    whose id is the lowercased word. This is the case that made ``ok: true``
    on garbage impossible.
    """
    defined_in_the_new_module("orca_check_input")
    out = api.orca_check_input(json.dumps(
        {"keywords": ["DefinitelyNotAKeyword"], "method_family": "dft"}))
    assert out["ok"] is False, "an invented keyword was passed"
    assert out["n_findings"] == 1, out["findings"]
    finding = out["findings"][0]
    assert finding["id"] == "unknown-keyword.definitelynotakeyword"
    assert finding["kind"] == "unknown_keyword"
    assert finding["severity"] == "error"
    assert finding["keyword"] == "DefinitelyNotAKeyword"


def test_numbers_and_qualified_keywords_are_never_accused():
    """``_unknown_keywords``: the numeric guard and the paren split (465-467).

    ``5000`` and ``300K`` are values, not keywords; ``CPCM(water)`` qualifies a
    keyword the dictionary holds with a solvent name it does not. Both are
    ordinary ORCA input, and reporting either as "cannot run as written" is the
    false accusation these lines exist to prevent.
    """
    defined_in_the_new_module("orca_check_input")
    out = api.orca_check_input(json.dumps(
        {"keywords": ["5000", "300K", "CPCM(water)", "TightSCF(water)"],
         "method_family": "dft"}))
    assert out["findings"] == [], out["findings"]
    assert out["ok"] is True, out


def test_a_repeated_keyword_is_checked_once():
    """``_unknown_keywords``: the ``seen`` set (line 462).

    The same word twice is one defect: one finding, not two. ``NotAKeyword``
    and ``NotAKeyword<TAB>`` differ before trimming, so removing the ``seen``
    test reports the word twice.
    """
    defined_in_the_new_module("orca_check_input")
    once = api.orca_check_input(json.dumps(
        {"keywords": ["NotAKeyword", "NotAKeyword"], "method_family": "dft"}))
    assert [f["id"] for f in once["findings"]] == ["unknown-keyword.notakeyword"]
    spaced = api.orca_check_input(json.dumps(
        {"keywords": ["NotAKeyword", "NotAKeyword\t"], "method_family": "dft"}))
    assert [f["id"] for f in spaced["findings"]] == ["unknown-keyword.notakeyword"]


def test_a_manual_keyword_the_dictionary_lacks_is_not_reported_unknown():
    """``_unknown_keywords``: the second witness (line 468 against 483).

    The dictionary is not the whole of what ORCA accepts. ``STABILITY`` is
    named in the manual and held by the catalog, not the dictionary; asking
    only the dictionary refused a calculation that runs.
    """
    defined_in_the_new_module("orca_check_input")
    out = api.orca_check_input(json.dumps(
        {"keywords": ["STABILITY"], "method_family": "dft"}))
    assert out["findings"] == [], out["findings"]


def test_an_applies_condition_gates_a_card_before_its_keywords_match():
    """``_card_matches``: the ``applies`` gate (line 508).

    The card's keyword matches, but its condition speaks about ``job`` and the
    described calculation is a single point. A matcher that ignored the gate
    would return an optimisation-only statement for a single point.
    """
    k = moved_module()
    card = {"applies": {"job": ["opt"]}, "keywords": ["tightscf"]}
    assert k._card_matches(card, {"job": "opt", "keywords": ["TightSCF"]}) is True
    assert k._card_matches(card, {"job": "sp", "keywords": ["TightSCF"]}) is False


def test_a_card_matches_on_a_shared_keyword_case_blindly():
    """``_card_matches``: the keyword intersection (line 517).

    ``TightSCF`` in the description and ``tightscf`` on the card are the same
    keyword; ORCA is case-blind. The empty-keyword case shows the intersection
    is not "a card without keywords matches everything".
    """
    k = moved_module()
    assert k._card_matches({"keywords": ["tightscf"]},
                           {"keywords": ["TightSCF"]}) is True
    assert k._card_matches({"keywords": ["opt"]},
                           {"keywords": ["TightSCF"]}) is False
    assert k._card_matches({"keywords": []},
                           {"keywords": ["TightSCF"]}) is False


def test_a_card_matches_when_its_topic_is_the_method_family_or_the_job():
    """``_card_matches``: ``topic == family or topic == job`` (line 519).

    A card filed under ``scf`` speaks about a DFT calculation; one filed under
    ``opt`` speaks about an optimisation. Each equality is enough on its own,
    which the two separate true cases show.
    """
    k = moved_module()
    assert k._card_matches({"topic": "scf"},
                           {"method_family": "dft", "job": "sp"}) is True
    assert k._card_matches({"topic": "opt"},
                           {"method_family": "dft", "job": "opt"}) is True
    assert k._card_matches({"topic": "nexus"},
                           {"method_family": "dft", "job": "opt"}) is False


def test_a_card_matches_through_the_manual_s_own_synonyms():
    """``_card_matches``: the synonym table (line 533).

    Each entry maps a manual topic onto the words DELFIN's own descriptions
    use. The last case shows the table is consulted and not bypassed: ``nexus``
    is in no entry, so no family makes it match.
    """
    k = moved_module()
    for topic, family in (("tddft", "esd"), ("scf", "hf"),
                          ("optimization", "opt"), ("transition-state", "neb"),
                          ("frequencies", "freq"), ("solvation", "solv"),
                          ("ri", "ri"), ("parallel", "par")):
        assert k._card_matches({"topic": topic},
                               {"method_family": family}) is True, (topic, family)
    assert k._card_matches({"topic": "nexus"},
                           {"method_family": "dft"}) is False


def test_a_malformed_card_is_not_repeated_as_a_relevant_statement():
    """``orca_check_input``: the ``id in {f["id"] ...}`` skip (line 420).

    A card whose condition cannot be evaluated yields a finding carrying its
    own id. It must not be offered again as a relevant card: that would show
    the agent the same broken statement twice, once as a defect and once as
    advice.
    """
    defined_in_the_new_module("orca_check_input")
    broken = {"id": "broken", "severity": "info", "statement": "s",
              "sources": [], "applies": {"bogus": 1}}
    sound = {"id": "sound", "severity": "info", "statement": "s",
             "sources": [], "keywords": ["tightscf"]}
    with with_card_store([broken, sound],
                         {"keywords": ["TightSCF"],
                          "method_family": "dft"}) as out:
        assert [f["id"] for f in out["findings"]] == ["broken"]
        assert [c["id"] for c in out["relevant_cards"]] == ["sound"], (
            out["relevant_cards"])


def test_a_topic_synonym_reaches_a_relevant_card_through_the_entry_point():
    """The synonym table as the agent sees it (line 533 through line 422).

    The shipped store is all v1 statements, so a synonym-matching card is
    supplied; the call is the real public entry point and the assertion is on
    the ``relevant_cards`` it returns.
    """
    defined_in_the_new_module("orca_check_input")
    card = {"id": "scf-hint", "severity": "info", "statement": "s",
            "sources": [], "topic": "scf"}
    with with_card_store([card], {"method_family": "hf"}) as out:
        assert [c["id"] for c in out["relevant_cards"]] == ["scf-hint"]
    with with_card_store([card], {"method_family": "nexus"}) as miss:
        assert miss["relevant_cards"] == [], miss["relevant_cards"]


def test_the_feature_catalog_keeps_only_the_category_it_was_asked_for():
    """``list_delfin_features``: the category filter (line 267).

    The catalog holds features of several categories; asking for one must drop
    the others, so every returned row carries that category and the count is
    smaller than the unfiltered one. Without the ``continue`` every feature is
    returned under any category, which is what a mutant of that line does.
    """
    every = defined_in_the_new_module("list_delfin_features")()
    config = api.list_delfin_features(category="config")
    assert every, "the catalog came back empty"
    assert config, "no feature is filed under 'config'"
    assert all(r["category"] == "config" for r in config), [
        r["category"] for r in config]
    assert len(config) < len(every), (
        "the category filter kept the whole catalog"
    )
    # Case and surrounding space are the caller's, not the filter's problem.
    assert api.list_delfin_features(category=" CONFIG ") == config


def test_a_science_rule_finding_survives_the_moved_checker():
    """``orca_check_input``: the science-rule append and its dedupe (line 414).

    An anion on a basis without diffuse functions trips the diffuse-basis rule
    through the public entry point, so the finding must come back with the
    ``science.`` id. The ``continue`` at line 414 skips only an id that is
    already present; inverted, it drops the finding instead — which is what a
    mutant of that line does.
    """
    check = defined_in_the_new_module("orca_check_input")
    out = check(json.dumps({"keywords": ["PBE0", "def2-SVP"],
                            "charge": -1, "mult": 2}))
    ids = [f["id"] for f in out["findings"]]
    assert "science.diffuse-basis-required" in ids, ids
    assert out["n_findings"] == 1, out["n_findings"]
