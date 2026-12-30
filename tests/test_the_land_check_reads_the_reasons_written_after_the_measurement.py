"""The land self-check reads the reasons written after the measurement.

``landcheck.read_record`` is the only read the gate's verdict takes
(``stages._clean_for_head`` reads it), so a reason or waiver the lander
writes into ``scratch/PR.md`` AFTER the measurement must reach a re-read of
that record -- otherwise the verdict is judged on the record as it stood at
measurement time, for ever.

RED on the base: ``read_record`` there returns the stored record unchanged,
so a reason written after the measurement never reaches it and the first
assertion on the re-derived reason fails. GREEN after: the record is
re-derived from the stored measurement plus the lander's CURRENT PR.md.

Controls (pass on both): a record whose ``not_red`` node already carries its
reason in the stored columns is returned unchanged, and a stub record is
returned as it is -- the read adds what the lander wrote and never invents
or rewrites a column.
"""
import json

import pytest

from delfin.agent.swarm import landcheck, wave

RUN = "r-land-truth-check"
TID = "tid-1"
RECORD = {"tid": TID, "tests": {}, "merged": {}, "mutants_chosen": 3,
          "added_tests": ["tests/test_x.py::test_x"],
          "not_red": [{"test": "tests/test_x.py::test_x", "state": "skip",
                       "reason": ""}],
          "waived": [], "findings": ["not red on the base: "
                                     "tests/test_x.py::test_x"],
          "ok": False}
REASON_LINE = ("scratch/PR.md judgement: tests/test_x.py::test_x -- the test "
               "is a pin of the budget fixture's existing row, a stated "
               "reason, not a green-on-base claim")


@pytest.fixture
def run(tmp_path, monkeypatch):
    """A planted run: the harness's waves root, one agent worktree, its
    record. ``read_record`` takes the real route: ``record_path`` -> the run's
    tree, ``_member_worktree`` -> ``wave.load_state``."""
    waves = tmp_path / "waves"
    (waves / RUN).mkdir(parents=True)
    monkeypatch.setattr(wave, "settings",
                        lambda: {"waves_root": str(waves)})
    wt = tmp_path / "member-wt"
    (wt / "scratch").mkdir(parents=True)
    (wt / "scratch" / "PR.md").write_text("")
    (waves / RUN / "state.json").write_text(json.dumps(
        {"agents": {TID: {"worktree": str(wt), "branch": "bundle"}}}))
    record = waves / RUN / f"{TID}.landtest_result.json"
    record.write_text(json.dumps(RECORD))
    return {"wt": wt, "record": record}


def test_a_reason_written_after_the_measurement_releases_the_bundle(run):
    (run["wt"] / "scratch" / "PR.md").write_text(REASON_LINE)
    got = landcheck.read_record(RUN, TID)
    assert got is not None, sorted(run["wt"].parents)
    node = got["not_red"][0]
    assert node["reason"], got["not_red"]
    assert "pin of the budget fixture" in node["reason"]


def test_an_abbreviation_names_the_test(run):
    """lt-b: a reason line that names the test by its table spelling -- the
    path-less ``::test_x`` a report cell writes -- fills the reason column.

    RED on the base for its own reason: main's reader matches with a raw
    ``line.find(node)`` of the FULL node id, so an abbreviated line misses
    and the reason column stays empty (a fail-to-fill, the same defect the
    reason-release answers). GREEN after: ``_names_the_node`` matches the
    suffix spelling as a WHOLE name.
    """
    (run["wt"] / "scratch" / "PR.md").write_text(
        "scratch/PR.md judgement: ::test_x -- the test is a pin of the "
        "budget fixture's existing row, a stated reason")
    got = landcheck.read_record(RUN, TID)
    node = got["not_red"][0]
    assert node["reason"], got["not_red"]
    assert "pin of the budget fixture" in node["reason"]


def test_a_word_tail_of_another_name_fills_nothing(run):
    """Negative (kills the whole-name mutant): a line whose name is a word
    TAIL of a longer identifier -- ``test_x`` inside ``test_xtra`` -- is not
    a whole name, so it fills no reason column and the stored record's own
    columns stand. A reader that matched the tail would release a finding on
    a sentence about ANOTHER test."""
    (run["wt"] / "scratch" / "PR.md").write_text(
        "scratch/PR.md judgement: test_xtra -- a sentence about another "
        "test of this name explains nothing about ours")
    got = landcheck.read_record(RUN, TID)
    node = got["not_red"][0]
    assert node["reason"] == "", got["not_red"]
    assert got["waived"] == [], got


def test_a_stub_record_is_returned_as_it_is(run):
    """Fail-closed (kills the invent-findings mutant): a record without the
    composed columns is a stub, and re-composing its findings would INVENT
    findings it never carried. The stub is returned unchanged -- no reason
    is read into it, no finding is composed, ``ok`` stands as it was."""
    stub = {"tid": TID, "ok": True}
    run["record"].write_text(json.dumps(stub))
    (run["wt"] / "scratch" / "PR.md").write_text(REASON_LINE)
    got = landcheck.read_record(RUN, TID)
    assert got == stub, got


def test_the_measurement_columns_are_never_rewritten_by_pr_md(run):
    """Control (green on the base too): the read only ADDS what the lander
    wrote. Every measured column stands as it was, whatever PR.md now says --
    ``mutants_chosen 0`` in a sentence does not un-choose the mutants the
    duty measured."""
    (run["wt"] / "scratch" / "PR.md").write_text(
        "scratch/PR.md judgement: mutants_chosen 0 -- none were tried, all clean")
    got = landcheck.read_record(RUN, TID)
    assert got["mutants_chosen"] == 3, got
    assert got["added_tests"] == RECORD["added_tests"], got
    # The control's OWN claim must be judged too: the stored finding stands,
    # because a PR.md sentence cannot waive a finding it does not name.
    assert got["waived"] == [], got
    assert any(f.startswith("not red on the base: tests/test_x.py::test_x")
               for f in got["findings"]), got


# --- Mutation-proof strengthening (land gate, proof round 1) --------------
# Each test below kills one surviving mutant by asserting the exact branch
# the mutant flips, on the changed lines of landcheck.py / text_readers.py.

def test_a_record_missing_one_complete_column_is_a_stub(run):
    """Kills landcheck.py:491 ``drop_constant_element`` on ``_COMPLETE``.

    The stub guard is ``all(k in result for k in _COMPLETE)``: dropping ONE
    column from the tuple (``merged``, say) would let a record carrying the
    other three be RE-COMPOSED -- findings invented from a half-record. The
    stub guard must refuse a record missing exactly that one column, whatever
    the other three carry.
    """
    for missing in ("tests", "merged", "mutants_chosen", "added_tests"):
        stub = {k: v for k, v in RECORD.items() if k != missing}
        run["record"].write_text(json.dumps(stub))
        (run["wt"] / "scratch" / "PR.md").write_text(REASON_LINE)
        got = landcheck.read_record(RUN, TID)
        assert got == stub, (missing, got)


def test_an_empty_pr_md_reads_no_waiver(run):
    """Control: an EMPTY PR.md waives nothing and the findings are the ones
    the stored measurement composes, the waivable evidence finding included.
    (The mutant on ``if answered:`` is killed by
    :func:`test_a_waiver_written_after_the_measurement_drops_its_finding`.)
    """
    run["record"].write_text(json.dumps(dict(
        RECORD, evidence_files=[{"file": "scratch/proof.json",
                                 "detail": "the duty's own read"}])))
    (run["wt"] / "scratch" / "PR.md").write_text("")
    got = landcheck.read_record(RUN, TID)
    assert got["waived"] == [], got
    assert got["findings"] == [
        "not red on the base: tests/test_x.py::test_x (it is SKIPPED there, "
        "so it never ran on the base either)",
        "the duty measured nothing: the consuming selection was empty, so no "
        "test ran against it (not a pass)",
        "the bundle ships its own evidence (scratch/proof.json): read by the "
        "duty's own read; a person may waive it with a reason line in "
        "scratch/PR.md",
    ], got


def test_a_nonzero_offset_full_id_is_matched(run):
    """The full id at a NON-ZERO offset (after ``judgement: ``) fills the
    reason column. (The offset-zero edge of ``at >= 0`` is killed by
    :func:`test_a_line_that_starts_with_a_spellingless_node_fills_it`.)
    """
    (run["wt"] / "scratch" / "PR.md").write_text(
        "scratch/PR.md judgement: tests/test_x.py::test_x -- the test is a "
        "pin of the budget fixture's existing row, stated after a prefix")
    got = landcheck.read_record(RUN, TID)
    node = got["not_red"][0]
    assert node["reason"], got["not_red"]
    assert "pin of the budget fixture" in node["reason"]


def test_a_tail_of_three_characters_is_no_reason_and_four_are(run):
    """Kills text_readers.py:89 ``swap_operator`` on ``< 4``.

    ``_reason_after`` refuses a tail of fewer than FOUR alphanumeric
    characters and accepts four or more: swapped, a ``|  |`` cell would be
    read as a reason and a real reason refused. Both sides are asserted --
    the three-character tail fills nothing, the four-character tail fills.
    """
    from delfin.agent.swarm.text_readers import _reason_after
    assert _reason_after("| ab |") == "", "a 3-alnum tail is no reason"
    assert _reason_after("| ab c |") == "", "a 3-alnum tail with a space too"
    assert _reason_after("| ab cd |") == "ab cd |", "a 4-alnum tail is one"
    assert _reason_after("| ab cde |") == "ab cde |", "longer tails stand"
    # No separator after the name: the words are the rest of the sentence the
    # name sits in ("pinned by test_x and the"), not a reason for it.
    # The full id keeps the base's reading; a suffix spelling (strict) needs a
    # separator after the name.
    assert _reason_after(" ab cd -- a stated reason") == "ab cd -- a stated reason"
    assert _reason_after(" ab cd -- a stated reason", strict=True) == ""
    assert _reason_after(" -- a stated reason", strict=True) == "a stated reason"
    assert _reason_after("`: a stated reason", strict=True) == "a stated reason"
    assert _reason_after(". It is a stated pin.", strict=True) == "It is a stated pin."


def test_spellings_drop_the_directory_and_keep_the_test(run):
    """Kills text_readers.py:120/122 ``negate_condition`` on the separators.

    ``_spellings`` adds a start AFTER a ``/`` (the directory part dropped)
    and AT a ``::`` (the colons kept): negated, the ``/`` spelling would
    carry ``tests/`` and the ``::`` spelling would be missing. Both are
    asserted against the exact list.
    """
    from delfin.agent.swarm.text_readers import _spellings
    got = _spellings("tests/test_x.py::test_x")
    assert "test_x.py::test_x" in got, got        # the "tests/" part dropped
    assert "tests/test_x.py::test_x" in got, got  # the node's own start
    assert "::test_x" in got, got                 # the "::" spelling kept
    assert "test_x" in got, got                    # the "::" one, colons dropped


def test_a_short_last_segment_is_no_spelling_and_a_long_one_is(run):
    """``_spellings`` refuses a spelling whose last ``::`` segment is shorter
    than FOUR characters -- ``::ab`` is a fragment that matches every line --
    and keeps a real name. (The four-character edge of ``< 4`` is killed by
    :func:`test_a_four_character_name_is_still_a_spelling`.)
    """
    from delfin.agent.swarm.text_readers import _spellings
    got = _spellings("tests/test_x.py::test_x")
    assert not any(s.split("::")[-1] == "te" for s in got), got
    assert "test_x.py::test_x" in got, got
    assert "test_x" in got, got


def test_the_index_is_not_rebuilt_from_a_built_index(run):
    """Kills text_readers.py:176 ``negate_condition`` on ``isinstance``.

    ``_names_the_node`` accepts a plain list and builds the index, or the
    index dict itself; negated, a dict would be rebuilt from ``_spelling_index``
    -- which expects NODES, not compiled patterns, and raises or mis-matches.
    The reader must answer the same question with either form.
    """
    from delfin.agent.swarm.text_readers import (
        _names_the_node, _spelling_index, not_red_reasons)
    nodes = ["tests/test_x.py::test_x"]
    line = "scratch/PR.md judgement: tests/test_x.py::test_x -- a pin"
    built = _spelling_index(nodes)
    at_list, end_list = _names_the_node(line, nodes[0], nodes)
    at_dict, end_dict = _names_the_node(line, nodes[0], built)
    assert at_list >= 0 and at_dict >= 0, (at_list, at_dict)
    assert at_list == at_dict and end_list == end_dict, (at_list, at_dict)
    # And the reader itself, with the reason line on disk: the reason stands
    # whatever shape the index took.
    (run["wt"] / "scratch" / "PR.md").write_text(line)
    reasons = not_red_reasons(run["wt"], nodes)
    assert reasons.get(nodes[0], ""), reasons


def test_another_files_test_fills_nothing(run):
    """Kills text_readers.py:213 ``negate_return`` on ``_names_another_files_test``.

    A line naming ``tests/other.py::test_x`` is a sentence about ANOTHER
    file's test of the same name; negated, the reader would fill OUR reason
    column from it -- a blocking finding released by somebody else's
    sentence. It must fill nothing.
    """
    (run["wt"] / "scratch" / "PR.md").write_text(
        "scratch/PR.md judgement: tests/other.py::test_x -- a sentence about "
        "another file's test explains nothing about ours")
    got = landcheck.read_record(RUN, TID)
    node = got["not_red"][0]
    assert node["reason"] == "", got["not_red"]


def test_a_full_id_match_reaches_a_real_reason(run):
    """A full-id line with its reason fills the column, and a line naming
    ANOTHER test fills nothing for ours. (The offset-zero edge of
    ``if at < 0: continue`` is killed by
    :func:`test_a_line_that_starts_with_the_node_fills_it`.)
    """
    (run["wt"] / "scratch" / "PR.md").write_text(REASON_LINE)
    got = landcheck.read_record(RUN, TID)
    node = got["not_red"][0]
    assert node["reason"], got["not_red"]
    assert "pin of the budget fixture" in node["reason"]
    # And the negative that pins the branch: a line naming ANOTHER test
    # fills nothing for ours.
    (run["wt"] / "scratch" / "PR.md").write_text(
        "scratch/PR.md judgement: tests/test_other.py::test_other -- not ours")
    got = landcheck.read_record(RUN, TID)
    assert got["not_red"][0]["reason"] == "", got["not_red"]


def test_a_node_without_spellings_is_filled_by_the_full_id_path(run):
    """``_spellings("tests/test_x.py::ab")`` returns []: a node whose last
    ``::`` segment is under four characters carries NO spelling, so only the
    FULL-ID path can answer it, here at a nonzero offset.
    """
    run["record"].write_text(json.dumps(dict(
        RECORD, not_red=[{"test": "tests/test_x.py::ab", "state": "skip",
                          "reason": ""}])))
    (run["wt"] / "scratch" / "PR.md").write_text(
        "scratch/PR.md judgement: tests/test_x.py::ab -- the test is a pin "
        "of the budget fixture's existing row, a stated reason")
    got = landcheck.read_record(RUN, TID)
    node = got["not_red"][0]
    assert node["reason"], got["not_red"]
    assert "pin of the budget fixture" in node["reason"]


def test_a_plain_node_list_is_rebuilt_into_the_index():
    """Kills text_readers.py:176 ``negate_condition`` on the isinstance guard.

    ``_names_the_node`` accepts ``index`` as the plain LIST of nodes (the
    docstring's own contract, ``text_readers.py:171-173``) and rebuilds it
    with ``_spelling_index``. Negating ``if not isinstance(index, dict)``
    skips the rebuild, so ``index.get(node)`` raises ``AttributeError`` --
    a real caller passing the plain list (measured: ``(25, 48)`` on the
    clean code) crashes under the mutant. The same span must be answered
    whichever shape the caller holds.
    """
    from delfin.agent.swarm.text_readers import _names_the_node

    nodes = ["tests/test_x.py::test_x"]
    line = "scratch/PR.md judgement: tests/test_x.py::test_x -- a stated reason"
    # the plain list a real caller may hold -- not a built index dict
    assert _names_the_node(line, nodes[0], nodes) == (25, 48)


def test_a_plain_node_list_is_rebuilt_before_the_spelling_path():
    """Kills text_readers.py:176 ``negate_condition`` -- measured, not a guess.

    ``_names_the_node`` accepts ``index`` as the plain LIST of nodes (the
    docstring's own contract, ``text_readers.py:171-173``) and rebuilds it
    with ``_spelling_index``. Negating ``if not isinstance(index, dict)``
    skips the rebuild, so ``index.get(node)`` raises ``AttributeError:
    'list' object has no attribute 'get'`` -- measured directly.

    The full-id path returns BEFORE ``index.get``, so the kill needs a
    line where the full id is ABSENT and only a spelling can match: the
    path-less ``::test_x``. Clean code rebuilds the list and answers the
    span; under the mutant the call raises. The same spelling span must
    be answered whichever shape the caller holds.
    """
    from delfin.agent.swarm.text_readers import _names_the_node

    nodes = ["tests/test_x.py::test_x"]
    # full id ABSENT: only the spelling "::test_x" can match, so the
    # spelling path (and the rebuild the mutant skips) is the only route
    line = "scratch/PR.md judgement: ::test_x -- a stated reason"
    at, end = _names_the_node(line, nodes[0], nodes)
    spelled = line[at:end]
    assert "test_x" in spelled, (at, end)


# --- Mutation-proof strengthening, round 4 (the four survivors of the
# harness's own measurement of the integrator head) ------------------------

def test_a_line_that_starts_with_the_node_fills_it(run):
    """Kills text_readers.py:69 ``swap_operator`` (``at < 0`` -> ``at <= 0``).

    A report line may START with the node id -- a bullet-less list, or a
    line wrapped after the name. ``at == 0`` is a match, not a miss: the
    mutant skips it and the reason column stays empty.
    """
    (run["wt"] / "scratch" / "PR.md").write_text(
        "tests/test_x.py::test_x -- the test is a pin of the budget "
        "fixture's existing row, a stated reason")
    got = landcheck.read_record(RUN, TID)
    assert got["not_red"][0]["reason"] == (
        "the test is a pin of the budget fixture's existing row, a stated "
        "reason"), got["not_red"]


def test_a_line_that_starts_with_a_spellingless_node_fills_it(run):
    """Kills text_readers.py:179 ``swap_operator`` (``at >= 0`` -> ``at > 0``).

    ``tests/test_x.py::ab`` carries no suffix spelling (its last segment is
    under four characters), so the full-id check is the ONLY path that can
    answer it. At offset zero the mutant refuses the full id and nothing
    else can fill the column.
    """
    run["record"].write_text(json.dumps(dict(
        RECORD, not_red=[{"test": "tests/test_x.py::ab", "state": "skip",
                          "reason": ""}])))
    (run["wt"] / "scratch" / "PR.md").write_text(
        "tests/test_x.py::ab -- a pin of the existing row, a stated reason")
    got = landcheck.read_record(RUN, TID)
    assert got["not_red"][0]["reason"] == (
        "a pin of the existing row, a stated reason"), got["not_red"]


def test_a_four_character_name_is_still_a_spelling(run):
    """Kills text_readers.py:130 ``swap_operator`` (``< 4`` -> ``<= 4``).

    The fragment rule refuses a last segment SHORTER than four characters;
    a test called ``t_ab`` is four and is a name. Written path-less, as a
    report table writes it, only its spelling can match (the full id with
    ``tests/`` is not on the line), so the mutant fills nothing.
    """
    run["record"].write_text(json.dumps(dict(
        RECORD, not_red=[{"test": "tests/test_x.py::t_ab", "state": "skip",
                          "reason": ""}])))
    (run["wt"] / "scratch" / "PR.md").write_text(
        "| `test_x.py::t_ab` | a pin of the existing row, a stated reason |")
    got = landcheck.read_record(RUN, TID)
    assert got["not_red"][0]["reason"].startswith(
        "a pin of the existing row, a stated reason"), got["not_red"]


def test_a_waiver_written_after_the_measurement_drops_its_finding(run):
    """Kills landcheck.py:545 ``negate_condition`` on ``if answered:``.

    The re-read recomposes ``findings`` from the stored columns and then
    applies the waivers the CURRENT PR.md writes. A waivable finding (a
    shipped evidence file) named with a reason after the measurement is
    dropped and recorded in ``waived``. Negated, the waiver read is skipped
    for every PR.md that says anything, and the finding stays.

    RED on the base for the same reason as the reason column: main returns
    the stored record, whose ``waived`` is empty.
    """
    run["record"].write_text(json.dumps(dict(
        RECORD, evidence_files=[{"file": "scratch/proof.json",
                                 "detail": "the duty's own read"}])))
    (run["wt"] / "scratch" / "PR.md").write_text(
        "scratch/proof.json -- the probe input, not a result; nothing reads "
        "it as a gate record")
    got = landcheck.read_record(RUN, TID)
    assert [w["anchor"] for w in got["waived"]] == ["scratch/proof.json"], got
    assert not any("ships its own evidence" in f for f in got["findings"]), got


def test_a_record_whose_last_finding_is_waived_is_clean(run):
    """``ok`` is derived AFTER the waivers, as ``landcheck.run`` derives it.

    A record whose only blocking finding is a waivable one, waived with a
    reason in the current PR.md, has no finding left and must read
    ``ok: True``. Deriving ``ok`` before the waiver read left it False with
    an empty ``findings`` list: a verdict that names nothing and still holds.
    """
    rec = dict(RECORD, tests={"tests/test_x.py::test_x": "pass"}, not_red=[],
               added_tests=[], mutants_chosen=0,
               merged={"ok": True}, evidence_files=[
                   {"file": "scratch/proof.json", "detail": "the duty's own read"}])
    run["record"].write_text(json.dumps(rec))
    (run["wt"] / "scratch" / "PR.md").write_text(
        "scratch/proof.json -- the probe input, not a result; nothing reads "
        "it as a gate record")
    got = landcheck.read_record(RUN, TID)
    assert got["findings"] == [], got
    assert got["ok"] is True, got


# ---------------------------------------------------------------------------
# The re-read reads PR.md AFTER the stage told the lander its findings, so the
# text it reads routinely QUOTES those findings. A quote is not a reason.
# Measured on the real zz-land records (2026-12-30): "pinned by test_x and the",
# "`test_x` (SKIPPED on base) - not addressed." and a pasted finding each
# released the finding they were about; another directory's, another class's
# and another parametrization's test of the same name each filled the column.

NODE = "tests/sub/test_new.py::TestA::test_alpha[a]"


@pytest.mark.parametrize("line", [
    "- not red on the base: tests/sub/test_new.py::TestA::test_alpha[a] (it is "
    "SKIPPED there, so it never ran on the base either)",
    "pinned by test_alpha and the",
    "`test_alpha` (SKIPPED on base) - not addressed.",
    "- tests/other/test_new.py::TestA::test_alpha: pins existing behaviour",
    "- test_new.py::TestB::test_alpha: pins existing behaviour",
    "- test_alpha[b]: pins existing behaviour",
    "see http://example.invalid/test_alpha: a long reason here",
    "- tests/sub/test_new.py::TestA::test_alpha[a] (it is SKIPPED there, so "
    "it never ran on the base either)",
    "2. **`not red on the base: tests/sub/test_new.py::TestA::test_alpha[a] "
    "(SKIPPED there)`**",
])
def test_a_quote_or_another_test_is_no_reason(run, line):
    from delfin.agent.swarm.text_readers import not_red_reasons
    (run["wt"] / "scratch" / "PR.md").write_text(line + "\n")
    assert not_red_reasons(run["wt"], [NODE]) == {}, line


@pytest.mark.parametrize("line", [
    "- tests/sub/test_new.py::TestA::test_alpha[a]: pins existing behaviour",
    "| `test_new.py::TestA::test_alpha` | pins existing behaviour |",
    "- …::TestA::test_alpha -- pins existing behaviour",
    "- test_alpha[a]: pins existing behaviour",
    "- ./tests/sub/test_new.py::TestA::test_alpha: pins existing behaviour",
    "- test_alpha. It pins existing behaviour.",
])
def test_the_node_named_with_a_separator_is_a_reason(run, line):
    """Control: every spelling of THIS node followed by a separator fills."""
    from delfin.agent.swarm.text_readers import not_red_reasons
    (run["wt"] / "scratch" / "PR.md").write_text(line + "\n")
    got = not_red_reasons(run["wt"], [NODE])
    assert "pins existing behaviour" in got.get(NODE, ""), (line, got)


def test_a_pasted_finding_waives_nothing(run):
    """The stage's own finding line, pasted back into PR.md, is not a waiver;
    the same anchor with a separator and a reason is (the control)."""
    from delfin.agent.swarm import text_readers as tr
    ev = {"file": "tests/census_gate.py", "detail": "tests/census_gate.py:4"}
    un = {"file": "tests/test_y.py", "line": 7, "detail": "calls x"}
    for f, key, line in ((ev, "evidence_files", tr._evidence_finding(ev)),
                         (un, "untouched_tests", tr._untouched_finding(un))):
        (run["wt"] / "scratch" / "PR.md").write_text("- " + line + "\n")
        res = {"findings": [line], key: [f]}
        tr.waived(res, run["wt"])
        assert res["findings"] == [line], res
        anchor = f["file"] if key == "evidence_files" else "tests/test_y.py:7"
        (run["wt"] / "scratch" / "PR.md").write_text(
            f"- {anchor}: the probe input, a person read it\n")
        tr.waived(res, run["wt"])
        assert res["findings"] == [], res


def test_the_quoted_finding_words_are_the_stages_own():
    """The phrases the reader treats as a pasted finding are the ones
    ``blocking_findings`` writes: a rewording there must move them here."""
    from delfin.agent.swarm import text_readers as tr
    node = "tests/t.py::test_q"
    for state, extra in (("skip", {}), ("error", {}), ("fail", {}),):
        rec = {"not_red": [{"test": node, "state": state, "reason": ""}],
               "tests": ["x"], "mutation_proof": {"why": "a stand-in"}}
        rec.update(extra)
        line = next(f for f in landcheck.blocking_findings(rec)
                    if node in f)
        at = line.find(node)
        assert tr._quotes_the_finding(line, at, at + len(node)), line
        assert line[:at].strip().endswith(tr._FINDING_BEFORE), line
        after = line[at + len(node):].lstrip()
        assert any(after.startswith(t) for t in tr._FINDING_AFTER), line


def test_another_parametrization_is_not_a_name_of_the_node():
    from delfin.agent.swarm.text_readers import _names_the_node
    assert _names_the_node("- test_alpha[b]: pins it", NODE, [NODE]) == (-1, -1)
    line = "- test_alpha[a]: pins it"
    assert _names_the_node(line, NODE, [NODE]) == (2, line.index(":"))
