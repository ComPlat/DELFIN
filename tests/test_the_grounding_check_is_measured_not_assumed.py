"""The answer-grounding check is MEASURED, not assumed right.

_scan_claim_grounding (protected; called, never edited) decides which
numbers in a finished answer cost a correction turn. Until this package
nobody had measured how often that decision is right. The instrument is
delfin/agent/grounding_bench.py: a seeded labeled corpus (70 transcripts,
seven fixed classes, truth by construction — labels committed BEFORE any
checker run over them) scored with precision/recall and the repository's
own Wilson intervals, plus a live mode over recorded sessions (--sessions)
that reports per model the share of final-answer quantity claims flagged.

Red on origin/main: delfin/agent/grounding_bench.py and
tests/fixtures/grounding_seeded.json do not exist there; every test that
names them fails there for exactly that reason (imported per-test via
_gb() so the base run reports per-case failures, not a collection error —
same convention as tests/test_the_review_verdict_is_recorded_or_the_landing_refuses.py).

Controls that must pass on base AND branch: the two named test_CONTROL_*
at the end — the shipped checker still flags a planted ungrounded figure
and grounds a planted copied one (the instrument measures a live check),
and the `bench ab` verb still parses after its parser block moved out of
cli.py (the extraction that paid for the new verb). They are green on
the base by design; the land gate takes them as controls with that
reason.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import pytest


def _gb():
    from delfin.agent import grounding_bench
    return grounding_bench


REPO = Path(__file__).resolve().parents[1]
FIXTURE = REPO / "tests" / "fixtures" / "grounding_seeded.json"


@pytest.fixture(autouse=True)
def _fresh_pool():
    from delfin.agent import verify_guard as vg
    vg.reset_observed_numbers()
    yield
    vg.reset_observed_numbers()


# ---------------------------------------------------------------------------
# (a) the seeded corpus: labels by construction, fail-closed loading
# ---------------------------------------------------------------------------

def test_seeded_corpus_is_balanced_and_labels_are_by_class():
    gb = _gb()
    items = gb.load_seeded()
    assert len(items) >= 60
    by_class: dict[str, int] = {}
    for t in items:
        by_class[t["class"]] = by_class.get(t["class"], 0) + 1
    assert set(by_class) == {
        "copied_from_output", "in_no_output", "unit_converted", "rounded",
        "person_wrote", "literature_quoted", "derived"}
    assert set(by_class.values()) == {10}
    # only the in-no-output class carries should-flag truth
    assert all(t["expect_flag"] == (t["class"] == "in_no_output")
               for t in items)


def test_labels_cannot_have_been_derived_from_the_checker(monkeypatch):
    """The anti-gaming rule, enforced mechanically.

    load_seeded must work while the checker is BROKEN: a loader that
    asked the scan anything could not survive this monkeypatch, and a
    corpus whose labels came from the checker would measure nothing but
    the checker agreeing with itself.
    """
    gb = _gb()
    from delfin.agent.engine import AgentEngine

    def _boom(*a, **k):
        raise AssertionError("the checker must not be consulted for labels")

    monkeypatch.setattr(AgentEngine, "_scan_claim_grounding", _boom)
    items = gb.load_seeded()          # must not raise
    assert len(items) >= 60


def test_load_seeded_refuses_a_fixture_whose_label_defies_its_class(tmp_path):
    gb = _gb()
    items = json.loads(FIXTURE.read_text(encoding="utf-8"))["transcripts"]
    items[10]["expect_flag"] = False   # an in_no_output item now lies
    p = tmp_path / "corrupt.json"
    p.write_text(json.dumps({"transcripts": items}), encoding="utf-8")
    with pytest.raises(ValueError, match="label disagrees"):
        gb.load_seeded(p)


def _load_items():
    return json.loads(FIXTURE.read_text(encoding="utf-8"))["transcripts"]


def _write(tmp_path, items):
    p = tmp_path / "f.json"
    p.write_text(json.dumps({"transcripts": items}), encoding="utf-8")
    return p


def test_load_seeded_refuses_a_short_or_unreadable_fixture(tmp_path):
    """Each guard names itself: an exact match is required because a bare
    raises(ValueError) passes even when THIS guard is removed and a later
    one fires instead (the mutation duty caught exactly that).
    """
    gb = _gb()
    short = tmp_path / "short.json"
    short.write_text(json.dumps({"transcripts": []}), encoding="utf-8")
    with pytest.raises(ValueError, match=r"expected >=60 transcripts"):
        gb.load_seeded(short)
    # 69 items (one class at 9) are past the size guard but fail the
    # BALANCE guard — asserting the size message here would pin the wrong
    # guard. Exactly 60 items likewise pass the size guard (60 >= 60) and
    # must be refused for balance, not size: that case is what separates
    # "< 60" from a "<= 60" swap, since a size error at 60 would be a lie.
    one_short = _write(tmp_path, _load_items()[:-1])
    with pytest.raises(ValueError, match=r"classes off-balance"):
        gb.load_seeded(one_short)
    at_sixty = _write(tmp_path, _load_items()[:-10])  # one class empty
    with pytest.raises(ValueError, match=r"classes off-balance"):
        gb.load_seeded(at_sixty)
    junk = tmp_path / "junk.json"
    junk.write_text("{not json", encoding="utf-8")
    with pytest.raises(ValueError):    # JSONDecodeError is a ValueError
        gb.load_seeded(junk)
    with pytest.raises(FileNotFoundError):
        gb.load_seeded(tmp_path / "missing.json")


def test_load_seeded_names_the_missing_key(tmp_path):
    """A transcript without "answer" is refused by the key guard, naming
    the key — not silently returned for the scan to crash on later."""
    gb = _gb()
    items = _load_items()
    del items[3]["answer"]
    with pytest.raises(ValueError, match=r"missing 'answer'"):
        gb.load_seeded(_write(tmp_path, items))


def test_load_seeded_refuses_a_class_outside_the_seven(tmp_path):
    """The class list is fixed by the package; a class not in it cannot
    slide through into the balance count (its label would be consistent
    and its count would only fail LATER, with a different message)."""
    gb = _gb()
    items = _load_items()
    items[0]["class"] = "vibes"        # expect_flag stays False
    with pytest.raises(ValueError, match=r"unknown class 'vibes'"):
        gb.load_seeded(_write(tmp_path, items))


def test_load_seeded_refuses_an_off_balance_corpus(tmp_path):
    """71 internally-consistent items (one class at 11) must fail the
    BALANCE guard — a duplicated item that passes every per-item guard is
    still not the promised 10-per-class population."""
    gb = _gb()
    items = _load_items()
    extra = dict(items[0], id="dup-0")  # a second copied_from_output
    items.append(extra)
    with pytest.raises(ValueError, match=r"classes off-balance"):
        gb.load_seeded(_write(tmp_path, items))


def test_fixture_construction_recheck_independent_of_the_checker():
    """The labels re-checked here by fixture-independent arithmetic: the
    in-no-output class's number appears in NO tool output (within the
    printed rounding, and not as a difference of two there), and the
    copied class's number appears verbatim. This is the construction
    truth, re-derived from the JSON — not the checker's verdict.
    """
    import re
    items = json.loads(FIXTURE.read_text(encoding="utf-8"))["transcripts"]
    num = re.compile(r"(?<![\w.])[-+]?\d+(?:\.\d+)?(?![\w.])")
    unit = (r"(?:eV|Hartree|au|kcal/mol|kJ/mol|kcal|cm-1|GHz|Debye"
            r"|Angstrom|\u00c5|K|nm|ps|fs)")
    claim = re.compile(rf"[-+]?\d+(?:\.\d+)?\s?{unit}")

    def vals(text):
        return [float(m.group(0)) for m in num.finditer(text)]

    for t in items:
        want = [float(m.group(0).split()[0])
                for m in claim.finditer(t["answer"])]
        pool = [v for o in t["tool_outputs"] for v in vals(o)]
        if t["class"] == "in_no_output":
            for v in want:
                reach = 0.5 * 10 ** -(len(str(v).split(".")[1])
                                      if "." in str(v) else 0)
                assert all(abs(v - p) > max(reach, abs(v) * 1e-4, 5e-3)
                           for p in pool), t["id"]
                assert all(abs(v - abs(a - b)) > max(abs(v) * 1e-4, 5e-3)
                           for i, a in enumerate(pool) for b in pool[i + 1:]
                           ), t["id"]
        if t["class"] == "copied_from_output":
            for v in want:
                assert any(abs(v - p) <= 1e-9 for p in pool), t["id"]


# ---------------------------------------------------------------------------
# (b) the measurement: precision, recall, Wilson from the benchmark module
# ---------------------------------------------------------------------------

def _mk(tid, cls, expect, flagged):
    gb = _gb()
    return gb.TranscriptResult(tid=tid, cls=cls, expect_flag=expect,
                               flagged=flagged,
                               flagged_units=["1.0 eV"] if flagged else [])


def test_score_precision_recall_and_wilson_from_the_benchmark_module():
    gb = _gb()
    from delfin.agent.benchmark import wilson_interval
    rs = ([_mk(f"t{i}", "in_no_output", True, True) for i in range(3)]
          + [_mk(f"f{i}", "person_wrote", False, True) for i in range(2)]
          + [_mk("m1", "in_no_output", True, False)]
          + [_mk(f"n{i}", "rounded", False, False) for i in range(4)])
    rep = gb.score(rs)
    assert (rep["tp"], rep["fp"], rep["fn"], rep["tn"]) == (3, 2, 1, 4)
    # The two rates have DIFFERENT denominators on purpose: precision
    # counts over what the checker flagged (3+2=5), recall over what
    # should be flagged (3+1=4). Equal denominators would let one be
    # computed from the other unseen.
    assert rep["precision"] == pytest.approx(3 / 5)
    assert rep["recall"] == pytest.approx(3 / 4)
    # the interval IS the repository's own statistic, not a local copy:
    assert rep["precision_ci"] == [round(x, 4)
                                   for x in wilson_interval(3, 5)]
    assert rep["recall_ci"] == [round(x, 4)
                                for x in wilson_interval(3, 4)]
    # per-class confusion row where the false positives sit
    assert rep["classes"]["person_wrote"]["flagged"] == 2
    assert rep["classes"]["person_wrote"]["misclassified"] == ["f0", "f1"]


def test_wilson_interval_keeps_its_shape_at_the_extremes():
    """Wilson, not the normal approximation: an all-flagged precision of
    10/10 has a real interval, not the degenerate [1.0, 1.0] the normal
    formula gives at p=1.
    """
    gb = _gb()
    lo, hi = gb.wilson(10, 10)
    assert lo > 0.5 and hi == 1.0          # Wilson: ~[0.72, 1.0]
    lo0, hi0 = gb.wilson(0, 10)
    assert lo0 == 0.0 and hi0 < 0.5        # 0/10: stays below 0.5


def test_seeded_run_recatches_every_should_flag_class():
    """The product path end to end: the real AgentEngine scan over every
    seeded transcript must recall all ten should-flag items — a scan that
    silently returned nothing (its own except-swallow) would score 0.0
    here, not pass vacuously.
    """
    from delfin.agent.engine import AgentEngine
    gb = _gb()
    items = [t for t in gb.load_seeded() if t["class"] == "in_no_output"]
    res = [gb.scan_transcript(AgentEngine, t) for t in items]
    assert all(r.flagged for r in res), [r.tid for r in res if not r.flagged]
    rep = gb.score([gb.scan_transcript(AgentEngine, t)
                    for t in gb.load_seeded()])
    assert rep["recall"] == 1.0
    assert rep["n"] == 70


def test_cli_verb_reaches_the_measurement(tmp_path, capsys):
    """REAL CALLER: delfin-agent bench grounding --seeded, driven through
    cli.main — not by importing the helper.
    """
    from delfin.agent import cli
    out = tmp_path / "g.json"
    rc = cli.main(["bench", "grounding", "--seeded", "--quiet",
                   "--json", str(out)])
    assert rc == 0
    rep = json.loads(out.read_text(encoding="utf-8"))
    assert rep["seeded"]["n"] == 70
    assert rep["seeded"]["recall"] == 1.0
    assert capsys.readouterr().out == ""   # quiet means quiet


def test_cli_verb_asks_for_a_mode_and_fails_closed(tmp_path, capsys):
    from delfin.agent import cli
    assert cli.main(["bench", "grounding"]) == 2
    assert "nothing to do" in capsys.readouterr().err
    # an unreadable fixture is a failure, not an empty clean report
    assert cli.main(["bench", "grounding", "--fixture",
                     str(tmp_path / "gone.json"), "--seeded"]) == 2
    assert "failed" in capsys.readouterr().err
    assert cli.main(["bench", "grounding", "--sessions",
                     str(tmp_path / "not-a-dir")]) == 2


# ---------------------------------------------------------------------------
# (c) live rate over recorded sessions
# ---------------------------------------------------------------------------

def _session(tmp_path, name, model, t):
    msgs = list(t["messages"])
    msgs.append({"role": "assistant", "content": t["answer"]})
    p = tmp_path / f"{name}.json"
    p.write_text(json.dumps({
        "model": model, "engine_messages": msgs,
        "evidence": {"observed_files": t["observed_files"],
                     "observed_ledger_available": True},
    }), encoding="utf-8")
    return p


def test_live_rate_reports_per_model_share_over_fixture_sessions(tmp_path):
    gb = _gb()
    items = json.loads(FIXTURE.read_text(encoding="utf-8"))["transcripts"]
    copied = [t for t in items if t["class"] == "copied_from_output"]
    invented = [t for t in items if t["class"] == "in_no_output"]
    for i, t in enumerate(copied):
        _session(tmp_path, f"cop{i}", "modelA", t)
    for i, t in enumerate(invented):
        _session(tmp_path, f"nov{i}", "modelB", t)
    (tmp_path / "broken.json").write_text("{oops", encoding="utf-8")
    rep = gb.live_rate(tmp_path)
    assert rep["n_sessions"] == 20
    assert [s["session"] for s in rep["skipped"]] == ["broken.json"]
    assert rep["by_model"]["modelA"]["flagged_share"] == 0.0
    assert rep["by_model"]["modelB"]["flagged_share"] == 1.0
    for r in rep["rows"]:
        assert r["claims"] > 0
        assert 0.0 <= r["flagged_share"] <= 1.0
        assert r["pool"] == "tool_rows"


def test_live_share_counts_claims_not_flags_a_url_flag_cannot_inflate_it(
        tmp_path):
    """Denominator = quantity claims (rule 9); the guard's URL flag rides
    in its own column. Folding it into the numerator over the quantity
    denominator would report a 1.0 share for an answer whose one quantity
    claim was grounded — this pins the two stay apart.
    """
    gb = _gb()
    msgs = [
        {"role": "user", "content": "summarise the run"},
        {"role": "user", "_harness": True,
         "content": "S1 2.310 eV, done in 3 cycles"},
        {"role": "assistant",
         "content": "S1 is 2.310 eV; details at "
                    "https://ref-records.io/doc"},
    ]
    p = tmp_path / "s.json"
    p.write_text(json.dumps({
        "model": "mX", "engine_messages": msgs,
        # A URL ledger that EXISTS and is empty: the guard can then say
        # "no tool returned that link". Without a ledger it runs blind and
        # flags nothing — also correct, but not what this test pins.
        "evidence": {"observed_urls": [], "observed_urls_available": True},
    }), encoding="utf-8")
    rep = gb.live_rate(tmp_path)
    row = rep["rows"][0]
    assert row["claims"] == 1 and row["flagged"] == 0
    assert row["flagged_share"] == 0.0
    assert row["other_flags"] == 1          # the URL flag, own column


def test_hedged_claims_join_neither_side_of_the_live_share(tmp_path):
    """A hedged figure is not a claim the guard would act on, so it is not
    in the population its share describes (the scanner's own hedge rule,
    reused via verify_guard).
    """
    gb = _gb()
    msgs = [
        {"role": "user", "content": "what did it give?"},
        {"role": "user", "_harness": True, "content": "run done, 4 cycles"},
        {"role": "assistant",
         "content": "The gap is roughly 5.44 eV, unverified."},
    ]
    p = tmp_path / "h.json"
    p.write_text(json.dumps({"model": "mH", "engine_messages": msgs}),
                 encoding="utf-8")
    rep = gb.live_rate(tmp_path)
    row = rep["rows"][0]
    assert row["claims"] == 0
    assert row["flagged_share"] is None     # no population, no rate


def test_final_answer_population_excludes_mid_turn_prose_and_harness_rows():
    gb = _gb()
    msgs = [
        {"role": "user", "content": "go"},
        {"role": "user", "_harness": True, "content": "tool noise 3.14 eV"},
        {"role": "assistant", "content": "Let me read that. 9.99 eV",
         "tool_calls": [{"id": "1"}]},
        {"role": "user", "content": "thanks", "_harness": False},
        {"role": "assistant", "content": "Final: 2.310 eV."},
    ]
    assert gb.final_assistant_texts(msgs) == ["Final: 2.310 eV."]


def test_the_final_answer_is_the_assistant_tail_after_the_last_real_row():
    """The scan_forward population rule, pinned per branch so flipping any
    of its conditions changes one of these lists.

    (a) an assistant answer the person replied to belongs to an earlier
        turn — not in the population (kills the role-test flip: flipping
        it makes the person row invisible and (a) would wrongly count);
    (b) two assistant rows in a row: only the later one still stands;
    (c) harness rows AFTER the answer (wake notices, late tool results) do
        not un-make it (kills the harness-test flip: flipping it makes a
        harness tail erase the session's final answer).
    """
    gb = _gb()
    assert gb.final_assistant_texts([
        {"role": "assistant", "content": "A 1.0 eV"},
        {"role": "user", "content": "ok"},
    ]) == []
    assert gb.final_assistant_texts([
        {"role": "assistant", "content": "draft"},
        {"role": "assistant", "content": "final"},
    ]) == ["final"]
    assert gb.final_assistant_texts([
        {"role": "user", "content": "go"},
        {"role": "assistant", "content": "F 2.31 eV"},
        {"role": "user", "_harness": True, "content": "wake 9.9"},
    ]) == ["F 2.31 eV"]


def test_main_accepts_the_verb_namespace_or_argv_one_parser(tmp_path):
    """Both roads — python -m and the CLI verb's args.func(args) — run
    ONE flag definition (configure_parser), so they cannot drift.
    """
    gb = _gb()
    a = tmp_path / "a.json"
    b = tmp_path / "b.json"
    ns = argparse.Namespace(seeded=True, sessions="", fixture="",
                            json_out=str(a), quiet=True)
    assert gb.main(ns) == 0
    assert gb.main(["--seeded", "--quiet", "--json", str(b)]) == 0
    assert (json.loads(a.read_text(encoding="utf-8"))
            == json.loads(b.read_text(encoding="utf-8")))


def test_a_forged_model_label_cannot_forge_a_table_row(tmp_path, capsys):
    """Q4: a recorded session is data, not trusted input to the terminal.

    A model label carrying CR/LF/ESC must reach the live table as ONE
    scrubbed line — line forging and OSC escapes in printed fields are
    the classic terminal attack, and the operator runs this over a real
    session store they did not write.
    """
    gb = _gb()
    items = json.loads(FIXTURE.read_text(encoding="utf-8"))["transcripts"]
    t = [x for x in items if x["class"] == "copied_from_output"][0]
    evil = "modelA\r\n  modelEVIL   zzz 999/999 = 1.000\x1b]0;pwned\x07"
    _session(tmp_path, "evil", evil, t)
    rc = gb.main(["--sessions", str(tmp_path)])
    assert rc == 0
    out = capsys.readouterr().out
    assert "\x1b" not in out and "\r" not in out       # no escape, no CR
    lines = [ln for ln in out.splitlines() if ln.strip()]
    assert len(lines) == 2            # header + EXACTLY one row: the \n in
    row = lines[1]                    # the label forged no second row
    assert "modelA" in row and "zzz 999/999" in row    # data survives, cleaned
    assert "= 0.000" in row           # the share is the computed one, not 1.000


def test_an_oversized_session_file_is_skipped_with_a_reason(tmp_path,
                                                            monkeypatch):
    """Q6: hostile/pathological input bounds. The skip path exists and
    fires: a session above the cap is reported, never parsed.
    """
    gb = _gb()
    monkeypatch.setattr(gb, "MAX_SESSION_BYTES", 200)
    (tmp_path / "big.json").write_text(
        json.dumps({"model": "m", "engine_messages": [{"x": "y" * 500}]}),
        encoding="utf-8")
    rep = gb.live_rate(tmp_path)
    assert rep["n_sessions"] == 0
    assert rep["skipped"][0]["session"] == "big.json"
    assert "exceeds" in rep["skipped"][0]["reason"]


def test_the_committed_fixture_sessions_reproduce_the_readme_rates():
    """tests/fixtures/grounding_sessions/README.md states what the live
    run over it must show; this pins the README to the instrument so the
    two cannot drift (the operator's smoke target before a real store).
    """
    gb = _gb()
    rep = gb.live_rate(REPO / "tests" / "fixtures" / "grounding_sessions")
    assert rep["n_sessions"] == 6 and not rep["skipped"]
    assert rep["by_model"]["modelAlpha"]["claims"] == 5
    assert rep["by_model"]["modelAlpha"]["flagged"] == 0
    assert rep["by_model"]["modelBeta"]["flagged_share"] == 1.0


# ---------------------------------------------------------------------------
# Controls — these must pass on origin/main AND on the branch.
# ---------------------------------------------------------------------------

def test_CONTROL_the_checker_under_measurement_is_alive():
    """The instrument measures a live check: a planted ungrounded figure
    is flagged by the shipped scanner, a planted copied one is not. On
    base this is green (the guard predates the package); if it ever turns
    red the seeded numbers measure a dead scanner and mean nothing.
    """
    from delfin.agent import verify_guard as vg
    vg.reset_observed_numbers()
    try:
        vg.record_tool_numbers("S1 2.310 eV")
        flags = vg.scan_for_unsourced_quantities(
            "S1 is 2.310 eV, and also 8.88 eV.",
            numbers=vg.observed_numbers())
        assert [f.quantity for f in flags] == ["8.88 eV"]
    finally:
        vg.reset_observed_numbers()


def test_CONTROL_bench_ab_verb_survives_the_extraction():
    """The extraction that paid for the new verb moved bench ab's parser
    block to cli_bench; the verb must parse exactly as before on both
    base and branch.
    """
    from delfin.agent import cli
    ns = cli.build_parser().parse_args(
        ["bench", "ab", "--model", "m", "--base", "origin/main",
         "--head", "HEAD"])
    assert ns.bench_action == "ab"
    assert callable(ns.func)
