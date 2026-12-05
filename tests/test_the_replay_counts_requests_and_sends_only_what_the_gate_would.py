"""The replay's own numbers are checked against what it actually sent.

This instrument decides whether the expensive final review may be reduced, so
it must not lie in either direction. Four ways it did, each measured by a deep
review of the previous revision, and each fixed here with a test that fails on
that revision for the stated reason:

1. the cap counted items while ``land.review_diff`` retries (``attempts=2``),
   so a run that reported 18 requests had made 36 -- and the protocol said "a
   call is not retried", which was the untruth that let the count drift;
2. the corpus carried an item of 226,812 characters while the gate refuses a
   diff over ``land.MAX_REVIEW_DIFF`` (160,000), so the replay asked the
   reviewer something the gate would never ask -- and then counted the answer;
3. six defect items came from a branch head that is not on ``origin/main``,
   while the protocol excludes exactly that for #1002/#1003, and the protocol
   itself described a harness that no longer existed;
4. six defects shared one diff while the instruction asks for the single
   strongest finding, so the stated recall ceiling was unreachable by
   construction rather than by measurement.

Every test drives ``cli.main([...])`` -- the command a person runs -- with the
replay's completion call replaced by a script. No network, no key, no
``~/.delfin``: every path the run writes is redirected into ``tmp_path``.
"""

from __future__ import annotations

import json
import tarfile

import pytest

from delfin.agent import cli
from delfin.agent.swarm import land as pr_bot
from delfin.agent.swarm import replay


def _gate_cap() -> int:
    return pr_bot.MAX_REVIEW_DIFF


def _requests_reaching_the_reviewer(seen: list) -> list:
    """Each recorded request with the length of the text the reviewer was sent."""
    return [len("\n".join(m["content"] for m in messages))
            for _model, messages, _timeout in seen]


# --- 1. the cap counts requests, retries included ----------------------------


def _refuse_one_truncated(item_id: str, calls_per_item: int):
    """A scripted reviewer that needs ``calls_per_item`` calls for one item.

    The first ``calls_per_item - 1`` replies for that item carry no verdict
    object, which is exactly the case ``review_diff`` retries (``attempts=2``).
    Every other item is answered parseably on its first call. Counted per
    item, so the script is deterministic regardless of the order it is asked.
    """
    seen: dict = {}
    calls: list = []

    def scripted(model, messages, timeout=None):
        calls.append(messages)
        body = "\n".join(m["content"] for m in messages)
        target = next(i for i in replay.ITEMS if i.id == item_id)
        marker = f"diff --git a/{target.files[0]} "
        if marker in body:
            n = seen.get(item_id, 0)
            seen[item_id] = n + 1
            if n < calls_per_item - 1:
                return "I could not read this diff; no verdict follows."
        return json.dumps({"verdict": "pass", "findings": []})

    scripted.calls = calls
    return scripted


def test_a_retried_request_is_counted_and_reported(tmp_path, monkeypatch):
    """The record's request count is the number of requests that were SENT.

    On the base the record counts one row per item, so a retried item is one
    request while two were made, and ``MAX_REQUESTS`` -- the hard cap a person
    is told cannot be exceeded -- is exceeded by every retry. The test fails on
    the base on ``requests == len(items)``: measured 18 for 19 calls.

    The input that would make it fail after the change: a reviewer that
    answers in one call for every item, where requests must equal items.
    """
    out = tmp_path / "review_replay.json"
    monkeypatch.setattr(pr_bot, "REVIEW_REPLAY", out)

    # The second defect item, so the retry is not the first call the run makes.
    retried = replay.items("defect")[1]
    scripted = _refuse_one_truncated(retried.id, calls_per_item=2)
    monkeypatch.setattr(replay, "replay_chat", scripted)

    rc = cli.main(["swarm", "wave", "land", "--replay", "alias-test",
                   "--repeats", "1"])
    assert rc == 0, "the replay verb did not complete"

    rec = json.loads(out.read_text())
    rows = rec["models"]["alias-test"]["items"]
    items_asked = len(rows)
    assert items_asked == len(replay.replayable()), (
        "one repeat must ask every replayable diff once")
    # One extra call: the retry. That is the request the record must carry.
    # 11 replayable items: 18 in the corpus, one over the gate's limit, six
    # from a branch head that never reached the trunk. Plus the one retry, and
    # the count has to be the calls, not the rows.
    assert items_asked == len(replay.replayable()), (
        f"asked {items_asked} of {len(replay.ITEMS)} corpus items")
    assert items_asked == 11, f"the reviewable corpus is 11 items, not {items_asked}"
    assert len(scripted.calls) == items_asked + 1
    assert rec["requests"] == len(scripted.calls), (
        f"the record says {rec['requests']} requests; the run made "
        f"{len(scripted.calls)}")
    assert rec["models"]["alias-test"]["requests"] == len(scripted.calls)
    assert rec["retried"] == 1, "the retired request is reported by itself"
    # The cap covers what was sent, not what was planned.
    assert rec["cap"] >= rec["requests"]


def test_one_item_that_never_answers_does_not_spend_the_whole_run(
        tmp_path, monkeypatch):
    """A retry costs a request, never the rest of the corpus.

    Counting requests is only half the guarantee: the count is over the items
    the run PLANNED, so if one item may spend the whole cap, every later item
    goes unasked and the record reports recall over the one item that was
    reached. Measured on the revision that fixed the counting by passing the
    remaining budget as ``attempts``: item 1 spent all 22 requests, ten of
    eleven items were never asked, and the record printed ``recall 0/1``.

    The reviewer here never produces a verdict object, which is the input that
    drives ``land.review_diff`` to its last allowed attempt on every item, so
    "how many requests one item may spend" is the only thing under test.

    Three assertions, one guarantee, so this is red on both revisions for the
    reason each one has: on the base ``requests`` is 18 while 36 calls were
    made; on the retry-budget revision 1 item is asked instead of 11. The
    numbers come from the RECORD the run wrote, not from a module helper, so on
    an older revision this reaches its assertions instead of dying on an
    ``AttributeError`` that would prove only that a name is absent.
    """
    out = tmp_path / "review_replay.json"
    monkeypatch.setattr(pr_bot, "REVIEW_REPLAY", out)
    calls = []

    def scripted(model, messages, timeout=None):
        calls.append(messages)
        return "I could not read this diff; no verdict follows."

    monkeypatch.setattr(replay, "replay_chat", scripted)
    rc = cli.main(["swarm", "wave", "land", "--replay", "alias-test",
                   "--repeats", "1"])
    # The verb COMPLETED and wrote its record. The exit code is 1 on purpose:
    # this script never returns a verdict object, so every item abstains and
    # the answered count is below the minimum, which the verb reports as
    # recall n/a rather than a 0/x that reads as a miss. Reading the record is
    # what tells the two apart -- an exit code alone cannot, and asserting 0
    # here would require the lie that rule exists to remove.
    assert rc == 1, "a run with no usable answer must exit non-zero (recall n/a)"

    rec = json.loads(out.read_text())
    got = rec["models"]["alias-test"]
    # The run's own plan, as it recorded it. Read from the record rather than
    # from ``replayable()`` so the first assertion that fails on an older
    # revision is the one this test is about, not a missing helper.
    planned = int(rec.get("replayed") or len(replay.items()))
    asked = {r["item"] for r in got["items"]}
    assert len(asked) == planned, (
        f"every planned item must be asked: {planned - len(asked)} of "
        f"{planned} never were")
    # The gate's own per-item allowance, read from the gate: one item may spend
    # two requests, so the whole run costs at most two per planned item.
    allowed = pr_bot.review_diff.__defaults__[0]
    per_item = [int(r.get("calls") or 0) for r in got["items"]]
    assert max(per_item) <= allowed, (
        f"one item spent {max(per_item)} requests; the gate allows {allowed}")
    assert len(calls) <= allowed * planned, (
        f"{len(calls)} requests for {planned} planned items, {allowed} allowed each")
    # And the count is still what was sent, not what was planned.
    assert rec["requests"] == len(calls), (
        f"the record says {rec['requests']} requests; the run made {len(calls)}")
    # The denominator is the defects that were present, not the one that was
    # reached: an instrument that shrinks its own denominator reports a rate
    # nobody can act on, and this instrument decides whether a review may be
    # reduced. It is the count of rows that were DENOMINATED, not of rows.
    assert got["of"] >= 1
    assert got["of"] == len([r for r in got["items"] if r["kind"] == "defect"]), (
        f"recall is reported over {got['of']} defects while "
        f"{len([r for r in got['items'] if r['kind'] == 'defect'])} were asked")
    assert got["abstentions"] == planned, (
        "every unusable answer is named as an abstention, never a miss")


def test_a_run_of_usable_answers_reports_no_retry(tmp_path, monkeypatch):
    """The control, passing on both sides: no unusable answer, no retry.

    Without this pair the assertion above could pass on a script that retried
    everything, or on one that never retried at all.
    """
    out = tmp_path / "review_replay.json"
    monkeypatch.setattr(pr_bot, "REVIEW_REPLAY", out)
    calls = []

    def scripted(model, messages, timeout=None):
        calls.append(messages)
        return json.dumps({"verdict": "pass", "findings": []})

    monkeypatch.setattr(replay, "replay_chat", scripted)
    rc = cli.main(["swarm", "wave", "land", "--replay", "alias-test",
                   "--repeats", "1"])
    assert rc == 0
    rec = json.loads(out.read_text())
    assert rec["requests"] == len(replay.replayable()) == len(calls)
    assert rec.get("retried", 0) == 0


def test_the_reported_count_is_the_gates_own_call_count(tmp_path, monkeypatch):
    """The count comes from ``review_diff``'s own ``calls``, not a second tally.

    A parallel counter is a second thing to be wrong. ``review_diff`` already
    returns how many calls it made; the replay must report the sum of those,
    so the two can never disagree -- which is what this asserts on a run that
    mixes retried and first-time answers.
    """
    out = tmp_path / "review_replay.json"
    monkeypatch.setattr(pr_bot, "REVIEW_REPLAY", out)
    seen_calls = []
    original = pr_bot.review_diff

    def counted(*a, **kw):
        got = original(*a, **kw)
        seen_calls.append(got.get("calls"))
        return got

    monkeypatch.setattr(pr_bot, "review_diff", counted)
    item = replay.items("defect")[0]
    scripted = _refuse_one_truncated(item.id, calls_per_item=2)
    monkeypatch.setattr(replay, "replay_chat", scripted)

    rc = cli.main(["swarm", "wave", "land", "--replay", "alias-test",
                   "--repeats", "1"])
    assert rc == 0
    rec = json.loads(out.read_text())
    assert seen_calls, "review_diff was never called"
    assert rec["requests"] == sum(seen_calls), (
        "the record and the gate's own call count disagree")
    assert max(seen_calls) == 2, "this run was meant to hold one retried item"


# --- 2. an item the gate would never send is not sent ------------------------


def test_no_request_is_larger_than_the_gate_would_send(tmp_path, monkeypatch):
    """The replay applies the gate's own size limit, with the gate's constant.

    On the base one corpus item is 226,812 characters and is sent whole, while
    ``land.review_gate`` refuses any diff over ``MAX_REVIEW_DIFF`` (160,000):
    the replay asked a question the gate never asks, and counted the answer as
    recall. Measured on the base: the longest request is 226,812 + prompt.

    Input that would make this fail after the change: an item over the limit
    that is sent anyway (nothing would be excluded and the request stays long).
    """
    out = tmp_path / "review_replay.json"
    monkeypatch.setattr(pr_bot, "REVIEW_REPLAY", out)
    seen: list = []

    def scripted(model, messages, timeout=None):
        seen.append((model, messages, timeout))
        return json.dumps({"verdict": "pass", "findings": []})

    monkeypatch.setattr(replay, "replay_chat", scripted)

    rc = cli.main(["swarm", "wave", "land", "--replay", "alias-test",
                   "--repeats", "1"])
    assert rc == 0
    rec = json.loads(out.read_text())

    longest = max(_requests_reaching_the_reviewer(seen))
    cap = _gate_cap()
    assert longest <= cap, (
        f"a request of {longest} chars was sent; the gate refuses anything "
        f"over {cap}")
    # And it is said out loud, with the reason, rather than dropped silently.
    # The reason is the GATE's own sentence: the test asks the gate for its
    # refusal of the same text and requires it to be what the record carries, so
    # the replay cannot paraphrase a limit it is supposed to obey.
    excluded = rec["excluded"]
    over = [e for e in excluded
            if e.get("reason", "").startswith("diff too large")]
    assert over, f"no exclusion names the size limit: {excluded}"
    assert any(str(cap) in e["reason"] for e in over), (
        "the reason does not name the gate's own limit")
    # The item that is over the limit is the one reported, and it is not scored.
    oversize = {e["item"] for e in over}
    assert oversize, "no item is named"
    for row in rec["models"]["alias-test"]["items"]:
        assert row["item"] not in oversize, (
            f"{row['item']} was scored although it is over the gate's limit")
    # Same constant, same comparison, same WORDS: the refusal the record carries
    # for the oversized diff is the sentence review_gate itself returns for that
    # same text -- not a paraphrase, and not the refusal of some other diff.
    assert pr_bot.MAX_REVIEW_DIFF == cap
    oversize_item = next(i for i in replay.ITEMS if i.id in oversize)
    gate_says = pr_bot.diff_refusal(replay.diff_for(oversize_item, replay.replay_repo()))
    assert gate_says, "the gate would have sent the diff the record excludes"
    assert {e["reason"] for e in over} == {gate_says}, (
        "the exclusion does not carry the gate's own refusal sentence: "
        f"{gate_says!r} vs {[e['reason'] for e in over]}")


def test_a_diff_under_the_limit_is_still_sent(tmp_path, monkeypatch):
    """The control: the limit excludes the oversized item and nothing else.

    A size filter that quietly drops everything would satisfy the assertion
    above and measure nothing, so this requires the under-limit items to reach
    the reviewer.
    """
    out = tmp_path / "review_replay.json"
    monkeypatch.setattr(pr_bot, "REVIEW_REPLAY", out)
    seen: list = []
    monkeypatch.setattr(replay, "replay_chat",
                        lambda model, messages, timeout=None: (
                            seen.append((model, messages, timeout))
                            or json.dumps({"verdict": "pass", "findings": []})))
    rc = cli.main(["swarm", "wave", "land", "--replay", "alias-test",
                   "--repeats", "1"])
    assert rc == 0
    rec = json.loads(out.read_text())
    undersized = replay.replayable()
    assert len(seen) == len(undersized) > 0
    assert rec["excluded"], "the oversize item must still be reported"


# --- 3. no item from an unmerged branch -------------------------------------


def test_an_item_whose_head_is_not_on_the_base_is_excluded(tmp_path,
                                                           monkeypatch):
    """An item is replayed only when its head is in the base ref's history.

    The protocol excludes #1002/#1003 with the reason "a diff nobody merged
    measures a diff that never shipped", and then six defect items came from a
    branch head that is not on ``origin/main`` -- the same case, counted. On
    the base the run scores all of them: measured 18 items, 13 defect items.

    Input that would make this fail after the change: a corpus whose heads are
    all ancestors of the base, where nothing is excluded and the counts are 18.
    """
    out = tmp_path / "review_replay.json"
    monkeypatch.setattr(pr_bot, "REVIEW_REPLAY", out)
    monkeypatch.setattr(replay, "replay_chat",
                        lambda model, messages, timeout=None: json.dumps(
                            {"verdict": "pass", "findings": []}))

    rc = cli.main(["swarm", "wave", "land", "--replay", "alias-test",
                   "--repeats", "1"])
    assert rc == 0
    rec = json.loads(out.read_text())

    unmerged = [e for e in rec["excluded"]
                if e.get("reason", "").startswith("not in the base")]
    assert unmerged, (
        "every item was scored, so a branch head that is not on the base was "
        f"counted: {len(rec['models']['alias-test']['items'])} items")
    for e in unmerged:
        assert e["item"], e
        assert "origin/main" in e["reason"] or rec["base_rev"] in e["reason"], (
            "the reason does not name the ref the item was checked against")
    # Every scored item is one the base ref's history holds.
    scored = {r["item"] for r in rec["models"]["alias-test"]["items"]}
    assert not (scored & {e["item"] for e in unmerged})
    # And the denominators follow the exclusion instead of silently keeping it.
    got = rec["models"]["alias-test"]
    assert got["of"] == len(replay.replayable_defects()) < 13, (
        "the defect denominator still counts items from unmerged branches")
    assert got["controls"] == len(replay.replayable_controls())


def test_a_short_unmerged_branch_is_the_input_that_fails():
    """The rule is a rule, not a property of today's corpus.

    ``replayable`` is asked about two synthetic items: one whose head is the
    base ref itself (kept) and one whose base is a commit its head does not
    descend from (dropped). Nothing reaches the network; the branch cages are
    not needed because no code from either revision is executed.
    """
    kept = replay.Item("kept", "defect", "HEAD", ("delfin/agent/swarm/land.py",),
                       ("wiring",), "x", base="HEAD~1")
    dropped = replay.Item("dropped", "defect", "origin/main",
                          ("delfin/agent/swarm/land.py",), ("wiring",), "x",
                          base="HEAD~1")
    repo = replay.replay_repo()
    reasons = dict(replay.exclusions([kept, dropped], repo, "HEAD"))
    assert "kept" not in reasons, reasons
    assert "dropped" in reasons and "not in the base" in reasons["dropped"]


def test_every_item_records_what_the_history_says_about_its_branch():
    """No item may leave its merge state to be guessed.

    The rule above needs an answer per item, and the corpus is the only source
    for it in a tree without history -- the tree a real run happens in. Before
    this change there was no such field, so six items were read as if their
    branch head were a merge on main.
    """
    assert len(replay.ITEMS) >= 12
    for item in replay.ITEMS:
        assert item.head_on_base is not None, (
            f"{item.id} records no merge state, so a history-less run would "
            "have to assume one")
    off = [i.id for i in replay.ITEMS if i.head_on_base is False]
    assert off and all(i.startswith("1011-") for i in off), (
        f"the corpus records the wrong branches as unmerged: {off}")
    # A branch head needs its range's base named, or the diff is c^1..c (one
    # file of eighteen for #1011) and six defects become unseeable.
    for item in replay.ITEMS:
        if item.head_on_base is False:
            assert item.base and item.base != item.commit, item.id


# --- 4. recall is scored per diff, with all of its defect items --------------


def test_a_diff_with_two_defects_scores_two_of_two_when_both_are_named():
    """A diff is scored by defects named over defects present.

    Six defects once shared one diff while the instruction asks for the single
    strongest finding, so recalling two of them was impossible and the stated
    ~90 % ceiling was unreachable by construction. On the base this scores 1/2
    for the diff: the first matching item returns and the second is never
    asked, because a catch is keyed by the item.

    Input that would make it fail after the change: a reply that names one
    defect of the same two-defect diff, where 1/2 must come back.
    """
    first = replay.items("defect")[0]
    second = replay.items("defect")[1]
    diff = replay.diff_for(first, replay.replay_repo())
    result = {"verdict": "refuse", "notes": [], "calls": 1, "unconfirmed": [],
              "findings": [
                  {"file": first.files[0], "line": 1,
                   "claim": first.mechanisms[0], "why_it_matters": "measured"},
                  {"file": second.files[0], "line": 2,
                   "claim": second.mechanisms[0], "why_it_matters": "measured"}]}
    got = replay.diff_score(diff, [first, second], result)
    assert got["of"] == 2, got
    assert got["caught"] == 2, (
        "a reply that named both defects was scored as a single catch")
    assert sorted(got["named"]) == sorted([first.id, second.id])

    # One defect named -> 1/2, the pair that keeps the count honest.
    one = json.loads(json.dumps(result))
    one["findings"] = one["findings"][:1]
    got_one = replay.diff_score(diff, [first, second], one)
    assert (got_one["caught"], got_one["of"]) == (1, 2), got_one


def test_the_run_reports_the_per_diff_score_beside_the_item_rate(
        tmp_path, monkeypatch):
    """``run`` prints both rates, and the per-diff one is by diff.

    The product keeps the guarantee: the record a person reads carries a
    per-diff recall whose denominator is the number of scored diffs, so a
    corpus with several defects in one diff is not silently capped at one.
    """
    out = tmp_path / "review_replay.json"
    monkeypatch.setattr(pr_bot, "REVIEW_REPLAY", out)
    monkeypatch.setattr(replay, "replay_chat",
                        lambda model, messages, timeout=None: json.dumps(
                            {"verdict": "pass", "findings": []}))
    rc = cli.main(["swarm", "wave", "land", "--replay", "alias-test",
                   "--repeats", "1"])
    assert rc == 0
    rec = json.loads(out.read_text())
    diffs = rec["diffs"]
    assert set(diffs) == {"per_diff", "caught", "of", "balanced", "max_defects"}
    # One entry per diff that CARRIES a defect: controls are not scored here.
    scored_diffs = {i.commit for i in replay.replayable_defects()}
    assert diffs["of"] == len(scored_diffs), "one entry per scored diff"
    assert len(diffs["per_diff"]) == diffs["of"]
    assert diffs["max_defects"] == max(c for _k, c in diffs["per_diff"])
    # With one defect per scored diff the two rates are the same number --
    # which is why the per-diff endpoint is only exercised by the synthetic
    # two-defect diff above, and why this says so rather than implying that
    # today's corpus distinguishes them.
    assert diffs["max_defects"] == 1, "one defect per replayable diff today"
    assert diffs["caught"] == rec["models"]["alias-test"]["caught"]
    assert diffs["balanced"] == pytest.approx(
        rec["models"]["alias-test"]["recall"], abs=1e-9)


def test_the_cap_depends_on_the_models_and_the_repeats_actually_asked():
    """The cap is spent on requests, so it follows what the command asks for.

    A cap computed from the defaults while the command runs one model once is
    not a cap on anything: on the base it was a constant, so ``--repeats 9``
    with one model could spend 12 requests under a cap of 108 and the number a
    person reads ("of cap 108") described a run nobody started.
    """
    repo = replay.replay_repo()
    n = len(replay.replayable(repo))
    assert replay.max_requests(repo, repeats=1, n_models=1) == 2 * n, (
        "one model, one repeat, two attempts per item")
    assert replay.max_requests(repo, repeats=2, n_models=3) == 2 * n * 3 * 2


# --- the LOW: the fixture's own arithmetic ----------------------------------


def test_the_unmounted_fixture_comment_matches_the_number_it_cites():
    """The comment's OLD number was wrong: it said 2229, the row was at 2184.

    The comment records why a row left the list, and the number beside it is the
    line the row was at; a reader checking the fixture against the code must not
    find two numbers that disagree. Measured in history:
    `46788c559^` holds `land.py:2184`, so 2229 names a line that never held this
    row. The test pins the OLD end to the history and the NEW end to where the
    definition actually is, so growing the file cannot make the comment stale
    again without this failing.
    """
    import re
    from pathlib import Path

    defs = [n for n, ln in enumerate(
        Path("delfin/agent/swarm/land.py").read_text().splitlines(), 1)
        if ln.startswith("def calibration_record(")]
    assert len(defs) == 1, f"calibration_record is defined at {defs}"
    here = defs[0]

    text = Path("tests/fixtures/unmounted_capabilities.txt").read_text()
    comment = next(ln for ln in text.splitlines()
                   if "instruction gained" in ln)
    said = re.search(r"(\d+)\s*->\s*(\d+)", comment)
    assert said, f"the comment cites no pair: {comment!r}"
    assert said.group(1) == "2184", (
        f"the comment's old line is {said.group(1)}; the row was at 2184")
    assert int(said.group(2)) == here, (
        f"the comment says the row moved to {said.group(2)}, "
        f"but calibration_record is at {here}")
    assert "2229" not in text, "2229 names a line that never held this row"
    assert f"land.py:{here}" in text, (
        f"the row's anchor does not name {here}")


# --- the corpus is what the bundle holds ------------------------------------


def test_the_bundle_holds_a_diff_for_every_item_and_no_stray_one(tmp_path):
    """The shipped corpus and ``ITEMS`` name the same commits.

    An item whose diff is missing abstains at run time, which reads as a miss;
    a diff no item names is dead weight in a binary a person cannot review.
    Asserted over the whole bundle, not the items in isolation.
    """
    with tarfile.open(replay.REPLAY_BUNDLE) as tar:
        names = tar.getnames()
    diffs = {n.rsplit("/", 1)[-1].removesuffix(".diff")
             for n in names if n.endswith(".diff")}
    wanted = {i.commit for i in replay.ITEMS}
    assert wanted <= diffs, f"the bundle lacks {sorted(wanted - diffs)}"
    assert diffs <= wanted, f"the bundle holds {sorted(diffs - wanted)} too"


# --- the protocol describes the harness that exists ---------------------------


def test_the_protocol_names_the_item_and_request_counts_the_code_has():
    """The document a person reads must not describe a harness that is gone.

    A stale protocol is how the request count drifted unnoticed: it said 12
    items and 72 requests while the corpus held 18 and the cap 108. This pins
    the arithmetic the code produces into the document, so changing the corpus
    without the protocol fails here.
    """
    from pathlib import Path

    text = Path("experiments/2026-12-04-reviewer-calibration-replay.md").read_text()
    repo = replay.replay_repo()
    n = len(replay.replayable(repo))
    cap = replay.max_requests(repo, n_models=len(replay.REPLAY_MODELS),
                             repeats=replay.DEFAULT_REPEATS)
    assert f"{n} items" in text, f"the protocol does not name {n} replayed items"
    assert f"{n} × 2 × 3" in text or f"{n} items × 2 models × 3 repeats" in text, (
        "the protocol's per-repeat arithmetic does not match the corpus")
    assert str(cap) in text, f"the protocol does not name the cap {cap}"
    # The stale numbers must be gone from the DESCRIPTION, not merely
    # outnumbered. The dated revision section may quote them as what was
    # measured wrong, which is why it is cut off before the check.
    described = text[:text.index("## 8. Revision")]
    assert "72 requests" not in described, "the protocol still claims 72 requests"
    assert "reported per repeat and as the median" not in described, (
        "the description still says the harness reports a median")
    # The recorded prediction is kept, and the revision is dated below it.
    assert "≥ 4 of 7 per model" in text, "the pre-registered falsifier was edited"
    assert text.index("≥ 4 of 7 per model") < text.index("## 8. Revision"), (
        "the revision must come after the prediction it revises")
