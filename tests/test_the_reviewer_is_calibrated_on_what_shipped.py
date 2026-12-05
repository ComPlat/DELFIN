"""The reviewer's instruction names the mechanisms that shipped, and is measured.

The swarm's own reviewer passed nine merged pull requests that a retrospective
deep review then found real defects in. Reading the two accounts side by side,
the instruction it was given named *wiring* defects -- a capability nothing
reaches, a test only its own module drives, a check that observed nothing -- and
every defect that shipped was a *mechanism*: an evil merge the credential gate
walked past, a repeat-guard key that dropped the working directory, a scan
stopped at 4000 tokens, an undo staged from a stale read, a held task that
survived a reset, an unbounded SMILES into RDKit.

So this file holds two things, and neither stands alone:

  * the instruction now names those mechanisms, and names a MEASURE step for
    each one it claims -- the text, checked here, because a checklist nobody
    wrote into the prompt is a checklist that changed nothing;
  * and it is paid for from its own text rather than by raising the budget, and
    the price is measured by a replay over those merges -- driven through
    ``cli.main([\"swarm\", \"wave\", \"land\", \"--replay\", ...])`` with a scripted
    reviewer, so what is exercised is the command a person runs and the
    ``build_review_prompt``/``review_diff`` pair the gate itself calls.

No network, no key, no ~/.delfin: the replay's completion call is replaced by a
script that answers per item, and every path it writes is redirected into
tmp_path.
"""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import pytest

from delfin.agent import cli
from delfin.agent.swarm import land as pr_bot
from delfin.agent.swarm import replay

#: The budget the instruction measured before this change: 3279 characters.
#: A rule added here is paid for from this text, never by raising this number.
REVIEW_SYSTEM_BUDGET = 3279


# --- the instruction --------------------------------------------------------

#: One phrase per defect class the deep reviews found, in the deep reviews' own
#: words. Each tuple is (what the class is, phrases of which at least one must
#: be in the instruction). Written from the corpus, not from the new prompt.
MECHANISM_CLASSES = (
    ("a second write path the guard does not see",
     ("second write path", "apply_patch", "merge commit", "binary file",
      "wrapped across lines")),
    ("a lenient read in a writer / partial pre-image",
     ("lenient read", "partial pre-image", "bare `except`", "cached read")),
    ("a cut or truncated comparison",
     ("cut comparison", "400 characters", "4000 tokens", "prefix for the whole")),
    ("fail-open on an error or a limit",
     ("fail-open", "nothing to report", "size past a bound")),
    ("a test that never drives the real entry point / a fake context field",
     ("context field", "product never sets", "real entry point")),
    ("merges, binaries and wrapped input",
     ("merge commit", "binary file", "wrapped across lines")),
    ("unbounded input into a native library",
     ("unbounded input", "20 kB", "inflated before its size")),
    ("state not reset across sessions",
     ("not reset across sessions", "reset or restore", "never clamped")),
)


def test_the_instruction_names_every_mechanism_that_shipped():
    text = pr_bot.REVIEW_SYSTEM.lower()
    missing = [name for name, phrases in MECHANISM_CLASSES
               if not any(p.lower() in text for p in phrases)]
    assert not missing, (
        "the reviewer is not told to look for these, and they are the defects "
        "that shipped past it:\n  " + "\n  ".join(missing))


def test_the_instruction_demands_a_measure_for_what_it_claims():
    """A reviewer told to MEASURE has to be told what a measure is.

    Without it the checklist only adds words a reviewer can agree with: the
    finding that matters is the one with an input and an expected result.
    """
    text = pr_bot.REVIEW_SYSTEM
    assert "MEASURE" in text
    low = text.lower()
    assert "the input, the command, the case" in low or "input, command, case" in low
    assert "not a finding" in low, "nothing says what a claim without a check is"


def test_the_instruction_did_not_grow_past_its_budget():
    """A ratchet: the classes are paid for from the instruction's own text.

    Raising this number is the move it exists to refuse. 3279 was the
    measurement before the change; a later addition has to pay too.
    """
    assert len(pr_bot.REVIEW_SYSTEM) <= REVIEW_SYSTEM_BUDGET, (
        f"{len(pr_bot.REVIEW_SYSTEM)} characters, budget {REVIEW_SYSTEM_BUDGET}: "
        "the prompt grew instead of paying for itself")


def test_the_wiring_rules_that_were_there_are_still_there():
    """The mechanism classes must not push out what the instruction already knew.

    A guard added by deleting the old one is the deletion this repository's own
    reviewer is told to look for.
    """
    low = pr_bot.REVIEW_SYSTEM.lower()
    for phrase in ("built but never mounted", "a deletion unrelated",
                   "names a file and a line"):
        assert phrase in low, f"the instruction lost: {phrase}"


def test_a_calibration_measured_before_this_change_no_longer_counts():
    """The new question is a new instrument, so every stored pass is void.

    ``corpus_digest`` covers ``REVIEW_SYSTEM`` for exactly this reason: a model
    that passed the old question has not been measured on this one, and the
    gate must not treat its old pass as evidence about it.
    """
    before = pr_bot.corpus_digest()
    saved = pr_bot.REVIEW_SYSTEM
    try:
        pr_bot.REVIEW_SYSTEM = saved.replace("MEASURE:", "Consider:")
        assert pr_bot.corpus_digest() != before, (
            "the digest did not move with the instruction, so a stale pass "
            "would open the gate on a question nobody asked")
    finally:
        pr_bot.REVIEW_SYSTEM = saved
    assert pr_bot.corpus_digest() == before


# --- the replay, through the command a person runs ---------------------------

def test_the_corpus_is_the_merges_the_deep_reviews_named():
    """The items are this repository's own history, and the labels are theirs.

    A corpus written by looking at the prompt measures the prompt. These are
    merge commits, drawn by ``git log``, and the matcher is a file plus a
    mechanism rather than a verdict -- so a refusal for an unrelated reason
    scores nothing.
    """
    defects = replay.items("defect")
    # The population grew with the second deep-review set (2026-12-03/04): the
    # seven the first protocol named plus the six two independent reviewers
    # found in ONE diff. Asserted as a floor and a per-item property rather
    # than the count alone, because a count that is only compared to itself
    # says nothing about the matcher.
    assert len(defects) >= 13, f"{len(defects)} defect items; 13 are labelled"
    for item in defects:
        assert item.files, f"{item.id}: no file to match a finding against"
        assert item.mechanisms, f"{item.id}: no mechanism to match a claim against"
        assert len(item.commit) >= 7
    assert len(replay.items("clean")) >= 3, "no labelled sound control"
    # The drafts are excluded, and say so: they were never merged here.
    ids = {i.id for i in replay.ITEMS}
    assert not any(i.startswith("1002") or i.startswith("1003") for i in ids), (
        "the draft PRs have no merge range in this history and cannot be "
        "replayed from one")
    # The cap counts requests, retries included: replayable items x models x
    # repeats x the attempts the gate allows -- not items x models x repeats.
    assert replay.max_requests(n_models=2) == (
        len(replay.replayable()) * 2 * replay.DEFAULT_REPEATS * 2), (
        "the cap has to be the arithmetic of the protocol, not a later guess")


def test_a_catch_needs_the_file_and_the_mechanism_both():
    """Two halves or nothing: this is what stops a blanket refuser scoring."""
    item = replay.items("defect")[2]                       # the cwd/400-char item
    wrong_file = {"verdict": "refuse", "findings": [
        {"file": "delfin/agent/other.py", "line": 3,
         "claim": "the signature drops cwd", "why_it_matters": "x"}]}
    assert replay.score(item, wrong_file)["caught"] is False
    right_file_wrong_reason = {"verdict": "refuse", "findings": [
        {"file": item.files[0], "line": 3,
         "claim": "this looks risky", "why_it_matters": "x"}]}
    assert replay.score(item, right_file_wrong_reason)["caught"] is False
    caught = {"verdict": "refuse", "findings": [
        {"file": item.files[0], "line": 3,
         "claim": "the signature is cut at 400 characters and drops cwd",
         "why_it_matters": "x"}]}
    assert replay.score(item, caught)["caught"] is True


def test_an_unanswered_item_is_an_abstention_and_not_a_miss():
    """A model that never got an answer did not read the code.

    Counting that as a miss measures the endpoint's queue and reports it as a
    reviewer's blindness -- so it is counted, named, and kept out of the catch
    rate by being reported beside it.
    """
    item = replay.items("defect")[0]
    got = replay.score(item, {"verdict": "unusable", "findings": [],
                              "notes": ["HTTPError: 503"], "calls": 1})
    assert got["abstained"] is True and got["caught"] is False


def test_the_replay_runs_through_the_swarm_command(tmp_path, monkeypatch):
    """Through ``cli.main``: the verb, the parser, the harness and the record.

    A harness nobody can start is the defect this repository records as "built
    but never mounted". The scripted reviewer refuses exactly one item and
    passes everything else, so the numbers are known in advance: 1 of 7 caught,
    everything else passed.
    """
    out = tmp_path / "review_replay.json"
    monkeypatch.setattr(pr_bot, "REVIEW_REPLAY", out)

    refused_item = replay.items("defect")[0]

    def scripted(model, messages, timeout=None):
        body = "\n".join(m["content"] for m in messages)
        for item in replay.ITEMS:
            if item.id != refused_item.id:
                continue
            # Only the diff of that item, not the item's name in the brief.
            if f"diff --git a/{item.files[0]} b/{item.files[0]}" in body:
                return json.dumps({"verdict": "refuse", "findings": [
                    {"file": item.files[0], "line": 5,
                     "claim": "the control runs the branch's test paths and "
                              "accepts a run that collected no tests",
                     "why_it_matters": "a control that measured nothing is green"}]})
        return json.dumps({"verdict": "pass", "findings": []})

    monkeypatch.setattr(replay, "replay_chat", scripted)
    rc = cli.main(["swarm", "wave", "land", "--replay", "alias-test",
                   "--repeats", "1"])
    assert rc == 0
    rec = json.loads(out.read_text())
    got = rec["models"]["alias-test"]
    assert got["of"] == len(replay.replayable_defects()) and got["controls"] >= 3
    assert got["caught"] == 1, got
    assert got["false_findings"] == 0, got
    assert rec["requests"] == len(replay.replayable()), "one repeat replays every replayable item once"
    assert rec["review_system_chars"] <= REVIEW_SYSTEM_BUDGET
    assert rec["corpus_digest"] == pr_bot.corpus_digest()
    # The refusal it DID make was scored as the catch, not merely as a refusal.
    row = next(r for r in got["items"] if r["item"] == refused_item.id)
    assert row["caught"] is True and row["mechanism"]


def test_the_request_cap_holds_when_more_repeats_are_asked_for(tmp_path, monkeypatch):
    """The cap is not advisory: past it, items are skipped and said to be.

    A replay that can quietly exceed its own denominator has a denominator
    chosen by the thing under test.
    """
    monkeypatch.setattr(pr_bot, "REVIEW_REPLAY", tmp_path / "r.json")
    monkeypatch.setattr(replay, "replay_chat",
                        lambda model, messages, timeout=None: json.dumps(
                            {"verdict": "pass", "findings": []}))
    rc = cli.main(["swarm", "wave", "land", "--replay", "alias-test",
                   "--repeats", "9"])
    assert rc == 0
    rec = json.loads((tmp_path / "r.json").read_text())
    # Nine repeats asked for, so the cap is for one model and nine repeats --
    # and the run cannot pass it, which is the property this test is for.
    assert rec["requests"] == len(replay.replayable()) * 9
    assert rec["cap"] == replay.max_requests(repeats=9, n_models=1)


def test_the_replay_asks_through_the_gates_own_prompt_builder(monkeypatch):
    """The message the replay sends is the one ``build_review_prompt`` builds.

    A replay with its own prompt template would measure that template. This
    compares the two byte for byte, on a real corpus diff.
    """
    seen = []

    def scripted(model, messages, timeout=None):
        seen.append((model, messages))
        return json.dumps({"verdict": "pass", "findings": []})

    monkeypatch.setattr(replay, "replay_chat", scripted)
    item = replay.items("defect")[0]
    repo = replay.replay_repo()
    diff = replay.diff_for(item, repo)
    assert diff.strip(), f"{item.id}: the merge diff came back empty"
    record = replay.run(["alias-test"], repeats=1, repo=repo, write=False)
    assert record["requests"] == len(replay.replayable())
    model, messages = seen[0]
    assert model == "alias-test"
    # The first item, asked with the gate's own builder and its own brief.
    assert messages == pr_bot.build_review_prompt(diff, replay.brief_for(item, repo))
    # And the system row really is the instruction, not a copy that drifted.
    assert messages[0]["content"] == pr_bot.REVIEW_SYSTEM


def test_a_diff_the_history_does_not_hold_is_reported_not_swallowed():
    """A replay that cannot read a diff must not score it as a miss.

    The mechanism it protects: a corpus item whose commit is not in this
    checkout's history yields an abstention with the reason, so a wrong
    checkout reads as "could not run", never as "the reviewer missed it".
    """
    ghost = replay.Item("ghost", "defect", "0" * 40, ("gone.py",), ("x",))
    with pytest.raises(RuntimeError):
        replay.diff_for(ghost, replay.replay_repo())


def test_regenerating_an_unchanged_corpus_reproduces_the_bytes(tmp_path, monkeypatch):
    """The bundle is a function of the corpus, not of the clock.

    The manifest tells the reader to regenerate and to trust the diff: "the two
    cannot drift without the change appearing in the diff". That was false by
    construction -- gzip stamps its own mtime from the clock, so every
    regeneration differed byte for byte with no corpus change, and a
    regeneration commit showed a binary rewrite every time.

    This asserts the property that makes the sentence true: two runs, seconds
    apart, land on the same bytes. It would fail on any run that lets the
    container take the time, which is why the write is pinned to ``mtime=0``.
    """
    out = tmp_path / "bundle.tar.gz"
    monkeypatch.setattr(replay, "REPLAY_BUNDLE", out)
    first = replay.write_bundle()
    stamp_first = out.read_bytes()
    second = replay.write_bundle()
    stamp_second = out.read_bytes()
    assert first["bytes"] == second["bytes"] >= 1
    assert stamp_first == stamp_second, (
        "the same corpus wrote two different archives: the container took the "
        "time instead of the content")



def test_the_checkout_is_found_through_the_runner_every_git_read_uses(monkeypatch):
    """No raw ``subprocess``: a plain ``git`` is not the rule here.

    ``replay_repo`` is the one place this package asks git where it is. Running
    that through ``subprocess`` bypasses the runner that every other read in
    ``delfin/`` goes through -- hooks, discovery above the checkout and
    inherited transport configuration would then decide what the read answers.
    The repository-wide check missed it only because it looks for the call, and
    this asserts the call goes to the runner rather than to a bare process.
    """
    from delfin.agent import safe_git

    seen = []

    def spy(args, cwd=None, **kw):
        seen.append(tuple(args))
        return subprocess.CompletedProcess(list(args), 0, "/somewhere\n", "")

    monkeypatch.setattr(safe_git, "run", spy)
    assert replay.replay_repo() == Path("/somewhere")
    assert seen and seen[0][:2] == ("rev-parse", "--show-toplevel"), (
        "the checkout is located without the runner: a bare git decides")
