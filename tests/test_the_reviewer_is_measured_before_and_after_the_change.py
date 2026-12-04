"""The calibration is a before/after on ONE harness, and it runs where a run does.

The package lands on one number: recall rises, and the false findings do not
rise with it. Neither half means anything on its own -- a checklist that makes
the reviewer refuse everything raises recall and stalls every person, and a
recall reported without the instruction it was measured under is a number about
today, not about the change.

So this file holds the three things that make the number real:

  * ``--compare`` asks the SAME items twice, through the gate's own
    ``build_review_prompt``/``review_diff``, under the instruction the base
    revision carried and the live one. The base instruction is read with ``ast``
    as a literal -- never imported, never executed -- so replaying a revision
    does not run that revision's code.
  * a catch whose mechanism phrase is literally in the instruction it was asked
    under is marked ``leaked``: the checklist was derived from this corpus, so a
    catch on a checklist word is weaker evidence than one on a mechanism the
    instruction does not name, and reporting the two as the same number would
    flatter the change.
  * the corpus ships as data beside the module, because a real run's workspace
    is a ``git archive`` copy: the files are there and the HISTORY is not, so a
    replay that reads ``git diff`` could never run in the one place a person
    runs it. The bundle is generated from the history and is asserted byte for
    byte against it.

Every test here drives ``cli.main([...])`` -- the command a person runs -- and
none touches the network: the completion call is scripted, and every path a test
writes is redirected into ``tmp_path``.
"""

from __future__ import annotations

import json

import pytest

from delfin.agent import cli
from delfin.agent.swarm import land as pr_bot
from delfin.agent.swarm import replay


def _refuse_only_under(marker: str, item_id: str):
    """A scripted reviewer that refuses ONE item, only when ``marker`` is asked.

    The marker is a phrase the branch instruction carries and the base one does
    not, so the same script gives recall 0/13 under the base and 1/13 under the
    branch: the difference is the instruction, which is the thing under test.
    """
    item = next(i for i in replay.ITEMS if i.id == item_id)

    def scripted(model, messages, timeout=None):
        system = messages[0]["content"]
        body = "\n".join(m["content"] for m in messages)
        if marker in system and f"diff --git a/{item.files[0]} " in body:
            return json.dumps({"verdict": "refuse", "findings": [
                {"file": item.files[0], "line": 1,
                 "claim": f"{item.mechanisms[0]}: the defect the item names",
                 "why_it_matters": "measured"}]})
        return json.dumps({"verdict": "pass", "findings": []})

    return scripted


# --- the before/after the package lands on ---------------------------------


def test_compare_reports_recall_before_and_after_on_the_same_items(
        tmp_path, monkeypatch):
    """``--compare`` prints two numbers from one harness, and they differ.

    The base instruction is the one ``origin/main``'s land.py carried -- read as
    a literal, so this asserts the real base text was parsed and used, not a
    stand-in. The scripted reviewer refuses one item ONLY when it is asked under
    the branch instruction, so a rise of exactly one is the only correct
    outcome: a harness that scored both sides from the same instruction would
    report no rise, and one that scored nothing would report none either.
    """
    out = tmp_path / "review_replay.json"
    monkeypatch.setattr(pr_bot, "REVIEW_REPLAY", out)
    # A defect item the base ref can actually replay: the rise this test
    # measures has to come from a diff both sides were asked, and the #1011
    # items come from a branch head that never reached the trunk, so they are
    # excluded from both sides now.
    item_id = replay.replayable_defects()[0].id
    # A phrase the branch instruction carries. Chosen by reading both texts,
    # not by hoping: the assertion below fails loudly if it ever stops holding.
    marker = "MEASURE"
    assert marker in pr_bot.REVIEW_SYSTEM
    base_prompt = replay.system_prompt_at("origin/main", replay.replay_repo())
    assert marker not in base_prompt, (
        "the marker is in the BASE instruction too, so this test could not "
        "tell the two sides apart")
    monkeypatch.setattr(replay, "replay_chat",
                        _refuse_only_under(marker, item_id))

    rc = cli.main(["swarm", "wave", "land", "--replay", "alias-test",
                   "--repeats", "1", "--compare", "origin/main"])
    # A rise with no extra false finding is the landing condition, so the verb
    # exits 0; a run that measured no rise exits non-zero and is not silent.
    assert rc == 0
    rec = json.loads(out.read_text())
    assert rec["base_rev"] == "origin/main"
    v = rec["verdict"]["alias-test"]
    assert (v["caught_before"], v["caught_after"]) == (0, 1), v
    assert v["of"] == len(replay.replayable_defects())
    assert v["false_before"] == 0 and v["false_after"] == 0, v
    assert v["rose"] is True
    # Both sides were asked, and the cap covers both: the total is the sum.
    assert rec["requests"] == 2 * len(replay.replayable())
    assert rec["cap"] == 2 * replay.max_requests(repeats=1, n_models=1)
    # Each side names the instruction it asked, so a reader can tell which
    # number came from which text.
    assert rec["before"]["review_system_chars"] == len(base_prompt)
    assert rec["after"]["review_system_chars"] == len(pr_bot.REVIEW_SYSTEM)
    assert (rec["before"]["review_system_sha"]
            != rec["after"]["review_system_sha"])


def test_compare_says_so_when_the_two_instructions_are_the_same(
        tmp_path, monkeypatch):
    """The control: an unchanged instruction is reported, not scored as a rise.

    Without this, a comparison whose two sides were silently the same text would
    print a difference of zero and look like an honest measurement.
    """
    monkeypatch.setattr(pr_bot, "REVIEW_REPLAY", tmp_path / "r.json")
    head = pr_bot.git(["rev-parse", "HEAD"], replay.replay_repo()).stdout.strip()
    with pytest.raises(RuntimeError, match="identical"):
        replay.compare(["alias-test"], base_rev=head, repeats=1, write=False)


def test_a_rise_in_false_findings_is_not_a_rise(tmp_path, monkeypatch):
    """A checklist that catches more BY refusing sound code does not land.

    The scripted reviewer refuses under the branch instruction, so both the
    defect AND the controls are refused: recall rises and so does the cost. The
    landing condition is both, so ``rose`` must be false and the verb must say
    so in its exit code.
    """
    monkeypatch.setattr(pr_bot, "REVIEW_REPLAY", tmp_path / "r.json")
    base_prompt = replay.system_prompt_at("origin/main", replay.replay_repo())
    marker = "MEASURE"
    assert marker not in base_prompt

    def refuses_everything_under_the_branch(model, messages, timeout=None):
        system = messages[0]["content"]
        if marker in system:
            return json.dumps({"verdict": "refuse", "findings": [
                {"file": "delfin/agent/swarm/land.py", "line": 1,
                 "claim": "this looks wrong", "why_it_matters": "x"}]})
        return json.dumps({"verdict": "pass", "findings": []})

    monkeypatch.setattr(replay, "replay_chat",
                        refuses_everything_under_the_branch)
    rc = cli.main(["swarm", "wave", "land", "--replay", "alias-test",
                   "--repeats", "1", "--compare", "origin/main"])
    assert rc == 1, "a rise bought with false findings was reported as a pass"
    rec = json.loads((tmp_path / "r.json").read_text())
    v = rec["verdict"]["alias-test"]
    assert v["false_after"] > v["false_before"], v
    assert v["rose"] is False


# --- leakage: the checklist was derived from the corpus it scores ----------


def test_a_catch_on_a_word_the_instruction_names_is_marked_leaked():
    """A mechanism phrase that IS in the instruction is weaker evidence.

    Two catches, same file, one quotes a phrase the instruction carries and one
    does not. Only the first is flagged. The input that would make this fail is
    a scorer that flags both (it is not comparing against the text) or neither
    (it has no such concept).
    """
    item = next(i for i in replay.ITEMS
                if i.id == "991-smiles-segfaults-rdkit")
    leaked_word = "rdkit"
    assert leaked_word in pr_bot.REVIEW_SYSTEM.lower(), (
        "the instruction stopped naming this mechanism; pick another")
    found = {"verdict": "refuse", "findings": [
        {"file": item.files[0], "line": 1,
         "claim": f"a 20 kB SMILES reaches {leaked_word} unbounded",
         "why_it_matters": "x"}]}
    assert replay.score(item, found)["caught"] is True
    assert replay.score(item, found)["leaked"] is True

    # The same catch, asked under an instruction that does NOT carry the word:
    # the mechanism is named, so it is still a catch, and no longer leaked.
    plain = "Review this diff and say whether it is sound."
    assert leaked_word not in plain
    got = replay.score(item, found, system=plain)
    assert got["caught"] is True and got["leaked"] is False


def test_a_clean_control_is_never_marked_leaked():
    """Leakage applies to catches; a false finding is a different defect."""
    control = replay.items("clean")[0]
    refused = {"verdict": "refuse", "findings": [
        {"file": "delfin/agent/swarm/land.py", "line": 1,
         "claim": "merge commit binary wrapped", "why_it_matters": "x"}]}
    got = replay.score(control, refused)
    assert got["caught"] is True and got["leaked"] is False


def test_the_summary_reports_leaked_catches_beside_the_raw_recall():
    """A number a person reads carries the caveat it was measured under."""
    rec = {"repeats": 1, "requests": 1, "cap": 1,
           "review_system_chars": 10, "review_system_sha": "x",
           "corpus_digest": "d", "system_rev": "live",
           "models": {"m": {"caught": 2, "of": 13, "recall": 2 / 13,
                            "leaked": 1, "false_findings": 0, "controls": 5,
                            "abstentions": 0, "requests": 1, "items": []}}}
    text = "\n".join(replay.summary(rec))
    assert "leaked catches 1" in text, text


# --- the corpus ships as data, so the replay runs where a run does ---------


def test_the_shipped_bundle_is_the_history_byte_for_byte():
    """The bundle a history-less tree reads is the diff the history gives.

    A real run's workspace is a ``git archive`` copy: files, no history. If the
    shipped diffs drifted from the history, the replay would measure a different
    corpus in a real run than in a clone, and the two numbers would not be
    comparable -- the silent wrong answer this file exists to prevent.
    """
    repo = replay.replay_repo()
    assert repo is not None, "this checkout should have history"
    for item in replay.ITEMS:
        assert replay.diff_for(item, None) == replay.diff_for(item, repo), (
            f"{item.id}: the shipped diff is not the history's diff")
        assert replay.brief_for(item, None) == replay.brief_for(item, repo), (
            f"{item.id}: the shipped brief is not the history's brief")


def test_the_bundle_holds_the_base_instruction_the_comparison_asks():
    """``--compare`` in a history-less tree needs the base text as data too.

    Without it the before/after -- the one measurement this package lands on --
    would work in a developer's clone and fail in a real run.
    """
    bundled = replay.system_prompt_at("origin/main", None)
    assert bundled == replay.system_prompt_at("origin/main", replay.replay_repo())
    assert len(bundled) > 1000 and "MEASURE" not in bundled


def test_the_replay_runs_with_no_history_at_all(tmp_path, monkeypatch):
    """The whole point: the replay works in a ``git archive`` copy.

    ``replay_repo()`` is made to report no history, which is exactly what the
    product's own workspace builder produces. Every diff must still be readable,
    and the run must score normally -- the input that would make this fail is a
    replay that needs ``git diff`` and therefore abstains on every item.
    """
    monkeypatch.setattr(pr_bot, "REVIEW_REPLAY", tmp_path / "r.json")
    monkeypatch.setattr(replay, "replay_repo", lambda: None)
    monkeypatch.setattr(replay, "replay_chat",
                        lambda model, messages, timeout=None: json.dumps(
                            {"verdict": "pass", "findings": []}))
    record = replay.run(["alias-test"], repeats=1, write=True)
    assert record["requests"] == len(replay.replayable())
    assert record["models"]["alias-test"]["abstentions"] == 0, (
        "items were unreadable without git history")
    assert all(r["verdict"] != "unusable"
               for r in record["models"]["alias-test"]["items"])


def test_the_bundle_cannot_be_written_without_history(tmp_path, monkeypatch):
    """The control: writing the bundle needs the history it is generated from."""
    monkeypatch.setattr(replay, "REPLAY_BUNDLE", tmp_path / "out.tar.gz")
    monkeypatch.setattr(replay, "replay_repo", lambda: None)
    with pytest.raises(RuntimeError, match="history"):
        replay.write_bundle()
    assert not (tmp_path / "out.tar.gz").exists()


def test_the_write_flag_reports_what_it_wrote(tmp_path, monkeypatch, capsys):
    """Through ``cli.main``: the verb, the count, and the file it landed in."""
    target = tmp_path / "bundle.tar.gz"
    monkeypatch.setattr(replay, "REPLAY_BUNDLE", target)
    rc = cli.main(["swarm", "wave", "land", "--write-corpus-bundle", "origin/main"])
    assert rc == 0
    assert target.is_file()
    printed = capsys.readouterr().out
    # One diff per distinct commit in the corpus: the count the writer reports
    # is the count it wrote, and a person reads it to see the bundle changed.
    distinct = len({i.commit for i in replay.ITEMS})
    assert f"{distinct} diffs" in printed, printed
    # The file it wrote is the one the reader can read back.
    replay._bundle_cache.clear()
    monkeypatch.setattr(replay, "REPLAY_BUNDLE", target)
    assert replay.diff_for(replay.ITEMS[0], None).strip()
