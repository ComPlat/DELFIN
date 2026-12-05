"""An item without a reviewer answer is ABSTAINED, never a miss.

The calibration must not lie in either direction: a dead endpoint, a timeout
or a missing diff leaves the item UNANSWERED, so recall is computed over
answered items only, is reported with the answered count beside it, and a run
whose answered count fell below the stated minimum reports no recall at all
(n/a) and exits non-zero -- never 0/13, which reads as a fail.

Every test here drives ``cli.main([...])`` -- the command a person runs --
with a scripted chat, so no test touches the network.
"""

from __future__ import annotations

import json

from delfin.agent import cli
from delfin.agent.swarm import land as pr_bot
from delfin.agent.swarm import replay


def _dead_endpoint(model, messages, timeout=None):
    """A scripted reviewer whose endpoint is unreachable: every call errors."""
    raise RuntimeError("dead endpoint: every call fails")


def test_dead_endpoint_reports_n_a_and_exits_non_zero(
        tmp_path, monkeypatch, capsys):
    """Every item abstains, so recall is n/a and the verb exits non-zero.

    RED on ``origin/main``: there the error row carried ``abstained: False``,
    the recall divided by every defect row, and the plain replay returned 0 --
    a 0/13 that reads as "the reviewer caught nothing", the exact lie this
    package exists to remove. GREEN here: the rows are abstained, the answered
    count is 0, below MIN_ANSWERED, so recall is n/a and the run exits 1.
    """
    out = tmp_path / "review_replay.json"
    monkeypatch.setattr(pr_bot, "REVIEW_REPLAY", out)
    monkeypatch.setattr(replay, "replay_chat", _dead_endpoint)

    rc = cli.main(["swarm", "wave", "land", "--replay", "alias-test",
                   "--repeats", "1"])
    printed = capsys.readouterr().out

    assert rc == 1, f"expected a non-zero exit for an n/a run, got {rc}"
    assert "recall n/a" in printed, printed
    record = json.loads(out.read_text())
    for model, res in record["models"].items():
        assert res["abstained"] == res["of"], (
            f"{model}: abstention total must equal the defect count, got "
            f"{res['abstained']} of {res['of']}")
        assert res["answered"] < replay.MIN_ANSWERED
        assert res["recall"] is None


def test_answered_items_only_are_scored(tmp_path, monkeypatch, capsys):
    """Recall divides by answered items, and the answered count is reported.

    RED on ``origin/main``: there the recall divided by ``len(defects)`` and
    carried no answered count, so an abstention inflated the denominator and
    the record could not say how many items were actually answered.
    """
    out = tmp_path / "review_replay.json"
    monkeypatch.setattr(pr_bot, "REVIEW_REPLAY", out)

    def _half_answer(model, messages, timeout=None):
        return json.dumps({"verdict": "pass", "findings": []})

    monkeypatch.setattr(replay, "replay_chat", _half_answer)
    # One item's diff cannot be built: that item is abstained, not a miss.
    real_diff_for = replay.diff_for

    def _one_unusable(item, repo):
        if item.kind == "defect" and item.id == replay.ITEMS[0].id:
            raise RuntimeError("no diff for this item")
        return real_diff_for(item, repo)

    monkeypatch.setattr(replay, "diff_for", _one_unusable)

    rc = cli.main(["swarm", "wave", "land", "--replay", "alias-test",
                   "--repeats", "1"])
    printed = capsys.readouterr().out

    record = json.loads(out.read_text())
    for model, res in record["models"].items():
        assert res["abstained"] == 1, res
        assert res["answered"] == res["of"] - 1, res
        # The answered count is in the record beside the recall it denominates.
        assert res["recall"] == res["caught"] / res["answered"], res
    assert rc == 0, printed
