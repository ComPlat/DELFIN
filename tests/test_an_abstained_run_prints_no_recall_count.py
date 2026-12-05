"""An abstained run's summary line does not print a recall it does not have.

``recall`` is computed over ANSWERED items (the rule the calibration package
put in the record). The printed line beside it still divided by the corpus, so
an all-abstained run printed ``recall 0/7 (n/a)`` -- the ``0`` reads as "the
reviewer caught nothing" on a run where nothing was asked, which is the exact
lie the record change was made to remove. A person reads the line, not the
JSON.

Every test here drives ``cli.main([...])``, the command a person runs, with a
scripted chat, so nothing touches the network.
"""

from __future__ import annotations

import json

from delfin.agent import cli
from delfin.agent.swarm import land as pr_bot
from delfin.agent.swarm import replay


def _dead_endpoint(model, messages, timeout=None):
    """A scripted reviewer whose endpoint is unreachable: every call errors."""
    raise RuntimeError("dead endpoint: every call fails")


def _run(tmp_path, monkeypatch, chat):
    out = tmp_path / "review_replay.json"
    monkeypatch.setattr(pr_bot, "REVIEW_REPLAY", out)
    monkeypatch.setattr(replay, "replay_chat", chat)
    return out


def _headline(printed):
    """The per-model summary line, not the diagnostic line below it."""
    for line in printed.splitlines():
        if "requests" in line and "recall" in line:
            return line
    raise AssertionError(f"no summary line in:\n{printed}")


def test_an_all_abstained_run_prints_no_recall_count(tmp_path, monkeypatch,
                                                     capsys):
    """Nothing was answered, so the headline must not print ``0/<corpus>``.

    RED on the pre-fix bundle: the line read ``recall 0/7 (n/a)`` -- a count of
    zero catches out of the whole corpus, on a run whose every call errored.
    GREEN after: the headline says ``n/a`` and the answered count, and carries
    no ``0/`` at all.
    """
    _run(tmp_path, monkeypatch, _dead_endpoint)

    rc = cli.main(["swarm", "wave", "land", "--replay", "alias-test",
                   "--repeats", "1"])
    printed = capsys.readouterr().out
    line = _headline(printed)

    assert rc == 1, f"an n/a run must exit non-zero, got {rc}"
    assert "recall 0/" not in line, (
        "an abstained run printed a recall count it does not have: " + line)
    assert "n/a" in line, line
    assert "answered 0" in line, line


def test_an_answered_run_still_prints_its_count(tmp_path, monkeypatch, capsys):
    """The control: a run that answers everything keeps ``caught/of``.

    Passes before and after the fix. It is here so the change cannot be "print
    n/a everywhere" -- that would also pass the first test.
    """
    def _answers(model, messages, timeout=None):
        return json.dumps({"verdict": "pass", "findings": []})

    _run(tmp_path, monkeypatch, _answers)

    rc = cli.main(["swarm", "wave", "land", "--replay", "alias-test",
                   "--repeats", "1"])
    printed = capsys.readouterr().out
    line = _headline(printed)

    assert rc == 0, printed
    assert "abstentions 0" in line, line
    # The count stays: this test passes on the base and on the fix alike, which
    # is what makes it a control rather than a second red test.
    assert "recall 0/" in line, line
