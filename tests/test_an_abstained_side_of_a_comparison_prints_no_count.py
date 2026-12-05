"""An abstained side of a comparison prints no recall count either.

``compare_lines`` prints the two sides side by side. A side that answered
nothing has no rate, and printing ``0/<corpus>`` beside an ``n/a`` is a count of
zero catches on a run that was never asked -- the same lie ``summary`` was
fixed for, in the comparison a person reads before a landing decision.

Driven through ``cli.main([...])``; the chat is scripted, so no network.
"""

from __future__ import annotations

import json

from delfin.agent import cli
from delfin.agent.swarm import land as pr_bot
from delfin.agent.swarm import replay


def _dead_endpoint(model, messages, timeout=None):
    raise RuntimeError("dead endpoint: every call fails")


def _answers(model, messages, timeout=None):
    return json.dumps({"verdict": "pass", "findings": []})


def _compare_line(printed):
    for line in printed.splitlines():
        if line.startswith("alias-test: recall"):
            return line
    raise AssertionError(f"no comparison line in:\n{printed}")


def _system_text(messages):
    """The instruction a call is asked under, as the prompt builder laid it out."""
    return " ".join(str(m.get("content") or "") for m in messages
                    if isinstance(m, dict))


def test_a_crashed_side_is_not_reported_as_a_recall_of_zero(
        tmp_path, monkeypatch, capsys):
    """The before-side answered nothing, so it reads ``n/a``, not ``0/7``.

    RED on the pre-fix bundle: the line read ``recall 0/7 -> 0/7 (n/a -> 0.0 %)``
    -- the crashed side and the working side rendered identically, both as a
    count over the whole corpus. GREEN after: the unasked side is ``n/a`` and
    the asked side keeps its own count.
    """
    out = tmp_path / "rr.json"
    monkeypatch.setattr(pr_bot, "REVIEW_REPLAY", out)
    base_prompt = replay.system_prompt_at("origin/main", replay.replay_repo())
    assert base_prompt != pr_bot.REVIEW_SYSTEM, (
        "the base instruction matches the live one, so the comparison refuses "
        "before printing anything -- this test could not see the line at all")
    calls = {"base": 0, "live": 0}

    def _base_side_dies(model, messages, timeout=None):
        # The comparison asks the base instruction first; kill only that side,
        # and tell them apart by the instruction the prompt carries.
        if base_prompt in _system_text(messages):
            calls["base"] += 1
            raise RuntimeError("dead endpoint")
        calls["live"] += 1
        return _answers(model, messages, timeout)

    monkeypatch.setattr(replay, "replay_chat", _base_side_dies)

    cli.main(["swarm", "wave", "land", "--replay", "alias-test",
              "--repeats", "1", "--compare", "origin/main"])
    printed = capsys.readouterr().out
    line = _compare_line(printed)

    assert calls["base"] > 0, "the base side was never asked"
    assert "recall 0/" not in line, (
        "an unanswered side was printed as zero catches: " + line)
    assert line.split("recall ", 1)[1].startswith("n/a ->"), line
