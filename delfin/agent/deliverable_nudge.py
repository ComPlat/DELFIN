"""One nudge per turn at 75 % of the turn's budget: stop investigating, write
the deliverable now.

Measured over every swarm run to 2026-12-27 (``swarm wave friction``): 1,012
member sessions ended ``budget`` and 1,732 ended ``timeout``, most of them
before their report or commit existed -- the session spent its allowance
reading, and the stop came while it was still reading. The run budget's
wind-down (``budget_ledger``, from 80 %) is a block of the system prompt for
the run's own ceilings; a swarm member's session is ONE turn of hundreds of
rounds, the turn's own ceilings (tool rounds, output tokens) are not among
the run's dimensions, and the mid-turn refresh that carries the block is
capped per turn and gated by role.

Input, between two tool rounds of a turn (``OpenAIClient.stream_message``):
the round index, the turn's round cap, the output tokens the turn generated
and the output backstop, and the run budget's worst fraction (the engine's
``_run_budget_status``, reached through the client's ``run_ceiling`` probe
-- wall clock, spend, turns, tokens). Output: at the first round where the
largest of these shares reaches :data:`NUDGE_AT`, one harness row for the
model and one notice for the stream (``swarm.friction`` counts it as
``nudge``/``deliverable``); nothing at any other round. A turn is nudged at
most once; the next turn (a resume) starts unnudged.

The share of a ceiling that is 0 (uncapped) is 0, so a turn with nothing
capped is never nudged.
"""
from __future__ import annotations

from .harness_rows import harness_row

#: The share of a budget at which the nudge is given.
NUDGE_AT = 0.75

#: The words ``swarm.friction`` matches to count the nudge.
MARKER = "[deliverable]"

_TEXT = (MARKER + " {pct}% of this turn's budget is used ({what}). Stop "
         "investigating and write your deliverable now: the report or the "
         "change your task asks for, committed or saved where the task says. "
         "Finish the step in hand, then write it; whatever is not written when "
         "the budget ends is lost.")


def _run_share(client) -> float:
    """The run budget's worst fraction, from the engine behind the client's
    ``run_ceiling`` probe; 0.0 without one."""
    owner = getattr(getattr(client, "run_ceiling", None), "__self__", None)
    status = getattr(owner, "_run_budget_status", None)
    try:
        return float(status()[0]) if callable(status) else 0.0
    except Exception:
        return 0.0


def due(client, rows: list, round_no: int, max_rounds: int,
        out_tokens: int, max_out: int) -> list:
    """The notice events to yield at this round (empty, or one), after
    appending the nudge to ``rows`` when it is due. Never raises."""
    from .api_client import StreamEvent
    try:
        if round_no == 0:
            client._deliverable_nudged = False
        if getattr(client, "_deliverable_nudged", False):
            return []
        shares = {
            "tool rounds": round_no / max_rounds if max_rounds > 0 else 0.0,
            "output tokens": out_tokens / max_out if max_out > 0 else 0.0,
            "run budget": _run_share(client),
        }
        what, share = max(shares.items(), key=lambda kv: kv[1])
        if share < NUDGE_AT:
            return []
        client._deliverable_nudged = True
        text = _TEXT.format(pct=min(999, int(share * 100)), what=what)
        rows.append(harness_row(text))
        return [StreamEvent(type="notice", text=f"\n{text}\n")]
    except Exception:
        return []
