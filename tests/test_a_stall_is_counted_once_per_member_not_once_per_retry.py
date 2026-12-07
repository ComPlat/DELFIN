"""One member whose request was cut twice is ONE stalled member, not two.

The production shape this file pins: the endpoint cuts a request before the
model starts, ``api_client`` prints ``No byte from the endpoint in N s`` and
RETRIES, and the retry writes one ``no_first_byte`` row per RETRY LINE.
``friction`` classifies each line into the ledger, and ``capacity`` counted
those rows -- so a member whose request was cut on attempt 1/7 and again on
2/7 produced two rows and met the operator's ``stalls >= max(2, live // 3)``
floor ON ITS OWN at ``live <= 8``, lowering the cap of a model that was
merely slow to start.

The fix measures distinct ``(run, member)`` pairs per model in the window,
unioned with the members a turn record already called a stall.

This file is the proof of that one claim and is ADDED by the change: it does
not exist on the base, so the land gate finds it red there for the reason it
names, and green on the branch. Once present on a base copy it is red there
for the reason the docstrings below state -- measured on the package's base
(land/w204) with this file copied onto it: ``assert 2 == 1`` for one member cut
twice.

The control passes on BOTH trees: two DIFFERENT members cut once each are two
stalls. Deduplication may not be passed by collapsing every row of a model
into one.

Reached through the product: ``guard.tick`` is what the systemd unit, the
scheduler entry and ``delfin-agent swarm wave tick`` call, and it calls
``capacity.decide``. Nothing here reads this machine's state or the network:
the waves root, the capacity state, the audit file, the member logs and the
turn-metrics directory all live under ``tmp_path``, and the fixture writes the
shapes the real writers write.
"""
from __future__ import annotations

from test_swarm_capacity_holds_where_it_is_read import (  # noqa: F401
    M_A,
    swarm,
)
from test_the_cap_counts_the_stalls_a_member_retried_through import (  # noqa: F401,E402
    ON,
    _live,
    _models,
    _zero_byte,
)

from delfin.agent.swarm import guard


def test_one_member_whose_request_was_cut_twice_counts_once(swarm):  # noqa: F811
    """ONE member, ONE request, cut on attempt 1/7 and again on 2/7: the client
    retried through both, and ``friction`` writes one ``no_first_byte`` row per
    RETRY LINE. Two rows, one stalled member.

    RED ON BASE: each row adds one, so ``stalls`` is 2, which meets
    ``max(2, 6 // 3)`` = 2 on its own and lowers the cap for a member that is
    merely slow to start. GREEN: 1, under the floor, so the cap holds at 16.

    The control is the sibling test below: two DIFFERENT members cut once each
    still count 2, so deduplication cannot be satisfied by collapsing every
    row of a model into one.
    """
    swarm["settings"](capacity=dict(ON), model_caps={})
    tids = _live(swarm, 6, cap=16)
    for tid in tids:
        swarm["turn"](member_=tid, model=M_A, tool_calls=3, ttft_ms=800,
                      total_ms=1500)
    # One member, one request, two retry lines.
    _zero_byte(swarm, "h0", attempt=1)
    _zero_byte(swarm, "h0", attempt=2)

    row = _models(guard.tick()["capacity"])[M_A]
    assert row["stalls"] == 1, row          # ONE stalled member, not two rows
    assert row["action"] == "hold", row
    assert row["cap"] == 16, row


def test_two_members_cut_once_each_are_two_stalls(swarm):  # noqa: F811
    """The control, GREEN ON BASE AND BRANCH: deduplication must not swallow a
    real second stall. Two different members, one cut each, is two stalled
    members -- the rule's own floor -- and the cap falls. PIN, not a claim: it
    passes on the package's base (land/w204) with these two files copied onto
    it (measured there: 1 failed, 1 passed in this file, and the failure is
    the claim above).

    An implementation that collapsed every row of a model into one would pass
    the test above and fail here, so this case is what makes that one a claim
    about MEMBERS and not about counting less.
    """
    swarm["settings"](capacity=dict(ON), model_caps={})
    tids = _live(swarm, 6, cap=16)
    for tid in tids:
        swarm["turn"](member_=tid, model=M_A, tool_calls=3, ttft_ms=800,
                      total_ms=1500)
    _zero_byte(swarm, "h0", attempt=1)
    _zero_byte(swarm, "h1", attempt=1)

    row = _models(guard.tick()["capacity"])[M_A]
    assert row["stalls"] == 2, row
    assert row["action"] == "down", row
    assert row["cap"] == 2, row             # live 6 - small step 4
