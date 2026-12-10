"""The two shapes the SDK hands a program: ``Event`` and ``Result``.

Nothing here invents a vocabulary. ``Event.type`` is checked against
``delfin.agent.service.protocol.EVENTS`` -- the same table the worker emits
into and the TUI draws from -- so a program that switches on ``event.type``
is switching on names that are already contract. An event name the protocol
does not know is a bug in the SDK, not something a caller should have to
tolerate, so it raises (fail closed) instead of being passed along.

``Result`` is what one turn leaves behind. Its fields are the ones a program
actually consumes: the answer, what was called, what was refused, what it
cost, and which session it happened in.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Mapping

from ..service import protocol

#: Every event name the agent service protocol defines. The SDK may pass
#: these and only these; ``test_sdk_surface_is_frozen`` pins the set so
#: neither side can widen it unnoticed.
EVENT_NAMES: frozenset[str] = frozenset(protocol.EVENTS)


class SDKError(Exception):
    """A refusal or a broken assumption at the SDK boundary."""


@dataclass(frozen=True)
class Event:
    """One protocol event: its name and the fields the protocol gives it.

    Deliberately a thin view rather than a second event type. ``data`` is
    the event's own payload, so a value the protocol defines today is
    reachable without the SDK having to list it: ``event["requestId"]``
    on a ``permission.asked`` is the id ``approve()`` takes.
    """

    type: str
    data: Mapping[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if self.type not in EVENT_NAMES:
            raise SDKError(
                f"{self.type!r} is not a name in protocol.EVENTS; the SDK "
                f"passes protocol events only"
            )

    def __getitem__(self, key: str) -> Any:
        return self.data[key]

    def get(self, key: str, default: Any = None) -> Any:
        return self.data.get(key, default)

    @property
    def text(self) -> str:
        """The event's text, whichever field this event carries it in.

        ``notice``/``error``/``wait`` carry ``text``; the streamed parts
        carry ``delta`` and then the whole ``text`` on ``*.ended``. One
        reader for a program that just wants "what was said".
        """
        for key in ("text", "delta"):
            value = self.data.get(key)
            if isinstance(value, str):
                return value
        return ""

    def as_dict(self) -> dict[str, Any]:
        return {"type": self.type, **dict(self.data)}


@dataclass
class Result:
    """What one turn produced: the answer and the evidence around it."""

    #: The assistant's final text, stripped.
    text: str = ""
    #: One row per tool call, ``{"name": ..., "input": {...}}``, in call order.
    tool_calls: list[dict[str, Any]] = field(default_factory=list)
    #: What the gate refused, as the turn recorded it.
    denials: list[dict[str, Any]] = field(default_factory=list)
    #: ``{"input_tokens", "output_tokens", "cost_usd"}`` for this turn.
    usage: dict[str, Any] = field(default_factory=dict)
    #: The session the turn ran in (a service session id, or the engine's).
    session_id: str = ""
    #: Set when the turn could not finish; "" on a completed turn.
    error: str = ""

    @property
    def ok(self) -> bool:
        return not self.error

    def as_dict(self) -> dict[str, Any]:
        return {
            "text": self.text,
            "tool_calls": self.tool_calls,
            "denials": self.denials,
            "usage": self.usage,
            "session_id": self.session_id,
            "error": self.error,
        }


def tool_names(result: Result) -> list[str]:
    """The distinct tool names a turn called, in first-call order."""
    seen: list[str] = []
    for call in result.tool_calls:
        name = str(call.get("name") or "")
        if name and name not in seen:
            seen.append(name)
    return seen
