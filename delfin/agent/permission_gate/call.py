"""The one call the permission gate decides, and what its phases share.

``_DocToolExecutor._run_permission_gate`` builds a :class:`GateCall` and
hands it to the phases in order. A phase returns the verdict -- a refusal
text, or None for "allowed" -- or :data:`NEXT` when it does not decide the
call. The bash phases carry what a later phase reads on the call itself
(the command, the egress finding, the scripts in unknown directories, an
approval given in an own dialog, the reason a calculation was not admitted),
where the single function kept them as locals.

``ac`` is the ``api_client`` module, read at call time: a helper replaced
there (a test, a host probe) is the helper every phase uses, exactly as it
was when the phases were one function in that module. Nothing here imports
``api_client``, so the package adds no import cycle.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Optional


class _Next:
    """A phase's answer when it does not decide the call."""

    __slots__ = ()

    def __repr__(self) -> str:
        return "NEXT"


#: Returned by a phase that leaves the call to the next one.
NEXT = _Next()


@dataclass
class GateCall:
    ac: Any
    ex: Any
    name: str
    args: dict
    perms: Any
    mode: str
    caged_admission: Optional[list] = None
    wall_limit_s: Optional[float] = None
    calc_notes: Optional[list] = None
    approval_seen: Optional[list] = None
    foreground_shell: bool = False
    # What the bash phases hand on.
    cmd: str = ""
    egress: Any = None
    unknown_scripts: list = field(default_factory=list)
    approved_here: bool = False
    env_root_approved: bool = False
    publishes: Any = False
    calc_reason: str = ""
