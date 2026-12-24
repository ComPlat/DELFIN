"""The lab tools' names, imported once, and the side-effect gate's question.

Input: a tool name and its arguments. Output: the name sets ``api_client``
derives its lab lists from, and -- for a lab call -- the gate's decision or
the executor's answer.

THE ONE LIST. ``delfin.lab.tools`` owns the names, because that module
implements them; this module is only where ``delfin/agent`` reads them. The
names were written four times in ``api_client.py`` -- the plan-mode read-only
list, the read-only roles' reporting list, ``_LAB_TOOL_NAMES`` and the
dispatch branch -- and a name added to one and missed by another is a tool
that runs in plan mode, or is advertised where no executor answers it. Each
of the four reads a set from here now, and ``TOOLS`` is the family itself, so
the four cannot disagree.

WHY A SIBLING MODULE RATHER THAN AN IMPORT IN api_client. The sets are read
while ``_DocToolExecutor``'s class body is built, which is at import time, so
the import has to be a module-level one, and this file is what keeps
``api_client.py`` inside its size ceiling
(``tests/fixtures/module_size_budget.txt``). ``delfin/lab/tools.py`` imports
nothing from ``delfin/agent`` at module level, so the direction adds no cycle.
"""

from __future__ import annotations

import json
from typing import Optional

from delfin.lab import tools as _lab_tools

#: Every lab tool, from the module that implements them.
TOOLS: frozenset[str] = _lab_tools.TOOL_NAMES

#: The lab tools that only report state.
REPORTING_TOOLS: frozenset[str] = _lab_tools.REPORTING_TOOLS

#: The reports a read-only role may still call (no emergency stop).
ROLE_REPORTING_TOOLS: frozenset[str] = _lab_tools.ROLE_REPORTING_TOOLS

#: The lab tools that write to a device.
DEVICE_WRITE_TOOLS: frozenset[str] = _lab_tools.DEVICE_WRITE_TOOLS


def refusal(name: str, args: dict, perms, executor) -> Optional[str]:
    """The existing side-effect gate's answer for one lab call: error or None.

    A lab write ACTS on hardware outside the working tree, which is exactly
    the category ``_DocToolExecutor._gate_side_effecting_mcp_tool`` decides:
    there is no native counterpart to remap onto, so the only honest gate is
    the person -- ask when someone can be asked, refuse when nobody can, and
    let bypassPermissions through because that profile promises to ask
    nothing. No second gate is written here; the same method is called.

    Reads are never asked about (``REPORTING_TOOLS``: the manifest, the fresh
    readings, a plan check and the emergency stop). ``lab_run`` is admitted
    on its own default dry run through ``_is_honoured_dry_run``.

    Below the gate the kernel answers again, and that is not a duplicate:
    this decides whether a PERSON was asked, and ``Kernel.set`` decides
    whether the MANIFEST allows the write and files its own approval request.
    """
    if name not in DEVICE_WRITE_TOOLS:
        return None
    from . import api_client as _api

    if _api._is_honoured_dry_run(name, args):
        return None
    return executor._gate_side_effecting_mcp_tool(
        name, name, args if isinstance(args, dict) else {}, perms)


def target(args: dict) -> str:
    """What a lab write acts on, as ``device.channel``.

    A device write has no filesystem path, so the audit record's ``path`` is
    the instrument and the channel it moved -- which is what makes
    ``/changes`` able to name it rather than answer "No recorded changes".
    ``lab_run`` names a workflow, not a channel, and answers the run's own id
    once there is one.
    """
    args = args or {}
    device = str(args.get("device") or "")
    channel = str(args.get("channel") or "")
    if device and channel:
        return f"{device}.{channel}"
    return device or str(args.get("run_id") or "") or "lab"


def execute(name: str, arguments: dict, perms, executor) -> str:
    """The gate's answer, then ``delfin.lab.tools``: one JSON string.

    The dispatch reaches every lab tool through here, so the gate cannot be
    skipped by a second call site. A refused call answers the same shape the
    executor does -- ``{"error": ...}`` -- so a caller that reads ``error``
    needs no special case.
    """
    refusal_text = refusal(name, arguments, perms, executor)
    if refusal_text is not None:
        return json.dumps({"error": refusal_text})
    from delfin.lab import tools as _lab_tools

    return _lab_tools.execute(name, arguments, perms)
