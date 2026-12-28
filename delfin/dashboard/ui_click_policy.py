"""What ``/ui`` may do to a control: one table per alias, not name guessing.

The agent drives the dashboard with ``/ui <alias> <property> [value]``. Two
decisions used to be made from the alias's spelling or not at all:

* **The permission profile and the mode.** ``/perms`` and ``/perm-cycle``
  are reserved for the person, but the selectors behind them are controls in
  the same vocabulary (``perm``, ``mode``), so ``ACTION: /ui perm value
  all_free`` moved a session on Plan to Bypass. Its tier was 2 ("value") and
  its zone was read from the text ``value all_free``, which resolves inside
  calc/, where Plan allows tier 2. ``ACTION: /ui input value /perms all_free``
  followed by ``ACTION: /ui send-btn click`` reached the same command through
  the Send button. Both are refused here, whoever issues them: the selectors
  are the person's controls, and ``/perms`` stays the typed route.
* **Button risk.** A click was tier 3 only when the alias contained one of
  submit/recalc/ssh/archive/transfer/cancel/override, and the zone was read
  from the word ``click``, which also resolves to calc/. Renaming, creating
  and duplicating in calc/ and in the remote archive -- which the profiles
  describe as read-only in every case -- ran as tier 2, without a question,
  even under Plan.

``CLICK_RISK`` names every clickable alias of ``control_vocabulary`` with one
of four levels, and a test holds the two tables together, so a new button
cannot arrive without a decision:

``normal``
    tier 2; runs where the profile allows configuring.
``gate``
    tier 3; the profile's tier-3 rule decides (Approve/Deny where it asks).
``confirm``
    tier 3, and the click itself waits for the person's Approve whatever the
    profile says -- the remote archive and every control the vocabulary marks
    DESTRUCTIVE.
``blocked``
    never clicked by the agent.

An alias missing from the table is treated as ``gate`` (fail closed).

The ``/mode <name>`` slash command is not touched: it is the documented
hand-off from the dashboard role to the Code role, and what a mode may do is
still bounded by the profile the person chose.
"""

from __future__ import annotations

from typing import Callable

from delfin.dashboard.control_vocabulary import CONTROLS

NORMAL = "normal"
GATE = "gate"
CONFIRM = "confirm"
BLOCKED = "blocked"

_TIER = {NORMAL: 2, GATE: 3, CONFIRM: 3, BLOCKED: 3}

#: Ref keys of the controls only the person sets: the permission profile and
#: the agent mode. Every alias that resolves to one of them is protected, so a
#: second alias for the same selector is covered without a second rule.
PERSON_ONLY_REF_KEYS = frozenset({"perm_dropdown", "mode_dropdown"})

#: Properties that only read a control.
READ_PROPS = frozenset({"show", "options"})

#: The Send button: clicking it runs whatever the input holds.
SEND_REF_KEYS = frozenset({"send_btn"})

#: Click risk for every clickable alias in ``control_vocabulary.CONTROLS``.
CLICK_RISK: dict[str, str] = {
    # Submit Job
    "submit-btn": CONFIRM,
    # ORCA Builder
    "orca-submit-btn": CONFIRM,
    "orca-copy-coords-btn": NORMAL,
    "orca-check-numbering-btn": NORMAL,
    "orca-apply-numbering-btn": NORMAL,
    "orca-save-btn": NORMAL,
    "orca-mol-prev-btn": NORMAL,
    "orca-mol-next-btn": NORMAL,
    # Calculations Browser
    "calc-new-folder-btn": CONFIRM,
    "calc-rename-btn": CONFIRM,
    "calc-duplicate-btn": CONFIRM,
    "calc-copy-btn": NORMAL,
    "calc-copy-path-btn": NORMAL,
    "calc-ssh-btn": GATE,
    "calc-to-calc-btn": GATE,
    "calc-to-archive-btn": GATE,
    "calc-visualize": NORMAL,
    "calc-png-btn": NORMAL,
    "calc-report-btn": NORMAL,
    "calc-table-btn": NORMAL,
    "calc-table-recursive": NORMAL,
    "calc-table-decimal": NORMAL,
    "calc-table-save-btn": NORMAL,
    "calc-table-add-col-btn": NORMAL,
    "calc-table-run-btn": NORMAL,
    "calc-table-csv-btn": NORMAL,
    "calc-recalc-btn": CONFIRM,
    "calc-submit-recalc-btn": CONFIRM,
    "calc-override-btn": CONFIRM,
    "calc-delete-btn": BLOCKED,
    "calc-xyz-png-btn": NORMAL,
    # Remote Archive: read-only for the agent; whatever writes waits for the
    # person.
    "remote-new-folder-btn": CONFIRM,
    "remote-rename-btn": CONFIRM,
    "remote-duplicate-btn": CONFIRM,
    "remote-copy-btn": NORMAL,
    "remote-copy-path-btn": NORMAL,
    "remote-download-btn": CONFIRM,
    "remote-to-calc-btn": CONFIRM,
    "remote-to-archive-btn": CONFIRM,
    "remote-transfers-btn": GATE,
    "remote-transfers-refresh-btn": GATE,
    "remote-visualize": NORMAL,
    "remote-png-btn": NORMAL,
    "remote-table-btn": NORMAL,
    "remote-table-recursive": NORMAL,
    "remote-table-decimal": NORMAL,
    "remote-table-save-btn": NORMAL,
    "remote-table-add-col-btn": NORMAL,
    "remote-table-run-btn": NORMAL,
    "remote-table-csv-btn": NORMAL,
    "remote-delete-btn": BLOCKED,
    # The Agent tab itself
    "send-btn": NORMAL,
}


def _ref_key(alias: str) -> str:
    target = (alias or "").strip().lower()
    for name, _tab, ref in CONTROLS:
        if name == target:
            return ref
    return ""


def click_risk(alias: str) -> str:
    """The risk level of clicking *alias*; ``gate`` for an unknown alias."""
    return CLICK_RISK.get((alias or "").strip().lower(), GATE)


def click_tier(alias: str) -> int:
    """The command tier of ``/ui <alias> click`` (2 or 3)."""
    return _TIER[click_risk(alias)]


def confirm_aliases() -> frozenset[str]:
    """Aliases whose click waits for the person's Approve (blocked included,
    so a blocked alias is never clicked even if the block were lifted)."""
    return frozenset(a for a, r in CLICK_RISK.items() if r in (CONFIRM, BLOCKED))


def blocked_aliases() -> frozenset[str]:
    """Aliases the agent may never click."""
    return frozenset(a for a, r in CLICK_RISK.items() if r == BLOCKED)


def person_only_aliases() -> frozenset[str]:
    """Every alias that resolves to the permission or the mode selector."""
    return frozenset(a for a, _t, ref in CONTROLS if ref in PERSON_ONLY_REF_KEYS)


def refusal(alias: str, prop: str, pending_input: str = "",
            reserved: Callable[[str], bool] | None = None) -> str:
    """A refusal message for ``/ui <alias> <prop>``, or ``""`` to go on.

    *pending_input* is the chat input's current text and *reserved* tells
    whether a line is a command only the person may run (the tab's
    ``_slash_is_user_only``); both matter only for the Send button.
    """
    name = (alias or "").strip().lower()
    what = (prop or "").strip().lower()
    if name in person_only_aliases() and what not in READ_PROPS:
        return ("⛔ Refused: the permission profile and the mode are set by "
                "you, with the Perms and Mode selectors (or by typing "
                "/perms). The agent cannot change them.")
    if what == "click" and _ref_key(name) in SEND_REF_KEYS:
        line = (pending_input or "").strip()
        if line and _sends_a_reserved_command(line, reserved):
            first = line.split(None, 1)[0]
            return (f"⛔ Refused: the input holds `{first}`, a command only "
                    "you can run. The agent cannot send it.")
    return ""


def _sends_a_reserved_command(line: str, reserved) -> bool:
    if reserved is not None and reserved(line):
        return True
    parts = line.lower().split(None, 3)
    # A /ui line aimed at a protected selector would be refused when it runs;
    # it is refused here too, so the reason names the send.
    return (len(parts) >= 3 and parts[0] == "/ui"
            and parts[1] in person_only_aliases()
            and parts[2] not in READ_PROPS)
