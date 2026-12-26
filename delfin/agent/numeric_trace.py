"""Pre-run provenance trace for numeric tool arguments.

``tool_args.check`` validates SHAPES; a numeric argument (a charge, a
multiplicity, a temperature) can be a number the model invented, and the
post-hoc evidence pool (``verify_guard_evidence``) only sees numbers a
tool RESULT carried, after the fact. This module answers the pre-run
question, BEFORE the tool runs: is this number traced to something
observed or registered?

Two witnesses, each with a real feed on the product path:

* ``tool`` -- the value appeared in a tool result this turn. Read from
  the EXISTING per-turn pool in ``verify_guard_evidence`` (fed at
  engine.py:4290 ``record_tool_numbers`` on every tool result); no new
  feed, no engine edit (engine.py is at its size-ratchet ceiling).
* ``setting`` -- the value is a registered project setting
  (``DELFIN_NUMERIC_SETTINGS``, a JSON object of numbers). Fail-closed:
  a missing or unreadable registry is EMPTY, which flags -- it can
  never produce a pass.

An untraced number is FLAGGED to the model and recorded (default:
flag, never refuse). ``DELFIN_NUMERIC_TRACE_MODE=refuse`` turns the
flag into a pre-run refusal instead. The post-hoc answer scan is
unchanged.

Never raises: a trace that cannot run reports ``untraced`` for every
value, which fails toward flagging, never toward silence.
"""

from __future__ import annotations

import json
import os
from typing import Any, Dict, List, Optional

_TRACE_MODE_ENV = "DELFIN_NUMERIC_TRACE_MODE"
_SETTINGS_ENV = "DELFIN_NUMERIC_SETTINGS"

# Bounded, so a huge argument object cannot spend unbounded memory.
_MAX_TRACED_PER_CALL = 64


def load_settings_numbers() -> Dict[str, float]:
    """Registered numeric settings: {name: value}. Never raises.

    Fail-closed shape: a missing or unreadable settings file returns an
    EMPTY registry -- every setting-number the trace would answer for is
    absent, so the argument FLAGS. An unreadable registry never passes.
    """
    out: Dict[str, float] = {}
    try:
        path = os.environ.get(_SETTINGS_ENV, "")
        if path and os.path.exists(path):
            with open(path, "r", encoding="utf-8") as fh:
                data = json.load(fh)
            if isinstance(data, dict):
                for key, val in data.items():
                    try:
                        out[str(key)] = float(val)
                    except (TypeError, ValueError):
                        continue
    except Exception:
        return {}
    return out


def trace_value(field: str, value: Any) -> Optional[str]:
    """Witness for one numeric argument, or None when untraced.

    The ledger (``numbers_the_tools_returned``) answers first -- did a
    tool return this number this turn? -- then the settings registry.
    Both reads are best-effort; a failed read is an empty answer, which
    flags.
    """
    try:
        fval = float(value)
    except (TypeError, ValueError):
        return None  # non-numeric: the shape check owns it, not the trace
    try:
        from .verify_guard_evidence import numbers_the_tools_returned
        if fval in numbers_the_tools_returned():
            return "tool"
    except Exception:
        pass
    settings = load_settings_numbers()
    if fval in settings.values():
        return "setting"
    return None


def _walk(obj: Any, path: str, out: List[str]) -> None:
    """Walk one nested value, appending dotted numeric-leaf paths."""
    if isinstance(obj, dict):
        for key, val in obj.items():
            sub = f"{path}.{key}" if path else str(key)
            _walk(val, sub, out)
    elif isinstance(obj, list):
        for i, item in enumerate(obj):
            _walk(item, f"{path}[{i}]", out)
    elif isinstance(obj, bool):
        return  # a shape question, never a value witness
    elif isinstance(obj, (int, float)):
        out.append(path)


def walk_numeric_args(args: Any) -> List[str]:
    """Dotted paths of ``args`` leaves that carry a number. Never raises.

    ``int``/``float`` only; ``bool`` is excluded (a shape question, not
    a value one). Strings that LOOK numeric are not values: an invention
    is a number in the JSON, not a number in prose. Bounded at
    ``_MAX_TRACED_PER_CALL`` leaves.
    """
    out: List[str] = []
    try:
        if not isinstance(args, dict):
            return out
        _walk(args, "", out)
    except Exception:
        return out
    return out[:_MAX_TRACED_PER_CALL]
