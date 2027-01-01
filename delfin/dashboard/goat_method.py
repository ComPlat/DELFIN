"""GOAT's method in the CONTROL text, as the Submit tab reads it.

GOAT optimises with the ``xTB_method`` unless CONTROL.txt names a
machine-learned potential in ``global_opt_method=mlip:<backend>`` (validated by
delfin.common.control_validator).  The text is the single source of truth:
:func:`read_method` reads it, and :func:`status_html` is the line under the
CONTROL when it holds a value the tab cannot read.  Nothing here imports
ipywidgets, torch or an MLIP stack.
"""

from __future__ import annotations

import html
import re
from typing import Optional

METHOD_KEY = "global_opt_method"

#: The value for the classic GOAT with the xTB_method.
XTB = ""
#: The value while the text holds something the tab cannot read.
UNKNOWN = "?"

#: The values the tab reads: xTB and the MLIPs DELFIN can run GOAT with.
#: The ORCA xTB keywords the validator accepts name the classic GOAT too —
#: the input writes the keyword itself instead of xTB_method.
METHODS = (
    XTB,
    "mlip:aimnet2",
    "mlip:orb",
    "mlip:mace",
    "mlip:uma",
    "XTB2",
    "XTB1",
    "XTB0",
    "XTBFF",
    "GXTB",
)

_LINE = r"(?m)^[ \t]*{key}[ \t]*=(.*)$"


def _values(text: str, key: str) -> list:
    return [m.group(1).strip() for m in re.finditer(_LINE.format(key=re.escape(key)), text or "")]


def _value(text: str, key: str) -> Optional[str]:
    """The value of *key* as DELFIN's parser takes it (the last line wins), or None."""
    found = _values(text, key)
    return found[-1] if found else None


def read_method(text: str) -> tuple:
    """``(value, raw value)`` of the CONTROL text's GOAT method.

    An absent or empty ``global_opt_method`` (and every spelling the validator
    reads as "xTB": none, no, xtb ...) is :data:`XTB`; ``mlip:<plugin>`` in any
    spelling the validator accepts is that plugin; anything else is
    :data:`UNKNOWN` with its raw text, which the tab names as such and
    never replaces.
    """
    from delfin.common.control_validator import _as_global_opt_method

    raw = _value(text, METHOD_KEY)
    if raw is None:
        return XTB, ""
    try:
        value = _as_global_opt_method(raw)
    except ValueError:
        return UNKNOWN, raw
    return (value if value in METHODS else UNKNOWN), raw


def status_html(raw: str) -> str:
    """The line under the CONTROL for a ``global_opt_method`` the tab cannot read."""
    known = ", ".join(METHODS[1:])
    return ('<span style="font-size:12px;color:#b71c1c;">global_opt_method='
            + html.escape(raw)
            + f' is not a GOAT method DELFIN knows (empty = xTB, or {known}); '
              'the check under the CONTROL says what is wrong. The text is left as it is.</span>')
