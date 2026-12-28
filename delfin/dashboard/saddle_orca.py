"""Which ORCA the viewer's saddle searches run, and which xtb it drives.

ORCA 7.0.0 runs GFN2, GFN1 and GFN-FF through the xtb it bundles, and that
xtb is 6.8.0; ORCA 6.1.1 bundles 6.7.1.  Measured on the viewer's own
:func:`delfin.dashboard.saddle.optimise_to_saddle` and
:func:`~delfin.dashboard.saddle.neb_to_saddle` (Baker's 22 reactions by the
path finder and by NEB-TS, and 41 held-out bands, judged by an independent
Hessian and downhill check; the bench is kept outside the repository):

* ORCA 7.0.0 with its bundled xtb 6.8.0 lost judge-valid saddles that 6.1.1
  found;
* ORCA 7.0.0 with ``XTBEXE`` naming an xtb 6.7.1 found as many on every set
  (19 and 19, 5 and 5, 35 against 33), the same saddles to 0.0002 kcal/mol,
  at a paired median wall-time ratio of 1.02-1.05, and 79 of its 82 outputs
  print "xtb version 6.7.1" (the other three are bands stopped before the
  climb, in both arms).

So ORCA 7 is used where :func:`delfin.dashboard.surff.find_orca7` finds one
-- the one place that lookup lives -- and only together with an xtb 6.7.1:
without one the call goes to the ORCA every other workflow uses, and its
status says so.  g-xTB, which ORCA reaches through ExtOpt rather than its
own xtb, is not touched by any of this.
"""

from __future__ import annotations

import contextvars
import functools
import os
import shutil
from collections.abc import Callable
from pathlib import Path
from typing import Any

from . import gfn_optimize as _gfn
from . import surff as _surff

__all__ = ['XTB_ENV_VAR', 'XTB_VERSION', 'DRIVEN_BY_ORCAS_XTB', 'FELL_BACK',
           'find_xtb671', 'choose', 'tells_the_choice']

#: Names an xtb 6.7.1 binary, read before anything is looked for.
XTB_ENV_VAR = 'DELFIN_XTB671'
#: The one xtb ORCA 7 is measured to give 6.1.1's saddles with.
XTB_VERSION = '6.7.1'
#: The methods ORCA runs through its own xtb, the ones ``XTBEXE`` redirects.
DRIVEN_BY_ORCAS_XTB = ('gfn2', 'gfn1', 'gfnff')
#: What a call says when it had an ORCA 7 and no xtb 6.7.1 to give it.
FELL_BACK = (f'ORCA 7 was found but no xtb {XTB_VERSION} for it, so this ran '
             'on ORCA 6.1.')

_said: contextvars.ContextVar = contextvars.ContextVar('saddle_orca_note')


def _is_671(path: Any) -> bool:
    """Whether this binary's version line says 6.7.1 (asked once a binary)."""
    return bool(path) and _gfn.judge_xtb(path).get('version') == XTB_VERSION


def find_xtb671(find_orca: Callable[[], str | None]) -> str | None:
    """An xtb 6.7.1: DELFIN_XTB671, the otool_xtb beside a 6.1 ORCA, the PATH.

    *find_orca* is the caller's lookup of the ORCA every other workflow uses;
    when that is a 6.1, the otool_xtb in its directory is the second
    candidate.  Every candidate must say 6.7.1 on its version line:
    :func:`delfin.dashboard.gfn_optimize.judge_xtb` asks a binary once and
    remembers the answer per path and modification time.
    """
    old = find_orca()
    beside = (str(Path(old).parent / 'otool_xtb')
              if old and _surff.orca_version(old)[:2] == (6, 1) else None)
    for named in (os.environ.get(XTB_ENV_VAR), beside, shutil.which('xtb')):
        if named and os.path.isfile(named) and _is_671(named):
            return named
    return None


def choose(method: Any, find_orca: Callable[[], str | None]
           ) -> tuple[str | None, dict[str, str]]:
    """The ORCA to start for *method*, and what to add to its environment.

    ORCA 7 with ``XTBEXE`` on an xtb 6.7.1 (overriding any value already
    set) when both are found and the method is one ORCA runs through its own
    xtb; otherwise *find_orca*'s ORCA and nothing added.  A fall-back from an
    ORCA 7 is noted for :func:`tells_the_choice` to put in the status.
    """
    if str(method or '').lower() not in DRIVEN_BY_ORCAS_XTB:
        return find_orca(), {}
    new = _surff.find_orca7()
    if new is None:
        return find_orca(), {}
    xtb = find_xtb671(find_orca)
    if xtb is not None:
        return new, {'XTBEXE': xtb}
    notes = _said.get(None)
    if notes is not None:
        notes.append(FELL_BACK)
    return find_orca(), {}


def tells_the_choice(search: Callable[..., dict[str, Any]]
                     ) -> Callable[..., dict[str, Any]]:
    """Put what :func:`choose` had to note in front of the call's status."""
    @functools.wraps(search)
    def wrapped(*args: Any, **kwargs: Any) -> dict[str, Any]:
        notes: list = []
        token = _said.set(notes)
        try:
            result = search(*args, **kwargs)
        finally:
            _said.reset(token)
        if notes and isinstance(result, dict):
            result['status'] = ' '.join(
                [*notes, str(result.get('status') or '')]).strip()
        return result
    return wrapped
