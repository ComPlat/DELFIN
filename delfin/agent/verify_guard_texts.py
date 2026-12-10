"""The framework's own notes, and the words they are made of.

Part of :mod:`delfin.agent.verify_guard`, which re-exports every
name here; this module is one claim kind's half of the guard.
"""

from __future__ import annotations



# Every note the framework itself writes for the user, in English. The
# table used to carry a German variant chosen by the session's language;
# the user's rule is that the framework speaks English everywhere (the
# strip, the toggles, the notices) and the MODEL answers in the user's
# language. A cold-start notice in German under an English dashboard
# was the last of those to go (2026-09-11).
_CAVEAT_TEXTS: dict[str, str] = {
    "unsourced": ("\n\n[verify] Caveat: the following figures are "
                  "unsupported — no file access and no lookup in this "
                  "session covers them: "),
    "unsourced_end": ". Please treat them as unconfirmed.",
    "unlinked": ("\n\n[verify] Caveat: no tool in this session returned "
                 "these links: "),
    "unlinked_end": ". Check them before you open one.",
    "truncated_a": "\n\n> ⚠️ This answer states ",
    "truncated_b": ", but the output of ",
    "truncated_c": (" was truncated in this turn. A number whose only "
                    "source was cut short is an estimate, not a count — "
                    "please check it against the full list before "
                    "passing it on."),
    "truncated_where": "a tool result",
    "cold_start_a": "\n> ⏳ First turn on ",
    "cold_start_b": (": the endpoint is building its cache for this "
                     "prompt — usually about "),
    "cold_start_c": (" here, and on a busy day its queue adds more (the "
                     "spinner counts the wait). Later turns of this "
                     "session are faster.\n"),
}


def cold_start_notice(model: str, seconds: float) -> str:
    """The line a user reads instead of watching nothing happen.

    A first turn that takes minutes and says nothing is indistinguishable
    from a hang, and the user reported it as one. The figure is the
    profile's measured cold start, in seconds as measured, not rounded up
    to minutes: 200 s said as "3 minutes" read as a promise the queue
    then broke.
    """
    if not model or seconds <= 0:
        return ""
    return (f"{_t('cold_start_a')}{model}{_t('cold_start_b')}"
            f"{int(seconds)} s{_t('cold_start_c')}")


def _t(key: str) -> str:
    """The caveat text for *key*."""
    return _CAVEAT_TEXTS.get(key, "")
