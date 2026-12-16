"""What the reader is shown after the answer is finished.

Part of :mod:`delfin.agent.verify_guard`, which re-exports every
name here; this module is one claim kind's half of the guard.
"""

from __future__ import annotations


from .verify_guard_arithmetic import ArithmeticFlag

from .verify_guard_claims import (
    LocationClaimFlag,
    UrlClaimFlag,
)

from .verify_guard_quantities import QuantityClaimFlag

from .verify_guard_texts import _t


def verification_marker(new_files) -> str:
    """The line printed when a forced correction turn actually verified.

    Derived from the RE-SCAN of the correction, never from a flag: the
    flag that used to drive the dashboard's "✓ Self-verification …" was
    assigned BEFORE the correction turn was even attempted, so the
    checkmark also appeared after a correction that raised a NEW claim,
    directly above the caveat saying the claims stayed unverified, and
    when the model had done nothing but add hedges.

    Emitted by the engine rather than a UI layer, so the CLI and headless
    paths — where a guard-forced retry was previously invisible — see it
    too.
    """
    names = sorted({str(p).replace("\\", "/").rsplit("/", 1)[-1]
                    for p in (new_files or ()) if str(p).strip()})
    if not names:
        return ""
    shown = ", ".join(names[:3])
    more = f" (+{len(names) - 3})" if len(names) > 3 else ""
    return (
        f"\n\n[verify] Self-check: die Angaben oben wurden gegen "
        f"{shown}{more} geprüft, gelesen im Korrekturzug."
    )


# ---------------------------------------------------------------------------
# The language a caveat is written in
# ---------------------------------------------------------------------------
#
# German, all of them. The line drawn here is not "user-facing text" —
# it is who READS the string and whether anything translates it:
#
#   * A tool result, an error, a note the model gets back — ENGLISH. The
#     model reads it and answers the user in the user's language, so it
#     is translated on the way out. Every message in office.py is that
#     kind and stays English.
#   * A caveat — GERMAN. It is appended to the FINISHED answer, after the
#     model's last turn; nothing comes after it to translate it, and it
#     asks the reader to do something ("bitte nachrechnen, bevor die Zahl
#     weitergegeben wird"). An instruction the reader skips is not a
#     warning.
#
# The ``[verify] Caveat:`` / ``[verify] Self-check:`` tags stay as they
# are: they are machine markers the engine and the tests key on, not
# prose, and translating a marker breaks what reads it.
#
# It used to be decided per function rather than by a rule, so one German
# answer about one spreadsheet came back with three caveats — German,
# English, German — two of them from this file, and the English one
# quoted the German noun back at the reader ("This answer states 31
# Belege"). The users of this framework write German; a warning they
# stop reading is worse than no warning.
def grounding_caveat(
    location_flags: list[LocationClaimFlag],
    quantity_flags: list[QuantityClaimFlag],
    arithmetic_flags: list[ArithmeticFlag] | None = None,
    url_flags: list[UrlClaimFlag] | None = None,
) -> str:
    """Visible caveat appended when the single correction turn still lacks
    grounding — the turn is never failed, the reader is warned instead."""
    items: list[str] = []
    items.extend(f"'{f.claim}'" for f in location_flags)
    items.extend(f"'{f.quantity}'" for f in quantity_flags)
    items.extend(f"'{f.equation}'" for f in arithmetic_flags or ())
    # A link is not a figure: it gets its own sentence.
    links = [f"'{f.url}'" for f in url_flags or ()]
    out = ""
    if items:
        out += _t("unsourced") + ", ".join(items) + _t("unsourced_end")
    if links:
        out += _t("unlinked") + ", ".join(links) + _t("unlinked_end")
    return out
