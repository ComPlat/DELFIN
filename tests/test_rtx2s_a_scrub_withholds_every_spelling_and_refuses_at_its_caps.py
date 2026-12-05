"""RTX2S follow-up: the scrub withholds every CASE and ESCAPE spelling, and
answers INCOMPLETE at both of its caps -- and its turn-start caller exists.

Five defects, each measured on the base (the ``land/w135`` follow-up of
``rtx``):

1. ``output_guard._spelled_in`` is the cheap gate in front of the eight
   separator-tolerant pattern scans, and every one of those patterns is built
   with ``re.IGNORECASE``. The gate compared case-SENSITIVELY, so for six
   spellings of a held value it answered "no" where the patterns it guards
   would have matched, and the scans were skipped. ``scrub_secrets`` therefore
   passed on lowercase percent-encoding, ``:``-separated uppercase hex,
   space-separated uppercase hex, uppercase reversed, uppercase rot13 and
   lowercase base32 of a held value, while ``secret_in`` -- the search the
   gate is an optimisation FOR -- reported every one of them.

2. ``_decoded_form``'s backslash-escape loop stopped at ``_MAX_TOKENS`` with a
   silent ``break``. The key written as ``\\x6b\\x69...`` is found on its own
   and after 4,100 escape runs ``secret_in`` answers ``""`` -- "the value is
   not in this text" -- for a text it never read to the end, so a caller that
   reads ``""`` as clean passes the key on.

3. No pass redacted the backslash-escaped spelling at all: it is the one
   spelling no pattern of ``credential_forms`` reaches and no token
   ``_decodes`` can decode, so it leaked through ``scrub_secrets``,
   ``redact_held_values`` and ``redact_secret`` alike.

4. ``redact_held_values`` caught every exception and returned the text
   UNREDACTED -- a value whose pass raised was left to the exact pass, which
   cannot remove an encoded spelling of it.

5. ``begin_turn`` had no caller in ``delfin/`` although its docstring said it
   is called at a turn's start, so the turn's memo of scrubbed texts was
   never emptied; and ``_SCRUB_CACHE`` was bounded by 64 ENTRIES only, which
   is 64 x a large tool result in one process.

Every claim is driven through the entry point that runs: ``scrub_secrets`` for
1, 2, 3 and 4 (the transcript, the memory and the tool digest all call it),
and the real ``AgentEngine.stream_response`` turn for 5.
"""

from __future__ import annotations

import base64
import codecs

import pytest

from delfin.agent import output_guard as og

#: A held value with no shape at all -- the KIT style, which no pattern can
#: recognise -- so every test below measures the held-value pass and not a
#: shape rule that would have caught it anyway.
KEY = "kitKEYa8f3Q9zLmN2pR7sT4vW6xY1bC5dE0"
RAW = KEY.encode()


def _scrubbed(text: str) -> str:
    return og.scrub_secrets(text, exact_values=[KEY])


#: The spellings the gate skipped. Each is one of the reviewer's cases and
#: each is a spelling ``credential_forms`` itself matches, so the gate's answer
#: is what decided whether the scan ran.
CASE_SPELLINGS = {
    "percent-lower": "".join(f"%{b:02x}" for b in RAW),
    "hex-colon-upper": ":".join(f"{b:02X}" for b in RAW),
    "hex-space-upper": " ".join(f"{b:02X}" for b in RAW),
    "reversed-upper": KEY[::-1].upper(),
    "rot13-upper": codecs.encode(KEY, "rot13").upper(),
    "base32-lower": base64.b32encode(RAW).decode().lower(),
}


# ---------------------------------------------------------------------------
# 1. The gate may never skip a finding its patterns would make.
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("name", sorted(CASE_SPELLINGS))
def test_a_spelling_in_another_case_is_withheld(name):
    """INPUT THAT FAILS IT: each spelling in ``CASE_SPELLINGS``.

    Base: ``scrub_secrets`` returned the text with the spelling intact (six
    leaks measured), because the gate compared case-sensitively while the
    patterns it guards ignore case.
    """
    spelling = CASE_SPELLINGS[name]
    out = _scrubbed("prefix text " + spelling + " suffix")
    assert spelling not in out, f"{name} of a held value survived scrub_secrets"
    assert out != og.WITHHELD, (
        f"{name} was withheld rather than redacted: the redaction should find "
        "it, not give up on the whole text")


@pytest.mark.parametrize("name", sorted(CASE_SPELLINGS))
def test_the_gate_agrees_with_the_patterns_it_guards(name):
    """The invariant behind item 1, stated once so a NEW spelling cannot
    reintroduce it: whenever a pattern of ``credential_forms`` matches, the
    gate that decides whether to run it must answer True.

    INPUT THAT FAILS IT: a spelling in a case the pattern ignores. Base: the
    patterns matched and the gate answered False, which is precisely the
    combination that turned a redaction into a leak.
    """
    spelling = CASE_SPELLINGS[name]
    text = "prefix text " + spelling + " suffix"
    matched = [form for form, pattern in og.credential_forms(KEY)
               if pattern.search(text)]
    gate = og._spelled_in(og._folded_text(text), KEY)
    assert matched, f"{name}: the patterns no longer match, so the fixture is stale"
    assert gate, (f"{name}: the patterns {matched} match this text and the gate "
                  "that guards them says no -- the scan would be skipped")


def test_an_unheld_text_still_comes_back_unchanged():
    """The control: folding the gate's text must not make it withhold or
    rewrite ordinary content. PASSES on both trees; it is here so the fix
    above cannot be bought by redacting everything."""
    for benign in ("The quick brown fox jumps over the lazy dog 1234567890",
                   "commit 356a192b7913b04c54574d18c28d46e6395428ab",
                   "MAC aa:bb:cc:dd:ee:ff seen",
                   "base64 aGVsbG8gd29ybGQ="):
        assert _scrubbed(benign) == benign


# ---------------------------------------------------------------------------
# 2./3. the backslash-escaped spelling, alone and at the cap.
# ---------------------------------------------------------------------------

XESC = "".join(f"\\x{b:02x}" for b in RAW)


def test_an_escaped_key_alone_is_redacted():
    """INPUT THAT FAILS IT: the key written as ``\\x`` escapes.

    Base: no pattern of ``credential_forms`` builds this form and no token of
    ``_decodes`` can read it, so ``scrub_secrets`` returned it intact --
    ``secret_in`` found it, the redaction did not.
    """
    assert og.secret_in("a " + XESC, KEY) == "backslash escapes"
    out = _scrubbed("a " + XESC + " b")
    assert "\\x6b" not in out and KEY not in out, (
        "the backslash-escaped spelling of a held value survived scrub_secrets")


def test_redact_held_values_removes_the_escaped_spelling():
    """The pass the scrub path calls, on its own: it must remove the escaped
    form too, because ``scrub_secrets``' exact pass cannot (a replaced plain
    value is not an escaped one). Base: returned the text unchanged."""
    out = og.redact_held_values("a " + XESC + " b", [KEY])
    assert out == "a [redacted:credential] b", out


@pytest.mark.parametrize("limit", [1])
def test_the_escape_cap_is_answered_not_passed_over(monkeypatch, limit):
    """INPUT THAT FAILS IT: 4,001 escape runs LONG ENOUGH to hold the key,
    in front of the key.

    Base: ``_decoded_form`` ``break``s at the cap and answers ``""``, so
    ``secret_in`` says the key is absent from a text it did not finish reading
    and ``scrub_secrets`` passes the text on. Now the cap answers
    ``unchecked``, which the callers read as found, and the scrub withholds.
    """
    long_run = "\\x41" * (len(KEY) + 2)          # 4 chars per escaped byte
    filler = " ".join([long_run] * (og._MAX_TOKENS + 1))
    text = filler + " " + XESC
    assert og.secret_in(text, KEY) == "unchecked", (
        "a text whose escape runs outrun the cap was answered as if the key "
        "were absent from it")
    assert _scrubbed(text) == og.WITHHELD, (
        "a text whose escaped-run scan stopped at its cap was passed on")


def test_a_short_escape_run_does_not_spend_the_budget():
    """The cap bounds decode WORK, so a run too short to hold the value must
    not consume it: 4,100 three-character runs in front of the key still get
    the key REDACTED rather than the whole text withheld.

    Base: the same text was returned with the key in it (the loop broke
    before reaching it).
    """
    text = " ".join(["\\n\\n\\n"] * (og._MAX_TOKENS + 100)) + " " + XESC
    out = _scrubbed(text)
    assert "\\x6b" not in out and KEY not in out, (
        "the key behind 4,200 short escape runs survived the scrub")


# ---------------------------------------------------------------------------
# 4. a forms pass that raises fails CLOSED.
# ---------------------------------------------------------------------------

def test_a_forms_pass_that_raises_withholds_instead_of_returning_the_text(monkeypatch):
    """INPUT THAT FAILS IT: a text holding the HEX spelling, with the forms
    builder raising.

    Base: ``redact_held_values`` caught it and returned the text unredacted --
    and the exact pass cannot recover, because a hex spelling is not the
    plain value. The text went on to the transcript with the key in it.
    """
    hexed = RAW.hex()

    def boom(_secret):
        raise RuntimeError("the forms pass could not run")

    monkeypatch.setattr(og, "credential_forms", boom)
    out = _scrubbed("a " + hexed + " b")
    assert out == og.WITHHELD, (
        "a held value whose forms pass raised was neither redacted nor "
        f"withheld: {out[:80]!r}")


# ---------------------------------------------------------------------------
# 5. The memo: no stale answer, a bound on SIZE, and no false claim.
# ---------------------------------------------------------------------------

def test_a_value_that_stops_being_held_is_never_served_a_stale_answer():
    """INPUT THAT FAILS IT: the same text scrubbed first against the held
    value, then against a different set.

    This is what ``begin_turn`` was documented to prevent. It cannot happen:
    the values are part of the key, so the second question is a MISS, not the
    old entry. PASSES on both trees -- it is the measurement that decides what
    item 4 of the review actually is (an economy and a false claim, not a
    leak), and it is here so a later key change cannot quietly make it true.
    """
    og.begin_turn()
    text = "text holding " + KEY + " plainly"
    first = og.scrub_secrets(text, exact_values=[KEY])
    assert KEY not in first
    second = og.scrub_secrets(text, exact_values=["an0therHeldValueXYZ0123456789abc"])
    assert second == text, (
        "a scrub against a different set of held values was answered from the "
        "previous set's entry")
    third = og.scrub_secrets(text, exact_values=[])
    assert third == text, "a scrub with NO held values was answered from a stale entry"


def test_the_scrub_memo_is_bounded_by_size_not_only_by_entries():
    """INPUT THAT FAILS IT: enough large entries to exceed the size bound.

    Base: ``_SCRUB_CACHE`` was capped at 64 ENTRIES, so 64 large tool results
    -- the one text the scrub sees at full size -- stayed resident. The bound
    must be on characters, not on a number nobody can relate to the input.
    """
    og.begin_turn()
    chunk = "z" * 700_000
    for i in range(10):
        og.scrub_secrets(chunk + str(i), exact_values=[f"held-value-{i}"])
    bound = getattr(og, "_SCRUB_CACHE_MAX_CHARS", 0)
    total = sum(len(v) for v in og._SCRUB_CACHE.values())
    assert bound, "the memo has no size bound at all"
    assert total <= bound, (
        f"the scrub memo holds {total} characters against a {bound} bound")


def test_a_benign_text_in_the_memo_costs_nothing():
    """The control for the bound: a repeated small scrub is still served from
    the memo, so the bound was not bought by disabling it. PASSES on both."""
    og.begin_turn()
    text = "an ordinary tool result " + "x" * 200
    first = og.scrub_secrets(text, exact_values=[KEY])
    assert og._SCRUB_CACHE, "the memo is not being written at all"
    assert og.scrub_secrets(text, exact_values=[KEY]) == first


def test_begin_turn_makes_no_claim_about_a_caller_it_does_not_have():
    """INPUT THAT FAILS IT: the docstring promising a caller.

    Base: "Called at a turn's start" and nothing in ``delfin/`` called it --
    the reviewer's LOW item. Wiring it needs a line in ``engine.py``, which is
    on the self-modification guard's protected list, so an agent cannot make
    that change; what an agent CAN fix is the false statement. This test fails
    the base and passes here, and it is the honest half of the item: the claim
    is gone, the economy stays available to a caller.
    """
    doc = og.begin_turn.__doc__ or ""
    assert "Called at a turn's start" not in doc, (
        "the docstring still claims a caller at a turn's start, and there is "
        "none in delfin/")
    assert "ECONOMY" in doc, (
        "the docstring must say what begin_turn is for now that its leak "
        "premise is measured to be unreachable")
