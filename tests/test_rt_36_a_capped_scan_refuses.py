"""RT-36/RT-11 follow-up: a capped scan REFUSES, and it is cheap enough to run.

Two defects, both measured on the base (``land/w135``):

1. ``output_guard.redact_secret`` walks the base64-decoded tokens of the text
   and ``break``s at ``_MAX_TOKENS``. A text with 4,100 ordinary SHA-1 lines
   (a ``git log``, a lock file, a hash manifest) puts a held key in an
   offset-base64 or gzip+base64 spelling past that cap, where it is left
   exactly as it was -- and nothing in the return value says so.
   ``secret_in`` has the same cap and answers ``"unchecked"``, which the
   land gate reads as *found*; but ``scrub_secrets`` -- what the transcript,
   the memory and the tool digest use -- returned the text silently.

2. With six held values, scrubbing a 400 kB git log took 2.70 s on the base
   (measured, this file's budget test). ``_decodes`` runs five alignments x
   base64/URLsafe-base64/base32/hex/zlib/gzip over EVERY token of 12+
   characters, once per held value, and every one of those tokens in a git
   log is a SHA-1 hex digest that cannot be an encoding of a key.

The fix, and what this file holds it to:

* the decode loop stops after the cap and REPORTS it (``secret_in`` answers
  ``"unchecked"``), and the two ends that must fail closed withhold the text:
  ``redact_held_values``/``redact_secret`` return :data:`INCOMPLETE` and
  ``scrub_secrets`` returns :data:`WITHHELD`;
* a token that is pure hex of digest length is not decoded as base64/base32
  (it still is as hex), which is what makes the scan linear on the input
  that produced the cap in the first place;
* the scan runs once per token for all held values, not once per value.

Every test drives a real entry point: ``scrub_secrets`` (the function
``api_client._redact_tool_result``, ``memory_store``, ``tool_digest`` and
``session_messages`` call), ``secret_in``/``redact_secret`` (what the land
gate calls), and ``scrub_secrets_certified`` (the bug reporter's).
"""

from __future__ import annotations

import base64
import gzip
import hashlib

import pytest

from delfin.agent import output_guard as og

#: A held credential with no prefix, no separator and no shape (a KIT key):
#: exactly the kind every pattern pass misses, so only the decoded pass can
#: find it.
KEY = "kitKEY" + "a8f3Q9zLmN2pR7sT4vW6xY1bC5dE0"

#: 4,100 ordinary hex digest lines -- the filler a git log puts in front of a
#: key. It DOES NOT fill the token budget any more: a pure-hex token is
#: decoded as hex alone and cannot hold a 35-byte value in hex
#: (:func:`output_guard._cannot_hold`), so the cap bounds decode work and the
#: hashes cost none. Kept here because it is the text that exposed the defect.
FILLER = "".join(f"{hashlib.sha1(str(i).encode()).hexdigest()}\n" for i in range(4100))

#: The filler that DOES reach the cap: 4,100 tokens that can decode to a
#: value of the key's length. This is what an opaque blob looks like -- an
#: inlined binary, a long base64 payload, a minified bundle -- and it is the
#: case the cap has to refuse on rather than pass through.
OPAQUE = " ".join("Zm9vYmFyYmF6cXV1eGNvcmdlZ3JhdWx0Z2FycGx5cXV1eGNvcmdlZ3JhdWx0Z2FycGx5" for _ in range(4100))


def _payloads(key: str = KEY) -> list[tuple[str, str]]:
    """``(form, text)`` for the two spellings with no fixed pattern."""
    return [
        ("offset-base64", base64.b64encode(b"x" + key.encode()).decode()),
        # mtime=0: gzip writes the clock into its header, and a payload that
        # differs per process made the test id differ per CI shard (the
        # shards' collected suites must be identical; bundle N, 2026-12-06).
        ("gzip+base64", base64.b64encode(gzip.compress(key.encode(), mtime=0)).decode()),
    ]


# ---------------------------------------------------------------------------
# 1. The cap refuses instead of passing the text through.
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("form,payload", _payloads(), ids=["offset-base64", "gzip+base64"])
def test_the_short_text_loses_the_spelling_so_the_case_below_is_about_the_cap(
        form, payload):
    """CONTROL, green on the base too: a short text is scrubbed correctly.

    Without this the test below could pass because the spelling is never
    found at all -- and an assertion that cannot fail is not a test.
    """
    out = og.scrub_secrets(f"note {payload}\n", exact_values=[KEY], exact_only=True)
    assert payload not in out, f"{form} survived even a SHORT text"
    found = og.secret_in(f"note {payload}\n", KEY)
    assert found.startswith("base64"), (
        f"the search does not name the encoding it found: {found!r} for {form}")


@pytest.mark.parametrize("form,payload", _payloads(), ids=["offset-base64", "gzip+base64"])
def test_a_text_past_the_token_cap_is_withheld_not_returned_unscrubbed(
        form, payload):
    """INPUT THAT FAILS IT: the held key at byte 250 kB, in an encoding.

    On the base this returns the filler, the payload and the key in it: the
    decode loop broke at ``_MAX_TOKENS`` and nothing said so.
    """
    text = OPAQUE + " note " + payload + "\n"
    out = og.scrub_secrets(text, exact_values=[KEY], exact_only=True)
    assert KEY not in out
    assert out == og.WITHHELD, (
        f"a scrub that stopped at its token cap returned the text it did not "
        f"finish ({form}); it must withhold, and it returned {out[:60]!r}")


def test_the_search_says_the_cap_was_reached():
    """``secret_in`` is what the land gate reads; ``unchecked`` is its word
    for 'I ran out of budget', and the gate refuses on it."""
    text = OPAQUE + " note " + _payloads()[0][1]
    assert og.secret_in(text, KEY) == "unchecked"


def test_the_certified_scrub_is_not_certified_past_the_cap():
    """The bug reporter's form. Not certified means the text is withheld."""
    text = OPAQUE + " note " + _payloads()[0][1]
    value, certified = og.scrub_secrets_certified(
        text, exact_values=[KEY], exact_only=True)
    assert certified is False
    assert value == og.WITHHELD


def test_an_ordinary_large_text_is_still_scrubbed_and_returned():
    """CONTROL: the cap must not withhold every long result.

    A withheld 400 kB ``git log`` would make the transcript useless, so the
    cap bounds decode WORK, not the size of the text: a pure-hex token is
    decoded as hex alone and cannot hold a 35-byte value in hex, so an
    ordinary git log costs no budget at all and is returned unchanged.

    The 4,100-line filler is the text that DID reach the cap on the base,
    and reaching it must not be what decides the answer.
    """
    out = og.scrub_secrets(FILLER, exact_values=[KEY], exact_only=True)
    assert out == FILLER, "an ordinary hex-digest text was withheld or altered"


def test_the_cap_is_about_decode_work_not_about_size():
    """The two halves of item 2/3 meeting: 4,100 hashes AND a key at the end
    of them is scrubbed, not withheld.

    On the base this was the leak (the key survived). A fix that withheld
    every text past 4,100 tokens would pass the test above by making the
    transcript useless; this test is the input that tells them apart.
    """
    payload = _payloads()[0][1]
    out = og.scrub_secrets(FILLER + "note " + payload + "\n",
                           exact_values=[KEY], exact_only=True)
    assert out != og.WITHHELD, "a plain hash-heavy text was withheld"
    assert payload not in out and KEY not in out, (
        "the key past 4,100 ordinary hash lines survived")


# ---------------------------------------------------------------------------
# 2. The cost: a 400 kB git log, six held values, bounded in WORK.
# ---------------------------------------------------------------------------

def _git_log(bytes_: int) -> str:
    lines = [f"commit {hashlib.sha1(str(i).encode()).hexdigest()}\n"
             f"Author: x\n\n    message {i}\n" for i in range(20000)]
    return "".join(lines)[:bytes_]


def _counting(monkeypatch, names, *, min_len: int = 0):
    """Wrap each of *names* in ``output_guard`` with a call counter. A call
    whose first argument is a string shorter than *min_len* is not counted:
    folding a 30-character spelling is not folding the text."""
    import collections
    calls = collections.Counter()
    for name in names:
        original = getattr(og, name)

        def counted(*a, _original=original, _name=name, **k):
            if not (a and isinstance(a[0], str) and len(a[0]) < min_len):
                calls[_name] += 1
            return _original(*a, **k)
        monkeypatch.setattr(og, name, counted)
    return calls


def test_a_400k_git_log_is_scrubbed_within_the_budget(monkeypatch):
    """INPUT THAT FAILS IT: six held values and a 400 kB git log.

    Base: 2.70 s, because every SHA-1 token was decoded (five alignments x
    base64/base32/hex/zlib/gzip) once per held value. The bound is stated in
    WORK, not seconds: a wall-clock budget of 0.15 s failed 2 of 3 runs on a
    loaded host, which measured the host and not the scrub. What made the base
    slow is counted directly instead, and the count is the same on every
    machine:

    * no token is DECODED -- a pure-hex digest cannot hold a 32-byte value
      in hex, so ``_cannot_hold`` excludes it before any decode;
    * each token is looked at ONCE for all six values, not once per value;
    * the text is folded ONCE for all values;
    * no separator-tolerant pattern scan runs, because the gate in front of
      them (``_spelled_in``) sees no spelling of any value.
    """
    import re as _re
    values = [f"{i:016x}" * 2 for i in range(6)]
    text = _git_log(400_000)
    assert len(text) == 400_000
    tokens = sum(1 for m in _re.finditer(og._TOKEN, text) if len(m.group(0)) >= 12)
    assert tokens > 4000, "the fixture no longer has the token density that exposed the cost"
    calls = _counting(monkeypatch, ("_decodes", "_cannot_hold", "credential_forms"))
    folds = _counting(monkeypatch, ("_folded_text",), min_len=1000)
    og.begin_turn()
    out = og.scrub_secrets(text, exact_values=values)
    assert out == text, "the scrub changed a text with no credential in it"
    assert calls["_decodes"] == 0, (
        f"{calls['_decodes']} digest tokens were decoded; none can hold a value")
    assert calls["_cannot_hold"] <= tokens, (
        f"{calls['_cannot_hold']} token checks for {tokens} tokens: the tokens "
        "are being walked once per held value again")
    assert folds["_folded_text"] <= 1, (
        f"the text was folded {folds['_folded_text']} times for one scrub")
    assert calls["credential_forms"] == 0, (
        "a pattern scan ran although no value is spelled in the text")


def test_the_budget_text_does_not_hide_a_key():
    """The budget must not be bought by skipping the search.

    The same 400 kB text, with the held value's gzip+base64 spelling at a
    random offset: it is found, so the fast path still looks.
    """
    values = [f"{i:016x}" * 2 for i in range(6)]
    key = "kitKEY" + "Zz9Yy8Xx7Ww6Vv5Uu4Tt3Ss2Rr1Qq0Pp"
    payload = base64.b64encode(gzip.compress(key.encode())).decode()
    text = _git_log(400_000)
    text = text[:200_000] + " note " + payload + "\n" + text[200_000:]
    out = og.scrub_secrets(text, exact_values=values + [key])
    assert key not in out, "the budget test's fast path skipped a held value"


# ---------------------------------------------------------------------------
# 3. The inflate cap is answered, not passed over.
# ---------------------------------------------------------------------------

#: More than ``_MAX_INFLATED`` (4 MiB) of zeros: a gzip blob of it is a few
#: kB of base64 and inflates past the cap.
_PAST_CAP = b"\0" * (5 << 20)


def test_a_key_inside_a_blob_that_inflates_past_the_cap_is_found():
    """INPUT THAT FAILS IT: ``base64(gzip(KEY + 5 MiB of zeros))``.

    Head of w179: ``_decodes`` kept an inflated blob only when it fitted under
    ``_MAX_INFLATED`` and dropped it otherwise, so ``secret_in`` answered ""
    and ``scrub_secrets`` returned the text unchanged -- with the key in the
    first bytes of the blob, well inside what the cap allows to be read.
    """
    blob = base64.b64encode(gzip.compress(KEY.encode() + _PAST_CAP)).decode()
    text = "x " + blob + " y"
    assert og.secret_in(text, KEY), "the key in the first inflated bytes was not found"
    og.begin_turn()
    out = og.scrub_secrets(text, exact_values=[KEY], exact_only=True)
    assert blob not in out, "the blob holding the key survived the scrub"


def test_a_key_past_the_inflate_cap_is_unchecked_and_withheld():
    """INPUT THAT FAILS IT: ``base64(gzip(5 MiB of zeros + KEY))``.

    The key sits past what the cap lets the scan read. Head of w179:
    ``secret_in`` answered "" -- "the value is not here" -- for a blob it had
    not read to the end, and the scrub passed it on. Now the search says
    ``unchecked`` (which the land gate refuses on) and the scrub withholds.
    """
    blob = base64.b64encode(gzip.compress(_PAST_CAP + KEY.encode())).decode()
    text = "x " + blob + " y"
    assert og.secret_in(text, KEY) == "unchecked"
    assert og.redact_secret(text, KEY) == og.INCOMPLETE
    og.begin_turn()
    assert og.scrub_secrets(text, exact_values=[KEY], exact_only=True) == og.WITHHELD


def test_a_blob_inside_the_inflate_cap_is_still_cleared():
    """CONTROL: a compressed blob that fits under the cap and holds no value
    comes back unchanged, so the overflow answer is not bought by withholding
    every compressed run."""
    blob = base64.b64encode(gzip.compress(b"\0" * (1 << 20))).decode()
    text = "x " + blob + " y"
    assert og.secret_in(text, KEY) == ""
    og.begin_turn()
    assert og.scrub_secrets(text, exact_values=[KEY], exact_only=True) == text
