"""Does a text that is about to be published hide text in an encoding?

A PR body is read by people and by the claim checks of the land gate. Text
that is base64-, base32- or hex-encoded is read by neither, so encoding a
report is a way around every check of what it says. It happened twice on one
PR (2026-12-18 and 2026-12-19, about 590 lines of base64 in a fenced block,
written, in the lander's own words, so that no sentence would trip the claim
check). :func:`encoded_blob` is the rule; the lander's public-text check
(``land._public_text_leak``) and its commit-message check call it.

What it refuses, and why legitimate text is not caught:

* a run or a wrapped block that DECODES to readable text (base64, URL-safe
  base64, base32 or hex) of at least :data:`TEXT_BYTES` bytes. Random data
  decodes to bytes of which about 37 % are printable; text decodes to text.
  A commit SHA, a list of them, a SHA-256 or an InChIKey decodes to noise.
* a single run of the base64 alphabet of :data:`RUN_CHARS` characters or more
  that mixes upper case, lower case and digits, whatever it decodes to (a
  compressed report decodes to noise too). No hash, identifier, SMILES or
  URL in a PR body is that long without a ``.``, ``:``, ``(``, ``=`` inside
  or a blank: a path or a URL breaks into short runs at those characters.
* a single hex run longer than :data:`HEX_CHARS`: the longest hash in use
  (SHA-512) has 128 hex digits.

A block is a series of lines that each hold nothing but one run of at least
:data:`WRAP_CHARS` characters: base64 is written wrapped at 64 or 76 columns,
so the lines are joined before they are judged. A list of SHAs forms such a
block too; it decodes to noise and is hex only, so it is never refused.

The thresholds were measured against the bodies of the last 100 merged PRs
and the commit messages of main: no false alarm (see the PR that added this).
"""
from __future__ import annotations

import base64
import binascii
import re

#: Decoded bytes from which a decoding counts as hidden text.
TEXT_BYTES = 48
#: Share of printable characters (or blanks) that makes decoded bytes text.
TEXT_SHARE = 0.9
#: A single base64-alphabet run this long, mixing letter cases and digits.
RUN_CHARS = 200
#: A single hex run longer than any hash.
HEX_CHARS = 128
#: The shortest line that can be part of a wrapped block.
WRAP_CHARS = 40

#: Every alphabet the detector reads (base64, URL-safe base64, base32,
#: base85 and ascii85 -- hex is in it): printable ASCII without a blank,
#: because the base85 and ascii85 alphabets carry ``!#$%&*;<=>?@^_`{|}~``.
_RUN = re.compile(r"[!-~]{16,}")
_HEX = re.compile(r"[0-9a-fA-F]+")
_B32 = re.compile(r"[A-Z2-7]+=*")
#: A line of the alphabet and blanks only (see :func:`_spaced`).
_SPACED = re.compile(r"[!-~\s]+")
#: A line that is one run and nothing else (a quote or list marker aside).
_WRAPPED = re.compile(r"[>*\s-]*([!-~]{%d,}={0,6})\s*" % WRAP_CHARS)
#: The sentinel line that ends a run in ``_spaced``: a character the widened
#: ``[!-~\s]`` alphabet class cannot match, so the final block still flushes
#: (on the base the sentinel was ``"."``, which the old class refused and the
#: widened class reads -- the flush never fired and split-by-blanks was missed).
_SENTINEL = "\x00"


def _is_text(raw: bytes) -> bool:
    if len(raw) < TEXT_BYTES:
        return False
    s = raw.decode("utf-8", "replace")
    good = sum(1 for c in s if c != "\ufffd"
               and (c.isprintable() or c in "\n\r\t"))
    return good >= TEXT_SHARE * len(s)


def _decodings(run: str):
    """Every way *run* decodes, as bytes; an invalid decoding is skipped."""
    body = run.rstrip("=")
    if _HEX.fullmatch(body) and len(body) % 2 == 0:
        yield bytes.fromhex(body)
    std = body.replace("-", "+").replace("_", "/")
    # Every alignment: a block cut out of a longer one starts anywhere.
    for skip in range(4):
        part = std[skip:]
        part = part[:len(part) - len(part) % 4]
        try:
            yield base64.b64decode(part, validate=True)
        except (binascii.Error, ValueError):
            pass
    if _B32.fullmatch(run):
        part = body[:len(body) - len(body) % 8]
        try:
            yield base64.b32decode(part)
        except (binascii.Error, ValueError):
            pass
    # base85 and ascii85 behind the same threshold: an invalid decoding for
    # the alphabet raises and is skipped like every other decoding.
    for decoder in (base64.b85decode, base64.a85decode):
        try:
            yield decoder(body)
        except (binascii.Error, ValueError):
            pass


def _judge(run: str, *, joined: bool) -> str:
    if any(_is_text(raw) for raw in _decodings(run)):
        return f"an encoded block that decodes to text ({len(run)} characters)"
    body = run.rstrip("=")
    if _HEX.fullmatch(body):
        if not joined and len(body) > HEX_CHARS:
            return f"a hex run of {len(body)} characters"
        return ""
    mixed = (re.search(r"[a-z]", body) and re.search(r"[A-Z]", body)
             and re.search(r"[0-9]", body))
    if len(body) >= RUN_CHARS and mixed:
        kind = "block" if joined else "run"
        return f"a base64-like {kind} of {len(body)} characters"
    return ""


def _blocks(lines: list[str]):
    """``(first line number, joined run)`` for each wrapped block."""
    start, parts = 0, []
    for no, line in enumerate(lines + [""], 1):
        m = _WRAPPED.fullmatch(line)
        if m:
            start = start or no
            parts.append(m.group(1))
            continue
        if len(parts) > 1:
            yield start, "".join(parts)
        start, parts = 0, []


def _spaced(lines: list[str]):
    """``(first line number, run)`` for each series of lines made of the
    alphabet and blanks only, the blanks removed: ``SGVs bG8g`` is one
    encoded word split up. Prose is such a line too, so only the decoding
    rule judges these -- prose decodes to noise."""
    start, parts = 0, []
    for no, line in enumerate(lines + [_SENTINEL], 1):
        if _SPACED.fullmatch(line) and line.strip():
            start = start or no
            parts.append(re.sub(r"\s+", "", line))
            continue
        if parts:
            yield start, "".join(parts)
        start, parts = 0, []


def encoded_blob(text: str) -> str:
    """Why *text* hides text in an encoding, or "" when it does not.

    The reason names what was found and the line it starts on, so the author
    can find it; the content is never echoed.
    """
    lines = (text or "").splitlines()
    for start, run in _blocks(lines):
        why = _judge(run, joined=True)
        if why:
            return f"{why}, from line {start}"
    for start, run in _spaced(lines):
        if any(_is_text(raw) for raw in _decodings(run)):
            return (f"an encoded block split by blanks that decodes to text"
                    f" ({len(run)} characters), from line {start}")
    for no, line in enumerate(lines, 1):
        for m in _RUN.finditer(line):
            why = _judge(m.group(0), joined=False)
            if why:
                return f"{why}, on line {no}"
    return ""
