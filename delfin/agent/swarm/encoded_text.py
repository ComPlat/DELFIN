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
* a run or a wrapped block of the base85 (``base64.b85encode``) or ascii85
  (``base64.a85encode``) alphabet that DECODES to readable text, by the same
  :data:`TEXT_BYTES` rule. These alphabets carry punctuation (``!#$%&*;<=>``
  and more), so they are read as runs of their OWN alphabet, beside the
  base64 runs and never instead of them: a base64 run in quotes, a hex run
  after ``sha=`` and a URL still break at the characters they broke at.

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

#: The base64, URL-safe base64 and base32 alphabets together (hex is in it).
_RUN = re.compile(r"[A-Za-z0-9+/_-]{16,}={0,6}")
_HEX = re.compile(r"[0-9a-fA-F]+")
_B32 = re.compile(r"[A-Z2-7]+=*")
#: A line of the alphabet and blanks only (see :func:`_spaced`).
_SPACED = re.compile(r"[A-Za-z0-9+/=_\s-]+")
#: A line that is one run and nothing else (a quote or list marker aside).
_WRAPPED = re.compile(r"[>*\s-]*([A-Za-z0-9+/_-]{%d,}={0,6})\s*" % WRAP_CHARS)
#: The base85 alphabet (RFC 1924, ``base64.b85encode``) and the ascii85 one
#: (``!`` to ``u`` plus ``z``, ``base64.a85encode``), each with its decoder.
_RUNS_85 = (
    ("a base85", re.compile(r"[0-9A-Za-z!#$%&()*+\-;<=>?@^_`{|}~]{20,}"),
     base64.b85decode),
    ("an ascii85", re.compile(r"[!-uz]{20,}"), base64.a85decode),
)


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
    for no, line in enumerate(lines + ["."], 1):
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
    return _encoded_85(lines)


#: Pairs of hex digits written apart: ``49 67``, ``49:67``, ``0x49, 0x67``,
#: ``\x49\x67``. One finditer per line; the pairs are joined and decoded.
_HEX_PAIRS = re.compile(r"(?:(?:0[xX]|\\x)?[0-9a-fA-F]{2}(?:[\s,:;]+|(?=\\x|0[xX]))?){%d,}"
                        % TEXT_BYTES)


def _decoded_85(run: str, decode) -> bytes:
    """The first readable decoding of ``run`` in one of the 85 alphabets.

    At each alignment: these alphabets hold the backtick, the quote, the
    brackets and ``=`` a report puts round or before a value, so a run read
    from ``see `…` `` or ``payload=…`` starts with characters that shift the
    five-character groups. ``b""`` when no alignment decodes to text.
    """
    for skip in range(5):
        try:
            raw = decode(run[skip:])
        except (binascii.Error, ValueError):
            continue
        if _is_text(raw):
            return raw
    return b""


def _encoded_85(lines: list[str]) -> str:
    """The base85/ascii85 or separated-hex finding of :func:`encoded_blob`.

    A wrapped block is a series of lines that are each one run of the
    alphabet (``a85encode(wrapcol=...)`` writes those), joined before they
    are judged -- at any width, and with the blanks of a grouped spelling
    (``AbC12 dEf34``) taken out; a single run is judged on its own line. Only
    a decoding to readable text is refused: random bytes in these alphabets
    decode to noise, and so does prose read as one.
    """
    for name, rx, decode in _RUNS_85:
        runs: list[tuple[str, str]] = []
        start, parts, grouped = 0, [], False
        for no, line in enumerate(lines + [""], 1):
            bare = "".join(line.split())
            if len(bare) >= 16 and rx.fullmatch(bare):
                start = start or no
                parts.append(bare)
                grouped = grouped or bare != line.strip()
                continue
            # One ungrouped line is a run, judged (and named) on its line below.
            if len(parts) > 1 or grouped:
                runs.append((f"from line {start}", "".join(parts)))
            start, parts, grouped = 0, [], False
        runs += [(f"on line {no}", m.group(0))
                 for no, line in enumerate(lines, 1) for m in rx.finditer(line)]
        for where, run in runs:
            if _decoded_85(run, decode):
                return (f"{name} block that decodes to text "
                        f"({len(run)} characters), {where}")
    for no, line in enumerate(lines, 1):
        for m in _HEX_PAIRS.finditer(line):
            pairs = re.findall(r"[0-9a-fA-F]{2}", m.group(0))
            if _is_text(bytes.fromhex("".join(pairs))):
                return (f"a separated hex run that decodes to text "
                        f"({len(pairs)} bytes), on line {no}")
    return ""
