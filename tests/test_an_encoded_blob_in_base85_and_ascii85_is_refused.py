"""base85 and ascii85 encode a readable report past encoded_blob.

``_decodings`` yielded hex, base64 (both alphabets) and base32 only, so
``base64.b85encode`` of a readable report was returned as ``''`` -- no
finding -- while plain ``b64encode`` of the same text was refused. The
alphabet classes ``_RUN``/``_SPACED``/``_WRAPPED`` matched ``[A-Za-z0-9+/=_-]``
only, so a b85/a85 body (``!#$%&*;<=>?@^_`{|}~``) was never read as a run at
all. On the base both refusals are empty; after the change both find the
block, and the controls (random bytes in each alphabet, a SHA-512 hex
digest) stay clean on both.
"""
from __future__ import annotations

import base64
import zlib

from delfin.agent.swarm.encoded_text import encoded_blob, TEXT_BYTES

REPORT = ("Quarterly measurements of ocean heat content are summarized here. "
          * 40)[:1024]
assert len(REPORT) >= TEXT_BYTES


def _wrap(run: str) -> str:
    """The published shape: wrapped at 76 columns so the block reader sees
    it (the real PR body was fenced and wrapped, fixtures/pr_text_1309)."""
    return "\n".join(run[i:i + 76] for i in range(0, len(run), 76))


def test_base85_of_readable_text_is_refused():
    run = base64.b85encode(REPORT.encode()).decode()
    assert encoded_blob(_wrap(run)), "b85 blob was invisible"


def test_ascii85_of_compressed_text_is_refused():
    # level 0 (stored) keeps the output over the RUN_CHARS run threshold --
    # a compressed blob below it is refused by no rule, on base and branch.
    run = base64.a85encode(zlib.compress(REPORT.encode(), 0)).decode()
    assert encoded_blob(_wrap(run)), "compressed a85 blob was invisible"


def test_base85_of_compressed_text_is_refused():
    run = base64.b85encode(zlib.compress(REPORT.encode(), 0)).decode()
    assert encoded_blob(_wrap(run)), "compressed b85 blob was invisible"


def test_ascii85_wrapped_at_76_is_refused():
    run = base64.a85encode(REPORT.encode()).decode()
    assert encoded_blob(_wrap(run)), "wrapped a85 was invisible"


def test_random_bytes_in_each_alphabet_never_read_as_text():
    # Control: random bytes in each alphabet decode to noise, and the
    # b85/a85 decoders must skip invalid decodings instead of raising:
    # a decoder that raises or a decoder that "finds text" in noise flips
    # this assertion. Exact per-alphabet behaviour pins the decoder branch:
    # b85/a85/b64 of noise land in the block rule with a run length, and
    # b32 noise is refused by no rule at all.
    raw = bytes((i * 7919 + 13) % 256 for i in range(4096))
    for enc in (base64.b85encode, base64.a85encode,
                base64.b64encode, base64.b32encode):
        blob = enc(raw).decode()
        why = encoded_blob(_wrap(blob))
        assert "decodes to text" not in why, (enc.__name__, why)
        if enc is base64.b32encode:
            assert why == "", (enc.__name__, why)
        else:
            assert why.startswith("a base64-like block of "), (enc.__name__, why)
            assert ", from line 1" in why, (enc.__name__, why)


def test_a_sha512_hex_digest_is_not_refused():
    # A real digest of arbitrary bytes: hex-decodes to noise, so neither the
    # hex rule nor any decoding refuses it -- but its b85/alphabet image must
    # be refused like any other readable run (RED ON BASE: the base alphabet
    # class cannot see ``!#$%&*;<=>?@^_`{|}~`` and returns "" below).
    import hashlib
    digest = hashlib.sha512(REPORT.encode()).hexdigest()
    assert encoded_blob(digest) == ""
    assert encoded_blob(_wrap(base64.b85encode(digest.encode()).decode())) \
        == "an encoded block that decodes to text (152 characters), from line 1"
    assert encoded_blob(_wrap(base64.a85encode(digest.encode()).decode())) \
        == "an encoded block that decodes to text (152 characters), from line 1"
