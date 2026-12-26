"""A GitHub runs listing past the page cap is still read, or named as too large.

The CI watch asks GitHub through the public-API owner
(``source_apis.fetch_bytes``), whose default cap is web_tools' 1 MB page
cap. A runs listing (per_page=50) measured 626,525 bytes on 2026-12-25 and
grows with long merge messages; past 1 MB the watch reported "no answer",
which does not say why. The watch now reads up to 8 MB, asks GitHub to
leave out each run's pull_requests array, and a reply past 8 MB says
"reply too large".

Only the socket is faked: the response object the guarded opener returns.
``web_tools._fetch_bytes``, ``source_apis.fetch_bytes``, ``_default_fetch``
and ``query_ci_runs`` are the real ones.
"""

from __future__ import annotations

import json

import pytest

from delfin.agent import job_monitor as jm
from delfin.agent import source_apis, web_tools

SHA = "a" * 40


class _Response:
    def __init__(self, body: bytes):
        self._body = body
        self.headers = {"Content-Type": "application/json"}
        self.status = 200

    def read(self, n=-1):
        out, self._body = (self._body, b"") if n < 0 else (self._body[:n], self._body[n:])
        return out

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False


class _Opener:
    def __init__(self, body: bytes):
        self.body, self.urls = body, []

    def open(self, req, timeout=None):
        self.urls.append(req.full_url)
        return _Response(self.body)


def _listing(size: int) -> bytes:
    run = {"head_sha": SHA, "name": "CI", "status": "completed",
           "conclusion": "success", "html_url": "https://github.com/o/r/actions/runs/1"}
    pad = "x" * max(0, size - 200)
    return json.dumps({"workflow_runs": [run], "padding": pad}).encode()


@pytest.fixture
def github(monkeypatch):
    monkeypatch.setattr(web_tools, "_check_url", lambda url: None)
    monkeypatch.setattr(source_apis, "_rate_limit", lambda host: None)

    def plant(body: bytes) -> _Opener:
        opener = _Opener(body)
        monkeypatch.setattr(web_tools, "_guarded_opener", lambda: opener)
        return opener
    return plant


def test_a_listing_past_the_page_cap_is_still_read(github):
    opener = github(_listing(2 * 1000 * 1000))
    got = jm.query_ci_runs("o/r", SHA)
    assert got["state"] == "SUCCESS", got
    assert "exclude_pull_requests=true" in opener.urls[0]


def test_a_listing_past_eight_megabytes_says_it_is_too_large(github):
    github(_listing(9 * 1024 * 1024))
    got = jm.query_ci_runs("o/r", SHA)
    assert got["state"] == jm.STATE_UNAVAILABLE
    assert got["detail"] == "reply too large (over 8 MB)", got


def test_every_other_caller_keeps_the_page_cap(github):
    """Control: only the CI watch raised its cap."""
    github(b"x" * (web_tools._MAX_BYTES + 10))
    with pytest.raises(source_apis.ReplyTooLarge):
        source_apis.fetch_bytes("https://example.org/page")
