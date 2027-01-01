"""A listing the model asks for reads at most ``MAX_PAGES`` pages.

``eln_find`` passed the model's ``max_pages`` to the paging loops as it
came, so one call could walk thousands of pages of a server that keeps
answering full pages. The ELN has no rate limit of its own; this is it.
"""
from __future__ import annotations

import json

from delfin.lab import eln_api


def _client(seen):
    def transport(method, url, body, headers, timeout, **kw):
        seen.append(url)
        rows = [{"id": i} for i in range(eln_api.MAX_PER_PAGE)]
        key = "research_plans" if "research_plans" in url else "samples"
        return 200, {}, json.dumps({key: rows}).encode()
    return eln_api.Client("http://127.0.0.1:9", lambda n: "t",
                          transport=transport)


def test_a_search_stops_at_the_page_cap():
    seen = []
    _client(seen).search_all("samples", {}, max_pages=10_000)
    assert len(seen) == eln_api.MAX_PAGES


def test_a_plan_listing_stops_at_the_page_cap():
    seen = []
    _client(seen).research_plans(3, max_pages=10_000)
    assert len(seen) == eln_api.MAX_PAGES


def test_a_smaller_ask_is_kept():
    seen = []
    _client(seen).search_all("samples", {}, max_pages=3)
    assert len(seen) == 3
