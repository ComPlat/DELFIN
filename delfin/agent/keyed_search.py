"""One reader for a keyed search engine's JSON answer.

The two keyed engines -- Google's Custom Search JSON API and Brave Search --
were written as two functions that differed in three literals each and were
otherwise the same: the fetch, the decode, the rejection of a link that is not
``http(s)``, the 300-character snippet cap, the ``index`` tag. The clone
census recorded them as a 151-normalised-node cluster
(``tests/fixtures/duplication_census.txt``); this module is the half they
share.

Nothing here knows a key beyond the header it is handed, and nothing here
logs: a hit list is built from a response that already succeeded, and the
secret never appears in it.
"""
from __future__ import annotations

import json


def first_field(item: dict, fields: tuple, index: int = 0) -> str:
    """The first of *fields* the engine filled in.

    The two APIs name the same three things differently -- ``link`` against
    ``url``, ``snippet`` against ``description`` -- so the caller passes its
    names in order rather than the shared code branching on the engine.
    """
    for field in fields:
        value = item.get(field)
        if value:
            return str(value)
    return ""


def hits_from_json(engine: str, body: bytes, *, rows_of: str,
                   link_fields: tuple, text_fields: tuple,
                   limit: int) -> list[dict]:
    """*body* (one engine's JSON answer) as the product's hit dicts.

    *rows_of* is a dotted path into the decoded answer (``"items"`` for
    Google, ``"web.results"`` for Brave); a missing or non-list value reads
    as no rows, so an engine answering with an error object found nothing and
    the caller's error path reports it. A row that is not an object is
    skipped, and a link that is not ``http(s)`` is dropped -- both were in
    each of the two copies of this code.
    """
    data = json.loads(body.decode("utf-8", errors="replace"))
    rows: object = data
    for step in rows_of.split("."):
        rows = rows.get(step) if isinstance(rows, dict) else None
    hits = []
    for item in rows if isinstance(rows, list) else []:
        if not isinstance(item, dict):
            continue
        link = first_field(item, link_fields)
        if link.startswith(("http://", "https://")):
            hits.append({"title": first_field(item, text_fields).strip(),
                         "url": link,
                         "snippet": first_field(item, text_fields, 1).strip()[:300],
                         "index": engine})
    return hits[:limit]


def json_hits(engine: str, url: str, timeout_s: int, fetch,
              *, rows_of: str, link_fields: tuple, text_fields: tuple,
              limit: int, headers: dict | None = None) -> list[dict]:
    """Fetch one keyed engine's answer and read it as the product's hits.

    *fetch* is the module's own ``_fetch_bytes``, passed in so this function
    issues the request through the same seam every other search here uses
    (the tests replace that one name). *headers* carries the engine's key
    where the engine wants it in a header rather than in the query.
    """
    if headers:
        body, _ctype = fetch(url, timeout_s, headers=headers)[:2]
    else:
        body, _ctype = fetch(url, timeout_s)[:2]
    return hits_from_json(engine, body, rows_of=rows_of,
                          link_fields=link_fields, text_fields=text_fields,
                          limit=limit)


__all__ = ["first_field", "hits_from_json", "json_hits"]
