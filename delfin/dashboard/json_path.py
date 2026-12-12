"""JSON-path splitting, in one place.

Both calculation browsers carried their own copy of this walker -- the
duplication census recorded them as a 164-node clone cluster
(``create_tab._json_split_path`` in ``tab_calculations_browser`` and in
``tab_remote_archive``). The two copies were the same function written twice,
so it lives here once and each browser calls it.

It is not a general JSONPath implementation: it splits a path on the dots that
are NOT inside a bracket expression, which is all the browsers' table columns
need (``a.b`` -> ``["a", "b"]``, ``a[0].c`` -> ``["a[0]", "c"]``,
``a['b.c'].d`` -> ``["a['b.c']", "d"]``).

Quoting rules, as the copies implemented them:

* a quote character opens a quoted run ONLY inside brackets -- outside one it
  is an ordinary character, because a key may legitimately contain an
  apostrophe;
* inside a quoted run a backslash escapes the next character, so a quoted
  ``"\\""`` does not close the run;
* a dot at bracket depth 0 ends the part, and the part is stripped; empty
  parts are dropped.
"""
from __future__ import annotations


def split_json_path(path) -> list:
    """Split *path* on the dots outside bracket expressions.

    ``a[0].c`` -> ``['a[0]', 'c']``. A part is stripped and empty parts are
    dropped, so a leading, trailing or doubled dot cannot produce an empty
    token a lookup would then have to special-case.
    """
    parts: list = []
    buf: list = []
    bracket_depth = 0
    quote = None
    escaped = False
    for ch in path:
        if quote is not None:
            buf.append(ch)
            if escaped:
                escaped = False
                continue
            if ch == "\\":
                escaped = True
            elif ch == quote:
                quote = None
            continue
        if ch in ("'", '"') and bracket_depth > 0:
            quote = ch
            buf.append(ch)
            continue
        if ch == "[":
            bracket_depth += 1
            buf.append(ch)
            continue
        if ch == "]":
            if bracket_depth > 0:
                bracket_depth -= 1
            buf.append(ch)
            continue
        if ch == "." and bracket_depth == 0:
            token = "".join(buf).strip()
            if token:
                parts.append(token)
            buf = []
            continue
        buf.append(ch)
    tail = "".join(buf).strip()
    if tail:
        parts.append(tail)
    return parts
