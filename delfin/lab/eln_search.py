"""Finding things in the notebook, and what is written beside them.

Input: an open :class:`delfin.lab.eln_api.Client` and a question in lab words.
Output: a plain dict, short enough for a model: at most :data:`MAX_ROWS` rows,
the total the server counted, and ``more`` when something was left out.

Everything here is a READ. A request goes through ``Client._send``, so the
route table (:mod:`delfin.lab.eln_routes`) decides before anything is sent;
:data:`ROUTES` are the rows this module needs on top of those it already has.

==============  ==============================================================
``exact``       samples whose molecule has the InChIKey of a SMILES
``substructure``  elements with a sample that contains the drawn structure
``similar``     the same by fingerprint (Tanimoto) above ``threshold``
``text``        one text in one field, or in ``any`` field
``filter``      conditions on fields ("yield text contains ...", ranges)
``list``        a collection's elements, newest change first, by date
``comments``    the comments on one element
``literature``  the references of one element or of a collection
==============  ==============================================================

Source: ComPlat/chemotion_ELN at 20e13f1 (2026-12-21), files named at each
request. Three facts of it shape the answers:

* ``POST /search/*`` answers one block per element type. A search for a
  structure finds SAMPLES; the other blocks hold what these samples belong to.
* A similarity search is ordered by molecular formula, not by similarity, and
  the answer carries no score (``structure_search.rb``).
* A filter the server does not allow is no HTTP error: the block is empty and
  says so in ``error``. Reading that as "nothing found" would be wrong.
"""

from __future__ import annotations

from datetime import datetime
from typing import Any, Optional

from . import eln_api
from .eln_routes import Route

_SOURCE = "@main 2026-12-21 20e13f1"

#: Rows for ``eln_routes.ELN_ROUTES``. Every one only reads (see the source
#: file named in the reason). ``POST /api/v1/search/*`` is already there.
ROUTES: tuple = (
    Route("GET", "/api/v1/samples", writes=False, source=_SOURCE,
          reason="the samples of one collection, by date (sample_api.rb)"),
    Route("GET", "/api/v1/reactions", writes=False, source=_SOURCE,
          reason="the reactions of one collection, by date (reaction_api.rb)"),
    Route("GET", "/api/v1/wellplates", writes=False, source=_SOURCE,
          reason="the wellplates of one collection (wellplate_api.rb)"),
    Route("GET", "/api/v1/screens", writes=False, source=_SOURCE,
          reason="the screens of one collection (screen_api.rb)"),
    Route("GET", "/api/v1/comments", writes=False, source=_SOURCE,
          reason="the comments on one element (comment_api.rb)"),
    Route("GET", "/api/v1/literatures", writes=False, source=_SOURCE,
          reason="the references of one element (literature_api.rb)"),
    Route("GET", "/api/v1/literatures/collection", writes=False,
          source=_SOURCE,
          reason="the references of one collection (literature_api.rb)"),
)

MODES = ("exact", "substructure", "similar", "text", "filter", "list",
         "comments", "literature")

#: Rows of one answer, and the most a call may ask for.
DEFAULT_ROWS = 20
MAX_ROWS = 50
#: Characters of one text in an answer.
MAX_TEXT = 400
#: Characters of a searched text; longer is a pasted document, not a search.
MAX_QUERY = 200
MAX_FILTERS = 10

ELEMENTS = ("samples", "reactions", "wellplates", "screens",
            "research_plans", "cell_lines", "device_descriptions",
            "sequence_based_macromolecule_samples")
LISTED = (*ELEMENTS[:5], "device_descriptions")

#: element -> field -> ``search_by_method`` (``search_api.rb``,
#: ``search_elements``). ``any`` is the server's word search over everything.
TEXT_FIELDS: dict = {
    "samples": {
        "any": "substring", "name": "sample_name",
        "short_label": "sample_short_label",
        "external_label": "sample_external_label", "formula": "sum_formula",
        "iupac_name": "iupac_name", "molecule_name": "molecule_name",
        "inchikey": "inchikey", "inchi": "inchistring",
        "smiles": "cano_smiles", "cas": "cas"},
    "reactions": {
        "any": "substring", "name": "reaction_name",
        "short_label": "reaction_short_label", "status": "reaction_status",
        "rinchi": "reaction_rinchi_string"},
    "wellplates": {"any": "substring", "name": "wellplate_name"},
    "screens": {"any": "substring", "name": "screen_name"},
    "cell_lines": {"any": "substring", "name": "cell_line_sample_name",
                   "material": "cell_line_material_name"},
    "device_descriptions": {
        "any": "substring", "name": "device_description_name",
        "short_label": "device_description_short_label",
        "serial_number": "device_description_serial_number"},
    "sequence_based_macromolecule_samples": {
        "any": "substring", "name": "sbmm_sample_name",
        "short_label": "sbmm_sample_short_label"},
}

#: How a condition is said -> the operator, per kind of field. An operator
#: that does not fit a column is an SQL error on the server, so the pairs are
#: fixed here (``conditions_for_advanced_search.rb``, ``MATCHES``).
_MATCH: dict = {
    "text": {"contains": "ILIKE", "not_contains": "NOT ILIKE", "is": "="},
    # The server adds "OR <the dataset's own field> ILIKE", which would turn
    # a negation or an equality into something else.
    "analysis": {"contains": "ILIKE"},
    "number": {"at_least": ">=", "at_most": "<=", "is": "="},
    "range": {"within": "="},
}


def _analysis(column: str) -> tuple:
    return "analysis", {"table": "containers", "column": column}, ""


#: element -> field -> (kind, the server's field, default unit). Columns from
#: ``API::WL_TABLES`` (``api.rb``) and the special cases of
#: ``conditions_for_advanced_search.rb``.
FILTER_FIELDS: dict = {
    "samples": {
        "name": ("text", {"column": "name"}, ""),
        "short_label": ("text", {"column": "short_label"}, ""),
        "external_label": ("text", {"column": "external_label"}, ""),
        "location": ("text", {"column": "location"}, ""),
        "description": ("text", {"column": "description"}, ""),
        "cas": ("text", {"column": "xref", "opt": "cas"}, ""),
        "purity": ("number", {"column": "purity"}, ""),
        "density": ("number", {"column": "density"}, ""),
        "amount": ("number", {"column": "target_amount_value"}, "g"),
        "melting_point": ("range", {"column": "melting_point"}, ""),
        "boiling_point": ("range", {"column": "boiling_point"}, ""),
        "analysis_name": _analysis("name"),
        "analysis_kind": _analysis("kind"),
        "analysis_text": _analysis("plain_text_content"),
    },
    "reactions": {
        "name": ("text", {"column": "name"}, ""),
        "short_label": ("text", {"column": "short_label"}, ""),
        "status": ("text", {"column": "status"}, ""),
        "conditions": ("text", {"column": "conditions"}, ""),
        "description": ("text", {"column": "plain_text_description"}, ""),
        "observation": ("text", {"column": "plain_text_observation"}, ""),
        "purification": ("text", {"column": "purification"}, ""),
        "type": ("text", {"column": "rxno"}, ""),
        "temperature": ("number", {"column": "temperature"}, "°C"),
        "duration": ("number", {"column": "duration"}, "Hour(s)"),
        "analysis_name": _analysis("name"),
        "analysis_kind": _analysis("kind"),
        "analysis_text": _analysis("plain_text_content"),
    },
    "research_plans": {
        "name": ("text", {"column": "name"}, ""),
        "text": ("text", {"column": "body", "opt": "ops"}, ""),
    },
    "wellplates": {
        "name": ("text", {"column": "name"}, ""),
        "short_label": ("text", {"column": "short_label"}, ""),
        "description": ("text", {"column": "plain_text_description"}, ""),
    },
    "screens": {
        "name": ("text", {"column": "name"}, ""),
        "collaborator": ("text", {"column": "collaborator"}, ""),
        "requirements": ("text", {"column": "requirements"}, ""),
        "conditions": ("text", {"column": "conditions"}, ""),
        "result": ("text", {"column": "result"}, ""),
        "description": ("text", {"column": "plain_text_description"}, ""),
    },
}

#: The units a filter may name; the server compares them as stored.
UNITS = {"amount": ("g", "l", "mol"), "temperature": ("°C", "°F", "K"),
         "duration": ("Second(s)", "Minute(s)", "Hour(s)", "Day(s)",
                      "Week(s)")}

_COMMENTED = {"samples": "Sample", "reactions": "Reaction",
              "screens": "Screen", "wellplates": "Wellplate",
              "research_plans": "ResearchPlan", "cell_lines": "CellLine",
              "device_descriptions": "DeviceDescription",
              "sequence_based_macromolecule_samples":
                  "SequenceBasedMacromoleculeSample"}


class AskError(ValueError):
    """A question this module cannot ask as given; nothing was sent."""


# ---------------------------------------------------------------------------
# Small shared pieces (:mod:`delfin.lab.eln_files` uses them too)
# ---------------------------------------------------------------------------

def cut(value: Any, limit: int = MAX_TEXT) -> str:
    """``value`` on one line; a shortened one says how long it was."""
    text = " ".join(str(value if value is not None else "").split())
    if len(text) <= limit:
        return text
    return f"{text[:limit]}… [cut, {len(text)} characters]"


def element_name(value: Any, allowed: tuple = ELEMENTS,
                 default: str = "samples") -> str:
    name = eln_api._element_name(str(value or "").strip() or default)
    if name not in allowed:
        raise AskError(f"element is one of {', '.join(allowed)}, "
                       f"not {cut(value, 40)!r}"
                       + (". eln_find lists the other kinds"
                          if allowed is LISTED else ""))
    return name


def whole(value: Any, what: str, low: int = 1,
          high: Optional[int] = None) -> int:
    """An integer in ``low..high``; "7.5", True and "" are refused."""
    try:
        if isinstance(value, bool) or int(value) != float(value):
            raise ValueError
        number = int(value)
    except (TypeError, ValueError, OverflowError):
        raise AskError(f"{what} is a whole number, not "
                       f"{cut(value, 40)!r}") from None
    if number < low or (high is not None and number > high):
        raise AskError(f"{what} is at least {low}"
                       + (f" and at most {high}" if high is not None else ""))
    return number


def _paging(args: dict) -> tuple:
    page, asked = (default if args.get(key) in (None, "")
                   else whole(args[key], key)
                   for key, default in (("page", 1),
                                        ("per_page", DEFAULT_ROWS)))
    return page, min(asked, MAX_ROWS)


def collection_of(client: "eln_api.Client", wanted: Any) -> dict:
    """``{"id", "label"}`` of the named collection, or of the account's 'All'."""
    if str(wanted or "").strip():
        row = eln_api.resolve_collection(client, str(wanted))
    else:
        own = client.collections().get("own") or []
        row = next((r for r in own if isinstance(r, dict)
                    and str(r.get("label") or "").lower() == "all"), None)
        if row is None:
            raise AskError("name a collection; this account lists no "
                           "collection 'All'")
    return {"id": row.get("id"), "label": row.get("label") or row.get("name")}


def shown_part(count: int, total: Optional[int], page: int,
               pages: Optional[int]) -> dict:
    """``count``/``total`` and, when there is more, how to get it."""
    out: dict = {"count": count, "total": total}
    if pages and pages > 1:
        out["page"], out["pages"] = page, pages
        if page < pages:
            out["more"] = (f"only page {page} of {pages} is shown; ask again "
                           f"with page={page + 1}, or narrow the search")
        elif not count:
            out["more"] = f"there are only {pages} pages"
    return out


def _row(element: str, row: dict) -> dict:
    """The fields that identify one element; empty ones are left out."""
    out = {"id": row.get("id"), "short_label": row.get("short_label"),
           "name": cut(row.get("name"), 120)}
    if element == "samples":
        mol = row.get("molecule") if isinstance(row.get("molecule"), dict) \
            else {}
        out.update(external_label=cut(row.get("external_label"), 80),
                   formula=row.get("sum_formula") or mol.get("sum_formular"),
                   iupac_name=cut(mol.get("iupac_name"), 120),
                   smiles=cut(mol.get("cano_smiles"), 200),
                   inchikey=mol.get("inchikey"))
    elif element == "reactions":
        out["status"] = row.get("status")
    out.update(created_at=row.get("created_at"),
               updated_at=row.get("updated_at"))
    if row.get("is_restricted"):
        out["partly_visible"] = True
    return {k: v for k, v in out.items() if v not in (None, "")}


# ---------------------------------------------------------------------------
# The searches: POST /api/v1/search/{all,structure,advanced}
# ---------------------------------------------------------------------------

def _date(value: Any, what: str) -> int:
    """Unix seconds of that day's local midnight, as the web page sends it."""
    try:
        return int(datetime.strptime(str(value).strip(),
                                     "%Y-%m-%d").timestamp())
    except (ValueError, OverflowError, OSError):
        raise AskError(f"{what} is a day like 2026-01-31, not "
                       f"{cut(value, 40)!r}") from None


def _dates(args: dict) -> dict:
    """``from_date``/``to_date``/``filter_created_at``. ``to`` covers its day."""
    given = {k: args[k] for k in ("created_from", "created_to",
                                  "changed_from", "changed_to")
             if args.get(k) not in (None, "")}
    if not given:
        return {}
    created = any(k.startswith("created") for k in given)
    if created and any(k.startswith("changed") for k in given):
        raise AskError("give created_* or changed_* days, not both: the "
                       "server filters by one of them")
    out: dict = {"filter_created_at": created}
    for key, value in given.items():
        out["from_date" if key.endswith("from") else "to_date"] = \
            _date(value, key)
    if out.get("from_date", 0) > out.get("to_date", float("inf")):
        raise AskError("the first day is after the last day")
    return out


def _ask(client: "eln_api.Client", route: str, element: str, selection: dict,
         collection: dict, args: dict) -> tuple:
    """One search request; ``(rows, block, all blocks, page)``."""
    page, per_page = _paging(args)
    filters = _dates(args)
    if args.get("product_only"):
        filters["product_only"] = True
    if filters:
        selection = {**selection, "list_filter_params": filters}
    # `requires :collection_id, type: String`; `molecule_sort` stays off
    # because it pages by molecule, and a page then holds any number of rows.
    body = {"selection": selection, "collection_id": str(collection["id"]),
            "page": page, "per_page": per_page, "molecule_sort": False}
    answer = client._send("POST", f"/api/v1/search/{route}", body=body).body
    if not isinstance(answer, dict):
        raise eln_api.ClientError(
            f"the search was answered with "
            f"{type(answer).__name__ if answer is not None else 'nothing'} "
            "instead of a result", route=f"POST /api/v1/search/{route}")
    blocks = {k: v for k, v in answer.items() if isinstance(v, dict)}
    refused = next((str(b["error"]) for b in blocks.values()
                    if b.get("error")), "")
    if refused:
        raise eln_api.ClientError(f"the server refused this search: "
                                  f"{cut(refused)}",
                                  route=f"POST /api/v1/search/{route}")
    block = blocks.get(element) or {}
    rows = [r for r in block.get("elements") or [] if isinstance(r, dict)]
    return rows, block, blocks, page


def _answer(element: str, mode: str, collection: dict, rows: list,
            block: dict, blocks: dict, page: int) -> dict:
    out = {"mode": mode, "element": element, "collection": collection,
           "rows": [_row(element, r) for r in rows[:MAX_ROWS]],
           **shown_part(min(len(rows), MAX_ROWS),
                        eln_api._as_int(block.get("totalElements")), page,
                        eln_api._as_int(block.get("pages")))}
    beside = {name: eln_api._as_int(other.get("totalElements"))
              for name, other in blocks.items() if name != element}
    beside = {k: v for k, v in beside.items() if v}
    if beside:
        out["also_found"] = beside
        out["also_found_note"] = ("counts of other elements this search "
                                  "matched or that belong to the matches; "
                                  "ask with that element to see them")
    if not rows and "more" not in out:
        out["note"] = ("nothing found in this collection; elements this "
                       "account may not read are not mentioned")
    return out


def _structure(client: "eln_api.Client", mode: str, args: dict) -> dict:
    from . import eln_work

    element = element_name(args.get("element"), LISTED)
    if not str(args.get("smiles") or "").strip():
        raise AskError(f"{mode} needs a smiles")
    try:
        drawn = eln_work.structure(args.get("smiles"))
    except eln_work.WorkError as exc:
        raise AskError(str(exc)) from None
    collection = collection_of(client, args.get("collection"))
    selection = {"elementType": "structure", "search_by_method": "structure",
                 "structure_search": True, "molfile": drawn["molfile"],
                 "search_type": "sub"}
    threshold = None
    if mode == "similar":
        try:
            given = args.get("threshold")
            threshold = 0.7 if given in (None, "") else float(given)
        except (TypeError, ValueError):
            threshold = -1.0
        # The server divides by it (fingerprint.rb, search_similar).
        if not 0.1 <= threshold <= 1.0:
            raise AskError("threshold is a number from 0.1 to 1")
        selection.update(search_type="similar", tanimoto_threshold=threshold)
    out = _answer(element, mode, collection,
                  *_ask(client, "structure", element, selection, collection,
                        args))
    out["query"] = {"smiles": drawn["smiles"], "formula": drawn["formula"]}
    if threshold is not None:
        out["query"]["threshold"] = threshold
        out["order"] = ("by molecular formula; the server gives no "
                        "similarity value per row")
    if element != "samples":
        out["meaning"] = (f"{element} that contain a sample with a matching "
                          "structure")
    return out


def _exact(client: "eln_api.Client", args: dict) -> dict:
    """Samples of exactly this molecule.

    The server has no exact structure search. Its InChIKey search is a word
    search, so each candidate's own key is compared here.
    """
    from . import scheme_check

    element_name(args.get("element"), ("samples",))
    key = str(args.get("inchikey") or "").strip().upper()
    if not key:
        entry = scheme_check._species(str(args.get("smiles") or ""))
        key = str(entry.get("inchikey") or "")
        if not entry.get("ok") or not key:
            raise AskError("exact needs a smiles or an inchikey: "
                           f"{entry.get('error') or 'no InChIKey from it'}")
    collection = collection_of(client, args.get("collection"))
    selection = {"elementType": "samples", "search_by_method": "inchikey",
                 "name": key}
    rows, block, _blocks, page = _ask(client, "samples", "samples", selection,
                                      collection, args)
    same, unknown = [], 0
    for row in rows:
        mol = row.get("molecule")
        got = str(mol.get("inchikey") or "") if isinstance(mol, dict) else ""
        if got.upper() == key:
            same.append(row)
        elif not got or "*" in got:
            unknown += 1
    out = _answer("samples", "exact", collection, same, block, {}, page)
    out["query"] = {"inchikey": key}
    out["candidates"] = out.pop("total")
    if unknown:
        out["not_comparable"] = unknown
        out["note"] = (f"{unknown} candidates show no structure to this "
                       "account, so they may or may not be this molecule")
    return out


def _text(client: "eln_api.Client", args: dict) -> dict:
    element = element_name(args.get("element"))
    fields = TEXT_FIELDS.get(element)
    if fields is None:
        raise AskError("the server's text search does not cover research "
                       "plans; use mode=filter with the field name or text")
    text = " ".join(str(args.get("text") or "").split())
    if not text or len(text) > MAX_QUERY:
        raise AskError(f"text is 1 to {MAX_QUERY} characters")
    field = str(args.get("field") or "any").strip().lower()
    if field not in fields:
        raise AskError(f"field for {element} is one of {', '.join(fields)}")
    collection = collection_of(client, args.get("collection"))
    selection = {"elementType": "all", "search_by_method": fields[field],
                 "name": text}
    out = _answer(element, "text", collection,
                  *_ask(client, "all", element, selection, collection, args))
    out["query"] = {"text": text, "field": field}
    if field == "any":
        out["match"] = ("a loose word search over all fields: look at the "
                        "rows before calling one a match")
    return out


def _condition(element: str, given: Any, link: str) -> tuple:
    """One filter as ``advanced_params`` wants it, and in words."""
    if not isinstance(given, dict):
        raise AskError("a filter is {field, is, value}")
    extra = sorted(set(given) - {"field", "is", "value", "unit"})
    if extra:
        raise AskError(f"a filter has no {', '.join(map(str, extra))}")
    fields = FILTER_FIELDS[element]
    name = str(given.get("field") or "").strip().lower()
    if name not in fields:
        raise AskError(f"filter field for {element} is one of "
                       f"{', '.join(fields)}")
    kind, column, unit = fields[name]
    how = str(given.get("is") or next(iter(_MATCH[kind]))).strip().lower()
    if how not in _MATCH[kind]:
        raise AskError(f"{name} can be: {', '.join(_MATCH[kind])}")
    value = given.get("value")
    if kind == "range":
        ends = value if isinstance(value, (list, tuple)) else [value, value]
        if len(ends) != 2:
            raise AskError(f"{name} is one number or [lower, upper], in °C")
        low, high = (_float(v, name) for v in ends)
        if low > high:
            raise AskError(f"{name}: {low:g} is above {high:g}")
        # Split at blanks on the server, so a minus sign stays with its number.
        value = f"{low} - {high}"
    elif kind == "number":
        value = repr(_float(value, name))
    else:
        value = " ".join(str(value if value is not None else "").split())
        if not value or len(value) > MAX_QUERY:
            raise AskError(f"{name}: the value is 1 to {MAX_QUERY} characters")
    if name in UNITS:
        unit = str(given.get("unit") or unit)
        if unit not in UNITS[name]:
            raise AskError(f"unit of {name} is one of "
                           f"{', '.join(UNITS[name])}")
    elif given.get("unit"):
        raise AskError(f"{name} takes no unit")
    param = {"link": link, "match": _MATCH[kind][how], "table": element,
             "element_id": 0, "value": value, "unit": unit,
             "field": {"table": element, "label": name, **column},
             "sub_values": [], "available_options": []}
    return param, f"{name} {how.replace('_', ' ')} {value} {unit}".strip()


def _float(value: Any, what: str) -> float:
    try:
        number = float(value)
        if isinstance(value, bool) or number - number != 0:
            raise ValueError
    except (TypeError, ValueError):
        raise AskError(f"{what} is a number, not {cut(value, 40)!r}") from None
    return number


def _filter(client: "eln_api.Client", args: dict) -> dict:
    element = element_name(args.get("element"), tuple(FILTER_FIELDS))
    given = args.get("filters")
    given = [given] if isinstance(given, dict) else given
    if not isinstance(given, list) or not 1 <= len(given) <= MAX_FILTERS:
        raise AskError(f"filters is a list of 1 to {MAX_FILTERS} conditions "
                       "{field, is, value}; to see what changed when, use "
                       "mode=list")
    combine = str(args.get("combine") or "and").strip().lower()
    if combine not in ("and", "or"):
        raise AskError("combine is and, or or")
    params, words = [], []
    for item in given:
        param, said = _condition(element, item,
                                 combine.upper() if params else "")
        params.append(param)
        words.append(said)
    collection = collection_of(client, args.get("collection"))
    selection = {"elementType": "advanced", "search_by_method": "advanced",
                 "advanced_params": params}
    out = _answer(element, "filter", collection,
                  *_ask(client, "advanced", element, selection, collection,
                        args))
    out["query"] = f" {combine} ".join(words)
    return out


def _list(client: "eln_api.Client", args: dict) -> dict:
    """``GET /api/v1/<element>?collection_id=``, which takes the dates."""
    element = element_name(args.get("element"), LISTED)
    page, per_page = _paging(args)
    query: dict = _dates(args)
    if query:
        query["filter_created_at"] = str(query["filter_created_at"]).lower()
    if args.get("product_only"):
        if element != "samples":
            raise AskError("product_only is about samples")
        query["product_only"] = "true"
    if element == "reactions":
        query["sort_column"] = "updated_at"
    collection = collection_of(client, args.get("collection"))
    answer = client._send("GET", f"/api/v1/{element}", query={
        "collection_id": collection["id"], "page": page,
        "per_page": per_page, **query})
    body = answer.body if isinstance(answer.body, dict) else {}
    rows = [r for r in body.get(element) or [] if isinstance(r, dict)]
    total = answer.total
    pages = answer.total_pages
    if pages is None and total is not None:
        pages = -(-total // per_page)
    out = {"mode": "list", "element": element, "collection": collection,
           "rows": [_row(element, r) for r in rows[:per_page]],
           **shown_part(min(len(rows), per_page), total, page, pages)}
    if total is None and len(rows) >= per_page:
        out["more"] = ("the server gave no total; there may be more on "
                       f"page={page + 1}")
    return out


# ---------------------------------------------------------------------------
# Comments and references
# ---------------------------------------------------------------------------

def _slice(rows: list, args: dict) -> tuple:
    """A page of a list the server sends whole; ``(rows, what is shown)``."""
    page, per_page = _paging(args)
    part = rows[(page - 1) * per_page:page * per_page]
    return part, shown_part(len(part), len(rows), page,
                            -(-len(rows) // per_page))


def _comments(client: "eln_api.Client", args: dict) -> dict:
    element = element_name(args.get("element"))
    number = whole(args.get("id"), "id")
    body = client._send("GET", "/api/v1/comments", query={
        "commentable_id": number,
        "commentable_type": _COMMENTED[element]}).body
    rows = [r for r in (body.get("comments") if isinstance(body, dict)
                        else None) or [] if isinstance(r, dict)]
    part, shown = _slice(rows, args)
    return {"mode": "comments", "element": element, "id": number,
            "rows": [{"id": r.get("id"), "section": r.get("section"),
                      "status": r.get("status"), "by": r.get("submitter"),
                      "text": cut(r.get("content")),
                      "created_at": r.get("created_at")} for r in part],
            **shown}


def _reference(row: dict) -> dict:
    refs = row.get("refs") if isinstance(row.get("refs"), dict) else {}
    out = {"id": row.get("id"), "title": cut(row.get("title"), 200),
           "doi": row.get("doi"), "url": cut(row.get("url"), 200),
           "isbn": row.get("isbn"), "kind": row.get("litype"),
           "used_by": row.get("count")}
    if not out["title"]:
        out["citation"] = cut(refs.get("bibliography") or refs.get("bibtex"))
    return {k: v for k, v in out.items() if v not in (None, "")}


def _literature(client: "eln_api.Client", args: dict) -> dict:
    if args.get("id") not in (None, ""):
        element = element_name(args.get("element"))
        number = whole(args.get("id"), "id")
        body = client._send("GET", "/api/v1/literatures", query={
            "element_id": number, "element_type": element[:-1]}).body
        rows = body.get("literatures") if isinstance(body, dict) else None
        about = {"element": element, "id": number}
        rows = [_reference(r) for r in rows or [] if isinstance(r, dict)]
    else:
        collection = collection_of(client, args.get("collection"))
        body = client._send("GET", "/api/v1/literatures/collection",
                            query={"id": collection["id"]}).body
        body = body if isinstance(body, dict) else {}
        about = {"collection": collection}
        rows = [{**_reference(r), "cited_in": where}
                for key, where in (("collectionRefs", "the collection"),
                                   ("sampleRefs", "samples"),
                                   ("reactionRefs", "reactions"),
                                   ("researchPlanRefs", "research plans"))
                for r in body.get(key) or [] if isinstance(r, dict)]
    part, shown = _slice(rows, args)
    return {"mode": "literature", **about, "rows": part, **shown}


#: What :func:`run` accepts, as a tool schema.
PARAMETERS: dict = {
    "type": "object",
    "properties": {
        "mode": {"type": "string", "enum": list(MODES)},
        "element": {"type": "string", "enum": list(ELEMENTS),
                    "description": "what to return; default samples"},
        "collection": {"type": "string",
                       "description": "name or id; default 'All'"},
        "id": {"type": "integer",
               "description": "comments, literature: the element's id"},
        "smiles": {"type": "string"},
        "inchikey": {"type": "string", "description": "exact only"},
        "threshold": {"type": "number",
                      "description": "similar: 0.1 to 1, default 0.7"},
        "text": {"type": "string"},
        "field": {"type": "string",
                  "description": "text: any (default), name, short_label, "
                                 "formula, cas, iupac_name, status, ..."},
        "filters": {"type": "array", "items": {
            "type": "object",
            "properties": {
                "field": {"type": "string"},
                "is": {"type": "string", "enum": sorted(
                    {how for hows in _MATCH.values() for how in hows})},
                "value": {}, "unit": {"type": "string"}},
            "required": ["field", "value"]}},
        "combine": {"type": "string", "enum": ["and", "or"]},
        "created_from": {"type": "string", "description": "YYYY-MM-DD"},
        "created_to": {"type": "string"},
        "changed_from": {"type": "string"},
        "changed_to": {"type": "string"},
        "product_only": {"type": "boolean",
                         "description": "only samples that are products"},
        "page": {"type": "integer"},
        "per_page": {"type": "integer",
                     "description": f"at most {MAX_ROWS}"},
    },
    "required": ["mode"],
}


def run(client: "eln_api.Client", args: dict) -> dict:
    """Answer one question. A question that makes no sense is refused here
    (``refused_input``, nothing sent); a server's refusal is raised as
    :class:`delfin.lab.eln_api.ClientError`, as every ELN read does."""
    args = dict(args or {})
    mode = str(args.get("mode") or "").strip().lower()
    try:
        unknown = sorted(set(args) - set(PARAMETERS["properties"]))
        if unknown:
            raise AskError(f"unknown: {', '.join(map(str, unknown))}")
        # Before the first request, which looks the collection up.
        _paging(args), _dates(args)
        if mode in ("substructure", "similar"):
            return _structure(client, mode, args)
        ask = {"exact": _exact, "text": _text, "filter": _filter,
               "list": _list, "comments": _comments,
               "literature": _literature}.get(mode)
        if ask is None:
            raise AskError(f"mode is one of {', '.join(MODES)}")
        return ask(client, args)
    except AskError as exc:
        return {"error": f"{exc}. Nothing was sent.", "code": "refused_input"}
