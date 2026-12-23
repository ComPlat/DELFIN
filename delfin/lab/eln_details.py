"""Three changes to one notebook element that :mod:`eln_work` does not make.

==========================  ==================================================
``edit_research_plan``      changes a text, a table cell or a row INSIDE a
                            research plan, or puts a block between two others
``add_variations``          rows of a reaction's "Variations" table: the same
                            reaction under other conditions, or a result added
                            to a row that is there
``add_literature``          one literature reference on a sample, reaction or
                            research plan
==========================  ==================================================

Input and output are those of :mod:`eln_work`: fields in lab words go in, a
:class:`eln_work.Plan` comes out, and :func:`submit` files it for a person or
sends it once with their approval.

Request shapes, read from ComPlat/chemotion_ELN ``main`` at commit 20e13f16
(2026-12-21):

* ``app/api/chemotion/research_plan_api.rb``: ``PUT /research_plans/:id``
  replaces the whole ``body``, so every block that is not edited is sent back
  as it was read.
* ``app/api/chemotion/reaction_api.rb``: variations have no route of their
  own. ``PUT /reactions/:id`` takes ``variations`` (an array of rows) and
  replaces all of them; ``materials`` is required there, and a material left
  out is destroyed. ``app/api/entities/reaction_variation_entity.rb`` gives
  the row; ``app/models/reaction.rb`` (``transform_variations``) gives a row
  without a uuid one.
* ``app/api/chemotion/literature_api.rb``: ``POST /literatures`` with
  ``element_type``, ``element_id`` and ``ref``. The same reference on the
  same element is stored once however often it is sent.

A row's numbers follow the notebook's own table
(``variationsTab/ReactionVariationsMaterials.js`` and ``...Utils.js``): grams,
litres, moles, °C and seconds, equivalents against the reference material.

THE SHAPE GATE. :func:`eln_write._unverified` lets a shape pass that
``eln_api.UNVERIFIED`` does not name. :func:`gate` does not: a shape without a
capture is refused whether or not it is registered.
"""

from __future__ import annotations

import copy
import re
from typing import Any

from . import eln_api, eln_probe, eln_write
from .eln_routes import Route
from .eln_work import (
    Plan, Step, WorkError, _amount_text, _blocks, _DURATION, _facts,
    _ids, _known, _label, _load, _moles, _number, _plain, _PLURAL, _same_root,
    _shown, amount, submit as _submit_plan, update_reaction)

ACTIONS = ("edit_research_plan", "add_variations", "add_literature")

#: What ``eln_api.UNVERIFIED`` has to name once the probe captures them.
SHAPES = {
    "reaction.variations": "PUT /reactions/:id with variations, which "
                           "replaces every row of the table",
    "literature.add": "POST /literatures with a reference for one element",
}

#: What ``eln_routes.ELN_ROUTES`` has to hold before these can be sent.
ROUTES = (
    Route("GET", "/api/v1/literatures", writes=False,
          reason="the references of one element (element_type and element_id "
                 "in the query)", source="@20e13f16 2026-12-21"),
    Route("POST", "/api/v1/literatures", writes=True,
          reason="adds a literature reference to one element",
          source="@20e13f16 2026-12-21"),
)


def gate(step: Step) -> str:
    """Why ``step`` may not be sent yet, or "" when a capture covers it."""
    if step.shape in eln_api.UNVERIFIED:
        return eln_write._unverified(step.shape, body=step.body)
    got = eln_probe.verified(step.shape)
    if got is None:
        return (f"{step.shape}: no capture of this request was ever taken "
                f"({SHAPES.get(step.shape, 'unknown shape')}). A person runs "
                "`delfin-agent eln probe --capture DIR --test-instance` "
                "against a test instance first.")
    unseen = sorted(set(step.body) - set(got["request_keys"]))
    if unseen:
        return (f"{step.shape}: the request would carry {', '.join(unseen)}, "
                "which the capture never sent.")
    return ""


def _point(value: Any) -> Any:
    """A decimal comma as a point, where it can only be one."""
    if isinstance(value, list):
        return [_point(v) for v in value]
    if isinstance(value, dict):
        return {k: _point(v) for k, v in value.items()}
    if not isinstance(value, str):
        return value
    return re.sub(r"(?<![\d.,])(0,\d+|\d+,(?:\d{1,2}|\d{4,}))(?![\d.,])",
                  lambda m: m.group(1).replace(",", "."), value)


def _labels(row: dict) -> list:
    """The labels on an element, to send back with every update.

    ``update_element_labels`` (``user_label_helpers.rb``) sets them to what
    the request carries, so an update that leaves them out takes them off.
    """
    return list(row.get("user_labels") or [])


# ---------------------------------------------------------------------------
# Inside a research plan
# ---------------------------------------------------------------------------

_EDIT_KEYS = {"block", "find", "replace", "cell", "value", "add_rows",
              "after", "before", "text", "table", "link_samples",
              "link_reactions"}


def edit_research_plan(client: Any, element_id: int, fields: dict) -> Plan:
    """Edits at named places; every other block goes back as it was read."""
    _known(fields, {"edits"}, "edit_research_plan")
    edits = fields.get("edits")
    if isinstance(edits, dict):
        edits = [edits]
    if not isinstance(edits, list) or not edits:
        raise WorkError("edits is a list of changes; each names a block by "
                        "its id from eln_read")
    row = _load(client, "research_plan", element_id)
    old = row.get("body")
    if not isinstance(old, list) or not all(
            isinstance(b, dict) and b.get("id") for b in old):
        raise WorkError("the notebook answered no body with block ids for "
                        "this plan, so nothing in it can be addressed")
    body = copy.deepcopy(old)
    lines: list = []
    for number, edit in enumerate(edits):
        if not isinstance(edit, dict):
            raise WorkError("an edit is an object")
        _known(edit, _EDIT_KEYS, "an edit")
        if "block" in edit:
            lines.append(_edit_block(body, edit))
        elif ("after" in edit) != ("before" in edit):
            lines += _insert(body, edit, f"{element_id}:{number}")
        else:
            raise WorkError("an edit names the block it changes (block), or "
                            "the one a new block goes after or before")
    if body == old:
        raise WorkError("the plan says this already; nothing to change")
    request = {"body": body, "container": _same_root(
        row, f"research plan {element_id}")}
    if _labels(row):
        # Refused by the gate until the capture of this shape sends them.
        request["user_labels"] = _labels(row)
    return Plan("edit_research_plan", "research_plan", _label(row),
                [Step("PUT", f"/api/v1/research_plans/{element_id}",
                      request, "research_plan.update")],
                [f"edit research plan {_label(row)!r} (id {element_id}); the "
                 "rest of its text stays"] + lines,
                element_id=element_id, expect={"blocks": len(body)})


def _at(body: list, wanted: Any) -> int:
    for index, block in enumerate(body):
        if str(block["id"]) == str(wanted):
            return index
    raise WorkError(f"no block {wanted!r} in this plan; its blocks are "
                    + "; ".join(f"{b['id']} ({_block_text(b)})" for b in body))


def _block_text(block: dict) -> str:
    kind, value = block.get("type"), block.get("value")
    if kind == "richtext":
        return _shown(_plain(value) or "empty text", 40)
    if kind == "table" and isinstance(value, dict):
        return "table " + _shown(", ".join(
            str(c.get("headerName")) for c in value.get("columns") or []
            if isinstance(c, dict)), 40)
    return str(kind)


def _insert(body: list, edit: dict, seed: str) -> list:
    place = "after" if "after" in edit else "before"
    index = _at(body, edit[place])
    said = _block_text(body[index])
    new, lines = _blocks({k: v for k, v in edit.items() if k != place}, seed)
    if not new:
        raise WorkError("a new block needs text, a table or a link")
    body[index + (place == "after"):index + (place == "after")] = new
    return [f"new {place} the block {said!r}: {line}" for line in lines]


def _edit_block(body: list, edit: dict) -> str:
    block = body[_at(body, edit["block"])]
    value = block.get("value")
    if "find" in edit:
        if block.get("type") != "richtext" or not isinstance(value, dict):
            raise WorkError("find and replace work in a text block")
        return _replace(value, str(edit["find"]), edit.get("replace"))
    if block.get("type") != "table" or not isinstance(value, dict):
        raise WorkError("a text block is changed with find and replace, a "
                        "table with cell and value or with add_rows")
    if "cell" in edit:
        return _set_cell(value, edit["cell"], edit.get("value"))
    rows = edit.get("add_rows")
    columns = _columns(value)
    if not (isinstance(rows, list) and rows and all(
            isinstance(r, list) and len(r) == len(columns) for r in rows)):
        raise WorkError("add_rows is a list of rows with one value for each "
                        "column: " + ", ".join(h for h, _ in columns))
    value["rows"] = list(value.get("rows") or []) + [
        {key: "" if cell is None else str(cell)
         for (_, key), cell in zip(columns, row)} for row in rows]
    return f"{len(rows)} new rows in the table: " + "; ".join(
        _shown(", ".join("" if c is None else str(c) for c in row))
        for row in rows)


def _replace(value: dict, old: str, new: Any) -> str:
    """Replace one passage; the formatting of the rest is kept.

    An embedded picture counts as one character that no search text matches,
    so a passage never reaches across it.
    """
    if not old:
        raise WorkError("find is the passage as it stands in the plan")
    if not isinstance(new, str) or not new.strip():
        raise WorkError("replace is the new wording; taking text out without "
                        "a new one is done in the notebook itself")
    ops = value.get("ops")
    if not isinstance(ops, list):
        raise WorkError("this text block is in a form this tool cannot edit")
    parts = [op["insert"] if isinstance(op, dict)
             and isinstance(op.get("insert"), str) else "\0" for op in ops]
    text = "".join(parts)
    count = text.count(old)
    if count != 1:
        raise WorkError(f"{_shown(old)!r} is in the text {count} times; give "
                        "a passage that is there exactly once")
    start, out, seen = text.index(old), [], 0
    end = start + len(old)
    for op, part in zip(ops, parts):
        low, high = seen, seen + len(part)
        seen = high
        if high <= start or low >= end:
            out.append(op)
            continue
        kept = part[:max(0, start - low)]
        if low <= start:
            kept += new
        kept += part[end - low:] if high > end else ""
        if kept:
            out.append({**op, "insert": kept})
    value["ops"] = out
    return f"text: {_shown(old)!r} becomes {_shown(new)!r}"


def _columns(value: dict) -> list:
    """``(heading, key in a row)`` of each column."""
    return [(str(c.get("headerName") or c["field"]), c["field"])
            for c in value.get("columns") or []
            if isinstance(c, dict) and c.get("field")]


def _set_cell(value: dict, cell: Any, new: Any) -> str:
    if not isinstance(cell, dict) or new is None:
        raise WorkError('a cell is {"row": 1, "column": "Yield"} with its '
                        "new value; rows count from 1")
    _known(cell, {"row", "column"}, "a cell")
    rows, columns = value.get("rows") or [], _columns(value)
    hits = [c for c in columns if str(cell.get("column")) in c]
    if len(hits) != 1:
        raise WorkError(f"column {cell.get('column')!r} fits {len(hits)} "
                        "columns; the table has "
                        + ", ".join(h for h, _ in columns))
    row = _number(cell.get("row"), "row")
    if row != int(row) or not 1 <= row <= len(rows):
        raise WorkError(f"the table has {len(rows)} rows, counted from 1")
    heading, key = hits[0]
    target = rows[int(row) - 1]
    before = str(target.get(key) or "")
    target[key] = str(new)
    return (f"table row {int(row)}, {heading}: "
            f"{_shown(before) or 'empty'} becomes {_shown(new)}")


# ---------------------------------------------------------------------------
# Reaction variations
# ---------------------------------------------------------------------------

#: The groups of a row -> the reaction's own names.
_GROUP = {"startingMaterials": "starting_materials", "reactants": "reactants",
          "products": "products", "solvents": "solvents"}
_ENTRIES = {
    "startingMaterials": (("mass", "g"), ("amount", "mol"), ("volume", "l"),
                          ("equivalent", None), ("concentration", "mol/l")),
    "products": (("mass", "g"), ("amount", "mol"), ("volume", "l"),
                 ("yield", "%")),
    "solvents": (("volume", "l"),),
}
_ENTRIES["reactants"] = _ENTRIES["startingMaterials"]
_VARIATION_FIELDS = {"variation", "temperature", "duration", "notes",
                     "materials"}
_SECONDS = {"Second(s)": 1, "Minute(s)": 60, "Hour(s)": 3600,
            "Day(s)": 86400, "Week(s)": 604800}


class _Once:
    """A client that answers one element from the read that was just made."""

    def __init__(self, client: Any, row: dict) -> None:
        self._client, self._row = client, row

    def element(self, _element: str, _element_id: Any) -> dict:
        return copy.deepcopy(self._row)

    def __getattr__(self, name: str) -> Any:
        return getattr(self._client, name)


def add_variations(client: Any, element_id: int, fields: dict) -> Plan:
    """New rows, or results in a row that is there; all others stay."""
    _known(fields, {"variations"}, "add_variations")
    wanted = fields.get("variations")
    if isinstance(wanted, dict):
        wanted = [wanted]
    if not isinstance(wanted, list) or not wanted:
        raise WorkError("variations is a list of runs, each with what differs "
                        "from the reaction: temperature, duration, materials, "
                        "notes")
    row = _load(client, "reaction", element_id)
    present = row.get("variations")
    if not isinstance(present, list) or not all(
            isinstance(v, dict) and v.get("uuid") for v in present):
        raise WorkError("the notebook answered no list of variations for "
                        "this reaction; an update without them would drop "
                        "the ones it has")
    # The materials go back exactly as an ordinary update sends them, with
    # its refusals (gas phase, polymers, a reaction seen only in part).
    base = update_reaction(_Once(client, row), element_id,
                           {"name": str(row.get("name") or "-")})
    body = {k: v for k, v in base.steps[0].body.items() if k != "name"}
    materials = {str(m["id"]): (group, m) for group, name in _GROUP.items()
                 for m in row.get(name) or []}
    rows, lines = copy.deepcopy(present), []
    for item in wanted:
        if not isinstance(item, dict):
            raise WorkError("a variation is an object")
        _known(item, _VARIATION_FIELDS, "a variation")
        item = {k: v if k == "notes" else _point(v) for k, v in item.items()}
        if item.get("variation") is not None:
            target = next((r for r in rows
                           if str(r.get("id")) == str(item["variation"])),
                          None)
            if target is None:
                raise WorkError(
                    f"no variation {item['variation']!r}; there are "
                    + (", ".join(str(r.get("id")) for r in rows) or "none"))
            said = _fill(target, item, materials)
            title = f"variation {target['id']}"
        else:
            target = _new_row(rows, materials)
            said = _fill(target, item, materials)
            rows.append(target)
            title = f"new variation {target['id']}"
        if not said:
            raise WorkError(f"{title}: say what differs in this run")
        lines.append(f"{title}: " + "; ".join(said))
        lines += _not_displayed(rows, item, title)
    lines.append("everything else in a new row is as in the reaction; an "
                 "isolated amount that was not given stays empty")
    return Plan("add_variations", "reaction", _label(row),
                [Step("PUT", f"/api/v1/reactions/{element_id}",
                      {**body, "variations": rows,
                       "user_labels": _labels(row)}, "reaction.variations")],
                [f"variations of reaction {_label(row)!r} (id {element_id}); "
                 + (f"its {len(present)} rows stay, and so do its materials"
                    if present else "it has none yet; its materials stay")]
                + lines,
                element_id=element_id,
                expect={"materials": base.expect["materials"]})


def _new_row(rows: list, materials: dict) -> dict:
    """A row with the reaction's own amounts and no result."""
    out: dict = {"id": max([int(r.get("id") or 0) for r in rows], default=0)
                 + 1,
                 "properties": {k: {"value": None, "unit": u} for k, u in
                                (("temperature", "°C"),
                                 ("duration", "Second(s)"))},
                 "metadata": {"notes": ""}, "segments": {},
                 **{group: {} for group in _GROUP}}
    if rows:
        # The notebook takes the columns of the table from its first row, and
        # a row without one of them cannot be shown.
        first = rows[0]
        if "analyses" in (first.get("metadata") or {}):
            out["metadata"]["analyses"] = []
        if "group" in (first.get("metadata") or {}):
            out["metadata"]["group"] = {"group": 1, "subgroup": 1}
        out["segments"] = {
            name: {field: {**cell, "value": None} if isinstance(cell, dict)
                   else cell for field, cell in (segment or {}).items()}
            for name, segment in (first.get("segments") or {}).items()}
    for key, (group, material) in materials.items():
        out[group][key] = _cell(group, material)
        value, unit = (material.get(f"target_amount_{w}")
                       for w in ("value", "unit"))
        if group != "products" and value is not None and unit:
            _set_amount(out[group][key], float(value), unit)
    _derive(out)
    return out


def _cell(group: str, material: dict) -> dict:
    """One material of a row, empty, with the facts its numbers rest on."""
    molecule = material.get("molecule")
    molecule = molecule if isinstance(molecule, dict) else {}
    facts = _facts(material)
    return {**{name: {"value": None, "unit": unit}
               for name, unit in _ENTRIES[group]},
            "aux": {"coefficient": material.get("coefficient"),
                    "isReference": material.get("reference") is True,
                    "loading": None, "purity": facts["purity"],
                    "density": facts["density"],
                    "molarity": facts["molarity"],
                    "molecularWeight": facts["weight"],
                    "sumFormula": molecule.get("sum_formular"),
                    "gasType": "off", "vesselVolume": None,
                    "materialType": group}}


def _set_amount(cell: dict, value: float, unit: str) -> None:
    """One amount in g, l or mol, and the two others where they follow."""
    aux = cell["aux"]
    weight, purity = aux.get("molecularWeight"), aux.get("purity") or 1.0
    density, molarity = aux.get("density"), aux.get("molarity")
    mol = _moles(value, unit, weight, purity=purity, density=density,
                 molarity=molarity)
    grams = value if unit == "g" else (
        mol * float(weight) / float(purity) if mol is not None and weight
        else value * 1000 * float(density) if unit == "l" and density
        and not molarity else None)
    litres = value if unit == "l" else (
        mol / float(molarity) if mol is not None and molarity
        else grams / (float(density) * 1000) if grams is not None and density
        else None)
    for name, stored, got in (("mass", "g", grams), ("amount", "mol", mol),
                              ("volume", "l", litres)):
        if name in cell:
            cell[name] = {"value": None if got is None
                          else float(f"{got:.10g}"), "unit": stored}


def _derive(row: dict) -> None:
    """Equivalents and yields from the amounts, as the notebook does."""
    both = {**(row.get("startingMaterials") or {}),
            **(row.get("reactants") or {})}
    reference = next((c for c in both.values()
                      if (c.get("aux") or {}).get("isReference")), None)
    base = ((reference or {}).get("amount") or {}).get("value")
    if reference is not None and "equivalent" in reference:
        reference["equivalent"] = {"value": 1, "unit": None}
    for cell in both.values():
        if cell is not reference and "equivalent" in cell:
            have = (cell.get("amount") or {}).get("value")
            cell["equivalent"] = {"unit": None, "value": (
                float(f"{have / base:.10g}") if base and have is not None
                else None)}
    for cell in (row.get("products") or {}).values():
        if "yield" not in cell:
            continue
        have = (cell.get("amount") or {}).get("value")
        ratio = None
        if base and have is not None:
            ratio = have / base / (
                (cell["aux"].get("coefficient") or 1)
                / (reference["aux"].get("coefficient") or 1))
        # The notebook caps a yield at 100 %.
        cell["yield"] = {"unit": "%", "value": None if ratio is None else
                         float(f"{min(ratio, 1.0) * 100:.6g}")}


def _fill(row: dict, item: dict, materials: dict) -> list:
    """Write what ``item`` gives into ``row``; one sentence for each part."""
    said: list = []
    for group in _GROUP:
        for cell in (row.get(group) or {}).values():
            if (cell.get("amount") or {}).get("unit") not in (None, "mol"):
                raise WorkError(f"variation {row.get('id')} holds an amount "
                                "in a unit this tool does not calculate with")
    for key, read, unit in (("temperature", _celsius, "°C"),
                            ("duration", _seconds, "Second(s)")):
        if item.get(key) is not None:
            row.setdefault("properties", {})[key] = {
                "value": read(item[key]), "unit": unit}
            said.append(f"{key} {_shown(item[key])}")
    equivalents: list = []
    isolated: list = []
    given = item.get("materials") or []
    for change in given if isinstance(given, list) else [given]:
        if not isinstance(change, dict):
            raise WorkError("materials of a variation are objects with a "
                            "sample_id and an amount or equivalent")
        _known(change, {"sample_id", "amount", "equivalent"},
               "a material of a variation")
        key = str(change.get("sample_id"))
        if key not in materials:
            raise WorkError(
                f"sample {key} is not a material of this reaction; they are "
                + (", ".join(f"{_label(m)} (id {i})"
                             for i, (_, m) in materials.items()) or "none"))
        group, material = materials[key]
        if (change.get("amount") is None) == (change.get("equivalent")
                                              is None):
            raise WorkError(f"{_label(material)!r}: give an amount or an "
                            "equivalent, one of them")
        cell = row.setdefault(group, {}).setdefault(key,
                                                    _cell(group, material))
        if change.get("amount") is not None:
            _set_amount(cell, *amount(change["amount"]))
            if group == "products":
                isolated.append((cell, material))
            said.append(f"{_label(material)!r} "
                        + ("isolated " if group == "products" else "")
                        + _amount_text(change["amount"]))
        elif group == "products":
            raise WorkError("the yield is calculated from the isolated "
                            "amount; without one, write it in notes")
        elif group == "solvents" or (cell.get("aux") or {}).get(
                "isReference"):
            raise WorkError(f"{_label(material)!r} takes an amount, not an "
                            "equivalent")
        else:
            equivalents.append((cell, material,
                                _number(change["equivalent"], "equivalent")))
    _derive(row)
    if equivalents:
        base = next((c["amount"]["value"] for g in ("startingMaterials",
                                                    "reactants")
                     for c in (row.get(g) or {}).values()
                     if c["aux"].get("isReference")), None)
        if not base:
            raise WorkError("an equivalent needs a reference material with "
                            "an amount; give the amount instead")
        for cell, material, number in equivalents:
            _set_amount(cell, number * base, "mol")
            said.append(f"{_label(material)!r} {number:g} equiv")
        _derive(row)
    said += [f"yield of {_label(m)!r} {c['yield']['value']:.4g} % "
             "(calculated)" for c, m in isolated
             if (c.get("yield") or {}).get("value") is not None]
    if item.get("notes") is not None:
        meta = row.setdefault("metadata", {})
        old = str(meta.get("notes") or "").rstrip()
        meta["notes"] = f"{old}\n{item['notes']}" if old \
            else str(item["notes"])
        said.append(f"notes: {_shown(item['notes'])}")
    return said


def _not_displayed(rows: list, item: dict, title: str) -> list:
    """What the table will not show until its column is switched on."""
    first = rows[0]
    hidden = [key for key in ("temperature", "duration")
              if item.get(key) is not None
              and key not in (first.get("properties") or {})]
    if item.get("notes") is not None and "notes" not in (
            first.get("metadata") or {}):
        hidden.append("notes")
    if not hidden:
        return []
    return [f"{title}: the table shows the columns of its first row, so "
            f"{', '.join(hidden)} has to be switched on there to be seen"]


def _celsius(value: Any) -> float:
    got = re.fullmatch(r"\s*(-?\d+(?:\.\d+)?)\s*(°\s?C|°\s?F|K)\s*",
                       str(value))
    if not got:
        raise WorkError(f"temperature {value!r}: a variation holds a number "
                        "with °C, °F or K. Words such as 'RT' go into notes")
    number, unit = float(got.group(1)), got.group(2)[-1]
    out = {"C": number, "K": number - 273.15,
           "F": (number - 32) / 1.8}[unit]
    if out < -273.15:
        raise WorkError(f"temperature {value!r} is below absolute zero")
    return round(out, 2)


def _seconds(value: Any) -> float:
    got = re.fullmatch(r"\s*(\d+(?:\.\d+)?)\s*([A-Za-z]+)\s*", str(value))
    unit = got and (_DURATION.get(got.group(2).lower())
                    or _DURATION.get(got.group(2).lower().rstrip("s")))
    if not unit:
        raise WorkError(f"duration {value!r}: a variation holds a number with "
                        "s, min, h, d or w. Words such as 'overnight' go "
                        "into notes")
    return float(f"{float(got.group(1)) * _SECONDS[unit]:.10g}")


# ---------------------------------------------------------------------------
# Literature
# ---------------------------------------------------------------------------

#: ``CitationType.js``: the kinds the notebook offers for these elements.
CITATION = {
    "citedOwn": "own work that describes exactly this experiment",
    "citedRef": "work of others that describes this experiment",
    "referTo": "similar experiments or related literature",
}


def literatures(client: Any, element: str, element_id: Any) -> list:
    """The references on one element."""
    body = client._send("GET", "/api/v1/literatures", query={
        "element_type": element, "element_id": element_id}).body
    rows = body.get("literatures") if isinstance(body, dict) else None
    if not isinstance(rows, list):
        raise WorkError("the notebook answered no list of references")
    return [r for r in rows if isinstance(r, dict)]


def _reference(fields: dict) -> tuple:
    """The ``ref`` of the request and the sentence that shows it."""
    _known(fields, {"doi", "url", "title", "isbn", "kind"}, "add_literature")
    ref: dict = {"is_new": True}
    doi = re.sub(r"^(https?://(dx\.)?doi\.org/|doi:\s*)", "",
                 str(fields.get("doi") or "").strip(), flags=re.IGNORECASE)
    if doi:
        if not re.fullmatch(r"10\.\d{4,9}/\S+", doi):
            raise WorkError(f"{doi!r} is not a DOI (10.1234/abc)")
        ref["doi"] = doi
    url = str(fields.get("url") or "").strip()
    if url:
        if not re.fullmatch(r"https?://[^\s/]+\S*", url):
            raise WorkError(f"{url!r} is not a web address")
        ref["url"] = url
    for key in ("title", "isbn"):
        if str(fields.get(key) or "").strip():
            ref[key] = str(fields[key]).strip()
    if not {"doi", "url", "title"} & set(ref):
        raise WorkError("a reference needs a DOI, a web address or a title")
    kind = str(fields.get("kind") or "").strip()
    if kind and kind not in CITATION:
        raise WorkError(f"kind {kind!r} is not one the notebook offers: "
                        + "; ".join(f"{k} ({v})" for k, v in CITATION.items()))
    if kind:
        ref["litype"] = kind
    said = ", ".join(f"{k} {ref[k]}" for k in ("title", "doi", "url", "isbn")
                     if k in ref)
    return ref, said + (f"; {CITATION[kind]}" if kind
                        else "; its kind is left open")


def _same_reference(row: dict, ref: dict) -> bool:
    for key in ("doi", "url", "title"):
        if ref.get(key):
            return str(row.get(key) or "").strip().lower() \
                == ref[key].lower()
    return False


def add_literature(client: Any, element: str, element_id: int, fields: dict,
                   *, fresh: bool = False) -> Plan:
    """One reference; ``fresh`` for an element that does not exist yet."""
    ref, said = _reference(fields)
    row = _load(client, element, element_id)
    if not fresh and any(_same_reference(r, ref)
                         for r in literatures(client, element, element_id)):
        raise WorkError(f"{element} {_label(row)!r} has this reference "
                        "already")
    return Plan("add_literature", element, _label(row),
                [Step("POST", "/api/v1/literatures",
                      {"element_type": element, "element_id": element_id,
                       "ref": ref}, "literature.add")],
                [f"reference on {element} {_label(row)!r} (id {element_id}): "
                 + said], element_id=element_id)


# ---------------------------------------------------------------------------
# From a tool call to an answer
# ---------------------------------------------------------------------------

def build(client: Any, args: dict) -> Plan:
    """The plan one call asks for. Reads; writes and files nothing."""
    action, fields = args.get("action"), args.get("fields") or {}
    if not isinstance(fields, dict):
        raise WorkError("fields is a JSON object")
    ids = _ids(args.get("id") or None, "id")
    if len(ids) != 1:
        raise WorkError(f"{action} changes one element; give its id")
    if action == "edit_research_plan":
        return edit_research_plan(client, ids[0], fields)
    if action == "add_variations":
        return add_variations(client, ids[0], fields)
    if action == "add_literature":
        element = str(args.get("element") or "").strip().lower().rstrip("s")
        if element not in _PLURAL:
            raise WorkError("element is one of " + ", ".join(_PLURAL))
        return add_literature(client, element, ids[0], fields)
    raise WorkError(f"action {action!r} is not one of " + ", ".join(ACTIONS))


def submit(client: Any, plan: Plan, *, approval: str = "",
           session: str = "") -> dict:
    """:func:`eln_work.submit` behind :func:`gate`, with a fuller read back."""
    for step in plan.steps:
        why = gate(step)
        if why:
            raise eln_write.WriteRefused(
                f"{why} Nothing was filed and nothing was sent.",
                code="refused_shape_unverified",
                draft={"action": plan.action, "changes": plan.lines})
    out = _submit_plan(client, plan, approval=approval, session=session)
    try:
        out["not_confirmed"] = (out.get("not_confirmed") or []) \
            + unconfirmed(client, plan, plan.element_id)
    except (eln_api.ClientError, WorkError) as exc:
        out["not_confirmed"] = [f"the change could not be read back: {exc}"]
    return out


def unconfirmed(client: Any, plan: Plan, element_id: Any) -> list:
    """What a fresh read does not show of the change ``plan`` sent."""
    body = plan.steps[0].body
    if plan.action == "add_literature":
        for row in literatures(client, plan.element, element_id):
            if _same_reference(row, body["ref"]):
                return []
        return ["the reference is not on the element"]
    row = client.element(_PLURAL[plan.element], element_id)
    lost = [label for label in body.get("user_labels") or []
            if label not in _labels(row)]
    if lost:
        return [f"labels {lost} are no longer on the element"]
    if plan.action == "edit_research_plan":
        shown = {str(b.get("id")): b.get("value")
                 for b in row.get("body") or [] if isinstance(b, dict)}
        return [f"block {b['id']} ({_block_text(b)}) does not read as sent"
                for b in body["body"] if shown.get(str(b["id"]))
                != b.get("value")]
    shown = {str(v.get("id")): v for v in row.get("variations") or []}
    missing = []
    for sent in body["variations"]:
        got = shown.get(str(sent["id"])) or {}
        for part in ("properties", "metadata", *_GROUP):
            if not _covers(got.get(part), sent.get(part)):
                missing.append(f"variation {sent['id']}: its {part} do not "
                               "read as sent")
    return missing


def _covers(got: Any, sent: Any) -> bool:
    """Does ``got`` hold everything ``sent`` holds? Empty counts as absent."""
    if isinstance(sent, dict):
        return all(_covers(got.get(k) if isinstance(got, dict) else None, v)
                   for k, v in sent.items())
    if isinstance(sent, float) or isinstance(got, float):
        try:
            return abs(float(got) - float(sent)) <= 1e-9 * max(
                1.0, abs(float(sent)))
        except (TypeError, ValueError):
            return False
    return got == sent or (got in (None, "", []) and sent in (None, "", []))


def refusal(exc: "eln_write.WriteRefused", permissions: Any = None) -> dict:
    """A refused write as the tool answers it, with the person's command."""
    out = {"error": str(exc), "code": exc.code, "draft": exc.draft,
           "request_id": exc.request_id, "digest": exc.digest}
    if exc.code == "needs_approval":
        mode = str(getattr(permissions, "mode", "") or "")
        out["note"] = (
            f"this is not decided by the permission mode (this call's was "
            f"{mode or 'unset'}), by a prompt, or by a claimed approval. Only "
            f"the person's `delfin-agent eln approve {exc.request_id}` makes "
            "it sendable.")
        out["approve_with"] = f"delfin-agent eln approve {exc.request_id}"
    return out


def change(client: Any, args: dict, permissions: Any = None) -> dict:
    """One ``eln_change`` call whose action is in :data:`ACTIONS`."""
    try:
        return submit(client, build(client, args),
                      approval=str(args.get("approval") or "").strip(),
                      session=str(getattr(permissions, "task_session_id", "")
                                  or ""))
    except WorkError as exc:
        return {"error": f"{exc}. Nothing was filed and nothing was sent.",
                "code": "refused_input"}
    except eln_write.WriteRefused as exc:
        return refusal(exc, permissions)


# ---------------------------------------------------------------------------
# The probe's part
# ---------------------------------------------------------------------------

def probe_shapes(run_: Any, reaction_id: Any) -> None:
    """Capture :data:`SHAPES` on the reaction the probe made for itself.

    Called from ``eln_probe._probe_writes`` before its cleanup; the plans are
    the ones a later write sends. The reference goes with the reaction. A
    server that keeps no variations or references gets no capture of them,
    so they stay refused there; the rest of the probe goes on.
    """
    plans = {
        "reaction.variations": lambda: add_variations(
            run_.client, reaction_id, {"variations": [
                {"temperature": "60 °C", "duration": "4 h",
                 "notes": "delfin probe"}]}),
        "literature.add": lambda: add_literature(
            run_.client, "reaction", reaction_id, {
                "title": "delfin probe", "doi": "10.0000/delfin-probe",
                "url": "https://example.org/delfin-probe", "isbn": "0",
                "kind": "referTo"}),
    }
    for shape, plan in plans.items():
        try:
            step = plan().steps[0]
        except (WorkError, eln_api.ClientError) as exc:
            run_.record["shapes"][shape] = {
                "verified": False, "status": getattr(exc, "status", None),
                "absent": str(exc), "file": "", "response_keys": []}
            continue
        run_.call(step.method, step.path, body=step.body, shape=step.shape,
                  as_person=True)
