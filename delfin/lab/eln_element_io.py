"""The other element types of the notebook: their routes, and reading them.

Input: a client, an element type and an id. Output: the element as the
server answers it, whatever envelope that type uses. Also the DATA the
shared tables need before anything here can be reached: :data:`ROUTES` for
``eln_routes.ELN_ROUTES`` and :data:`SHAPES` for ``eln_api.UNVERIFIED`` and
``eln_probe.SHAPE_ROUTES``. Nothing in this module registers itself; until
they are listed there, every read is refused by the route gate and every
write by :func:`delfin.lab.eln_elements.submit`.

Source of every route: ComPlat/chemotion_ELN ``main`` @20e13f16
(2026-12-21), files under ``app/api/chemotion``. Generic elements come from
the gem that server mounts, LabIMotion/labimotion; its public repository
ends at v2.3.0 (@cbf25f80, 2026-10-02) while the server pins 2.3.4, so the
generic routes were read one patch line earlier than the server runs.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Any, Callable, Optional

from . import eln_api, eln_work
from .eln_routes import Route
from .eln_work import WorkError

_MAIN = "@main 2026-12-21"
_GEM = "@main 2026-10-02 LabIMotion/labimotion"


@dataclass(frozen=True)
class Kind:
    """How the server spells one element type."""

    plural: str            # the path segment
    root: str              # the key its single answer is wrapped in, or ""
    listed: str            # the key its list answer is wrapped in
    source: str            # the file its routes were read from


#: ``root`` is empty where the entity is presented without a root key.
KINDS = {
    "wellplate": Kind("wellplates", "wellplate", "wellplates",
                      "wellplate_api.rb"),
    "screen": Kind("screens", "screen", "screens", "screen_api.rb"),
    "cell_line": Kind("cell_lines", "", "cell_lines", "cell_line_api.rb"),
    "device_description": Kind("device_descriptions", "device_description",
                               "device_descriptions",
                               "device_description_api.rb"),
    "vessel": Kind("vessels", "", "vessels", "vessel_api.rb"),
    "macromolecule_sample": Kind(
        "sequence_based_macromolecule_samples",
        "sequence_based_macromolecule_sample",
        "sequence_based_macromolecule_samples",
        "sequence_based_macromolecule_sample_api.rb"),
    "generic_element": Kind("generic_elements", "element",
                            "generic_elements",
                            "labimotion/apis/generic_element_api.rb"),
}


def _reads() -> tuple:
    rows = []
    for name, kind in KINDS.items():
        source = _GEM if name == "generic_element" else _MAIN
        what = name.replace("_", " ")
        if name not in ("wellplate", "screen"):      # in the table already
            rows.append(Route("GET", f"/api/v1/{kind.plural}/*", writes=False,
                              reason=f"one {what} in full", source=source))
        rows.append(Route("GET", f"/api/v1/{kind.plural}", writes=False,
                          reason=f"the {what}s of one collection, or without "
                                 "collection_id those in own collections",
                          source=source))
    return tuple(rows)


#: What ``eln_routes.ELN_ROUTES`` has to list, in its own type.
ROUTES = _reads() + (
    Route("GET", "/api/v1/cell_lines/names/all", writes=False,
          reason="names and sources of the cell line records", source=_MAIN),
    Route("GET", "/api/v1/cell_lines/material/*", writes=False,
          reason="one cell line record", source=_MAIN),
    Route("GET", "/api/v1/vessels/names/all", writes=False,
          reason="the vessel templates", source=_MAIN),
    Route("GET", "/api/v1/sequence_based_macromolecules", writes=False,
          reason="looks a protein up by accession; the ELN server also asks "
                 "UniProt", source=_MAIN),
    Route("GET", "/api/v1/sequence_based_macromolecules/*", writes=False,
          reason="one protein record", source=_MAIN),
    Route("POST", "/api/v1/wellplates", writes=True,
          reason="creates a wellplate; samples placed in it are split off",
          source=_MAIN),
    Route("PUT", "/api/v1/wellplates/*", writes=True,
          reason="changes one wellplate; samples left out are DELETED",
          source=_MAIN),
    Route("PUT", "/api/v1/wellplates/resize/*", writes=True,
          reason="changes the grid of one wellplate", source=_MAIN),
    Route("POST", "/api/v1/screens", writes=True,
          reason="creates a screen", source=_MAIN),
    Route("PUT", "/api/v1/screens/*", writes=True,
          reason="changes one screen; wellplates and research plans left out "
                 "are unlinked", source=_MAIN),
    Route("POST", "/api/v1/cell_lines", writes=True,
          reason="creates a cell line sample, and its record when new",
          source=_MAIN),
    Route("PUT", "/api/v1/cell_lines", writes=True,
          reason="changes one cell line sample (id in the body); every field "
                 "left out is emptied", source=_MAIN),
    Route("POST", "/api/v1/device_descriptions", writes=True,
          reason="creates a device description", source=_MAIN),
    Route("PUT", "/api/v1/device_descriptions/*", writes=True,
          reason="changes one device description; a list is replaced",
          source=_MAIN),
    Route("POST", "/api/v1/vessels/instances/create", writes=True,
          reason="creates one vessel from a template", source=_MAIN),
    Route("PUT", "/api/v1/vessels/*", writes=True,
          reason="changes one vessel", source=_MAIN),
    Route("POST", "/api/v1/sequence_based_macromolecule_samples", writes=True,
          reason="creates a protein sample", source=_MAIN),
    Route("PUT", "/api/v1/sequence_based_macromolecule_samples/*",
          writes=True,
          reason="changes one protein sample; every field left out is emptied",
          source=_MAIN),
    Route("POST", "/api/v1/generic_elements", writes=True,
          reason="creates an element of a class the ELN defines", source=_GEM),
    Route("PUT", "/api/v1/generic_elements/*", writes=True,
          reason="changes one generic element; its properties are replaced",
          source=_GEM),
)

#: shape -> (verb, path, what the shape is): what ``eln_api.UNVERIFIED`` and
#: ``eln_probe.SHAPE_ROUTES`` have to list. Without the first, the gate that
#: asks for a capture would let the shape pass.
SHAPES = {
    "wellplate.create": (
        "POST", "/api/v1/wellplates",
        "POST /wellplates with the whole grid of wells"),
    "wellplate.update": (
        "PUT", "/api/v1/wellplates/:id",
        "PUT /wellplates/:id, which deletes the samples the wells leave out"),
    "wellplate.resize": (
        "PUT", "/api/v1/wellplates/resize/:id",
        "PUT /wellplates/resize/:id with width and height"),
    "screen.create": (
        "POST", "/api/v1/screens",
        "POST /screens with wellplate and research plan ids"),
    "screen.update": (
        "PUT", "/api/v1/screens/:id",
        "PUT /screens/:id, which unlinks the wellplates left out"),
    "cell_line.create": (
        "POST", "/api/v1/cell_lines",
        "POST /cell_lines with the sample and its cell line record"),
    "cell_line.update": (
        "PUT", "/api/v1/cell_lines",
        "PUT /cell_lines, which empties every field the body leaves out"),
    "device_description.create": (
        "POST", "/api/v1/device_descriptions",
        "POST /device_descriptions"),
    "device_description.update": (
        "PUT", "/api/v1/device_descriptions/:id",
        "PUT /device_descriptions/:id, which replaces whole lists"),
    "vessel.create": (
        "POST", "/api/v1/vessels/instances/create",
        "POST /vessels/instances/create from a template"),
    "vessel.update": (
        "PUT", "/api/v1/vessels/:id", "PUT /vessels/:id"),
    "macromolecule_sample.create": (
        "POST", "/api/v1/sequence_based_macromolecule_samples",
        "POST /sequence_based_macromolecule_samples for a UniProt protein"),
    "macromolecule_sample.update": (
        "PUT", "/api/v1/sequence_based_macromolecule_samples/:id",
        "PUT /sequence_based_macromolecule_samples/:id, which empties every "
        "field the body leaves out"),
    "generic_element.create": (
        "POST", "/api/v1/generic_elements",
        "POST /generic_elements with the properties of its class"),
    "generic_element.update": (
        "PUT", "/api/v1/generic_elements/:id",
        "PUT /generic_elements/:id, which replaces the properties"),
}

#: ``params[:per_page].to_i > 50 && (params[:per_page] = 50)`` in most lists.
_PER_PAGE = 50

_UUID = re.compile(r"[0-9a-f]{8}(-[0-9a-f]{4}){3}-[0-9a-f]{12}")


@dataclass
class ElementPlan(eln_work.Plan):
    """A plan whose read-back is a function of the element read afterwards."""

    #: ``row -> [what is not as it was sent]``
    verify: Optional[Callable[[dict], list]] = None


def get(client: Any, path: str, query: Optional[dict] = None) -> Any:
    """The body of one read; the route gate decides whether it is sent."""
    return client._send("GET", path, query=query).body         # noqa: SLF001


def element_id(element: str, value: Any) -> Any:
    """``value`` as an id of ``element``; it becomes part of a path."""
    text = str(value if value is not None else "").strip()
    if element == "vessel":
        if _UUID.fullmatch(text.lower()):
            return text.lower()
        raise WorkError(f"a vessel id is a uuid, not {value!r}")
    if isinstance(value, bool) or not re.fullmatch(r"[0-9]+", text):
        raise WorkError(f"the id of a {element} is a whole number, not "
                        f"{value!r}")
    return int(text)


def load(client: Any, element: str, wanted: Any, *,
         change: bool = False) -> dict:
    """One element in full; with ``change``, one that can be written back.

    A field this account may not see arrives as a placeholder (``***``, an
    empty list), and an update would store the placeholder.
    """
    kind = KINDS[element]
    wanted = element_id(element, wanted)
    body = get(client, f"/api/v1/{kind.plural}/{wanted}")
    row = body.get(kind.root) if kind.root and isinstance(body, dict) else body
    if not isinstance(row, dict) or str(row.get("id")) != str(wanted):
        raise eln_api.ClientError(
            f"no {element} with id {wanted} in the answer; it may not exist, "
            "or this account may not read it", status=404,
            route=f"GET /api/v1/{kind.plural}/{wanted}")
    if change and (row.get("is_restricted") or row.get("can_update") is False):
        raise WorkError(f"this account sees or may change only a part of "
                        f"{element} {wanted}, so it is not changed from here")
    return row


def listing(client: Any, element: str, collection_id: Any = None, *,
            klass: str = "", max_pages: int = 40) -> tuple:
    """``(rows, complete)``: the elements of one collection in list form.

    Without a collection, those in this account's own collections. ``klass``
    is the class name of generic elements, which the server needs beside a
    collection. ``complete`` is False when ``max_pages`` ended the list.
    """
    kind = KINDS[element]
    rows: list = []
    for page in range(1, max_pages + 1):
        query = {"page": page, "per_page": _PER_PAGE}
        if collection_id is not None:
            query["collection_id"] = collection_id
        if klass:
            query["el_type"] = klass
        answer = client._send("GET", f"/api/v1/{kind.plural}",  # noqa: SLF001
                              query=query)
        body = answer.body if isinstance(answer.body, dict) else {}
        # Past its last page the server answers the first one again.
        known = {str(r.get("id")) for r in rows}
        got = [r for r in body.get(kind.listed) or []
               if isinstance(r, dict) and str(r.get("id")) not in known]
        rows += got
        if (len(got) < _PER_PAGE
                or (answer.total is not None and len(rows) >= answer.total)):
            return rows, True
    return rows, False


def demand_own(client: Any, element: str, wanted: Any) -> None:
    """Refuse unless the element lies in a collection this account owns.

    For the types whose answer does not say whether the account may change
    the element: the list without a collection is the server's own statement
    of what is this account's.
    """
    rows, complete = listing(client, element)
    if any(str(r.get("id")) == str(wanted) for r in rows):
        return
    raise WorkError(
        f"{element} {wanted} is not in a collection of this account"
        + ("" if complete else f" (the first {len(rows)} were read)")
        + ", so it is not changed from here")


def demand_own_collection(client: Any, collection: dict, what: str) -> None:
    """Refuse a collection that is only shared with this account."""
    own = client.collections().get("own") or []
    if not any(str(r.get("id")) == str(collection["id"]) for r in own
               if isinstance(r, dict)):
        raise WorkError(f"{what} goes into a collection of this account; "
                        f"{collection['label']!r} is only shared with it")


def label(row: dict) -> str:
    return eln_work._label(row)


def replaced(what: str, old: Any, new: Any) -> str:
    """``what: new``, naming the value that is overwritten when there is one."""
    line = f"{what}: {eln_work._shown(new)}"
    if old not in (None, "", [], {}):
        line += f" (replaces {eln_work._shown(old)!r})"
    return line


def whole(value: Any, what: str) -> int:
    """A count, 0 or more; ``12.0`` is one, ``12.5`` is not."""
    number = eln_work._number(value, what)
    if number < 0 or number != int(number):
        raise WorkError(f"{what} is a whole number, not {value!r}")
    return int(number)


def quantity(value: Any, units: tuple, what: str) -> tuple:
    """``"2.5 mg/L"`` or ``{"value", "unit"}`` -> ``(2.5, "mg/L")``.

    The unit is stored as written, so it must be one the server takes; only
    the ways to write micro are treated as one.
    """
    if isinstance(value, dict):
        number, unit = value.get("value"), value.get("unit")
    else:
        got = re.fullmatch(r"\s*([-+]?[\d.]+(?:[eE][-+]?\d+)?)\s*(\S+)\s*",
                           str(value))
        if not got:
            raise WorkError(f"{what} {value!r}: write a number and one of "
                            + ", ".join(units))
        number, unit = got.groups()

    def plain(text: Any) -> str:
        return re.sub("^[\u00b5\u03bc]", "u", str(text or "").strip())

    for known in units:
        if plain(unit) == plain(known):
            return eln_work._number(number, what), known
    raise WorkError(f"{what}: unit {unit!r} is not one of {', '.join(units)}")


def differences(row: dict, wanted: dict) -> list:
    """What ``row`` does not show as ``wanted``; rich text by its words."""
    missing = []
    for key, value in wanted.items():
        got = row.get(key)
        if isinstance(value, dict) and "ops" in value:
            got, value = eln_work._plain(got), eln_work._plain(value)
        same = (abs(got - value) <= 1e-9 * max(1.0, abs(value))
                if isinstance(value, float) and isinstance(got, (int, float))
                else got == value)
        if not same:
            missing.append(f"{key}: sent {eln_work._shown(value)!r}, the "
                           f"notebook shows {eln_work._shown(got)!r}")
    return missing
