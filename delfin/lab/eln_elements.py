"""Wellplates, screens and the other element types as approved requests.

Input: the same tool arguments :mod:`delfin.lab.eln_work` takes (an action,
a collection or an id, fields in lab words). Output: an
:class:`~delfin.lab.eln_element_io.ElementPlan`, filed and sent through
``eln_work.submit``, so approval, single use and the exact-request digest
are the ones that already exist.

What the server does with an update, read from its source
(``usecases/wellplates/wellplate_updater.rb``, ``screen_api.rb``):

* A wellplate update DELETES every sample whose well the body does not name
  with it. So an update sends the whole grid back, each kept sample by its id.
* A sample placed from a bottle is split: the server makes one new sample per
  well. The bottle itself is not changed.
* A screen update unlinks every wellplate and research plan left out.
* Labels a user put on either are removed when ``user_labels`` is missing.

Refused here: emptying or refilling an occupied well, moving a sample,
shrinking a plate, taking a wellplate off a screen, renaming a readout. Each
of them removes something, and removal is not open from here.

One gap remains and cannot be closed from this side: the server takes no
version number, so a sample someone else places in the plate between the read
and the write is not in the body and would be deleted. The read happens
immediately before the write.

:mod:`delfin.lab.eln_elements_more` holds the plans of the rarer types.
"""

from __future__ import annotations

import re
from typing import Any, Optional

from . import eln_api, eln_routes, eln_work, eln_write
from . import eln_element_io as io
from .chemotion import root_container
from .eln_element_io import ElementPlan
from .eln_work import Step, WorkError

ACTIONS = tuple(f"{verb}_{element}" for element in io.KINDS
                for verb in ("create", "update")) + ("resize_wellplate",)

#: ``Usecases::Wellplates::Dimensions::MAX_DIMENSION``
MAX_DIMENSION = 100

#: ``app/models/well.rb`` stores a colour only in these forms and otherwise
#: saves nothing, without an error.
_COLOUR = re.compile(r"#(?:[0-9a-fA-F]{3}|[0-9a-fA-F]{6})")


# ---------------------------------------------------------------------------
# Wellplates
# ---------------------------------------------------------------------------

def well_name(x: int, y: int) -> str:
    """Column ``x`` and row ``y`` from 1 -> ``"B7"``; row 27 is ``AA``."""
    letters = ""
    while y > 0:
        y, rest = divmod(y - 1, 26)
        letters = chr(65 + rest) + letters
    return f"{letters}{x}"


def well_position(name: Any, width: int, height: int) -> tuple:
    """``"B7"`` -> ``(7, 2)``, inside a plate of this size."""
    got = re.fullmatch(r"\s*([A-Za-z]{1,2})\s*0*([1-9][0-9]*)\s*", str(name))
    if not got:
        raise WorkError(f"{name!r} is not a well; write a row letter and a "
                        "column number, for example 'B7'")
    row = 0
    for letter in got.group(1).upper():
        row = row * 26 + ord(letter) - 64
    column = int(got.group(2))
    if column > width or row > height:
        raise WorkError(f"well {name} is outside a plate of {width} columns "
                        f"and {height} rows")
    return column, row


def _size(value: Any) -> tuple:
    """``96``, ``"12x8"`` or ``[12, 8]`` -> ``(12, 8)``, columns first."""
    known = {384: (24, 16), 96: (12, 8), 24: (6, 4), 12: (4, 3)}
    text = str(value).strip()
    if isinstance(value, (list, tuple)) and len(value) == 2:
        pair = value
    elif text.isdigit() and int(text) in known:
        return known[int(text)]
    else:
        pair = re.fullmatch(r"(\d+)\s*[x×*]\s*(\d+)", text)
        pair = pair.groups() if pair else ()
    if len(pair) != 2:
        raise WorkError(f"size {value!r}: write columns x rows, for example "
                        "'12x8', or 96")
    width, height = (io.whole(v, "size") for v in pair)
    if not (1 <= width <= MAX_DIMENSION and 1 <= height <= MAX_DIMENSION):
        raise WorkError(f"a plate has 1 to {MAX_DIMENSION} columns and rows")
    return width, height


def _titles(value: Any) -> list:
    out = [str(t).strip() for t in
           (value if isinstance(value, list) else [value])]
    if not out or "" in out or len(set(out)) != len(out):
        raise WorkError("readout titles are different, non-empty names")
    return out


def _readout(value: Any) -> dict:
    """``0.52``, ``"0.52 AU"`` or ``{"value", "unit"}`` as a well stores it."""
    if isinstance(value, dict):
        if set(value) - {"value", "unit"}:
            raise WorkError("a readout is {\"value\", \"unit\"}")
        return {"value": str(value.get("value", "")),
                "unit": str(value.get("unit") or "")}
    if isinstance(value, (list, bool)) or value is None:
        raise WorkError(f"{value!r} is not a readout")
    number, _, unit = str(value).strip().partition(" ")
    if not re.fullmatch(r"[-+<>]?[\d.]+(?:[eE][-+]?\d+)?", number):
        return {"value": str(value).strip(), "unit": ""}
    return {"value": number, "unit": unit.strip()}


_WELL_FIELDS = {"sample_id", "readouts", "additive", "label", "color"}


def _set_well(client: Any, well: dict, name: str, given: Any, titles: list,
              parents: dict) -> list:
    """Apply one well's fields to its wire form; one line per change."""
    if not isinstance(given, dict):
        given = {"sample_id": given}            # {"A1": 4711}
    eln_work._known(given, _WELL_FIELDS, f"well {name}")
    lines = []
    if given.get("sample_id") is not None:
        parent = io.element_id("sample", given["sample_id"])
        if well.get("sample"):
            raise WorkError(
                f"well {name} already holds sample {well['sample'].get('id')}; "
                "a new one would delete it, which is not done from here")
        if parent not in parents:
            # The server splits any id it is given and does not check that
            # this account may read it.
            parents[parent] = client.element("samples", parent)
        well["sample"] = {"is_new": True, "parent_id": parent}
        lines.append(f"{name}: a portion of {io.label(parents[parent])!r} "
                     f"(id {parent}), as a new sample")
    readouts = given.get("readouts")
    if readouts is not None:
        if not isinstance(readouts, dict):
            if len(titles) != 1:
                raise WorkError(f"well {name}: name the readout; this plate "
                                f"has {', '.join(titles)}")
            readouts = {titles[0]: readouts}
        for title, value in readouts.items():
            if title not in titles:
                raise WorkError(f"readout {title!r} is not on this plate; it "
                                f"has {', '.join(titles)}")
            at = titles.index(title)
            old = well["readouts"][at]
            new = _readout(value)
            well["readouts"][at] = new
            lines.append(io.replaced(
                f"{name}: {title}", _said(old), _said(new)))
    for key, wire in (("additive", "additive"), ("label", "label"),
                      ("color", "color_code")):
        if given.get(key) is None:
            continue
        value = str(given[key]).strip()
        if key == "color" and not _COLOUR.fullmatch(value):
            raise WorkError(f"color {value!r}: write it as #rrggbb")
        if not value:
            raise WorkError(f"well {name}: {key} cannot be emptied from here")
        lines.append(io.replaced(f"{name}: {key}", well.get(wire), value))
        well[wire] = value
    if not lines:
        raise WorkError(f"nothing is given for well {name}")
    return lines


def _said(readout: dict) -> str:
    return f"{readout.get('value') or ''} {readout.get('unit') or ''}".strip()


def _fill(client: Any, wells: dict, given: Any, size: tuple,
          titles: list) -> tuple:
    """Apply ``{"A1": {...}}`` to ``wells``; ``(lines, positions, portions)``."""
    if given in (None, {}):
        return [], [], 0
    if not isinstance(given, dict):
        raise WorkError('wells is {"A1": {"sample_id": 1, "readouts": '
                        '{"title": "0.5 AU"}}, ...}')
    lines, changed, parents = [], [], {}
    for name in given:
        at = well_position(name, *size)
        if at in changed:
            raise WorkError(f"well {well_name(*at)} is named twice")
        changed.append(at)
        lines += _set_well(client, wells[at], well_name(*at), given[name],
                           titles, parents)
    portions = sum(1 for at in changed
                   if (wells[at].get("sample") or {}).get("is_new"))
    if portions:
        lines.append(f"{portions} new samples are split off for the wells; "
                     "the samples they come from stay as they are")
    return lines, changed, portions


def _check_wells(sent: dict, changed: list, kept: set) -> Any:
    """The read-back of a plate: the changed wells, and every kept sample."""
    def verify(row: dict) -> list:
        missing = []
        now = {(w["position"]["x"], w["position"]["y"]): w
               for w in row.get("wells") or []}
        held = {(w.get("sample") or {}).get("id") for w in now.values()}
        for sample in sorted(kept - held):
            missing.append(f"sample {sample} is no longer on the plate")
        for at in changed:
            name, want, got = well_name(*at), sent[at], now.get(at)
            if got is None:
                missing.append(f"well {name} is not on the plate")
                continue
            parent = (want.get("sample") or {}).get("parent_id")
            there = got.get("sample") or {}
            if parent and parent not in _ancestors(there):
                missing.append(f"well {name}: no portion of sample {parent}")
            missing += [f"well {name} {line}" for line in io.differences(got, {
                k: want[k] for k in ("readouts", "additive", "label",
                                     "color_code") if want.get(k)})]
        return missing
    return verify


def _ancestors(sample: dict) -> list:
    """``ancestor_ids`` of a sample; older servers leave the field out."""
    return [int(i) for i in sample.get("ancestor_ids") or []
            if str(i).isdigit()]


def _empty_well(x: int, y: int, titles: list) -> dict:
    return {"is_new": True, "position": {"x": x, "y": y},
            "readouts": [{"value": "", "unit": ""} for _ in titles]}


def create_wellplate(client: Any, fields: dict, collection: dict
                     ) -> ElementPlan:
    eln_work._known(fields, {"name", "description", "size", "readout_titles",
                             "wells"}, "create_wellplate")
    name = str(fields.get("name") or "").strip()
    if not name:
        raise WorkError("a wellplate needs a name")
    width, height = _size(fields.get("size") or 96)
    titles = _titles(fields.get("readout_titles") or ["Readout"])
    wells = {(x, y): _empty_well(x, y, titles)
             for y in range(1, height + 1) for x in range(1, width + 1)}
    lines, changed, _ = _fill(client, wells, fields.get("wells"),
                              (width, height), titles)
    body = {"name": name, "collection_id": collection["id"],
            "description": eln_work._delta(fields.get("description") or ""),
            "width": width, "height": height, "readout_titles": titles,
            "wells": list(wells.values()), "user_labels": [],
            "container": root_container(fresh_id=False)}
    head = [f"new wellplate {name!r}, {width} columns x {height} rows, in "
            f"collection {collection['label']!r}",
            f"readouts: {', '.join(titles)}"]
    if fields.get("description"):
        head.append(f"description: {eln_work._full(fields['description'])}")
    wells_ok = _check_wells(wells, changed, set())

    def verify(row: dict) -> list:
        return io.differences(row, {
            "name": name, "width": width, "height": height,
            "readout_titles": titles,
            "description": body["description"]}) + wells_ok(row)

    return ElementPlan("create_wellplate", "wellplate", name,
                       [Step("POST", "/api/v1/wellplates", body,
                             "wellplate.create")], head + lines,
                       collection_id=collection["id"], verify=verify)


def _plate(client: Any, plate_id: int) -> tuple:
    """A plate and its wells by position, each as an update has to send it."""
    row = io.load(client, "wellplate", plate_id, change=True)
    titles = row.get("readout_titles") or ["Readout"]
    size = (row.get("width") or 0, row.get("height") or 0)
    if not isinstance(row.get("wells"), list):
        raise WorkError("the notebook answered no wells for this plate; an "
                        "update would delete their samples")
    wells: dict = {}
    for well in row["wells"]:
        at = (well.get("position") or {})
        at = (at.get("x"), at.get("y"))
        sample = well.get("sample")
        if (well.get("is_restricted") or None in at or at in wells
                or (sample and sample.get("id") is None)):
            raise WorkError(f"wellplate {plate_id} holds a well this account "
                            "sees only in part, so it is not changed from here")
        kept = {k: well[k] for k in ("additive", "label", "color_code")
                if well.get(k) is not None}
        readouts = list(well.get("readouts") or [])
        readouts += [{"value": "", "unit": ""}
                     for _ in range(len(titles) - len(readouts))]
        # Only the id: an amount or molarity in here is written to the sample.
        wells[at] = {"id": well["id"], "position": {"x": at[0], "y": at[1]},
                     "readouts": readouts, **kept,
                     **({"sample": {"id": sample["id"]}} if sample else {})}
    return row, titles, size, wells


def update_wellplate(client: Any, plate_id: int, fields: dict) -> ElementPlan:
    eln_work._known(fields, {"name", "description", "append_description",
                             "add_readouts", "wells"}, "update_wellplate")
    row, titles, size, wells = _plate(client, plate_id)
    kept = {w["sample"]["id"] for w in wells.values() if w.get("sample")}
    expect, lines = _texts(row, fields)
    added = _titles(fields["add_readouts"]) if fields.get("add_readouts") \
        else []
    if added:
        titles = _titles([*titles, *added])
        for well in wells.values():
            well["readouts"] += [{"value": "", "unit": ""} for _ in added]
        lines.append(f"new readouts: {', '.join(added)}")
    for y in range(1, size[1] + 1):
        for x in range(1, size[0] + 1):
            wells.setdefault((x, y), _empty_well(x, y, titles))
    said, changed, _ = _fill(client, wells, fields.get("wells"), size, titles)
    lines += said
    if not lines:
        raise WorkError("nothing to change was given")
    body = {**expect, "readout_titles": titles, "wells": list(wells.values()),
            "user_labels": row.get("user_labels") or [],
            "container": eln_work._same_root(row, f"wellplate {plate_id}")}
    wells_ok = _check_wells(wells, changed, kept)

    def verify(now: dict) -> list:
        return io.differences(now, {**expect, "readout_titles": titles,
                                    "user_labels": body["user_labels"]}
                              ) + wells_ok(now)

    return ElementPlan(
        "update_wellplate", "wellplate", io.label(row),
        [Step("PUT", f"/api/v1/wellplates/{plate_id}", body,
              "wellplate.update")],
        [f"change wellplate {io.label(row)!r} (id {plate_id}); the "
         f"{len(kept)} samples on it stay"] + lines,
        element_id=plate_id, verify=verify)


def resize_wellplate(client: Any, plate_id: int, fields: dict) -> ElementPlan:
    """A larger grid. A smaller one deletes wells, so it is refused."""
    eln_work._known(fields, {"size"}, "resize_wellplate")
    row, _, (width, height), wells = _plate(client, plate_id)
    new = _size(fields.get("size"))
    if new == (width, height):
        raise WorkError(f"the plate is {width}x{height} already")
    if new[0] < width or new[1] < height:
        raise WorkError(f"the plate is {width}x{height}; making it smaller "
                        "deletes wells, which is not done from here")
    kept = {w["sample"]["id"] for w in wells.values() if w.get("sample")}
    wells_ok = _check_wells({}, [], kept)

    def verify(now: dict) -> list:
        return io.differences(now, {"width": new[0], "height": new[1]}
                              ) + wells_ok(now)

    return ElementPlan(
        "resize_wellplate", "wellplate", io.label(row),
        [Step("PUT", f"/api/v1/wellplates/resize/{plate_id}",
              {"width": new[0], "height": new[1]}, "wellplate.resize")],
        [f"make wellplate {io.label(row)!r} (id {plate_id}) larger: "
         f"{width}x{height} -> {new[0]}x{new[1]} (columns x rows)"],
        element_id=plate_id, verify=verify)


# ---------------------------------------------------------------------------
# Screens
# ---------------------------------------------------------------------------

_SCREEN_TEXT = ("collaborator", "requirements", "conditions", "result")


def _texts(row: dict, fields: dict, plain: tuple = ()) -> tuple:
    """The name, the rich-text description and ``plain`` fields that change."""
    out: dict = {}
    lines: list = []
    for key in ("name", *plain):
        if fields.get(key) is not None:
            value = str(fields[key]).strip()
            if not value:
                raise WorkError(f"{key} cannot be emptied from here")
            out[key] = value
            lines.append(io.replaced(key, row.get(key), value))
    if fields.get("description") is not None:
        out["description"] = eln_work._delta(fields["description"])
        lines.append(io.replaced(
            "description", eln_work._plain(row.get("description")),
            fields["description"]))
    if fields.get("append_description"):
        if "description" in out:
            raise WorkError("give description or append_description, not both")
        old = row.get("description")
        if old and not isinstance(old, dict):
            raise WorkError("the notebook's description is not rich text, so "
                            "nothing can be appended to it")
        out["description"] = eln_work._appended(old,
                                                fields["append_description"])
        lines.append("add to the description: "
                     + eln_work._full(fields["append_description"]))
    return out, lines


def _linked(client: Any, fields: dict, prefix: str = "",
            there: Optional[dict] = None) -> tuple:
    """The ids of the wellplates and research plans a screen groups.

    Each one is read first: the server links whatever id it is given and
    does not say when there is none.
    """
    out, lines = {}, []
    for element, load in (
            ("wellplate", lambda i: io.load(client, "wellplate", i)),
            ("research_plan", lambda i: client.element("research_plans", i))):
        old = list((there or {}).get(element) or [])
        for wanted in eln_work._ids(fields.get(f"{prefix}{element}s"),
                                    f"{prefix}{element}s"):
            if wanted in old:
                raise WorkError(f"{element} {wanted} is on the screen already")
            lines.append(f"with {element.replace('_', ' ')} "
                         f"{io.label(load(wanted))!r} (id {wanted})")
            old.append(wanted)
        out[element] = old
    return out, lines


def _check_links(links: dict) -> Any:
    def verify(row: dict) -> list:
        return [f"{element} {wanted} is not on the screen"
                for element, ids in links.items() for wanted in ids
                if wanted not in {r.get("id") for r in row.get(f"{element}s")
                                  or []}]
    return verify


def create_screen(client: Any, fields: dict, collection: dict) -> ElementPlan:
    eln_work._known(fields, {"name", "description", "wellplates",
                             "research_plans", *_SCREEN_TEXT},
                    "create_screen")
    if not str(fields.get("name") or "").strip():
        raise WorkError("a screen needs a name")
    texts, lines = _texts({}, fields, _SCREEN_TEXT)
    links, said = _linked(client, fields)
    body = {**{k: "" for k in _SCREEN_TEXT},
            "description": eln_work._delta(""), **texts,
            "collection_id": collection["id"],
            "wellplate_ids": links["wellplate"],
            "research_plan_ids": links["research_plan"],
            "component_graph_data": {"nodes": [], "edges": []},
            "user_labels": [], "container": root_container(fresh_id=False)}
    linked = _check_links(links)
    return ElementPlan(
        "create_screen", "screen", texts["name"],
        [Step("POST", "/api/v1/screens", body, "screen.create")],
        [f"new screen {texts['name']!r} in collection "
         f"{collection['label']!r}"] + lines[1:] + said,
        collection_id=collection["id"],
        verify=lambda row: io.differences(row, texts) + linked(row))


def update_screen(client: Any, screen_id: int, fields: dict) -> ElementPlan:
    eln_work._known(fields, {"name", "description", "append_description",
                             "add_wellplates", "add_research_plans",
                             *_SCREEN_TEXT}, "update_screen")
    row = io.load(client, "screen", screen_id, change=True)
    there = {}
    for element in ("wellplate", "research_plan"):
        rows = row.get(f"{element}s")
        if not isinstance(rows, list) or any(
                not isinstance((r or {}).get("id"), int) for r in rows):
            raise WorkError(f"the notebook did not name every {element} of "
                            "this screen; an update would unlink the rest")
        there[element] = [r["id"] for r in rows]
    texts, lines = _texts(row, fields, _SCREEN_TEXT)
    links, said = _linked(client, fields, "add_", there)
    if not lines + said:
        raise WorkError("nothing to change was given")
    body = {**texts, "wellplate_ids": links["wellplate"],
            "research_plan_ids": links["research_plan"],
            "user_labels": row.get("user_labels") or [],
            "container": eln_work._same_root(row, f"screen {screen_id}")}
    linked = _check_links(links)
    return ElementPlan(
        "update_screen", "screen", io.label(row),
        [Step("PUT", f"/api/v1/screens/{screen_id}", body, "screen.update")],
        [f"change screen {io.label(row)!r} (id {screen_id}); its "
         f"wellplates ({len(there['wellplate'])}) and research plans "
         f"({len(there['research_plan'])}) stay"] + lines + said,
        element_id=screen_id,
        verify=lambda now: io.differences(
            now, {**texts, "user_labels": body["user_labels"]}) + linked(now))


# ---------------------------------------------------------------------------
# From a tool call to a plan, and out
# ---------------------------------------------------------------------------

def build(client: Any, args: dict, refuse: Any = None) -> ElementPlan:
    """The plan one tool call asks for. Reads; writes and files nothing.

    Same arguments as :func:`delfin.lab.eln_work.build`; ``refuse`` is taken
    for that reason only, since no action here reads a local file.
    """
    from . import eln_elements_more

    action = str(args.get("action") or "").strip()
    if action not in ACTIONS:
        raise WorkError(f"action {action!r} is not one of "
                        + ", ".join(ACTIONS))
    fields = args.get("fields") or {}
    if not isinstance(fields, dict):
        raise WorkError("fields is a JSON object")
    make = globals().get(action) or getattr(eln_elements_more, action)
    verb, _, element = action.partition("_")
    if verb == "create":
        collection = eln_work._collection(client, args.get("collection"))
        if collection["is_locked"] or collection["label"] == "All":
            raise WorkError("name a collection of its own; every element is "
                            "in 'All' as well")
        return _in_full(make(client, fields, collection))
    if args.get("id") in (None, "", []):
        raise WorkError("give the id of the element")
    wanted = args["id"]
    if isinstance(wanted, list):
        if len(wanted) != 1:
            raise WorkError(f"{action} changes one element at a time")
        wanted = wanted[0]
    return _in_full(make(client, io.element_id(element, wanted), fields))


def _in_full(plan: ElementPlan) -> ElementPlan:
    """A name or note may hold an invisible character; the person sees it."""
    plan.lines = [eln_work._full(line) for line in plan.lines]
    return plan


class _Recorder:
    """The client, keeping what the server answered to the approved writes."""

    def __init__(self, client: Any) -> None:
        self._client = client
        self.answers: list = []

    def __getattr__(self, name: str) -> Any:
        return getattr(self._client, name)

    def send_approved(self, *args: Any, **kwargs: Any) -> Any:
        answer = self._client.send_approved(*args, **kwargs)
        self.answers.append(answer.body)
        return answer


def _unregistered(plan: ElementPlan) -> str:
    """Why the shared tables do not cover ``plan`` yet, or ""."""
    for step in plan.steps:
        # `eln_write._unverified` refuses this too; asked here first so the
        # answer names the table that lacks the entry.
        if step.shape not in eln_api.UNVERIFIED:
            return f"the shape {step.shape} is not in eln_api.UNVERIFIED"
        route = eln_routes.match_route(step.method, step.path)
        if route is None or not route.writes or route.person_only:
            return (f"{step.method} {step.path} is not a write "
                    "eln_routes.ELN_ROUTES lists")
    return ""


def submit(client: Any, plan: ElementPlan, *, approval: str = "",
           session: str = "") -> dict:
    """``eln_work.submit`` for these types: file, or send once and read back."""
    why = _unregistered(plan)
    if why:
        raise eln_write.WriteRefused(
            f"{why}. Nothing was filed and nothing was sent.",
            code="refused_shape_unregistered",
            draft={"action": plan.action, "element": plan.element,
                   "changes": plan.lines})
    recorder = _Recorder(client)
    out = eln_work.submit(recorder, plan, approval=approval, session=session)
    answer = recorder.answers[-1] if recorder.answers else None
    if isinstance(answer, dict) and answer.get("errors"):
        # `device_description_api.rb` answers a refused save with HTTP 200.
        raise eln_write.WriteRefused(
            f"the server did not save it: {eln_work._shown(answer['errors'])}."
            " The approval is used up.", code="refused_by_server",
            draft={"action": plan.action, "element": plan.element,
                   "changes": plan.lines}, request_id=str(approval),
            digest=out["digest"])
    element_id = plan.element_id
    if element_id is None:
        element_id = made_id(plan.element, answer)
    if element_id is None:
        out["not_confirmed"] = ["the server's answer named no new id"]
        return out
    out["id"] = element_id
    try:
        row = io.load(client, plan.element, element_id)
        out["not_confirmed"] = plan.verify(row) if plan.verify else []
    except (eln_api.ClientError, WorkError) as exc:
        out["not_confirmed"] = [f"the element could not be read back: {exc}"]
    return out


def made_id(element: str, answer: Any) -> Any:
    """The id in a create's answer, which is not wrapped for every type."""
    root = io.KINDS[element].root
    row = answer.get(root) if root and isinstance(answer, dict) else answer
    return row.get("id") if isinstance(row, dict) else None


def view(element: str, row: dict) -> dict:
    """One element for reading: a plate lists its used wells, by name."""
    out = {k: v for k, v in row.items()
           if k not in ("container", "wells", "wellplates", "research_plans",
                        "properties_release", "element_klass")}
    if element == "wellplate":
        titles = row.get("readout_titles") or ["Readout"]
        out["wells"] = {}
        for well in row.get("wells") or []:
            sample = well.get("sample") or {}
            used = {
                "sample": (f"{io.label(sample)} (id {sample.get('id')})"
                           if sample else ""),
                "readouts": {t: _said(r) for t, r in
                             zip(titles, well.get("readouts") or [])
                             if _said(r)},
                "additive": well.get("additive"),
                "color": well.get("color_code")}
            if any(used.values()):
                at = well["position"]
                out["wells"][well_name(at["x"], at["y"])] = {
                    "label": well.get("label"), **used}
    if element == "screen":
        for key in ("wellplates", "research_plans"):
            out[key] = [f"{io.label(r)} (id {r.get('id')})"
                        for r in row.get(key) or []]
    out["analyses"] = eln_work.analyses(row)
    return eln_work.readable(out)
