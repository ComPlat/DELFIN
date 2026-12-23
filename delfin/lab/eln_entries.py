"""Several related notebook entries as one request, approved once.

Input: ``fields = {"entries": [...]}``, each entry with an ``action``
(:data:`MEMBERS`), its ``fields`` as :mod:`eln_work` takes them, and a short
``ref``. A later entry names an earlier one as ``"@ref"``: a new starting
material in a reaction, the reaction in its plan. Output: one approval that
shows every entry in full, then every entry sent once, in order.

WHEN A PART FAILS. The first part that is refused or not answered ends the
run. What was written stays: taking it out again would be a delete, which is
a person's action. The error names what is in the notebook, what failed and
what was not sent. The same call, repeated without an approval, is recognised
and files a new request for the missing parts only; the failed part may be
corrected, a part that is in the notebook may not be changed that way.

NO PART TWICE. Each part is recorded in the lab's ledger as ``sending``
before its request goes out and as ``sent`` with its id afterwards. A part
whose answer never came may or may not have arrived, so before it is offered
again the collection is read: one element of its name that was not there
before the send is that part, none means it did not arrive, several are
refused with their ids. A call that repeats entries of a finished request is
refused as ``already_sent``. ``fields.start_over`` sets both aside, and then
the approval says that these entries were sent before.

REACTION PRODUCTS. ``"@ref.product"`` (or ``product2``) is the product of an
earlier reaction, so the next step starts from it. A product may carry its
label, melting range and ``analyses``, a sample its ``analyses``, a reaction
its ``literature``: each becomes a part of its own, sent after the element it
belongs to with the id the notebook gave. Those parts are approved with the
rest; what is read from the new element before they are sent are its ids and
the values an update has to send back.

HUMAN WORDING. ``8,1 ml`` is read as 8.1 mL; ``1,234 g`` is not, because it
has two readings. An amount may be a list of statements about one portion
(``["122 mg", "1.0 mmol"]``): the first is entered, and the call is refused as
contradictory when they, or an amount and an equivalent, differ by more than
:data:`TOLERANCE`. What nobody gave is listed as empty, never filled in.
"""

from __future__ import annotations

import copy
import hashlib
import json
import re
from typing import Any, Callable, Optional

from . import eln_api, eln_details, eln_work, eln_write
from .eln_details import _point
from .eln_work import Plan, WorkError

ACTIONS = ("create_entries",)

#: What one part may be. Nothing here changes an element that has content.
MEMBERS = ("create_sample", "create_reaction", "create_research_plan",
           "add_literature")
_MAKES = {"create_sample": "sample", "create_reaction": "reaction",
          "create_research_plan": "research_plan"}
#: Parts made from ``analyses`` and a product's own values. They are written
#: to elements of the same request only.
_ON_NEW = ("update_sample", "add_analysis")
_PRODUCT_FIELDS = ("external_label", "melting_point", "boiling_point",
                   "description", "location", "cas")

MAX_ENTRIES = 40
MAX_PARTS = 200

#: An element that does not exist yet stands in the approved request as this
#: number plus 1000 times its place; its k-th product is 10 k above that, and
#: the root and ``analyses`` containers of either follow it as + 1 and + 2.
#: The real id takes its place when it is sent.
_PENDING_ID = 10 ** 15

#: How far two statements about one amount may differ. A rounded equivalent
#: or molar mass stays inside it.
TOLERANCE = 0.05

#: Seconds without progress after which a run counts as ended. Two requests
#: may be waiting for their timeout.
_RUNNING_S = 180.0

#: Most elements of a collection that are compared by name, in pages of 100.
_LOOK_PAGES = 20

#: Finished requests are remembered this long, to refuse a repeat.
_KEEP_S = 30 * 86400.0

_LEDGER = "eln_batches"


# ---------------------------------------------------------------------------
# What a person writes
# ---------------------------------------------------------------------------

_NUMBERS = ("amount", "real_amount", "purity", "density", "molarity",
            "equivalent", "coefficient")
_HOURS = {"stunde": "h", "stunden": "h", "std": "h", "std.": "h",
          "tag": "d", "tage": "d", "minute": "min", "minuten": "min",
          "woche": "w", "wochen": "w", "sekunden": "s"}


def _duration(value: Any) -> Any:
    text = str(value).strip()
    got = re.fullmatch(r"(\d+(?:[.,]\d+)?)\s*([^\d\s]+)", text)
    if not got:
        raise WorkError(
            f"duration {text!r} names no number of hours. Ask for it, or "
            "leave duration out and keep the wording in description")
    unit = _HOURS.get(got.group(2).lower(), got.group(2))
    return f"{got.group(1).replace(',', '.')} {unit}"


def _reworded(item: dict) -> tuple:
    """``(fields for eln_work, {key: further statements})``."""
    out, more = dict(item), {}
    if isinstance(out.get("density"), str):
        out["density"] = re.sub(r"\s*(g/m[lL]|g/cm(3|³)|kg/[lL])\s*$", "",
                                out["density"])
    for key in _NUMBERS:
        if out.get(key) is None:
            continue
        out[key] = _point(out[key])
        if key in ("amount", "real_amount") and isinstance(out[key], list):
            if not out[key]:
                raise WorkError(f"{key} is an empty list")
            out[key], more[key] = out[key][0], out[key][1:]
    if out.get("duration") is not None:
        out["duration"] = _duration(out["duration"])
    return out, more


_TAGS = {"sup": ("script", "super"), "sub": ("script", "sub"),
         "i": ("italic", True), "b": ("bold", True)}


def _rich(text: Any) -> dict:
    """``<sup>13</sup>C`` and the like as the notebook's formatted text.

    Only complete pairs of the four tags count; "p < 0.05" stays as it is.
    """
    ops: list = []

    def put(piece: str, attributes: dict) -> None:
        while piece:
            got = re.search(r"<(sup|sub|i|b)>(.*?)</\1>", piece, re.DOTALL)
            plain = piece[:got.start()] if got else piece
            if plain:
                ops.append({"insert": plain, **(
                    {"attributes": attributes} if attributes else {})})
            if not got:
                return
            key, value = _TAGS[got.group(1)]
            put(got.group(2), {**attributes, key: value})
            piece = piece[got.end():]

    put(str(text), {})
    if not ops or ops[-1].get("attributes") or not ops[-1]["insert"].endswith(
            "\n"):
        ops.append({"insert": "\n"})
    # As eln_work writes a plain text: one piece with its line end.
    if len(ops) == 2 and not ops[0].get("attributes"):
        ops = [{"insert": ops[0]["insert"] + "\n"}]
    return {"ops": ops}


def _format(plan: Plan, fields: dict) -> None:
    """Put the formatted text where :mod:`eln_work` wrote it plainly."""
    body = plan.steps[0].body
    if plan.action == "create_reaction":
        for key in ("description", "observation"):
            if fields.get(key) is not None:
                body[key] = plan.expect[key] = _rich(fields[key])
    elif plan.action == "create_research_plan" and fields.get("text"):
        body["body"][0]["value"] = _rich(fields["text"])
    elif plan.action == "add_analysis" and fields.get("text"):
        analysis = body["container"]["children"][0]["children"][0]
        analysis["extended_metadata"]["content"] = _rich(fields["text"])


def _in_full(lines: list, fields: Any) -> list:
    """``lines`` with every text the plan shortened written out."""
    long: list = []

    def walk(node: Any) -> None:
        if isinstance(node, dict):
            node = list(node.values())
        if isinstance(node, list):
            for value in node:
                walk(value)
        elif isinstance(node, str):
            text = " ".join(node.split())
            if eln_work._shown(text) != text:
                long.append((eln_work._shown(text), text))

    walk(fields)
    # The longest first: one text may be the beginning of another.
    for short, text in sorted(set(long), key=lambda p: -len(p[1])):
        lines = [line[:-len(short)] + text if line.endswith(short) else line
                 for line in lines]
    return lines


# ---------------------------------------------------------------------------
# Do the numbers agree
# ---------------------------------------------------------------------------

def _agree(what: str, first: tuple, second: tuple) -> None:
    (said, a), (said_too, b) = first, second
    if a is None or b is None or not max(a, b):
        return
    if abs(a - b) > TOLERANCE * max(a, b):
        raise WorkError(
            f"contradictory amounts for {what}: {said} is {_mmol(a)}, "
            f"{said_too} is {_mmol(b)}. Ask which one is right")


def _mmol(moles: float) -> str:
    return f"{moles * 1000:.4g} mmol"


def _in_moles(value: Any, fact: dict) -> Optional[float]:
    return eln_work._moles(*eln_work.amount(value), fact.get("weight"),
                           purity=fact.get("purity"),
                           density=fact.get("density"),
                           molarity=fact.get("molarity"))


def _compare(what: str, item: dict, more: dict, fact: dict) -> list:
    """Refuse statements that disagree; a line for each that was checked."""
    lines = []
    for key, others in more.items():
        base = _in_moles(item[key], fact)
        for other in others:
            got = _in_moles(other, fact)
            _agree(what, (str(item[key]), base), (str(other), got))
            lines.append(f"{what}: also given as {other}, "
                         + ("which agrees" if None not in (base, got)
                            else "which could not be compared (density or "
                                 "structure missing)"))
    return lines


def _elements(formula: str) -> dict:
    text = re.sub(r"[\s.·*]|[+-]\d*$", "", formula)
    if not re.fullmatch(r"([A-Z][a-z]?\d*)+", text):
        raise WorkError(f"formula {formula!r}: write a plain sum formula such "
                        "as C14H14N2O2")
    out: dict = {}
    for symbol, number in re.findall(r"([A-Z][a-z]?)(\d*)", text):
        out[symbol] = out.get(symbol, 0) + int(number or 1)
    return out


def _check_formula(item: dict, what: str) -> list:
    """Takes ``formula`` out of ``item`` and holds it against the structure."""
    said = item.pop("formula", None)
    if said in (None, ""):
        return []
    if not item.get("smiles"):
        raise WorkError(f"{what}: a formula is checked against a structure, "
                        "and none is given")
    drawn = eln_work.structure(item["smiles"])["formula"]
    if _elements(str(said)) != _elements(drawn):
        raise WorkError(f"{what}: the structure is {drawn}, not {said}. Check "
                        "the structure")
    return [f"{what}: the structure has the stated formula {drawn}"]


def _check_reaction(client: Any, more: list) -> list:
    """Amounts against equivalents and yields of one reaction."""
    seen, lines = [], []
    for group, item, extra in more:
        entry, fact, _line = eln_work._material(client, group, item, 0)
        what = _called(item, client)
        lines += _compare(what, item if isinstance(item, dict) else {},
                          extra, fact)
        seen.append((group, item if isinstance(item, dict) else {}, fact,
                     what, entry))
    # As create_reaction picks it: the marked one, else the first.
    chosen = ([s for s in seen if s[4]["reference"]]
              or [s for s in seen if s[0] == "starting_materials"])[:1]
    base = _in_moles(chosen[0][1]["amount"], chosen[0][2]) \
        if chosen and chosen[0][1].get("amount") is not None else None
    for group, item, fact, what, entry in seen:
        key = "real_amount" if group == "products" else "amount"
        if group in ("solvents", "purification_solvents"):
            continue
        have = _in_moles(item[key], fact) if item.get(key) is not None \
            else None
        if chosen and item is chosen[0][1]:
            continue
        if base and have is not None and entry.get("equivalent") is not None:
            wanted = entry["equivalent"] * base * (
                entry["coefficient"] if group == "products" else 1)
            _agree(what, (str(item[key]), have),
                   (f"{entry['equivalent']:g} "
                    + ("yield" if group == "products" else "equiv"), wanted))
        if (group == "products" and base and have is not None
                and have > base * (entry["coefficient"] or 1) * 1.0001):
            lines.append(f"{what}: the isolated amount is above 100 % yield")
    return lines


def _called(item: Any, client: Any) -> str:
    if isinstance(item, dict):
        if item.get("name"):
            return repr(str(item["name"]))
        item = item.get("smiles") or item.get("sample_id")
    if str(item).isdigit():
        return repr(eln_work._label(client.element("samples", int(item))))
    return repr(str(item))


def _left_empty(plan: Plan, more: list, client: Any) -> list:
    """The amounts nobody gave, by name."""
    if plan.action != "create_reaction":
        return []
    body, empty, only = plan.steps[0].body["materials"], [], []
    place: dict = {}
    for group, item, _extra in more:
        index = place[group] = place.get(group, -1) + 1
        if group != "products" and body[group][index].get(
                "target_amount_value") is None:
            known = isinstance(item, dict) and item.get("equivalent")
            (only if known else empty).append(_called(item, client))
    return ([f"no amount for {', '.join(empty)}; it stays empty"]
            if empty else []) + (
        [f"only the equivalent for {', '.join(only)}, no mass or volume"]
        if only else [])


# ---------------------------------------------------------------------------
# Entries that refer to each other
# ---------------------------------------------------------------------------

class _Planned:
    """The client, with the elements of this request already in it.

    Reads only: a request built against it carries :data:`_PENDING_ID`
    numbers, which :func:`_real` replaces before anything is sent.
    """

    def __init__(self, client: Any) -> None:
        self._client = client
        self.rows: dict = {}

    def element(self, element: str, element_id: Any) -> dict:
        row = self.rows.get(int(element_id))
        return copy.deepcopy(row) if row is not None \
            else self._client.element(element, element_id)

    def __getattr__(self, name: str) -> Any:
        return getattr(self._client, name)


def _references(entry: dict, put: Callable) -> dict:
    """``entry["fields"]`` with ``put(kind, ref)`` for every ``"@ref"``.

    References are read only where an id belongs. "@" in a text is text.
    """
    fields = dict(entry["fields"])

    def one(kind: str, value: Any) -> Any:
        if isinstance(value, str) and value.strip().startswith("@"):
            return put(kind, value.strip()[1:])
        return value

    if entry["action"] == "create_reaction" and isinstance(
            fields.get("materials"), dict):
        groups = {}
        for group, items in fields["materials"].items():
            out = []
            for item in items if isinstance(items, list) else [items]:
                if isinstance(item, dict):
                    item = dict(item)
                    if "sample_id" in item:
                        item["sample_id"] = one("sample", item["sample_id"])
                    elif str(item.get("smiles") or "").startswith("@"):
                        item["sample_id"] = one("sample", item.pop("smiles"))
                else:
                    item = one("sample", item)
                out.append(item)
            groups[group] = out
        fields["materials"] = groups
    if entry["action"] == "create_research_plan":
        for kind in ("sample", "reaction"):
            value = fields.get(f"link_{kind}s")
            if value not in (None, "", []):
                fields[f"link_{kind}s"] = [one(kind, v) for v in (
                    value if isinstance(value, list) else [value])]
    return fields


def _read(args: dict) -> tuple:
    """The entries of a call, checked for shape, and ``start_over``."""
    fields = args.get("fields") or {}
    if not isinstance(fields, dict):
        raise WorkError("fields is a JSON object")
    eln_work._known(fields, {"entries", "start_over"}, "create_entries")
    given = fields.get("entries")
    if not isinstance(given, list) or not given:
        raise WorkError('entries is a list such as [{"ref": "acid", "action": '
                        '"create_sample", "fields": {...}}]')
    if len(given) > MAX_ENTRIES:
        raise WorkError(f"{len(given)} entries are more than a person can "
                        f"check at once (at most {MAX_ENTRIES})")
    out, refs = [], set()
    for place, item in enumerate(given, 1):
        if not isinstance(item, dict):
            raise WorkError(f"entry {place} is not an object")
        eln_work._known(item, {"ref", "action", "fields", "element", "id"},
                        f"entry {place}")
        action = str(item.get("action") or "")
        if action not in MEMBERS:
            raise WorkError(f"entry {place}: {action!r} is not one of "
                            + ", ".join(MEMBERS))
        ref = str(item.get("ref") or f"entry{place}").lstrip("@").strip()
        if re.search(r"\.product\d*$", ref):
            raise WorkError(f"{ref!r}: '.product' names a reaction's product; "
                            "call the entry something else")
        if ref in refs:
            raise WorkError(f"two entries are called {ref!r}")
        refs.add(ref)
        own = item.get("fields")
        if not isinstance(own, dict) or not own:
            raise WorkError(f"entry {ref!r} has no fields")
        _no_stand_in(item)
        out += _expanded({
            "ref": ref, "action": action, "fields": own,
            "element": str(item.get("element") or "").strip().lower()
            .rstrip("s"), "id": item.get("id")})
    if len(out) > MAX_PARTS:
        raise WorkError(f"with their analyses and references these are "
                        f"{len(out)} parts (at most {MAX_PARTS}); split them")
    return out, fields.get("start_over") is True


def _expanded(entry: dict) -> list:
    """An entry, then a part for each thing that hangs on its element."""
    fields, ref = dict(entry["fields"]), entry["ref"]
    name, out = str(fields.get("name") or "").strip(), []

    def part(action: str, target: str, own: Any, called: str) -> None:
        if not isinstance(own, dict) or not own:
            raise WorkError(f"entry {ref!r}: {called} is an object with "
                            "fields")
        out.append({"ref": f"{ref}: {called}", "action": action,
                    "fields": own, "element": "", "id": f"@{target}",
                    "called": f"{name}: {called}"})

    def analyses(target: str, given: Any, of: str) -> None:
        for item in given if isinstance(given, list) else [given]:
            title = str((item.get("name") or item.get("kind") or "").strip()
                        if isinstance(item, dict) else "")
            if not title:
                raise WorkError(f"entry {ref!r}: an analysis is an object "
                                "with name, kind and text")
            part("add_analysis", target, {**item, "name": title},
                 f"{of}analysis {title}")

    if entry["action"] == "create_sample" and fields.get("analyses"):
        analyses(ref, fields.pop("analyses"), "")
    if entry["action"] == "create_reaction":
        papers = fields.pop("literature", None) or []
        for paper in papers if isinstance(papers, list) else [papers]:
            part("add_literature", ref, paper, "reference")
            out[-1].pop("called")
        groups = fields.get("materials")
        made = groups.get("products") if isinstance(groups, dict) else None
        if made:
            kept = []
            for number, item in enumerate(
                    made if isinstance(made, list) else [made], 1):
                if isinstance(item, dict):
                    item = dict(item)
                    own = {k: item.pop(k) for k in _PRODUCT_FIELDS
                           if k in item}
                    own = {k: v for k, v in own.items()
                           if v not in (None, "", [])}
                    more = item.pop("analyses", None)
                    of = "product" + (str(number) if number > 1 else "")
                    if (own or more) and not item.get("smiles"):
                        raise WorkError(
                            f"entry {ref!r}: {', '.join(own) or 'analyses'} "
                            "go with a new product. This one is a sample of "
                            "its own; give them there")
                    if own:
                        part("update_sample", f"{ref}.{of}", own,
                             f"{of} details")
                    if more:
                        analyses(f"{ref}.{of}", more, f"{of} ")
                kept.append(item)
            fields["materials"] = {**groups, "products": kept}
    return [{**entry, "fields": fields}] + out


def _no_stand_in(node: Any) -> None:
    """A number in the range of the stand-ins would be replaced on sending."""
    if isinstance(node, dict):
        node = list(node.values())
    if isinstance(node, list):
        for value in node:
            _no_stand_in(value)
    elif not isinstance(node, bool) and (
            isinstance(node, int) or (isinstance(node, str)
                                      and node.strip().isdecimal())):
        if int(node) >= _PENDING_ID:
            raise WorkError(f"{node} is not an id of this notebook")


def _name(entry: dict) -> str:
    fields = entry["fields"]
    if entry.get("called"):
        return entry["called"]
    if entry["action"] == "add_literature":
        return str(fields.get("title") or fields.get("doi")
                   or fields.get("url") or "")
    return str(fields.get("name") or "").strip()


def _split(ref: str) -> tuple:
    """``"rxn.product2"`` -> ``("rxn", ".product", 2)``."""
    got = re.fullmatch(r"(.+)(\.product)(\d*)", ref)
    return (got.group(1), got.group(2), int(got.group(3) or 1)) if got \
        else (ref, "", 0)


def _key(action: str, name: str, print_: str) -> tuple:
    """What makes two parts the same one: an element its name, anything that
    hangs on an element its content and place."""
    return (action, name) if action in _MAKES else (action, print_)


def _prints(entries: list, base_url: str, collection: Any) -> list:
    """What each entry says, as a digest that follows its references."""
    known: dict = {}
    for entry in entries:
        def put(_kind: str, ref: str) -> str:
            base, of, number = _split(ref)
            return f"@{known.get(base, base)}{of}{number if of else ''}"
        target = entry["id"]
        if isinstance(target, str) and target.startswith("@"):
            target = put("", target[1:])
        blob = json.dumps(
            [eln_api.display_url(base_url), collection, entry["action"],
             entry["element"], target, _references(entry, put)],
            sort_keys=True, separators=(",", ":"), default=str)
        known[entry["ref"]] = hashlib.sha256(blob.encode()).hexdigest()
    return [known[e["ref"]] for e in entries]


# ---------------------------------------------------------------------------
# The ledger
# ---------------------------------------------------------------------------

def _mine(doc: dict, client: Any, collection: Any) -> list:
    from . import store
    who, url = store.person(), eln_api.display_url(client.base_url)
    return sorted((r for r in (doc.get(_LEDGER) or {}).values()
                   if r["person"] == who and r["base_url"] == url
                   and r["collection_id"] == collection),
                  key=lambda r: r["touched"], reverse=True)


def _earlier(client: Any, collection: Any, entries: list, prints: list,
             start_over: bool = False) -> Optional[dict]:
    """The unfinished request this call continues, or None.

    Raises when the call repeats a finished one. With ``start_over`` only a
    request that was itself begun that way is continued: a repeat after a
    failure must not begin a third time.
    """
    from . import store
    names = {(e["action"], _name(e)) for e in entries
             if e["action"] in _MAKES}
    for rec in _mine(store.snapshot(), client, collection):
        if start_over and not (rec.get("start_over")
                               and rec["status"] != "done"):
            continue
        # A reference or an analysis alone says nothing: the same paper may
        # belong to another reaction.
        begun = [p for p in rec["parts"] if p["state"] != "waiting"
                 and p["action"] in _MAKES]
        if rec["status"] == "done":
            again = [p for p in begun if p["print"] in prints]
            if again:
                raise eln_write.WriteRefused(
                    "already in the notebook from request "
                    f"{rec['id']}: {_listed(again)}. Nothing was filed. Name "
                    "them by id, or set start_over to true in fields when "
                    "the person wants them a second time.",
                    code="already_sent")
        elif any(
                p["print"] in prints or (p["action"], p["name"]) in names
                for p in begun):
            return rec
    return None


def _listed(parts: list) -> str:
    return ", ".join(f"{p['name']!r}"
                     + (f" (id {p['id']})" if p.get("id") else "")
                     for p in parts)


def _same_name(client: Any, collection: Any, action: str, name: str,
               seen: Optional[dict] = None) -> list:
    """The ids of the elements of this name in the collection.

    ``seen`` keeps what was read, for several names in one go.
    """
    if seen is not None and action in seen:
        rows = seen[action]
        return sorted(r["id"] for r in rows if isinstance(r, dict)
                      and str(r.get("name") or "").strip() == name)
    kind = _MAKES[action]
    if kind == "research_plan":
        rows = client.research_plans(collection, max_pages=_LOOK_PAGES)
    else:
        rows = client.search_all(kind + "s", eln_api.search_body(
            collection_id=collection), max_pages=_LOOK_PAGES)
    if len(rows) >= _LOOK_PAGES * eln_api.MAX_PER_PAGE:
        raise WorkError("this collection is too large to tell whether "
                        f"{name!r} arrived; look for it in the notebook")
    if seen is not None:
        seen[action] = rows
    return sorted(r["id"] for r in rows if isinstance(r, dict)
                  and str(r.get("name") or "").strip() == name)


def _settle(client: Any, rec: dict, part: dict) -> str:
    """Whether a part without a confirmed answer is in the notebook.

    Sets ``part["id"]`` when it is, and says what was found.
    """
    if part["action"] == "add_literature":
        return "sent again; the notebook keeps a reference only once"
    if part["action"] == "update_sample":
        return "sent again; it sets the same values"
    if part.get("before") is None:
        raise WorkError(f"it is not known whether {part['name']!r} arrived. "
                        "Look for it in the notebook")
    new = [i for i in _same_name(client, rec["collection_id"],
                                 part["action"], part["name"])
           if i not in part["before"]]
    if len(new) > 1:
        raise WorkError(f"{part['name']!r} may have arrived as one of the "
                        f"ids {', '.join(map(str, new))}. Ask the person to "
                        "look")
    if new:
        part["id"] = new[0]
        return (f"was not confirmed, but is in the notebook as id {new[0]}; "
                "not sent again")
    return "was looked for just now and is not in the notebook; sent again"


def _loose_ends(client: Any, collection: Any, names: list) -> list:
    """Parts of the last day whose fate is open and that this call does not
    name, as notes: a renamed entry must not hide one that arrived."""
    from . import store
    out = []
    for rec in _mine(store.snapshot(), client, collection):
        if rec["status"] == "done" or store.now() - rec["touched"] > 86400:
            continue
        for part in rec["parts"]:
            if part["state"] not in ("sending", "unclear") or part[
                    "action"] not in _MAKES or (
                    part["action"], part["name"]) in names:
                continue
            try:
                _settle(client, rec, part)
                if part["id"] is None:
                    continue
                found = f"is in the notebook as id {part['id']}"
            except WorkError as exc:
                found = f"is not settled: {exc}"
            out.append(f"NOTE: {part['name']!r} from request {rec['id']} got "
                       f"no answer when it was sent and {found}")
    return out


# ---------------------------------------------------------------------------
# The plan
# ---------------------------------------------------------------------------

class Batch:
    """The parts of one call: ``{entry, print, plan, id}``, in order."""

    def __init__(self, base_url: str, collection: dict,
                 record: Optional[dict], start_over: bool) -> None:
        self.base_url = eln_api.display_url(base_url)
        self.collection, self.record = collection, record
        self.start_over = start_over
        self.parts: list = []
        self.lines: list = []

    def missing(self) -> list:
        return [p for p in self.parts if p["plan"] is not None]

    def plan(self) -> Plan:
        """All that is missing as one plan, for its digest."""
        parts = self.missing()
        return Plan("create_entries", "entries",
                    ", ".join(p["name"] for p in parts),
                    [step for p in parts for step in p["plan"].steps],
                    self.lines, collection_id=self.collection["id"])


def build(client: Any, args: dict) -> Batch:
    """Read, check and describe every entry; writes and files nothing."""
    from . import store
    entries, start_over = _read(args)
    collection = eln_work._collection(client, args.get("collection"))
    prints = _prints(entries, client.base_url, collection["id"])
    names = [(e["action"], _name(e)) for e in entries]
    alike = [n + ((str(e["id"]),) if n[0] not in _MAKES else ())
             for e, n in zip(entries, names)]
    for name in alike:
        if alike.count(name) > 1:
            raise WorkError(f"two entries of the same kind are named "
                            f"{name[1]!r}; give each its own name")
    record = _earlier(client, collection["id"], entries, prints, start_over)
    if record and record["status"] == "running" and \
            store.now() - record["touched"] < _RUNNING_S:
        raise eln_write.WriteRefused(
            f"request {record['id']} is being sent just now; look again in "
            f"{int(_RUNNING_S / 60)} minutes. Nothing was filed.",
            code="in_progress")
    batch = Batch(client.base_url, collection, copy.deepcopy(record),
                  start_over)
    before = {} if record is None else {
        _key(p["action"], p["name"], p["print"]): p
        for p in batch.record["parts"] if p["state"] != "waiting"}
    planned = _Planned(client)
    ids: dict = {}
    for place, (entry, print_, name) in enumerate(
            zip(entries, prints, names), 1):
        part = {"entry": entry, "print": print_, "name": name[1],
                "plan": None, "id": None,
                "stand_in": _PENDING_ID + 1000 * place}
        batch.parts.append(part)
        head = f"{place}. {entry['ref']}: "
        old, note = before.get(_key(*name, print_)), ""
        if entry["action"] == "add_analysis":
            old, note = _on_it(planned, entry, ids, old)
            if note:
                batch.lines.append(f"{head}{note}")
                part["id"] = old["id"]
                continue
        elif old is not None:
            if old["state"] == "sent":
                note = "is in the notebook already" + (
                    f" as id {old['id']}" if old["id"] else "") \
                    + "; not sent again"
            else:
                note = _settle(client, record, old)
            part["id"] = old["id"]
            if old["state"] == "sent" or old["id"] is not None:
                if old["print"] != print_:
                    raise WorkError(
                        f"{name[1]!r} {note}, but this call gives it other "
                        "content. Leave its entry as it was sent, and change "
                        "it afterwards with an update")
                kind = _MAKES.get(entry["action"])
                ids[entry["ref"]] = (kind, old["id"])
                if kind == "reaction":
                    for number, made in enumerate(
                            _products(client, old["id"]), 1):
                        ids[f"{entry['ref']}.product{number}"] = ("sample",
                                                                  made)
                batch.lines.append(f"{head}{name[1]!r} {note}")
                continue
        try:
            plan, extra = _member(planned, entry, ids, collection)
        except WorkError as exc:
            if old is not None and entry["action"] == "add_literature" \
                    and "has this reference already" in str(exc):
                batch.lines.append(f"{head}{name[1]!r} was not confirmed, but "
                                   "is on its element; not sent again")
                continue
            raise WorkError(f"entry {entry['ref']!r}: {exc}") from None
        part["plan"] = plan
        kind = _MAKES.get(entry["action"])
        if kind:
            ids[entry["ref"]] = (kind, part["stand_in"])
            planned.rows[part["stand_in"]] = _will_be(
                plan, part["stand_in"], entry)
            for number, item in enumerate(_new_products(plan), 1):
                own = item.get("id") or part["stand_in"] + 10 * number
                ids[f"{entry['ref']}.product{number}"] = ("sample", own)
                if own >= _PENDING_ID:
                    planned.rows[own] = _made(item, own, entry, number)
        shown = plan.lines + extra + ([f"{name[1]!r} {note}"] if note else [])
        batch.lines.append(head + shown[0])
        batch.lines += [f"   - {line}" for line in
                        _in_full(shown[1:], entry["fields"])]
    batch.lines = [_readable(line, batch) for line in batch.lines]
    # ``_expanded`` names what hangs on an entry "<ref>: <what>".
    main = sum(": " not in p["entry"]["ref"] for p in batch.missing())
    batch.lines.insert(0, (
        f"{main} linked entries"
        + (f" and {len(batch.missing()) - main} parts that belong to them (product "
           "details, analyses, references)" if len(batch.missing()) > main else "")
        + f" in collection {collection['label']!r}, sent in this order. If "
        "one fails, the rest is not sent and what is there stays"))
    if start_over and record is None:
        try:
            old = _earlier(client, collection["id"], entries, prints)
            again = [] if old is None else [
                p for p in old["parts"] if p["state"] != "waiting"]
            warning = _listed(again)
        except eln_write.WriteRefused as exc:
            warning = str(exc).split(". Nothing")[0]
        if warning:
            batch.lines.insert(1, "SENT BEFORE, this writes them a second "
                                  f"time: {warning}")
    batch.lines += _loose_ends(client, collection["id"], names)
    return batch


def _member(client: Any, entry: dict, ids: dict, collection: dict) -> tuple:
    """``(plan, further lines)`` of one entry."""
    def put(kind: str, ref: str) -> int:
        base, of, number = _split(ref)
        made, value = ids.get(f"{base}{of}{number}" if of else ref,
                              (None, None))
        if value is None and base in ids:
            raise WorkError(f"'@{ref}': that reaction has no such product")
        if value is None:
            raise WorkError(f"'@{ref}' names no entry before this one")
        if kind and made != kind:
            raise WorkError(f"'@{ref}' is a {made}, not a {kind}" + (
                f"; its product is '@{ref}.product'"
                if (made, kind) == ("reaction", "sample") else ""))
        return value

    fields, action = _references(entry, put), entry["action"]
    if action in _ON_NEW:
        return _on_new(client, entry, put("sample", entry["id"][1:])), []
    if action == "add_literature":
        target, element = entry["id"], entry["element"]
        fresh = isinstance(target, str) and target.startswith("@")
        if fresh:
            ref = target[1:]
            target = put("", ref)
            element = "sample" if _split(ref)[1] else ids[ref][0]
            fresh = target >= _PENDING_ID
        wanted = eln_work._ids(target, "id")
        if len(wanted) != 1 or element not in eln_work._PLURAL:
            raise WorkError("a reference names its element: id is '@ref', or "
                            "element and id of one that is there")
        return eln_details.add_literature(client, element, wanted[0], fields,
                                          fresh=fresh), []
    fields, more = _reworded(fields)
    items: list = []
    lines: list = []
    if action == "create_reaction" and isinstance(fields.get("materials"),
                                                  dict):
        groups: dict = {g: [] for g in fields["materials"]}
        eln_work._known(groups, set(eln_work.GROUPS), "materials")
        for group in eln_work.GROUPS:
            for item in fields["materials"].get(group) or []:
                extra: dict = {}
                if isinstance(item, dict):
                    item, extra = _reworded(item)
                    lines += _check_formula(item, _called(item, client))
                groups[group].append(item)
                items.append((group, item, extra))
        fields["materials"] = groups
    if action == "create_sample":
        lines += _check_formula(fields, repr(str(fields.get("name"))))
    if action == "create_sample" and more:
        got = eln_work.structure(fields["smiles"]) if fields.get("smiles") \
            else {}
        values, _ = eln_work._sample_values(fields)
        lines += _compare(repr(str(fields.get("name"))), fields, more, {
            "weight": got.get("weight"), "purity": values.get("purity", 1.0),
            "density": values.get("density"),
            "molarity": values.get("molarity_value")})
    if items:
        lines += _check_reaction(client, items)
    plan = getattr(eln_work, action)(client, fields, collection)
    _format(plan, fields)
    if action == "create_research_plan" and fields.get("table"):
        # The plan names only the columns; a person approves the cells too.
        lines += ["row: " + " | ".join("" if v is None else str(v) for v in r)
                  for r in fields["table"]["rows"]]
    return plan, lines + _left_empty(plan, items, client)


def _on_new(client: Any, entry: dict, target: int) -> Plan:
    """The plan of a part that is written to an element of this request."""
    fields = dict(entry["fields"])
    if entry["action"] == "update_sample":
        row = client.element("samples", target)
        if row.get("user_labels"):
            raise WorkError(f"{eln_work._label(row)!r} has labels by now, "
                            "which this update would take off; change it with "
                            "update_sample")
        return eln_work.update_sample(client, target, _reworded(fields)[0])
    plan = eln_work.add_analysis(client, "sample", target, fields, [])
    _format(plan, fields)
    return plan


def _on_it(client: Any, entry: dict, ids: dict, old: Optional[dict]) -> tuple:
    """``(part, note)`` when an analysis of this name is on its sample."""
    base, of, number = _split(entry["id"][1:])
    target = ids.get(f"{base}{of}{number}" if of else base, (None, None))[1]
    if target is None or target >= _PENDING_ID:
        return old, ""
    name = entry["fields"]["name"]
    found = [a for a in eln_work.analyses(client.element("samples", target))
             if a["name"] == name]
    if not found:
        return old, ""
    if old is None:
        raise WorkError(f"sample {target} has an analysis {name!r} already, "
                        "and it was not sent with this content. Look at it in "
                        "the notebook")
    return {**old, "id": found[-1]["id"]}, (
        f"{_name(entry)!r} is in the notebook already; not sent again")


def _products(client: Any, reaction_id: Any) -> list:
    """The sample ids of a reaction's products, in their order."""
    rows = [m for m in client.element("reactions", reaction_id).get(
        "products") or [] if isinstance(m, dict) and m.get("id")]
    return [m["id"] for m in sorted(
        rows, key=lambda m: m.get("position") or 0)]


def _new_products(plan: Plan) -> list:
    return plan.steps[0].body["materials"]["products"] \
        if plan.action == "create_reaction" else []


def _box(stand_in: int) -> dict:
    """The containers the server gives every new element."""
    return {"id": stand_in + 1, "container_type": "root", "children": [
        {"id": stand_in + 2, "container_type": "analyses", "name": "",
         "description": "", "extended_metadata": {}, "children": []}]}


def _made(item: dict, stand_in: int, entry: dict, number: int) -> dict:
    """A product as later entries need to read it before it exists."""
    from rdkit import Chem
    from rdkit.Chem import Descriptors
    row = {k: v for k, v in item.items() if k not in ("molfile", "position")}
    row.update(id=stand_in, metrics="mmm", container=_box(stand_in),
               name=item.get("name") or f"product {number} of {_name(entry)}")
    if item.get("molfile"):
        row["molecule"] = {"molecular_weight": Descriptors.MolWt(
            Chem.MolFromMolBlock(item["molfile"]))}
    return row


def _will_be(plan: Plan, stand_in: int, entry: dict) -> dict:
    """The element as later entries need to read it before it exists."""
    body = plan.steps[0].body
    row = {k: v for k, v in body.items()
           if k not in ("container", "molfile", "materials", "body")}
    row.update(id=stand_in, metrics="mmm", container=_box(stand_in))
    if plan.element == "sample" and entry["fields"].get("smiles"):
        row["molecule"] = {"molecular_weight": eln_work.structure(
            entry["fields"]["smiles"])["weight"]}
    return row


def _readable(line: str, batch: Batch) -> str:
    """No stand-in number reaches the person."""
    for part in batch.parts:
        number, ref = str(part["stand_in"]), part["entry"]["ref"]
        line = line.replace(f"(id {number})", f"(new, entry {ref!r})") \
            .replace(number, f"{part['name']!r} (new, entry {ref!r})")
        base = re.escape(number[:-3])
        line = re.sub(rf"\(id {base}(\d\d)0\)", lambda m: (
            f"(new, product {int(m.group(1))} of entry {ref!r})"), line)
        line = re.sub(rf"{base}(\d\d)0", lambda m: (
            f"product {int(m.group(1))} of entry {ref!r}"), line)
    return line


class _Ids(dict):
    """Stand-in -> real id; a product's is read once it is needed."""

    def __init__(self, client: Any, known: dict) -> None:
        super().__init__(known)
        self._client = client

    def __contains__(self, number: Any) -> bool:
        if super().__contains__(number):
            return True
        base = number - number % 1000
        if number % 10 or not number % 1000 or not super().__contains__(base):
            return False
        for place, made in enumerate(
                _products(self._client, self[base]), 1):
            self[base + 10 * place] = made
        return super().__contains__(number)


def _real(node: Any, ids: dict) -> Any:
    """``node`` with each stand-in replaced by the id the notebook gave."""
    if isinstance(node, dict):
        return {k: _real(v, ids) for k, v in node.items()}
    if isinstance(node, list):
        return [_real(v, ids) for v in node]
    if isinstance(node, int) and node >= _PENDING_ID:
        if node not in ids:
            raise WorkError("a request still names an entry that was not "
                            "written")
        return ids[node]
    return node


# ---------------------------------------------------------------------------
# File, approve, send
# ---------------------------------------------------------------------------

def submit(client: Any, batch: Batch, *, approval: str = "",
           session: str = "") -> dict:
    """File the missing parts for a person, or send each once."""
    from . import store
    parts = batch.missing()
    if not parts:
        with store.state() as doc:
            _save(doc, batch, batch.record["id"], "done", store.now())
        return {"ok": True, "action": "create_entries", "nothing_to_send":
                True, "changes": batch.lines, "entries": _result(batch, []),
                "not_confirmed": []}
    whole = batch.plan()
    digest, person = whole.digest(client.base_url), store.person()
    draft = {"action": whole.action, "element": whole.element,
             "changes": batch.lines}
    for step in whole.steps:
        why = eln_details.gate(step)
        if why:
            raise eln_write.WriteRefused(
                f"{why} Nothing was filed and nothing was sent.",
                code="refused_shape_unverified", draft=draft)
    if not approval:
        rec = eln_write.file_request(
            digest_=digest, person=person, session=session,
            element=whole.element, base_url=client.base_url,
            body={"name": whole.name, "collection_id": whole.collection_id},
            changes=batch.lines)
        raise eln_write.WriteRefused(
            f"needs a person's approval: {batch.lines[0]} (every line is in "
            "draft.changes; show them all) -- at "
            f"{eln_api.display_url(client.base_url)} (request {rec['id']}, "
            f"digest {digest[:12]}). A person runs `delfin-agent eln approve "
            f"{rec['id']}`, then {eln_write.how_to_send(rec)}. Nothing was "
            "sent.",
            code="needs_approval", draft=draft, request_id=rec["id"],
            digest=digest)

    # Read before the approval is used: this is what tells an element that
    # arrived without an answer from one that was there all along.
    seen: dict = {}
    for part in parts:
        action = part["entry"]["action"]
        if action in _MAKES:
            try:
                part["before"] = _same_name(client, batch.collection["id"],
                                            action, part["name"], seen)
            except (WorkError, eln_api.ClientError):
                part["before"] = None
    key = batch.record["id"] if batch.record else str(approval)
    with store.state() as doc:
        held = (doc.get(_LEDGER) or {}).get(key)
        same = (held is None) if batch.record is None else (
            held is not None and held["touched"] == batch.record["touched"])
        why = "" if same else ("these entries were sent or changed by "
                               "another call meanwhile")
        why = why or eln_write.consume(doc, approval, digest_=digest,
                                       person=person, now=eln_write._now())
        if not why:
            _save(doc, batch, key, "running", store.now())
    if why:
        raise eln_write.WriteRefused(
            f"{why}. Nothing was sent.", code="refused_approval", draft=draft,
            request_id=str(approval), digest=digest)

    def mark(part: dict, state: str) -> None:
        part["state"] = state
        with store.state() as doc:
            _save(doc, batch, key, "running", store.now())

    ids = _Ids(client, {p["stand_in"]: p["id"] for p in batch.parts
                        if p["id"] is not None})
    sent: list = []
    for part in parts:
        step = part["plan"].steps[0]
        failed: Optional[BaseException] = None
        try:
            if part["entry"]["action"] in _ON_NEW:
                # Built again on the element as it is: the approved values
                # with its own container ids and the values it has to keep.
                step = _on_new(client, part["entry"], _real(
                    part["plan"].element_id, ids)).steps[0]
                body = step.body
            else:
                body = _real(step.body, ids)
            mark(part, "sending")
            answer = client.send_approved(step.method, step.path,
                                          digest=digest, body=body)
            if part["entry"]["action"] in _MAKES:
                made = answer.body.get(part["plan"].element) \
                    if isinstance(answer.body, dict) else None
                part["id"] = made.get("id") if isinstance(made, dict) \
                    else None
                if part["id"] is None:
                    raise eln_api.ClientError(
                        "the server's answer named no new id")
                ids[part["stand_in"]] = part["id"]
            mark(part, "sent")
        except (eln_api.ClientError, WorkError, OSError) as exc:
            failed = exc
        if failed is not None:
            status = getattr(failed, "status", None)
            part["state"] = "refused" if status and 400 <= status < 500 \
                else "unclear"
            with store.state() as doc:
                _save(doc, batch, key, "stopped", store.now())
            raise eln_write.WriteRefused(
                _stopped(batch, part, sent, failed),
                code="partly_sent" if sent else "refused_by_server",
                draft={**draft, "entries": _result(batch, sent)},
                request_id=str(approval), digest=digest) from failed
        sent.append(part)
    with store.state() as doc:
        _save(doc, batch, key, "done", store.now())
    missing = []
    for part in sent:
        missing += [f"{part['entry']['ref']}: {line}"
                    for line in _read_back(client, part, ids)]
    return {"ok": True, "request_id": str(approval), "digest": digest,
            "action": "create_entries", "changes": batch.lines,
            "entries": _result(batch, sent), "not_confirmed": missing}


def _read_back(client: Any, part: dict, ids: dict) -> list:
    plan = part["plan"]
    if part["entry"]["action"] in _MAKES:
        return eln_work.read_back(client, plan, part["id"])
    if part["entry"]["action"] in _ON_NEW:
        return eln_work.read_back(client, plan, _real(plan.element_id, ids))
    try:
        return eln_details.unconfirmed(client, plan,
                                       _real(plan.element_id, ids))
    except (eln_api.ClientError, WorkError) as exc:
        return [f"the reference could not be read back: {exc}"]


def _stopped(batch: Batch, part: dict, sent: list, why: Any) -> str:
    there = [p for p in batch.parts if p["id"] is not None
             and p is not part] + [p for p in sent if p["id"] is None]
    rest = [p for p in batch.missing() if p not in sent and p is not part]
    return (f"{part['name']!r} was "
            + ("refused" if part["state"] == "refused" else
               "sent without a clear answer, so it may or may not be in the "
               "notebook")
            + f": {why}. In the notebook: {_listed(there) or 'nothing'}. Not "
            f"sent: {_listed(rest) or 'nothing'}. The approval is used up. "
            "File the same eln_change call again, without an approval: it "
            "looks what is there and files only what is missing.")


def _result(batch: Batch, sent: list) -> list:
    return [{"ref": p["entry"]["ref"], "name": p["name"],
             "element": _MAKES.get(p["entry"]["action"],
                                   {"add_literature": "literature",
                                    "add_analysis": "analysis"}.get(
                                        p["entry"]["action"], "details")),
             "id": p["id"], "sent_now": any(p is s for s in sent)}
            for p in batch.parts]


def _save(doc: dict, batch: Batch, key: str, status: str,
          now: float) -> None:
    """Write the state of ``batch`` into the ledger, inside a transaction."""
    from . import store
    ledger = doc.setdefault(_LEDGER, {})
    for old in [k for k, r in ledger.items() if r["status"] == "done"
                and now - r["touched"] > _KEEP_S]:
        del ledger[old]
    names = {_key(p["entry"]["action"], p["name"], p["print"])
             for p in batch.parts}
    # Parts that are in the notebook stay recorded when a later call leaves
    # them out.
    kept = [p for p in (batch.record or {}).get("parts", ())
            if p["state"] != "waiting"
            and _key(p["action"], p["name"], p["print"]) not in names]
    parts = [{"action": p["entry"]["action"], "name": p["name"],
              "print": p["print"], "id": p["id"],
              "before": p.get("before"),
              "state": p.get("state") or (
                  "waiting" if p["plan"] is not None else "sent")}
             for p in batch.parts]
    ledger[key] = {
        "id": key, "person": store.person(), "status": status,
        "start_over": batch.start_over,
        "base_url": batch.base_url, "collection_id": batch.collection["id"],
        "touched": now, "parts": kept + parts}


# ---------------------------------------------------------------------------
# The tool's answer
# ---------------------------------------------------------------------------

def change(client: Any, args: dict, permissions: Any = None) -> dict:
    """One ``eln_change`` call whose action is ``create_entries``.

    A new structure is looked for in the collection first, as for a single
    entry, unless the call carries an approval or ``allow_duplicate``.
    """
    approval = str(args.get("approval") or "").strip()
    try:
        batch = build(client, args)
        if not approval and not args.get("allow_duplicate"):
            found = _already_there(client, batch)
            if found:
                return found
        return submit(client, batch, approval=approval, session=str(
            getattr(permissions, "task_session_id", "") or ""))
    except WorkError as exc:
        return {"error": f"{exc}. Nothing was filed and nothing was sent.",
                "code": "contradictory_amounts"
                if "contradictory amounts" in str(exc) else "refused_input"}
    except eln_write.WriteRefused as exc:
        return eln_details.refusal(exc, permissions)


def _already_there(client: Any, batch: Batch) -> Optional[dict]:
    from . import eln_tools
    wanted: list = []
    for part in batch.missing():
        fields = part["entry"]["fields"]
        if part["entry"]["action"] == "create_sample" and \
                fields.get("smiles"):
            wanted.append(fields["smiles"])
        elif part["entry"]["action"] == "create_reaction" and isinstance(
                fields.get("materials"), dict):
            wanted += [s for s in eln_tools._material_smiles({
                "starting_materials": fields["materials"].get(
                    "starting_materials") or []}) if not s.startswith("@")]
    own = {p["id"] for p in batch.parts}
    found = [row for row in eln_tools._duplicates(
        client, "samples", batch.collection["id"], wanted)
        if row["id"] not in own]
    return eln_tools._duplicate_refusal("sample", found) if found else None
