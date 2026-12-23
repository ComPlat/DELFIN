"""Everyday notebook work as exact requests: what a chemist does by hand.

Input: an action, the element it is about and the fields in lab words
("250 mg", "80 °C", a SMILES). Output: a :class:`Plan` -- the ordered
requests the server takes, and the sentences a person reads before they
approve them. Building a plan only READS; :func:`submit` files it for a
person's approval and, with one, sends it once.

The request shapes were read from ComPlat/chemotion_ELN ``main`` on
2026-12-21 (``sample_api.rb``, ``reaction_api.rb``, ``research_plan_api.rb``,
``container_api.rb``, ``attachment_api.rb``, ``collection_elements_api.rb``,
``usecases/reactions/update_materials.rb``,
``usecases/containers/update_datamodel.rb``). Four facts shape this module:

* An update without ``user_labels`` drops the labels this account put on the
  element (``helpers/user_label_helpers.rb``).
* An update is not a merge. ``PUT /samples/:id`` resets the solvent, the
  flags with a default and both temperature ranges when they are missing;
  ``PUT /reactions/:id`` DESTROYS every material the body leaves out and
  overwrites the amounts of those it names. So an update reads the element
  first and sends back what it read.
* A file travels as multipart chunks and is then hung on the dataset of an
  analysis. There is no route that links an upload to a sample directly.
* A sample is created with its structure as a molfile; the server finds or
  creates the molecule from it.

What is refused here instead of sent: a reaction whose materials carry data
this module does not send back (polymers, gas phase, weight percentages,
macromolecules), an element the account sees only in part (its fields arrive
as placeholders, which an update would write back), and any removal.
"""

from __future__ import annotations

import hashlib
import json
import re
import uuid
from dataclasses import dataclass, field
from datetime import datetime
from decimal import Decimal, InvalidOperation
from pathlib import Path
from typing import Any, Optional

from . import eln_api, eln_release, eln_write
from .chemotion import MAX_UPLOAD_CHUNK, root_container

ACTIONS = ("create_sample", "create_reaction", "create_research_plan",
           "create_collection",
           "update_sample", "update_reaction", "update_research_plan",
           "add_analysis", "add_to_collection", "move_to_collection",
           "create_report")

GROUPS = ("starting_materials", "reactants", "solvents",
          "purification_solvents", "products")

#: The options the notebook's own form offers (``staticDropdownOptions``).
STATUS = ("Planned", "Running", "Done", "Analyses Pending", "Successful",
          "Not Successful")
PURIFICATION = ("Flash-Chromatography", "TLC", "HPLC", "Extraction",
                "Distillation", "Dialysis", "Filtration", "Sublimation",
                "Crystallisation", "Recrystallisation", "Precipitation")

#: Analysis kinds by the short name a chemist uses; the value is what the
#: notebook stores (``20190617153000_convert_analysis_type.rb``).
KINDS = {
    "1h nmr": "CHMO:0000593 | 1H nuclear magnetic resonance spectroscopy (1H NMR)",
    "13c nmr": "CHMO:0000595 | 13C nuclear magnetic resonance spectroscopy (13C NMR)",
    "ms": "CHMO:0000470 | mass spectrometry (MS)",
    "ea": "CHMO:0001075 | elemental analysis (EA)",
    "gcms": "CHMO:0000497 | gas chromatography-mass spectrometry (GCMS)",
    "hplc": "CHMO:0001009 | high-performance liquid chromatography (HPLC)",
    "ir": "CHMO:0000630 | infrared absorption spectroscopy (IR)",
    "tlc": "CHMO:0001007 | thin-layer chromatography (TLC)",
    "xrd": "CHMO:0000156 | X-ray diffraction (XRD)",
}

_PLURAL = {"sample": "samples", "reaction": "reactions",
           "research_plan": "research_plans"}

#: What an analysis can be added to and a collection can hold.
_HOLDERS = {**_PLURAL, "wellplate": "wellplates", "screen": "screens",
            "device_description": "device_descriptions"}

#: unit as written -> (the unit the server stores, factor). It stores grams,
#: litres and moles; a bare "m" or "M" is refused as an amount.
_UNITS = {
    "kg": ("g", "1000"), "g": ("g", "1"), "mg": ("g", "0.001"),
    "ug": ("g", "0.000001"), "µg": ("g", "0.000001"), "μg": ("g", "0.000001"),
    "l": ("l", "1"), "ml": ("l", "0.001"), "ul": ("l", "0.000001"),
    "µl": ("l", "0.000001"), "μl": ("l", "0.000001"),
    "mol": ("mol", "1"), "mmol": ("mol", "0.001"),
    "umol": ("mol", "0.000001"), "µmol": ("mol", "0.000001"),
    "μmol": ("mol", "0.000001"),
}

_DURATION = {"s": "Second(s)", "sec": "Second(s)", "second": "Second(s)",
             "min": "Minute(s)", "minute": "Minute(s)", "h": "Hour(s)",
             "hr": "Hour(s)", "hour": "Hour(s)", "d": "Day(s)",
             "day": "Day(s)", "w": "Week(s)", "week": "Week(s)"}

#: Where an upload's key goes in a body. The server wants a fresh uuid per
#: upload and an approval needs the same bytes on both calls, so the body
#: carries this mark until it is sent.
_KEY_MARK = eln_release.KEY_MARK

MAX_FILE_BYTES = 50 * 1024 * 1024


class WorkError(ValueError):
    """A request that cannot be built as asked; nothing was filed or sent."""


@dataclass
class Step:
    method: str
    path: str
    body: dict
    shape: str
    #: The route that shows the element, when ``path`` does not name it.
    reads: str = ""


@dataclass
class Plan:
    """One approval's worth of work."""

    action: str
    element: str
    name: str
    steps: list
    lines: list
    element_id: Optional[int] = None
    collection_id: Any = None
    files: list = field(default_factory=list)     # (filename, bytes, source)
    expect: dict = field(default_factory=dict)    # field -> value to read back

    def digest(self, base_url: str) -> str:
        """SHA-256 over every request and every file this plan would send."""
        return eln_release.digest_of(self.text(base_url))

    def text(self, base_url: str) -> str:
        return json.dumps(
            [eln_api.display_url(base_url), self.action,
             [[s.method, s.path, s.body] for s in self.steps],
             [[name, len(data), hashlib.sha256(data).hexdigest()]
              for name, data, _ in self.files]],
            sort_keys=True, separators=(",", ":"))


# ---------------------------------------------------------------------------
# Lab words -> the server's values
# ---------------------------------------------------------------------------

def amount(value: Any) -> tuple:
    """``"250 mg"`` or ``{"value": 250, "unit": "mg"}`` -> ``(0.25, "g")``."""
    if isinstance(value, dict):
        number, unit = value.get("value"), value.get("unit")
    else:
        got = re.fullmatch(r"\s*([-+]?[\d.,]+(?:[eE][-+]?\d+)?)\s*(\S+)\s*",
                           str(value))
        if not got:
            raise WorkError(f"{value!r} is not an amount; write a number and "
                            "a unit, for example '250 mg'")
        number, unit = got.groups()
    key = str(unit or "").strip()
    known = _UNITS.get(key) or (
        _UNITS.get(key.lower()) if key not in ("M", "m", "MOL", "Mg") else None)
    if known is None:
        raise WorkError(f"unit {key or 'missing'!r} is not one of "
                        "kg, g, mg, µg, L, mL, µL, mol, mmol, µmol")
    text = _point(number)
    try:
        out = Decimal(text) * Decimal(known[1])
    except InvalidOperation:
        raise WorkError(f"{text!r} is not a number") from None
    if not out.is_finite() or out < 0:
        raise WorkError(f"{text!r} is not an amount")
    return float(out), known[0]


def _number(value: Any, what: str) -> float:
    try:
        if isinstance(value, bool):
            raise ValueError
        out = float(_point(value) if isinstance(value, str) else value)
    except (TypeError, ValueError):
        raise WorkError(f"{what} must be a number, not {value!r}") from None
    if out != out or out in (float("inf"), float("-inf")):
        raise WorkError(f"{what} must be a finite number")
    return out


_G_PER_ML = re.compile(r"\s*(g\s*/\s*m[lL]|g\s*/\s*cm(\^?3|³)|kg\s*/\s*[lL])"
                       r"\s*$")


def _density(value: Any) -> float:
    """g/mL; the unit may be written, also as g/cm³ or kg/L (the same)."""
    if isinstance(value, str):
        value = _G_PER_ML.sub("", value)
    return _number(value, "density (a number in g/mL, such as '0.79 g/mL')")


def open_points(steps: list) -> list:
    """What a new entry will lack, for the agent and the person to see.

    Allowed, all of it: a sample can have no drawing. But an agent left the
    structure and a plan's table out of its call, and nobody was told.
    """
    out = []
    for step in steps:
        if step.method != "POST" or not isinstance(step.body, dict):
            continue
        kind, body = step.path.rsplit("/", 1)[-1], step.body
        name = repr(str(body.get("name") or ""))
        if kind == "samples":
            if not body.get("molfile"):
                out.append(f"sample {name} has NO STRUCTURE (fields.smiles)")
            if not body.get("target_amount_value") \
                    and not body.get("real_amount_value"):
                out.append(f"sample {name} has no amount (fields.amount)")
        elif kind == "reactions":
            groups = body.get("materials") or {}
            out += [f"reaction {name} has no {g.replace('_', ' ')} "
                    f"(fields.materials.{g})"
                    for g in ("starting_materials", "products")
                    if not groups.get(g)]
        elif kind == "research_plans":
            held = {b.get("type") for b in body.get("body") or []}
            out += [f"research plan {name} has no {word} (fields.{word})"
                    for word, block in (("text", "richtext"),
                                        ("table", "table"))
                    if block not in held]
    return out


def missing_note(points: list) -> str:
    """The sentence of a filed request that names them; "" for none."""
    if not points:
        return ""
    return (" NOT IN THIS REQUEST: " + "; ".join(points) + ". If the person "
            "asked for it, file a new, complete request now and tell them to "
            "approve that one instead of this.")


def _purity(value: Any) -> float:
    if isinstance(value, str) and value.strip().endswith("%"):
        out = float(Decimal(str(_number(value.strip()[:-1], "purity"))) / 100)
    else:
        out = _number(value, "purity")
    if not 0 <= out <= 1:
        raise WorkError("purity is a fraction from 0 to 1, or a text such as "
                        f"'98 %'; got {value!r}")
    return out


def _delta(text: Any) -> dict:
    """Plain text as the notebook's rich-text value."""
    body = str(text)
    return {"ops": [{"insert": body if body.endswith("\n") else body + "\n"}]}


def _appended(old: Any, text: Any) -> dict:
    """``old`` rich text with ``text`` after it; every old part is kept."""
    ops = old.get("ops") if isinstance(old, dict) else None
    ops = [op for op in ops if op] if isinstance(ops, list) else []
    if not "".join(str(op.get("insert") or "") if isinstance(op, dict)
                   else "" for op in ops).strip():
        ops = [op for op in ops if isinstance(op, dict)
               and not isinstance(op.get("insert"), str)]
    return {"ops": ops + _delta(text)["ops"]}


def _temperature(value: Any) -> dict:
    text = str(value).strip()
    got = re.fullmatch(r"(.*?)\s*(°\s?[CF]|deg[CF]|K)", text)
    unit, shown = "°C", text
    if got:
        shown = got.group(1).strip()
        unit = {"C": "°C", "F": "°F", "K": "K"}[got.group(2)[-1]]
    elif re.fullmatch(r"-?[\d.]+", text):
        raise WorkError(f"temperature {text!r} has no unit (°C, °F or K)")
    return {"userText": shown, "data": [], "valueUnit": unit}


def _duration(value: Any) -> str:
    got = re.fullmatch(r"\s*(\d+(?:\.\d+)?)\s*([A-Za-z]+)(?:\(s\))?\s*",
                       str(value))
    unit = got and (_DURATION.get(got.group(2).lower())
                    or _DURATION.get(got.group(2).lower().rstrip("s")))
    if not unit:
        raise WorkError(f"duration {value!r}: write a number and s, min, h, "
                        "d or w, for example '16 h'")
    return f"{got.group(1)} {unit}"


def _when(value: Any) -> str:
    text = str(value).strip()
    for fmt in ("%Y-%m-%d %H:%M:%S", "%Y-%m-%dT%H:%M:%S", "%Y-%m-%d %H:%M",
                "%Y-%m-%dT%H:%M", "%d/%m/%Y %H:%M:%S", "%d.%m.%Y %H:%M"):
        try:
            return datetime.strptime(text, fmt).strftime("%d/%m/%Y %H:%M:%S")
        except ValueError:
            continue
    raise WorkError(f"{text!r} is not a time; write 2026-12-22 14:30")


def _choice(value: Any, options: tuple, what: str) -> str:
    for option in options:
        if str(value).strip().lower() == option.lower():
            return option
    raise WorkError(f"{what} {value!r} is not one the notebook offers: "
                    + ", ".join(options))


def _choices(value: Any, options: tuple, what: str) -> list:
    return [_choice(v, options, what)
            for v in (value if isinstance(value, list) else [value])]


def structure(smiles: Any) -> dict:
    """``{"molfile", "weight", "formula", "smiles"}`` of one SMILES.

    The molfile carries no time stamp, so the same SMILES gives the same
    request when a plan is filed and when it is sent.
    """
    from . import scheme_check

    entry = scheme_check._species(str(smiles or ""))
    if not entry.get("ok"):
        raise WorkError(f"structure {smiles!r}: {entry.get('error')}")
    from rdkit import Chem
    from rdkit.Chem import AllChem, Descriptors
    mol = Chem.MolFromSmiles(entry["canonical_smiles"])
    AllChem.Compute2DCoords(mol)
    return {"molfile": Chem.MolToMolBlock(mol),
            "weight": float(Descriptors.MolWt(mol)),
            "formula": entry.get("formula") or "",
            "smiles": entry["canonical_smiles"]}


def _solvents(value: Any) -> list:
    """The solvent list of a SAMPLE (what it is dissolved in)."""
    out = []
    for item in value if isinstance(value, list) else [value]:
        if isinstance(item, dict):
            out.append(dict(item))
        elif str(item or "").strip():
            out.append({"label": str(item).strip(), "ratio": 1})
    return out


def _bounds(value: Any, what: str) -> tuple:
    pair = value if isinstance(value, (list, tuple)) else [value, value]
    if len(pair) != 2:
        raise WorkError(f"{what} is one number or [lower, upper], in °C")
    low, high = (_number(v, what) for v in pair)
    if low > high:
        raise WorkError(f"{what}: {low} is above {high}")
    return low, high


def _read_bounds(value: Any, what: str) -> tuple:
    """The two ends of a range as the server prints it (``65.0..68.0``)."""
    text = str(value if value is not None else "").strip()
    if not text:
        return None, None
    ends = re.split(r"\.{2,3}(?!\.)", text, maxsplit=1)
    if len(ends) != 2:
        raise WorkError(f"the notebook's {what} {text!r} is in a form this "
                        "tool cannot send back, so it does not update this "
                        "sample")
    out = []
    for end in ends:
        end = end.strip()
        out.append(None if not end or "Infinity" in end
                   else _number(end, what))
    return out[0], out[1]


def _known(fields: dict, allowed: set, action: str) -> None:
    unknown = sorted(set(fields) - allowed)
    if unknown:
        raise WorkError(f"{action} has no field {', '.join(unknown)}; it "
                        f"takes {', '.join(sorted(allowed))}"
                        + (". Its text is added at the end and the present "
                           "text stays: give only the new part"
                           if action == "update_research_plan" else ""))


def _shown(value: Any, limit: int = 120) -> str:
    text = _full(value)
    return text if len(text) <= limit else (
        f"{text[:limit]}… ({len(text)} characters)")


def _full(value: Any) -> str:
    """What is about to be written, uncut: a person approves every word.

    A character that shows nothing or moves the cursor (a terminal escape, a
    change of text direction) is written out as its code.
    """
    return eln_write.visible(value)


def _old(value: Any) -> str:
    """A stored value in full, as text."""
    if isinstance(value, dict) and ("ops" in value or not value):
        return _full(_plain(value))
    if isinstance(value, dict) and "userText" in value:
        return _full(f"{value.get('userText') or ''} "
                     f"{value.get('valueUnit') or ''}") \
            if value.get("userText") else ""
    if isinstance(value, (dict, list)):
        return _full(json.dumps(value, ensure_ascii=False)) if value else ""
    return "" if value is None else _full(value)


def _replaced(row: dict, values: dict) -> list:
    """One line for each stored value that ``values`` overwrites, uncut."""
    out = []
    for key, new in values.items():
        name, stem = key, re.sub(r"_(value|lowerbound|upperbound)$", "", key)
        if key.endswith(("_unit", "_upperbound")):
            continue                        # said with its value
        if key.endswith("_amount_value") or key == "molarity_value":
            if not row.get(key):
                continue
            unit = row.get(f"{stem}_unit") or ""
            old = f"{row[key]} {unit}".strip()
            same = (row[key], unit) == (new, values.get(f"{stem}_unit"))
            name = {"target_amount": "amount"}.get(stem, stem)
        elif key.endswith("_lowerbound"):
            low, high = _read_bounds(row.get(stem), stem)
            same = (low, high) == (new, values.get(f"{stem}_upperbound"))
            old = "" if low is None and high is None else (
                f"{'' if low is None else low} to "
                f"{'' if high is None else high}")
            name = stem
        elif key == "xref":
            old = _old((row.get("xref") or {}).get("cas")
                       if isinstance(row.get("xref"), dict) else "")
            name, same = "cas", old == _old(new.get("cas"))
        else:
            old, same = _old(row.get(key)), row.get(key) == new
        if old.strip() and not same:
            out.append(f"replaces the present {name.replace('_', ' ')}: "
                       f"{old}")
    return out


def _point(text: Any) -> str:
    """``"8,1"`` -> ``"8.1"``. ``"1,234"`` is 1.234 to one reader and 1234
    to the next, so it is refused."""
    text = str(text).strip()
    if "," in text:
        if not re.fullmatch(r"[-+]?(0,\d+|\d+,(\d{1,2}|\d{4,}))", text):
            raise WorkError(f"{text!r}: write the decimal point as '.'")
        text = text.replace(",", ".")
    return text


# ---------------------------------------------------------------------------
# Reading what an update has to send back
# ---------------------------------------------------------------------------

def _load(client: "eln_api.Client", element: str, element_id: Any,
          change: bool = True) -> dict:
    """The element in full; with ``change``, one that can be written back."""
    row = client.element(_HOLDERS[element], element_id)
    if change and (row.get("is_restricted")
                   or row.get("can_update") is False):
        raise WorkError(
            f"this account sees or may change only a part of {element} "
            f"{element_id}, so it is not changed from here")
    return row


def _root(row: dict, what: str) -> dict:
    root = row.get("container")
    if not isinstance(root, dict) or root.get("id") is None:
        raise WorkError(f"the notebook answered no container for {what}; "
                        "without its id nothing can be updated")
    return root


def _same_root(row: dict, what: str) -> dict:
    """The container an update must name; without children none changes."""
    return {"id": _root(row, what)["id"], "is_new": False}


def _kept_labels(row: dict) -> dict:
    """The labels an update must send back: a body without ``user_labels``
    makes the server drop this account's own (``user_label_helpers.rb``).
    A server that answers no such key knows no labels."""
    if "user_labels" not in row:
        return {}
    return {"user_labels": list(row["user_labels"] or [])}


def _label(row: dict) -> str:
    parts = [str(row.get(k) or "").strip() for k in ("short_label", "name")]
    return " ".join(p for p in parts if p) or f"id {row.get('id')}"


# ---------------------------------------------------------------------------
# Samples
# ---------------------------------------------------------------------------

_SAMPLE_FIELDS = {"name", "amount", "real_amount", "description",
                  "external_label", "location", "purity", "density",
                  "molarity", "solvent", "dry_solvent", "boiling_point",
                  "melting_point", "cas", "top_secret"}


def _sample_values(fields: dict) -> tuple:
    """The wire values of the fields given, and one line per field."""
    out: dict = {}
    lines: list = []
    for key in sorted(fields):
        value = fields[key]
        if value is None or key in ("smiles", "collection"):
            continue
        if key in ("amount", "real_amount"):
            side = "target" if key == "amount" else "real"
            number, unit = amount(value)
            out[f"{side}_amount_value"] = number
            out[f"{side}_amount_unit"] = unit
            lines.append(f"{key.replace('_', ' ')} {_amount_text(value)}")
            continue
        if key == "purity":
            out["purity"] = _purity(value)
        elif key == "density":
            out["density"] = _density(value)
        elif key == "molarity":
            got = re.fullmatch(r"\s*([\d.]+)\s*(M|mol/[lL])?\s*", str(value))
            if not got:
                raise WorkError(f"molarity {value!r}: write it in mol/L, "
                                "for example '1.5 M'")
            out["molarity_value"] = _number(got.group(1), "molarity")
            out["molarity_unit"] = "M"
        elif key == "solvent":
            out["solvent"] = _solvents(value)
        elif key in ("dry_solvent", "top_secret"):
            if not isinstance(value, bool):
                raise WorkError(f"{key} is true or false")
            out["is_top_secret" if key == "top_secret" else key] = value
        elif key in ("boiling_point", "melting_point"):
            low, high = _bounds(value, key)
            out[f"{key}_lowerbound"], out[f"{key}_upperbound"] = low, high
        elif key == "cas":
            out["xref"] = {"cas": str(value).strip()}
        else:
            out[key] = str(value)
        lines.append(f"{key.replace('_', ' ')}: {_full(value)}")
    return out, lines


def _amount_text(value: Any) -> str:
    if isinstance(value, dict):
        value = f"{value.get('value')} {value.get('unit')}"
    return _full(value).replace(",", ".")       # as `amount` read it


def create_sample(client: Any, fields: dict, collection: dict) -> Plan:
    _known(fields, _SAMPLE_FIELDS | {"smiles"}, "create_sample")
    name = str(fields.get("name") or "").strip()
    if not name:
        raise WorkError("a sample needs a name")
    values, lines = _sample_values(fields)
    body = {**eln_write.SAMPLE_DEFAULTS, "xref": {}, "solvent": [],
            **values, "name": name, "collection_id": collection["id"],
            # What the notebook stores for a sample without a drawing.
            "decoupled": not fields.get("smiles"),
            "container": root_container(fresh_id=False)}
    if fields.get("smiles"):
        got = structure(fields["smiles"])
        body["molfile"] = got["molfile"]
        lines.insert(0, f"structure {got['smiles']} ({got['formula']})")
    else:
        lines.insert(0, "no structure")
    if "target_amount_value" not in values:
        lines.append("no amount")
    return Plan("create_sample", "sample", name,
                [Step("POST", "/api/v1/samples", body, "sample.create")],
                [f"new sample {name!r} in collection "
                 f"{collection['label']!r}"] + lines,
                collection_id=collection["id"], expect=_expect(values))


def update_sample(client: Any, element_id: int, fields: dict) -> Plan:
    if fields.get("smiles"):
        raise WorkError("the structure of an existing sample is not changed "
                        "from here; create a new sample with it")
    _known(fields, _SAMPLE_FIELDS | {"append_description"}, "update_sample")
    row = _load(client, "sample", element_id)
    fields = dict(fields)
    extra = fields.pop("append_description", None)
    if extra is not None:
        if "description" in fields:
            raise WorkError("give description or append_description, not both")
        old = str(row.get("description") or "").rstrip()
        fields["description"] = f"{old}\n{extra}" if old else str(extra)
    values, lines = _sample_values(fields)
    if not values:
        raise WorkError("nothing to change was given")
    if extra is not None:
        lines = [line for line in lines if not line.startswith("description:")]
        lines.append(f"adds to the description: {_full(extra)}")
    lines += _replaced(row, {k: v for k, v in values.items()
                             if extra is None or k != "description"})
    kept = {"solvent": _as_list(row.get("solvent")),
            "dry_solvent": bool(row.get("dry_solvent")),
            "decoupled": bool(row.get("decoupled")),
            "inventory_sample": bool(row.get("inventory_sample"))}
    if row.get("sample_type"):
        kept["sample_type"] = row["sample_type"]
    for what in ("boiling_point", "melting_point"):
        low, high = _read_bounds(row.get(what), what)
        kept[f"{what}_lowerbound"], kept[f"{what}_upperbound"] = low, high
    if "xref" in values:
        old = row.get("xref")
        values["xref"] = {**(old if isinstance(old, dict) else {}),
                          **values["xref"]}
    body = {**kept, **values, **_kept_labels(row),
            "container": _same_root(row, f"sample {element_id}")}
    return Plan("update_sample", "sample", _label(row),
                [Step("PUT", f"/api/v1/samples/{element_id}", body,
                      "sample.update")],
                [f"change sample {_label(row)!r} (id {element_id})"] + lines,
                element_id=element_id, expect=_expect(values))


def _as_list(value: Any) -> list:
    if isinstance(value, str):
        # Older samples hold the list as JSON text.
        try:
            value = json.loads(value)
        except ValueError:
            value = [{"label": value, "ratio": 1}] if value.strip() else []
    if isinstance(value, dict):
        value = [value]
    return [v for v in value or [] if isinstance(v, dict)]


def _expect(values: dict) -> dict:
    """What a read afterwards must show.

    Two bounds are one range there, and of ``xref`` and ``solvent`` only what
    was given is compared: the server adds keys of its own.
    """
    out = {k: v for k, v in values.items()
           if not k.endswith("bound") and k not in ("xref", "solvent")}
    for key in ("melting_point", "boiling_point"):
        if f"{key}_lowerbound" in values:
            out[key] = (values[f"{key}_lowerbound"],
                        values[f"{key}_upperbound"])
    if (values.get("xref") or {}).get("cas"):
        out["cas"] = values["xref"]["cas"]
    if values.get("solvent"):
        out["solvent"] = _solvent_names(values["solvent"])
    return out


def _solvent_names(value: Any) -> list:
    return [str(s.get("label") or "") for s in value or []
            if isinstance(s, dict)] if isinstance(value, list) else []


# ---------------------------------------------------------------------------
# Reactions
# ---------------------------------------------------------------------------

_REACTION_TEXT = {"description", "observation"}
_REACTION_FIELDS = _REACTION_TEXT | {
    "name", "status", "conditions", "temperature", "duration", "start",
    "stop", "purification", "tlc_solvents", "tlc_description", "rf_value",
    "rxno"}
_MATERIAL_FIELDS = {"sample_id", "smiles", "name", "amount", "real_amount",
                    "equivalent", "reference", "density", "molarity",
                    "purity", "coefficient"}


def _reaction_values(fields: dict) -> tuple:
    out: dict = {}
    lines: list = []
    for key in sorted(fields):
        value = fields[key]
        if value is None:
            continue
        if key in _REACTION_TEXT:
            out[key] = _delta(value)
        elif key == "status":
            out[key] = _choice(value, STATUS, "status")
        elif key == "temperature":
            out[key] = _temperature(value)
        elif key == "duration":
            out[key] = _duration(value)
        elif key in ("start", "stop"):
            out[f"timestamp_{key}"] = _when(value)
        elif key == "purification":
            out[key] = _choices(value, PURIFICATION, "purification")
        else:
            out[key] = str(value)
        lines.append(f"{key.replace('_', ' ')}: {_full(value)}")
    return out, lines


def _moles(value: Any, unit: Any, weight: Any, *, purity: Any = 1.0,
           density: Any = None, molarity: Any = None) -> Optional[float]:
    """Moles in an amount, or None when the data for it is missing."""
    if value is None or not unit:
        return None
    if unit == "mol":
        return float(value)
    if unit == "l":
        if molarity:
            return float(value) * float(molarity)
        if not density:
            return None
        value = float(value) * 1000 * float(density)
    if not weight:
        return None
    return float(value) * float(purity if purity is not None else 1) \
        / float(weight)


def _material(client: Any, group: str, item: Any, position: int) -> tuple:
    """One material as ``(wire entry, weight, line)``."""
    if isinstance(item, bool):
        raise WorkError(f"{item!r} is not a material")
    if isinstance(item, int) or str(item).strip().isdigit():
        item = {"sample_id": int(item)}
    elif isinstance(item, str):
        item = {"smiles": item}
    if not isinstance(item, dict):
        raise WorkError(f"a material is a sample id, a SMILES or an object "
                        f"with {', '.join(sorted(_MATERIAL_FIELDS))}")
    _known(item, _MATERIAL_FIELDS, "a material")
    if bool(item.get("sample_id")) == bool(item.get("smiles")):
        raise WorkError("a material names either an existing sample "
                        "(sample_id) or a structure (smiles)")
    entry: dict = {"position": position, "show_label": False, "waste": False,
                   "coefficient": _number(item.get("coefficient", 1),
                                          "coefficient"),
                   "reference": item.get("reference") is True}
    amounts: dict = {}
    for key, side in (("amount", "target"), ("real_amount", "real")):
        if item.get(key) is not None:
            amounts[f"{side}_amount_value"], amounts[f"{side}_amount_unit"] = \
                amount(item[key])
    if item.get("equivalent") is not None:
        entry["equivalent"] = _number(item["equivalent"], "equivalent")
    if item.get("sample_id"):
        sample_id = int(item["sample_id"])
        # A portion only reads the bottle; a linked product is written to.
        row = _load(client, "sample", sample_id, change=group == "products")
        own = str(row.get("name") or "").strip()
        for key in ("purity", "density", "molarity", "name"):
            # The sample's own name beside its id changes nothing.
            if key in item and not (
                    key == "name" and own and str(item[key]).strip() == own):
                raise WorkError(
                    f"leave out {key!r} of the {group} entry with sample_id "
                    f"{sample_id}: it belongs to the sample (now called "
                    f"{own!r}); update_sample changes it there")
        line = f"{group}: sample {_label(row)!r} (id {sample_id})"
        if group == "products":
            # A product is the sample itself, linked; its own values are
            # sent back because the server overwrites them.
            entry = {**_kept_material(row), **entry, "id": sample_id,
                     "is_new": False}
        else:
            # Used from the bottle: the server splits a portion off.
            entry.update(is_new=True, parent_id=sample_id,
                         metrics=row.get("metrics") or "mmm",
                         dry_solvent=bool(row.get("dry_solvent")))
            line += ", a portion of it"
        facts = _facts(row)
    else:
        got = structure(item["smiles"])
        name = str(item.get("name") or "").strip()
        entry.update(is_new=True, molfile=got["molfile"], xref={}, solvent=[],
                     purity=_purity(item.get("purity", 1.0)))
        if name:
            entry["name"] = name
        if item.get("density") is not None:
            entry["density"] = _density(item["density"])
        if item.get("molarity") is not None:
            sent, _ = _sample_values({"molarity": item["molarity"]})
            entry.update(sent)
        line = f"{group}: new sample {name + ' ' if name else ''}" \
               f"{got['smiles']}"
        facts = {"weight": got["weight"], "purity": entry["purity"],
                 "density": entry.get("density"),
                 "molarity": entry.get("molarity_value")}
    entry.update(amounts)
    for key in ("amount", "real_amount"):
        if item.get(key) is not None:
            line += f", {'' if key == 'amount' else 'weighed '}" \
                    f"{_amount_text(item[key])}"
    if entry.get("equivalent") is not None:
        line += f", {entry['equivalent']:g} equiv"
    elif not amounts:
        line += ", no amount given"
    return entry, facts, line


def _facts(row: dict) -> dict:
    """What turns an amount of this sample into moles."""
    molecule = row.get("molecule")
    return {"weight": molecule.get("molecular_weight")
            if isinstance(molecule, dict) else None,
            "purity": row.get("purity"), "density": row.get("density"),
            "molarity": row.get("molarity_value")}


#: What a material row must send back, because the server assigns each of
#: them from the body (``update_existing_sample``,
#: ``associate_sample_with_reaction``).
_KEPT = ("target_amount_value", "target_amount_unit", "real_amount_value",
         "real_amount_unit", "metrics", "dry_solvent", "equivalent",
         "reference", "show_label", "waste", "coefficient", "position",
         "gas_type", "gas_phase_data", "conversion_rate",
         "weight_percentage_reference", "weight_percentage")


def _kept_material(row: dict) -> dict:
    if row.get("residues") or row.get("_contains_residues"):
        raise WorkError(f"{_label(row)!r} is a polymer; its reaction is "
                        "changed in the notebook itself")
    out = {key: row.get(key) for key in _KEPT if key in row}
    out["solvent"] = _as_list(row.get("solvent"))
    return out


def _materials(client: Any, given: Any, start: Optional[dict] = None) -> tuple:
    """``{group: [entry]}`` for new materials, the facts and the lines."""
    if not isinstance(given, dict):
        raise WorkError("materials is an object with "
                        + ", ".join(GROUPS))
    _known(given, set(GROUPS), "materials")
    out: dict = {}
    facts: list = []
    lines: list = []
    for group in GROUPS:
        items = given.get(group)
        if items is None:
            continue
        for item in items if isinstance(items, list) else [items]:
            position = (start or {}).get(group, 0) + len(out.get(group, []))
            entry, fact, line = _material(client, group, item, position)
            out.setdefault(group, []).append(entry)
            facts.append((group, entry, fact, len(lines)))
            lines.append(line)
    return out, facts, lines


def _agree(given: float, calculated: float, what: str) -> None:
    """Refuse two numbers for one amount that differ by more than a tenth."""
    if abs(given - calculated) > 0.1 * max(abs(given), abs(calculated)):
        raise WorkError(f"{what} contradict each other ({given:.3g} given, "
                        f"{calculated:.3g} calculated). Ask which one is "
                        "right and give only that one")


def _fill_amounts(facts: list, lines: list, reference: Optional[float]) -> None:
    """Amount from equivalents and the reverse, said as calculated.

    ``reference`` is the moles of the reference material. For a product the
    notebook's "equivalent" is the yield, and its amount is what was weighed.
    """
    if not reference:
        return
    for group, entry, fact, index in facts:
        if entry.get("reference") or group in ("solvents",
                                               "purification_solvents"):
            continue
        kw = {k: fact.get(k) for k in ("purity", "density", "molarity")}
        if group == "products":
            made = _moles(entry.get("real_amount_value"),
                          entry.get("real_amount_unit"), fact["weight"], **kw)
            if entry.get("equivalent") is None and made:
                ratio = made / (reference * (entry.get("coefficient") or 1))
                entry["equivalent"] = round(ratio, 6)
                lines[index] += f", yield {ratio * 100:.1f} % (calculated)"
                if ratio > 1.02:
                    lines[index] += (" -- ABOVE 100 %: check the weight and "
                                     "the reference amount")
            elif made:
                _agree(entry["equivalent"], made / (
                    reference * (entry.get("coefficient") or 1)),
                    f"{lines[index]}: the yield and the weighed amount")
            continue
        have = _moles(entry.get("target_amount_value"),
                      entry.get("target_amount_unit"), fact["weight"], **kw)
        if entry.get("equivalent") is None and have:
            entry["equivalent"] = round(have / reference, 6)
            lines[index] += f", {have / reference:.3g} equiv (calculated)"
        elif have:
            _agree(entry["equivalent"], have / reference,
                   f"{lines[index]}: the equivalents and the amount")
        elif (entry.get("equivalent") is not None
              and entry.get("target_amount_value") is None and fact["weight"]):
            grams = (entry["equivalent"] * reference * float(fact["weight"])
                     / float(fact.get("purity") or 1))
            entry["target_amount_value"] = float(f"{grams:.6g}")
            entry["target_amount_unit"] = "g"
            lines[index] += f", {grams * 1000:.4g} mg (calculated)"


def create_reaction(client: Any, fields: dict, collection: dict) -> Plan:
    _known(fields, _REACTION_FIELDS | {"materials"}, "create_reaction")
    name = str(fields.get("name") or "").strip()
    if not name:
        raise WorkError("a reaction needs a name")
    values, lines = _reaction_values(
        {k: v for k, v in fields.items() if k != "materials"})
    materials, facts, said = _materials(client, fields.get("materials") or {})
    marked = [f for f in facts if f[1].get("reference")]
    if len(marked) > 1:
        raise WorkError("only one material can be the reference")
    if not marked:
        first = [f for f in facts if f[0] == "starting_materials"][:1]
        for fact in first:
            fact[1]["reference"] = True
        marked = first
    reference = None
    for _, entry, fact, index in marked:
        entry.setdefault("equivalent", 1.0)
        said[index] += ", the reference"
        reference = _moles(
            entry.get("target_amount_value"), entry.get("target_amount_unit"),
            fact["weight"], purity=fact.get("purity"),
            density=fact.get("density"), molarity=fact.get("molarity"))
    _fill_amounts(facts, said, reference)
    body = {**values, "name": name, "collection_id": collection["id"],
            "materials": {g: materials.get(g, []) for g in GROUPS},
            "container": root_container(fresh_id=False)}
    return Plan("create_reaction", "reaction", name,
                [Step("POST", "/api/v1/reactions", body, "reaction.create")],
                [f"new reaction {name!r} in collection "
                 f"{collection['label']!r}"] + (said or ["no materials"])
                + lines,
                collection_id=collection["id"],
                expect={**_expect_reaction(values),
                        "materials": len(facts)})


def _expect_reaction(values: dict) -> dict:
    return {k: v for k, v in values.items()
            if k in ("name", "status", "conditions", "duration",
                     "timestamp_start", "timestamp_stop", "rf_value",
                     "tlc_solvents", "tlc_description", "rxno",
                     "description", "observation")}


def update_reaction(client: Any, element_id: int, fields: dict) -> Plan:
    _known(fields, _REACTION_FIELDS
           | {"append_description", "append_observation", "add_materials",
              "change_materials"}, "update_reaction")
    row = _load(client, "reaction", element_id)
    if (row.get("gaseous") or row.get("weight_percentage")
            or row.get("reactant_sbmm_samples")):
        raise WorkError("this reaction uses gas amounts, weight percentages "
                        "or macromolecules; its materials cannot be sent "
                        "back safely, so change it in the notebook")
    plain = {k: v for k, v in fields.items() if k in _REACTION_FIELDS}
    values, lines = _reaction_values(plain)
    for key in sorted(_REACTION_TEXT):
        extra = fields.get(f"append_{key}")
        if extra is not None:
            if key in plain:
                raise WorkError(f"give {key} or append_{key}, not both")
            values[key] = _appended(row.get(key), extra)
            lines.append(f"adds to the {key}: {_full(extra)}")
    lines += _replaced(row, {k: v for k, v in values.items()
                             if f"append_{k}" not in fields})

    materials: dict = {}
    by_id: dict = {}
    products: set = set()
    for group in GROUPS:
        rows = row.get(group)
        if not isinstance(rows, list):
            raise WorkError(f"the notebook answered no list of {group}; an "
                            "update without it would delete them")
        materials[group] = []
        for material in rows:
            if material.get("is_restricted"):
                raise WorkError("one of the materials is visible only in "
                                "part, so this reaction is not changed here")
            entry = {**_kept_material(material), "id": material["id"],
                     "is_new": False}
            materials[group].append(entry)
            by_id[int(material["id"])] = (entry, material)
            if group == "products":
                products.add(int(material["id"]))
    kept = len(by_id)
    reweighed: list = []
    for change in fields.get("change_materials") or []:
        if not isinstance(change, dict) or not change.get("sample_id"):
            raise WorkError("change_materials is a list of objects with a "
                            "sample_id and the new amount, real_amount, "
                            "equivalent or coefficient")
        _known(change, {"sample_id", "amount", "real_amount", "equivalent",
                        "coefficient"}, "change_materials")
        got = by_id.get(int(change["sample_id"]))
        if got is None:
            raise WorkError(f"sample {change['sample_id']} is not a material "
                            "of this reaction; its materials are "
                            + (", ".join(f"{_label(m)} (id {i})" for i, (_, m)
                                         in by_id.items()) or "none"))
        entry, material = got
        said = []
        for key, side in (("amount", "target"), ("real_amount", "real")):
            if change.get(key) is not None:
                old = entry.get(f"{side}_amount_value")
                was = f" (replaces {old} {entry.get(f'{side}_amount_unit')})" \
                    if old else ""
                entry[f"{side}_amount_value"], entry[f"{side}_amount_unit"] = \
                    amount(change[key])
                said.append(f"{key.replace('_', ' ')} "
                            f"{_amount_text(change[key])}{was}")
        for key in ("equivalent", "coefficient"):
            if change.get(key) is not None:
                was = "" if entry.get(key) is None \
                    else f" (replaces {entry[key]})"
                entry[key] = _number(change[key], key)
                said.append(f"{key} {entry[key]:g}{was}")
        lines.append(f"{_label(material)!r}: " + ", ".join(said))
        if (int(change["sample_id"]) in products and change.get("real_amount")
                and change.get("equivalent") is None):
            reweighed.append((entry, material, len(lines) - 1))
    reference = None
    for entry, material in by_id.values():
        if entry.get("reference"):
            fact = _facts(material)
            reference = _moles(entry.get("target_amount_value"),
                               entry.get("target_amount_unit"),
                               fact.pop("weight"), **fact)
    for entry, material, index in reweighed:
        # The stored yield belongs to the old amount.
        old, entry["equivalent"] = entry.get("equivalent"), None
        _fill_amounts([("products", entry, _facts(material), index)], lines,
                      reference)
        if entry["equivalent"] is None:
            entry["equivalent"] = old
            lines[index] += ", the yield stays as it was"
        elif old is not None and old != entry["equivalent"]:
            lines[index] += f" (replaces {old * 100:g} %)"
    added = 0
    if fields.get("add_materials"):
        new, facts, said = _materials(
            client, fields["add_materials"],
            {g: 1 + max([int(e.get("position") or 0) for e in rows],
                        default=-1) for g, rows in materials.items()})
        if any(f[1].get("reference") for f in facts) and any(
                e.get("reference") for rows in materials.values()
                for e in rows):
            raise WorkError("this reaction already has a reference material")
        _fill_amounts(facts, said, reference)
        for group, entries in new.items():
            materials[group].extend(entries)
        added = len(facts)
        lines += [f"adds to {line}" for line in said]
    if not lines:
        raise WorkError("nothing to change was given")
    body = {**values, "materials": materials, **_kept_labels(row),
            "container": _same_root(row, f"reaction {element_id}")}
    return Plan("update_reaction", "reaction", _label(row),
                [Step("PUT", f"/api/v1/reactions/{element_id}", body,
                      "reaction.update")],
                [f"change reaction {_label(row)!r} (id {element_id}); its "
                 f"{kept} materials stay"] + lines,
                element_id=element_id,
                expect={**_expect_reaction(values),
                        "materials": kept + added})


def _plain(value: Any) -> str:
    """The text of a rich-text value."""
    if isinstance(value, dict):
        return "".join(op["insert"] for op in value.get("ops") or []
                       if isinstance(op, dict)
                       and isinstance(op.get("insert"), str)).strip()
    return str(value or "").strip()


# ---------------------------------------------------------------------------
# Research plans
# ---------------------------------------------------------------------------

def _blocks(fields: dict, seed: str) -> tuple:
    """Text, a table and links as body blocks, in that order."""
    out: list = []
    lines: list = []

    def block(kind: str, value: Any, **more: Any) -> None:
        # Derived from the content and its place, so filing and sending
        # build the same request.
        key = json.dumps([seed, len(out), kind, value], sort_keys=True)
        out.append({"id": str(uuid.uuid5(uuid.NAMESPACE_OID, key)),
                    "type": kind, "value": value, **more})

    if fields.get("text"):
        block("richtext", _delta(fields["text"]), title="Text")
        lines.append(f"text: {_full(fields['text'])}")
    table = fields.get("table")
    if table:
        header = table.get("columns") if isinstance(table, dict) else None
        rows = table.get("rows") if isinstance(table, dict) else None
        if not (isinstance(header, list) and header and isinstance(rows, list)
                and all(isinstance(r, list) and len(r) == len(header)
                        for r in rows)):
            raise WorkError('table is {"columns": [...], "rows": [[...]]} '
                            "with one value per column in every row")
        names = [f"c{i}" for i in range(len(header))]
        block("table", {
            "columns": [{"headerName": str(h), "field": n, "colId": n}
                        for h, n in zip(header, names)],
            "rows": [{n: "" if v is None else str(v)
                      for n, v in zip(names, r)} for r in rows]})
        lines.append(f"table with {len(rows)} rows: "
                     + _full(" | ".join(map(str, header))))
        lines += [f"  row {n}: " + _full(" | ".join(
            "" if v is None else str(v) for v in r))
            for n, r in enumerate(rows, 1)]
    for kind in ("sample", "reaction"):
        for element_id in _ids(fields.get(f"link_{kind}s"), f"link_{kind}s"):
            block(kind, {f"{kind}_id": element_id})
            lines.append(f"link to {kind} {element_id}")
    return out, lines


_PLAN_FIELDS = {"name", "text", "table", "link_samples", "link_reactions"}


def create_research_plan(client: Any, fields: dict, collection: dict) -> Plan:
    _known(fields, _PLAN_FIELDS, "create_research_plan")
    name = str(fields.get("name") or "").strip()
    if not name:
        raise WorkError("a research plan needs a name")
    blocks, lines = _blocks(fields, name)
    body = {"name": name, "body": blocks, "collection_id": collection["id"],
            "container": root_container(fresh_id=False)}
    return Plan("create_research_plan", "research_plan", name,
                [Step("POST", "/api/v1/research_plans", body,
                      "research_plan.create")],
                [f"new research plan {name!r} in collection "
                 f"{collection['label']!r}"] + lines,
                collection_id=collection["id"],
                expect={"name": name, "blocks": len(blocks)})


def update_research_plan(client: Any, element_id: int, fields: dict) -> Plan:
    _known(fields, _PLAN_FIELDS, "update_research_plan")
    row = _load(client, "research_plan", element_id)
    old = row.get("body")
    if not isinstance(old, list):
        raise WorkError("the notebook answered no body for this plan; an "
                        "update would replace it")
    blocks, lines = _blocks(fields, f"{element_id}:{len(old)}")
    body: dict = {"body": old + blocks, **_kept_labels(row),
                  "container": _same_root(row,
                                          f"research plan {element_id}")}
    expect: dict = {"blocks": len(old) + len(blocks)}
    if fields.get("name"):
        body["name"] = expect["name"] = str(fields["name"]).strip()
        lines.append(f"new name: {body['name']}")
    if not lines:
        raise WorkError("nothing to change was given")
    return Plan("update_research_plan", "research_plan", _label(row),
                [Step("PUT", f"/api/v1/research_plans/{element_id}", body,
                      "research_plan.update")],
                [f"add to research plan {_label(row)!r} (id {element_id}); "
                 f"its {len(old)} blocks stay"] + lines,
                element_id=element_id, expect=expect)


# ---------------------------------------------------------------------------
# Analyses and their files
# ---------------------------------------------------------------------------

def _ids(value: Any, what: str) -> list:
    if value in (None, "", []):
        return []
    try:
        out = [int(v) for v in (value if isinstance(value, list) else [value])
               if not isinstance(v, bool)]
    except (TypeError, ValueError):
        out = []
    if not out:
        raise WorkError(f"{what} is a list of whole numbers")
    return out


def add_analysis(client: Any, element: str, element_id: int, fields: dict,
                 files: list) -> Plan:
    """A new analysis on a sample, reaction or plan, with its files.

    The new analysis is hung under the element's own ``analyses`` container
    and nothing else is named, so every analysis already there stays as it is
    (``create_or_update_containers`` touches only the children it is given).
    """
    _known(fields, {"name", "kind", "text", "status", "description",
                    "instrument"}, "add_analysis")
    row = _load(client, element, element_id)
    root = _root(row, f"{element} {element_id}")
    kind = str(fields.get("kind") or "").strip()
    stored = KINDS.get(kind.lower(), kind)
    name = str(fields.get("name") or "").strip() or kind or (
        files[0][0] if files else "")
    if not name:
        raise WorkError("an analysis needs a name, a kind or a file")
    meta: dict = {"report": True, "kind": stored,
                  "content": _delta(fields.get("text") or "")}
    if fields.get("status"):
        meta["status"] = _choice(fields["status"],
                                 ("Confirmed", "Unconfirmed"), "status")
    if fields.get("instrument"):
        meta["instrument"] = str(fields["instrument"])

    def new(container_type: str, title: str, metadata: dict,
            **more: Any) -> dict:
        return {"is_new": True, "is_deleted": False, "name": title,
                "container_type": container_type, "description": "",
                "extended_metadata": metadata, "attachments": [],
                "children": [], **more}

    analysis = new("analysis", name, meta,
                   description=str(fields.get("description") or ""))
    if files:
        analysis["children"] = [new(
            "dataset", name,
            {"instrument": str(fields.get("instrument") or "")},
            attachments=[{"id": _KEY_MARK % i, "is_new": True,
                          "is_deleted": False, "filename": title}
                         for i, (title, _, _) in enumerate(files)])]
    holder = next((c for c in root.get("children") or []
                   if isinstance(c, dict)
                   and c.get("container_type") == "analyses"), None)
    if holder is None:
        parent = new("analyses", "", {"report": True})
    else:
        parent = {"id": holder["id"], "is_new": False,
                  "name": holder.get("name"), "container_type": "analyses",
                  "description": holder.get("description"),
                  "extended_metadata": holder.get("extended_metadata") or {}}
    parent["children"] = [analysis]
    lines = [f"new analysis {name!r} on {element} {_label(row)!r} "
             f"(id {element_id})"]
    if stored:
        lines.append(f"kind: {stored}")
    if fields.get("text"):
        lines.append(f"text: {_full(fields['text'])}")
    for title, data, source in files:
        lines.append(f"file {title!r} from {source or 'the agent'} "
                     f"({len(data)} bytes, sha256 "
                     f"{hashlib.sha256(data).hexdigest()[:12]})")
    return Plan("add_analysis", element, name,
                [Step("PUT", "/api/v1/containers/container",
                      {"container": {"id": root["id"], "is_new": False,
                                     "children": [parent]}},
                      "attachment.attach",
                      f"/api/v1/{_HOLDERS[element]}/{element_id}")],
                lines, element_id=element_id, files=list(files),
                expect={"analysis": name, "files": len(files)})


def read_files(paths: Any, refuse: Any) -> list:
    """The files a call names, each through ``refuse`` before it is opened."""
    out: list = []
    for raw in paths if isinstance(paths, list) else [paths]:
        text = str(raw or "").strip()
        if not text:
            continue
        why = refuse(text)
        if why is not None:
            raise WorkError(str(why.get("error") or why))
        path = Path(text).expanduser().resolve()
        try:
            data = path.read_bytes() \
                if path.stat().st_size <= MAX_FILE_BYTES else None
        except OSError as exc:
            raise WorkError(f"cannot read {text!r}: {exc}") from None
        if data is None:
            raise WorkError(f"{path.name} is larger than "
                            f"{MAX_FILE_BYTES // 2**20} MB")
        if not data:
            raise WorkError(f"{path.name} is empty")
        out.append((path.name, data, str(path)))
    return out


# ---------------------------------------------------------------------------
# Collections
# ---------------------------------------------------------------------------

def create_collection(client: Any, fields: dict,
                      parent: Optional[dict]) -> Plan:
    """A new, empty collection of this account, inside ``parent`` if given."""
    _known(fields, {"name"}, "create_collection")
    name = str(fields.get("name") or "").strip()
    if not name:
        raise WorkError("name the new collection")
    if parent and (parent.get("is_locked") or parent.get("label") == "All"):
        raise WorkError("nothing goes inside 'All'; leave collection out for "
                        "a collection at the top")
    listing = client.collections()
    for row in [*(listing.get("own") or []),
                *(listing.get("shared_with_me") or [])]:
        # Collections are named by their label here, so two of one name
        # could not be told apart afterwards.
        if isinstance(row, dict) and str(row.get("label")) == name:
            raise WorkError(f"there is a collection {name!r} already "
                            f"(id {row.get('id')})")
    line = f"new collection {name!r}"
    if parent:
        line += f" inside {parent['label']!r}"
    return Plan("create_collection", "collection", name,
                [Step("POST", "/api/v1/collections",
                      {"parent_id": parent["id"] if parent else None,
                       "label": name}, "collection.create")],
                [line], expect={"label": name})


def to_collection(client: Any, element: str, ids: list, target: dict,
                  source: Optional[dict]) -> Plan:
    """Put elements into ``target``; with ``source``, take them out there."""
    if not ids:
        raise WorkError("name the ids of the elements")
    if target.get("is_locked") or str(target.get("label")) == "All":
        raise WorkError("every element is in 'All' already")
    if source and str(source["id"]) == str(target["id"]):
        raise WorkError("both collections are the same one")
    if source and (source.get("is_locked") or source.get("label") == "All"):
        raise WorkError("nothing can be taken out of 'All'; use "
                        "add_to_collection")
    names = [_label(_load(client, element, i, change=False)) for i in ids]

    def body(origin: dict) -> dict:
        return {"ui_state": {"currentCollection": {"id": origin["id"]},
                             element: {"checkedAll": False,
                                       "checkedIds": list(ids),
                                       "uncheckedIds": []}}}

    steps = [Step("POST", "/api/v1/collection_elements",
                  {"collection_id": target["id"], **body(source or target)},
                  "collection.add")]
    said = ", ".join(f"{n!r} (id {i})" for n, i in zip(names, ids))
    line = f"put {element} {said} into collection {target['label']!r}"
    if source:
        steps.append(Step("DELETE",
                          f"/api/v1/collection_elements/{source['id']}",
                          body(source), "collection.remove"))
        line += f" and take it out of {source['label']!r}"
    return Plan("move_to_collection" if source else "add_to_collection",
                element, ", ".join(names), steps, [line],
                collection_id=target["id"])


# ---------------------------------------------------------------------------
# From a tool call to a plan
# ---------------------------------------------------------------------------

def _collection(client: Any, wanted: Any) -> dict:
    if wanted in (None, ""):
        raise WorkError("name the collection (its name or id)")
    row = eln_api.resolve_collection(client, str(wanted))
    return {"id": row.get("id"), "is_locked": row.get("is_locked"),
            "label": row.get("label") or row.get("name")}


def build(client: Any, args: dict, refuse: Any) -> Plan:
    """The plan one tool call asks for. Reads; writes and files nothing."""
    action = str(args.get("action") or "").strip()
    if action not in ACTIONS:
        raise WorkError(f"action {action!r} is not one of "
                        + ", ".join(ACTIONS))
    fields = args.get("fields") or {}
    if not isinstance(fields, dict):
        raise WorkError("fields is a JSON object")
    verb, _, rest = action.partition("_")
    if action == "create_collection":
        inside = args.get("collection")
        return create_collection(
            client, fields,
            _collection(client, inside) if inside not in (None, "") else None)
    if action == "create_report":
        from . import eln_files
        return eln_files.plan_report(client, fields)
    if verb == "create":
        return globals()[action](client, fields,
                                 _collection(client, args.get("collection")))
    element = str(args.get("element") or "").strip().lower().rstrip("s")
    if verb == "update":
        element = rest
    if element not in _HOLDERS:
        raise WorkError("element is one of " + ", ".join(_HOLDERS))
    ids = _ids(args.get("id") or None, "id")
    if not ids:
        raise WorkError("give the id of the element; eln_find lists them")
    if action.endswith("_to_collection"):
        source = _collection(client, args.get("from_collection")) \
            if action.startswith("move") else None
        return to_collection(client, element, ids,
                             _collection(client, args.get("collection")),
                             source)
    if len(ids) != 1:
        raise WorkError(f"{action} changes one element at a time")
    if action == "add_analysis":
        return add_analysis(client, element, ids[0], fields,
                            read_files(args.get("files"), refuse))
    return globals()[action](client, ids[0], fields)


# ---------------------------------------------------------------------------
# File, approve, send, read back
# ---------------------------------------------------------------------------

def submit(client: "eln_api.Client", plan: Plan, *, approval: str = "",
           session: str = "") -> dict:
    """File ``plan`` for a person, or send it once with their approval.

    The plan is built afresh on the second call, from the notebook as it is
    then. When someone changed the element in between, the requests differ,
    the approval does not fit and nothing is sent.
    """
    from . import store

    digest = plan.digest(client.base_url)
    person = store.person()
    draft = {"action": plan.action, "element": plan.element,
             "changes": plan.lines}
    for step in plan.steps:
        why = eln_write._unverified(step.shape, body=step.body)
        if why:
            raise eln_write.WriteRefused(
                f"{why} Nothing was filed and nothing was sent.",
                code="refused_shape_unverified", draft=draft)
    if not approval:
        points = open_points(plan.steps)
        if points:
            draft["not_in_this_request"] = points
        rec = eln_write.file_request(
            digest_=digest, person=person, session=session,
            element=plan.element,
            body={"name": plan.name, "collection_id": plan.collection_id},
            base_url=client.base_url,
            changes=plan.lines + [f"PLEASE CHECK: {p}" for p in points])
        raise eln_write.WriteRefused(
            f"needs a person's approval: {'; '.join(plan.lines)} -- at "
            f"{eln_api.display_url(client.base_url)} (request {rec['id']}, "
            f"digest {digest[:12]}). A person runs `delfin-agent eln approve "
            f"{rec['id']}`, then {eln_write.how_to_send(rec)}. "
            f"Nothing was sent.{missing_note(points)}",
            code="needs_approval", draft=draft, request_id=rec["id"],
            digest=digest)
    done: list = []

    def send(release: Any) -> Any:
        return _send(client, plan, release, done)

    try:
        answers = eln_write.send_with_approval(
            client, send, approval=approval, person=person,
            text=plan.text(client.base_url))
    except eln_api.ClientError as exc:
        raise eln_write.WriteRefused(
            f"{exc}. Done before that: {', '.join(done) or 'nothing'}. The "
            "approval is used up; read the element before trying again.",
            code="partly_sent" if done else "refused_by_server",
            draft=draft, request_id=str(approval), digest=digest) from exc
    out = {"ok": True, "request_id": str(approval), "digest": digest,
           "action": plan.action, "element": plan.element,
           "changes": plan.lines}
    if client.saved:
        out["state_before_saved_in"] = list(client.saved)
    element_id = plan.element_id
    if element_id is None and not plan.action.endswith("_to_collection"):
        made = answers[0].get(plan.element) \
            if isinstance(answers[0], dict) else None
        element_id = made.get("id") if isinstance(made, dict) else None
        if element_id is None:
            out["not_confirmed"] = ["the server's answer named no new id"]
    kept_back = [a["locked_sample_ids"] for a in answers
                 if isinstance(a, dict) and a.get("locked_sample_ids")]
    if kept_back:
        out["not_confirmed"] = [
            f"samples {kept_back[0]} stayed in the old collection because "
            "they belong to a reaction or wellplate there"]
    if element_id is not None:
        out["id"] = element_id
        out["not_confirmed"] = read_back(client, plan, element_id)
    return out


def _send(client: Any, plan: Plan, release: Any, done: list) -> list:
    """The files, then the requests, in order; stops at the first refusal."""
    keys: dict = {}
    grant = {"digest": release.digest, "release": release}
    for index, (name, data, _source) in enumerate(plan.files):
        key = str(uuid.uuid4())
        for counter, start in enumerate(range(0, len(data),
                                              MAX_UPLOAD_CHUNK)):
            _accepted(client.send_approved(
                "POST", "/api/v1/attachments/upload_chunk", **grant,
                form={"key": key, "counter": str(counter)},
                files=[("file", name, data[start:start + MAX_UPLOAD_CHUNK])]))
        _accepted(client.send_approved(
            "POST", "/api/v1/attachments/upload_chunk_complete",
            **grant,
            body={"key": key, "filename": name,
                  "checksum": hashlib.md5(data).hexdigest()}))   # noqa: S324
        keys[_KEY_MARK % index] = key
        done.append(f"upload of {name}")
    answers = []
    for step in plan.steps:
        answer = client.send_approved(step.method, step.path, **grant,
                                      reads=step.reads,
                                      body=with_keys(step.body, keys))
        answers.append(answer.body)
        done.append(f"{step.method} {step.path}")
    return answers


def _accepted(answer: "eln_api.Answer") -> None:
    """The upload routes answer a refusal with HTTP 200 and ``ok: false``."""
    body = answer.body
    if body is True or (isinstance(body, dict) and body.get("ok") is True):
        return
    raise eln_api.ClientError(
        f"{answer.route}: the server did not take the file "
        f"({_shown(json.dumps(body, default=str))})", route=answer.route)


def with_keys(node: Any, keys: dict) -> Any:
    """``node`` with each upload mark replaced by the key it was sent under."""
    if isinstance(node, dict):
        return {k: with_keys(v, keys) for k, v in node.items()}
    if isinstance(node, list):
        return [with_keys(v, keys) for v in node]
    return keys.get(node, node) if isinstance(node, str) else node


def read_back(client: Any, plan: Plan, element_id: Any) -> list:
    """What a fresh read does NOT show as it was sent; empty when all is there."""
    if not plan.expect:
        return []
    try:
        row = (eln_api.resolve_collection(client, str(element_id))
               if plan.element == "collection"
               else client.element(_HOLDERS[plan.element], element_id))
    except eln_api.ClientError as exc:
        return [f"the element could not be read back: {exc}"]
    missing: list = []
    for key, wanted in plan.expect.items():
        if key == "materials":
            got: Any = sum(len(row.get(g) or []) for g in GROUPS)
        elif key == "blocks":
            got = len(row.get("body") or [])
        elif key in ("melting_point", "boiling_point"):
            try:
                got = _read_bounds(row.get(key), key)
            except WorkError:
                got = row.get(key)
        elif key == "cas":
            got = (row.get("xref") or {}).get("cas")
        elif key == "solvent":
            got = _solvent_names(row.get("solvent"))
        elif key in ("analysis", "files"):
            continue
        else:
            got = row.get(key)
        if key in _REACTION_TEXT:
            got, wanted = _plain(got), _plain(wanted)
        same = (abs(got - wanted) <= 1e-9 * max(1.0, abs(wanted))
                if isinstance(wanted, float) and isinstance(got, (int, float))
                else got == wanted)
        if not same:
            missing.append(f"{key}: sent {_shown(wanted)!r}, the notebook "
                           f"shows {_shown(got)!r}")
    if "analysis" in plan.expect:
        found = [a for a in analyses(row)
                 if a["name"] == plan.expect["analysis"]]
        if not found:
            missing.append("the new analysis is not on the element")
        elif len(found[-1]["files"]) != plan.expect["files"]:
            missing.append(f"{plan.expect['files']} files were sent, the "
                           f"analysis shows {len(found[-1]['files'])}")
    return missing


def analyses(row: dict) -> list:
    """The analyses of one element with their text and file names."""
    out: list = []

    def walk(node: Any, depth: int = 0) -> None:
        if not isinstance(node, dict) or depth > 8:
            return
        if node.get("container_type") == "analysis":
            meta = node.get("extended_metadata") or {}
            out.append({
                "id": node.get("id"), "name": node.get("name"),
                "kind": meta.get("kind") or "",
                "status": meta.get("status") or "",
                "text": _plain(meta.get("content")),
                "files": [{"id": a.get("id"), "name": a.get("filename")}
                          for d in node.get("children") or []
                          if isinstance(d, dict)
                          for a in d.get("attachments") or []
                          if isinstance(a, dict)]})
            return
        for child in node.get("children") or []:
            walk(child, depth + 1)

    walk(row.get("container"))
    return out


#: Parts of an element that are drawings or bookkeeping. Read answers leave
#: them out: one reaction's materials carry a molfile and an SVG name each.
_BULK = {"molfile", "sample_svg_file", "reaction_svg_file", "code_log",
         "pubchem_tag", "molecule_computed_props", "molecule_name_hash",
         "molecule_svg_file", "molecule_names", "comments", "tag", "segments"}


def readable(node: Any, depth: int = 0) -> Any:
    """``node`` without :data:`_BULK` and without empty values."""
    if isinstance(node, dict):
        return {k: v for k, v in ((k, readable(v, depth + 1))
                                  for k, v in node.items() if k not in _BULK)
                if not (depth and v in (None, "", [], {}))}
    if isinstance(node, list):
        return [readable(v, depth + 1) for v in node]
    return node
