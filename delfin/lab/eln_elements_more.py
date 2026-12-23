"""Cell lines, devices, vessels, protein samples and generic elements.

The rarer half of :mod:`delfin.lab.eln_elements`, with the same input and
output. Five types, five ways the server treats what a body leaves out, all
read from the source named in :mod:`delfin.lab.eln_element_io`:

* **Cell line**: every field left out is EMPTIED, and the cell line record
  (name, source, organism, ...) is one row shared by every user of the
  server. An update sends that record back as it was read and never changes
  it. The route checks only that the account may READ the element, so the
  ownership check happens here.
* **Device**: a field left out stays, a list is replaced as a whole. The
  ``ontologies`` field is never sent.
* **Vessel**: a field left out stays. The route checks no permission at all,
  so the ownership check happens here too.
* **Protein sample**: every field left out is emptied. Only unmodified
  UniProt proteins are handled; the others carry modification records whose
  round trip was not established.
* **Generic element**: the properties are replaced as a whole, and a sample
  they no longer name is unlinked. The fields come from the class the ELN's
  administrator designed, so its answer decides what can be filled.
"""

from __future__ import annotations

import copy
from typing import Any

from . import eln_element_io as io
from . import eln_work
from .chemotion import root_container
from .eln_element_io import ElementPlan
from .eln_work import Step, WorkError


def _words(row: dict, fields: dict, keys: tuple) -> tuple:
    """The plain-text ``keys`` given in ``fields``; ``(values, lines)``."""
    out, lines = {}, []
    for key in keys:
        if fields.get(key) is None:
            continue
        value = str(fields[key]).strip()
        if not value:
            raise WorkError(f"{key} cannot be emptied from here")
        out[key] = value
        lines.append(io.replaced(key.replace("_", " "), row.get(key), value))
    if fields.get("append_description"):
        if "description" in out:
            raise WorkError("give description or append_description, not both")
        added = str(fields["append_description"]).strip()
        old = str(row.get("description") or "").rstrip()
        out["description"] = f"{old}\n{added}" if old else added
        lines.append(f"add to the description: {eln_work._shown(added)}")
    return out, lines


# ---------------------------------------------------------------------------
# Cell lines
# ---------------------------------------------------------------------------

#: field here -> (key in a request, column of the shared record)
_RECORD = {
    "organism": ("organism", "organism"), "tissue": ("tissue", "tissue"),
    "disease": ("disease", "disease"), "cell_type": ("cell_type", "cell_type"),
    "mutation": ("mutation", "mutation"), "variant": ("variant", "variant"),
    "biosafety_level": ("biosafety_level", "biosafety_level"),
    "growth_medium": ("growth_medium", "growth_medium"),
    "optimal_growth_temp": ("optimal_growth_temp", "optimal_growth_temp"),
    "cryo_pres_medium": ("cryo_pres_medium", "cryo_pres_medium"),
    "gender": ("gender", "gender"),
    "line_description": ("material_description", "description"),
}
_CELL_TEXT = ("name", "contamination", "description")
_CELL_UNITS = ("g", "units/cm²")
_BIOSAFETY = ("S0", "S1", "S2", "S3")


def _cell_values(row: dict, fields: dict) -> tuple:
    """The fields of the sample itself, which only this element has."""
    out, lines = _words(row, fields, _CELL_TEXT)
    if fields.get("amount") is not None:
        number, unit = io.quantity(fields["amount"], _CELL_UNITS, "amount")
        out["amount"], out["unit"] = io.whole(number, "amount"), unit
        old = row.get("amount")
        lines.append(io.replaced(
            "amount", old if old is None else f"{old} {row.get('unit')}",
            f"{out['amount']} {unit}"))
    if fields.get("passage") is not None:
        out["passage"] = io.whole(fields["passage"], "passage")
        lines.append(io.replaced("passage", row.get("passage"),
                                 out["passage"]))
    return out, lines


def _record_values(fields: dict) -> tuple:
    """The fields of the shared record; ``(by column, lines)``."""
    out, lines = {}, []
    for key, (_, column) in _RECORD.items():
        if fields.get(key) is None:
            continue
        if key == "optimal_growth_temp":
            value: Any = eln_work._number(fields[key], f"{key} (in °C)")
        elif key == "biosafety_level":
            value = eln_work._choice(fields[key], _BIOSAFETY, key)
        else:
            value = str(fields[key]).strip()
        if value == "":
            raise WorkError(f"{key} cannot be emptied from here")
        out[column] = value
        lines.append(f"{key.replace('_', ' ')}: {eln_work._shown(value)}")
    return out, lines


def _check_cell_line(sample: dict, record: dict) -> Any:
    def verify(row: dict) -> list:
        shown = row.get("cellline_material") or {}
        return io.differences(row, sample) + [
            f"the shared record's {line}"
            for line in io.differences(shown, record)]
    return verify


def create_cell_line(client: Any, fields: dict, collection: dict
                     ) -> ElementPlan:
    eln_work._known(fields, {"line_name", "source", "amount", "passage",
                             "short_label", *_CELL_TEXT, *_RECORD},
                    "create_cell_line")
    who = {k: str(fields.get(k) or "").strip() for k in ("line_name", "source")}
    for key in ("line_name", "source", "amount", "passage"):
        if fields.get(key) in (None, ""):
            raise WorkError("a cell line needs line_name, source, amount "
                            f"(in {' or '.join(_CELL_UNITS)}) and passage; "
                            f"{key} is missing")
    io.demand_own_collection(client, collection, "a cell line")
    sample, lines = _cell_values({}, fields)
    record, more = _record_values(fields)
    listed = io.get(client, "/api/v1/cell_lines/names/all")
    there = [r for r in listed if isinstance(r, dict)
             and r.get("name") == who["line_name"]
             and r.get("source") == who["source"]] \
        if isinstance(listed, list) else []
    if there:
        if record:
            raise WorkError(
                f"the server has a record {who['line_name']!r} from "
                f"{who['source']!r} already and would ignore "
                f"{', '.join(sorted(record))}; leave those out")
        more = ["uses the cell line record that exists for this name and "
                "source"]
    else:
        more.append("creates a new cell line record, which every user of "
                    "this server sees")
    if fields.get("short_label"):
        sample["short_label"] = str(fields["short_label"]).strip()
        lines.append(f"short label: {sample['short_label']}")
    else:
        lines.append("no short label; the server makes none for this type")
    body = {"collection_id": collection["id"], "name": None,
            "contamination": None, "description": None, "short_label": None,
            **sample, "material_names": who["line_name"],
            "source": who["source"],
            **{wire: record.get(column) for wire, column in _RECORD.values()},
            "container": root_container(fresh_id=False)}
    return ElementPlan(
        "create_cell_line", "cell_line", who["line_name"],
        [Step("POST", "/api/v1/cell_lines", body, "cell_line.create")],
        [f"new cell line {who['line_name']!r} from {who['source']!r} in "
         f"collection {collection['label']!r}"] + lines + more,
        collection_id=collection["id"],
        verify=_check_cell_line(sample, {"name": who["line_name"],
                                         "source": who["source"], **record}))


def update_cell_line(client: Any, element_id: int, fields: dict
                     ) -> ElementPlan:
    shared = sorted(set(fields) & {"line_name", "source", *_RECORD})
    if shared:
        raise WorkError(
            f"{', '.join(shared)} belong to the cell line record, which every "
            "user of this server shares; a change would overwrite other "
            "people's data, so it is not made from here")
    eln_work._known(fields, {"amount", "passage", "append_description",
                             *_CELL_TEXT}, "update_cell_line")
    row = io.load(client, "cell_line", element_id, change=True)
    io.demand_own(client, "cell_line", element_id)
    old = row.get("cellline_material")
    if not isinstance(old, dict) or not old.get("name") \
            or not old.get("source"):
        raise WorkError(f"the notebook answered no complete cell line record "
                        f"for {element_id}; an update would empty it")
    if any(isinstance(old.get(c), (dict, list)) for _, c in _RECORD.values()):
        raise WorkError("the cell line record holds a value this tool cannot "
                        "send back, so it is not changed from here")
    changed, lines = _cell_values(row, fields)
    if not lines:
        raise WorkError("nothing to change was given")
    sample = {**{k: row.get(k) for k in
                 (*_CELL_TEXT, "amount", "unit", "passage")}, **changed}
    if sample["passage"] is None or sample["amount"] is None \
            or not sample["unit"]:
        raise WorkError("the server takes no update without amount and "
                        "passage, and this element has none; give both")
    sample["amount"] = io.whole(sample["amount"], "amount")
    # A record field left out would be emptied for everyone.
    record = {column: old.get(column) for _, column in _RECORD.values()}
    body = {"cell_line_sample_id": str(element_id), **sample,
            "material_names": old["name"], "source": old["source"],
            **{wire: record[column] for wire, column in _RECORD.values()},
            "container": eln_work._same_root(row, f"cell line {element_id}")}
    name = " ".join(filter(None, (io.label(row), old["name"])))
    return ElementPlan(
        "update_cell_line", "cell_line", name,
        [Step("PUT", "/api/v1/cell_lines", body, "cell_line.update")],
        [f"change cell line {name!r} (id {element_id}); the "
         "record all users share stays as it is"] + lines,
        element_id=element_id,
        verify=_check_cell_line(sample, {
            "name": old["name"], "source": old["source"], **record}))


# ---------------------------------------------------------------------------
# Devices
# ---------------------------------------------------------------------------

_DEVICE_TEXT = (
    "name", "device_type_name", "device_class", "device_class_detail",
    "operation_mode", "vendor_device_name", "vendor_device_id",
    "serial_number", "vendor_company_name", "vendor_url", "description",
    "version_number", "owner_institution", "inventory_id",
    "university_campus", "institute", "building", "room",
    "infrastructure_assignment", "access_options", "access_comments", "size",
    "weight", "weight_unit", "application_name", "application_version",
    "policies_and_user_information", "description_for_methods_part",
    "maintenance_contract_available", "maintenance_scheduling",
    "measures_after_full_shut_down", "measures_after_short_shut_down",
    "measures_to_plan_offline_period", "restart_after_planned_offline_period")

_MAINTENANCE = ("date", "type", "details", "status", "costs", "time",
                "changes")
#: list -> the keys one entry has; the server drops any other.
_DEVICE_LISTS = {
    "operators": ("name", "phone", "email", "type", "comment"),
    "contact_for_maintenance": ("company", "contact", "email", "phone",
                                "comment"),
    "planned_maintenance": _MAINTENANCE,
    "unexpected_maintenance": _MAINTENANCE,
    "consumables_needed_for_maintenance": ("name", "type", "number", "status",
                                           "costs", "details"),
}


def _entry(what: str, given: Any, keys: tuple) -> dict:
    if not isinstance(given, dict) or not given or set(given) - set(keys):
        raise WorkError(f"an entry of {what} has {', '.join(keys)}")
    out: dict = {}
    for key, value in given.items():
        if key == "costs":
            out[key] = eln_work._number(value, "costs")
        elif key == "number":
            out[key] = io.whole(value, "number")
        elif key == "date":
            from datetime import date
            try:
                out[key] = date.fromisoformat(str(value).strip()).isoformat()
            except ValueError:
                raise WorkError(f"date {value!r}: write 2026-12-22") from None
        else:
            out[key] = str(value).strip()
    return out


def _device_values(row: dict, fields: dict, prefix: str) -> tuple:
    out, lines = _words(row, fields, _DEVICE_TEXT)
    for what, keys in _DEVICE_LISTS.items():
        given = fields.get(prefix + what)
        if not given:
            continue
        old = row.get(what) or []
        if not isinstance(old, list) or any(
                not isinstance(e, dict) or set(e) - set(keys) for e in old):
            raise WorkError(f"{what} holds an entry this tool cannot send "
                            "back, so the list is not changed from here")
        new = [_entry(what, e, keys)
               for e in (given if isinstance(given, list) else [given])]
        out[what] = old + new
        lines += [f"{what.replace('_', ' ')}: "
                  + ", ".join(f"{k} {v}" for k, v in e.items()) for e in new]
    tags = fields.get(f"{prefix}general_tags")
    if tags:
        tags = [str(t).strip() for t in
                (tags if isinstance(tags, list) else [tags])]
        out["general_tags"] = list(row.get("general_tags") or []) + tags
        lines.append(f"tags: {', '.join(tags)}")
    return out, lines


def create_device_description(client: Any, fields: dict, collection: dict
                              ) -> ElementPlan:
    eln_work._known(fields, {*_DEVICE_TEXT, *_DEVICE_LISTS, "general_tags"},
                    "create_device_description")
    if not str(fields.get("name") or "").strip():
        raise WorkError("a device needs a name")
    values, lines = _device_values({}, fields, "")
    return ElementPlan(
        "create_device_description", "device_description", values["name"],
        [Step("POST", "/api/v1/device_descriptions",
              {**values, "collection_id": collection["id"],
               "container": root_container(fresh_id=False)},
              "device_description.create")],
        [f"new device {values['name']!r} in collection "
         f"{collection['label']!r}"] + lines[1:],
        collection_id=collection["id"],
        verify=lambda row: io.differences(row, values))


def update_device_description(client: Any, element_id: int, fields: dict
                              ) -> ElementPlan:
    eln_work._known(
        fields, {*_DEVICE_TEXT, "append_description", "add_general_tags",
                 *(f"add_{k}" for k in _DEVICE_LISTS)},
        "update_device_description")
    row = io.load(client, "device_description", element_id, change=True)
    values, lines = _device_values(row, fields, "add_")
    if not lines:
        raise WorkError("nothing to change was given")
    return ElementPlan(
        "update_device_description", "device_description", io.label(row),
        [Step("PUT", f"/api/v1/device_descriptions/{element_id}", values,
              "device_description.update")],
        [f"change device {io.label(row)!r} (id {element_id})"] + lines,
        element_id=element_id,
        verify=lambda now: io.differences(now, values))


# ---------------------------------------------------------------------------
# Vessels
# ---------------------------------------------------------------------------

_VESSEL_TEXT = ("name", "description", "qr_code")
_WEIGHT_UNITS = ("g", "kg", "mg", "µg")


def _vessel_values(row: dict, fields: dict, keys: tuple) -> tuple:
    out, lines = _words(row, fields, keys)
    if fields.get("weight") is not None:
        out["weight_amount"], out["weight_unit"] = io.quantity(
            fields["weight"], _WEIGHT_UNITS, "weight")
        old = row.get("weight_amount")
        lines.append(io.replaced(
            "weight", old if old is None else f"{old} {row.get('weight_unit')}",
            f"{out['weight_amount']:g} {out['weight_unit']}"))
    return out, lines


def create_vessel(client: Any, fields: dict, collection: dict) -> ElementPlan:
    """One vessel of an existing template; templates are the server's own."""
    eln_work._known(fields, {"template", "name", "description", "short_label",
                             "weight"}, "create_vessel")
    listed = io.get(client, "/api/v1/vessels/names/all")
    templates = [t for t in listed if isinstance(t, dict)] \
        if isinstance(listed, list) else []
    wanted = str(fields.get("template") or "").strip()
    found = [t for t in templates if wanted
             and wanted in (str(t.get("id")), str(t.get("name")))]
    if len(found) != 1:
        raise WorkError(
            f"template {wanted!r} names {len(found)} vessel templates; there "
            "are: " + (", ".join(f"{t.get('name')} (id {t.get('id')})"
                                 for t in templates[:30]) or "none"))
    if not str(fields.get("name") or "").strip():
        raise WorkError("a vessel needs a name")
    values, lines = _vessel_values({}, fields,
                                   ("name", "description", "short_label"))
    return ElementPlan(
        "create_vessel", "vessel", values["name"],
        [Step("POST", "/api/v1/vessels/instances/create",
              {**values, "vessel_template_id": str(found[0]["id"]),
               "collection_id": collection["id"]}, "vessel.create")],
        [f"new vessel {values['name']!r} of template "
         f"{found[0].get('name')!r} in collection {collection['label']!r}"]
        + lines[1:], collection_id=collection["id"],
        verify=lambda row: io.differences(row, values))


def update_vessel(client: Any, element_id: str, fields: dict) -> ElementPlan:
    eln_work._known(fields, {*_VESSEL_TEXT, "append_description", "weight"},
                    "update_vessel")
    io.demand_own(client, "vessel", element_id)
    row = io.load(client, "vessel", element_id, change=True)
    values, lines = _vessel_values(row, fields, _VESSEL_TEXT)
    if not lines:
        raise WorkError("nothing to change was given")
    return ElementPlan(
        "update_vessel", "vessel", io.label(row),
        [Step("PUT", f"/api/v1/vessels/{element_id}", values,
              "vessel.update")],
        [f"change vessel {io.label(row)!r} (id {element_id})"] + lines,
        element_id=element_id,
        verify=lambda now: io.differences(now, values))


# ---------------------------------------------------------------------------
# Protein samples
# ---------------------------------------------------------------------------

_MOLAR = ("mol/L", "mmol/L", "µmol/L", "nmol/L", "pmol/L")
#: field -> the units ``params_helpers.rb`` takes; stored as _value and _unit.
_PROTEIN_AMOUNTS = {
    "concentration": ("ng/L", "mg/L", "g/L"),
    "concentration_rt": _MOLAR, "molarity": _MOLAR,
    "activity_per_volume": ("U/L", "U/mL"),
    "activity_per_mass": ("U/g", "U/mg"),
    "volume_as_used": ("L", "mL", "µL", "nL"),
    "amount_as_used_mol": ("mol", "mmol", "µmol", "nmol", "pmol"),
    "amount_as_used_mass": ("g", "kg", "µg", "mg"),
    "activity": ("U", "mU", "kat", "mkat", "µkat", "nkat"),
}
_PROTEIN_TEXT = ("name", "external_label", "function_or_application",
                 "supplier", "purity_detection", "purification_method")
_PROTEIN_CHOICES = {"obtained_by": ("purchased", "self_produced"),
                    "formulation": ("dissolved", "solid")}
_PROTEIN_KEYS = (*_PROTEIN_TEXT, *_PROTEIN_CHOICES, "purity",
                 "inventory_sample",
                 *(f"{k}_{end}" for k in _PROTEIN_AMOUNTS
                   for end in ("value", "unit")))
#: What names the protein; the rest of its record is UniProt's.
_PROTEIN = ("sbmm_type", "sbmm_subtype", "uniprot_derivation",
            "other_identifier", "primary_accession")


def _protein_values(row: dict, fields: dict) -> tuple:
    out, lines = _words(row, fields, _PROTEIN_TEXT)
    for key, options in _PROTEIN_CHOICES.items():
        if fields.get(key) is not None:
            out[key] = eln_work._choice(fields[key], options, key)
            lines.append(io.replaced(key.replace("_", " "), row.get(key),
                                     out[key]))
    if fields.get("purity") is not None:
        out["purity"] = eln_work._purity(fields["purity"])
        lines.append(io.replaced("purity", row.get("purity"), out["purity"]))
    for key, units in _PROTEIN_AMOUNTS.items():
        if fields.get(key) is None:
            continue
        value, unit = io.quantity(fields[key], units, key)
        out[f"{key}_value"], out[f"{key}_unit"] = value, unit
        old = row.get(f"{key}_value")
        lines.append(io.replaced(
            key.replace("_", " "),
            old if old is None else f"{old} {row.get(f'{key}_unit')}",
            f"{value:g} {unit}"))
    return out, lines


_PROTEIN_FIELDS = {*_PROTEIN_TEXT, *_PROTEIN_CHOICES, *_PROTEIN_AMOUNTS,
                   "purity"}


def create_macromolecule_sample(client: Any, fields: dict, collection: dict
                                ) -> ElementPlan:
    eln_work._known(fields, {"accession", *_PROTEIN_FIELDS},
                    "create_macromolecule_sample")
    accession = str(fields.get("accession") or "").strip().upper()
    if not accession:
        raise WorkError("give the protein's UniProt accession, for example "
                        "'P12345'; own and modified proteins are entered in "
                        "the notebook itself")
    if not str(fields.get("name") or "").strip():
        raise WorkError("a protein sample needs a name")
    # The server creates it without any collection when it may not write
    # to the one named, and answers as if all went well.
    io.demand_own_collection(client, collection, "a protein sample")
    # A record the ELN already has is saved over with what the body says, so
    # its subtype and identifier are read and sent back.
    old = _known_protein(client, accession)
    protein = {"sbmm_type": "protein",
               "sbmm_subtype": old.get("sbmm_subtype"),
               "uniprot_derivation": "uniprot",
               "other_identifier": old.get("other_identifier"),
               "primary_accession": accession}
    values, lines = _protein_values({}, fields)
    return ElementPlan(
        "create_macromolecule_sample", "macromolecule_sample", values["name"],
        [Step("POST", "/api/v1/sequence_based_macromolecule_samples",
              {**values, "collection_id": collection["id"],
               "sequence_based_macromolecule_attributes": protein,
               "container": root_container(fresh_id=False)},
              "macromolecule_sample.create")],
        [f"new protein sample {values['name']!r} in collection "
         f"{collection['label']!r}",
         f"protein: {old.get('full_name') or 'fetched by the server'} "
         f"(UniProt {accession})"] + lines[1:],
        collection_id=collection["id"], verify=_check_protein(
            values, accession))


def _known_protein(client: Any, accession: str) -> dict:
    """The protein record as the ELN, or else UniProt, has it."""
    body = io.get(client, "/api/v1/sequence_based_macromolecules",
                  {"search_field": "accession", "search_term": accession})
    found = [r for r in (body or {}).get("search_results") or []
             if isinstance(r, dict)
             and str(r.get("primary_accession")).upper() == accession]
    if not found:
        raise WorkError(f"neither the notebook nor UniProt has a protein "
                        f"{accession!r}")
    for row in found:
        if row.get("id") and "eln" in (row.get("available_sources") or []):
            got = io.get(client, "/api/v1/sequence_based_macromolecules/"
                         f"{int(row['id'])}", {"type": "eln"})
            full = (got or {}).get("sequence_based_macromolecule") or {}
            if full.get("uniprot_derivation") == "uniprot":
                return full
    return {"full_name": found[0].get("full_name")}


def _check_protein(values: dict, accession: str) -> Any:
    def verify(row: dict) -> list:
        protein = row.get("sequence_based_macromolecule") or {}
        return io.differences(row, values) + io.differences(
            protein, {"primary_accession": accession})
    return verify


def update_macromolecule_sample(client: Any, element_id: int, fields: dict
                                ) -> ElementPlan:
    eln_work._known(fields, _PROTEIN_FIELDS, "update_macromolecule_sample")
    row = io.load(client, "macromolecule_sample", element_id, change=True)
    protein = row.get("sequence_based_macromolecule") or {}
    if protein.get("uniprot_derivation") != "uniprot" \
            or not protein.get("primary_accession"):
        raise WorkError("this is a modified or own protein; an update would "
                        "have to send its modifications back, which is not "
                        "done from here")
    missing = [k for k in _PROTEIN_KEYS if k not in row]
    if missing:
        raise WorkError("the notebook did not answer "
                        f"{', '.join(missing)}; an update would empty them")
    values, lines = _protein_values(row, fields)
    if not lines:
        raise WorkError("nothing to change was given")
    sample = {**{k: row[k] for k in _PROTEIN_KEYS}, **values}
    body = {**sample, "container": eln_work._same_root(
                row, f"protein sample {element_id}"),
            "sequence_based_macromolecule_attributes": {
                k: protein.get(k) for k in _PROTEIN}}
    # A unit the element never had is refused as null and defaults when it
    # is left out.
    for key in [k for k in body if k.endswith("_unit") and body[k] is None]:
        del body[key], sample[key]
    return ElementPlan(
        "update_macromolecule_sample", "macromolecule_sample", io.label(row),
        [Step("PUT", "/api/v1/sequence_based_macromolecule_samples/"
              f"{element_id}", body, "macromolecule_sample.update")],
        [f"change protein sample {io.label(row)!r} (id {element_id})"] + lines,
        element_id=element_id,
        verify=_check_protein(sample, protein["primary_accession"]))


# ---------------------------------------------------------------------------
# Generic elements
# ---------------------------------------------------------------------------

#: Field types whose value is one word or number. The others (tables, files,
#: links, workflow steps) have a structure the ELN's client builds.
_FILLABLE = ("text", "textarea", "integer", "select", "checkbox",
             "system-defined")
_CLASS_ONLY = ("flow", "flowObject", "select_options")


def classes(client: Any) -> list:
    """The generic element classes this ELN offers."""
    body = io.get(client, "/api/v1/generic_elements/klasses",
                  {"generic_only": "true"})
    rows = body.get("klass") if isinstance(body, dict) else body
    return [r for r in rows or [] if isinstance(r, dict)
            and r.get("is_active", True)]


def _class(client: Any, wanted: Any) -> dict:
    text = str(wanted or "").strip()
    found = [k for k in classes(client) if text
             and text in (str(k.get("name")), str(k.get("label")))]
    if len(found) != 1:
        offered = ", ".join(f"{k.get('label')} ({k.get('name')})"
                            for k in classes(client))
        raise WorkError(f"class {text!r} names {len(found)} classes of this "
                        f"ELN; it offers: {offered or 'none'}")
    body = io.get(client, "/api/v1/generic_elements/klass",
                  {"name": found[0]["name"]})
    row = body.get("klass") if isinstance(body, dict) else None
    if not isinstance(row, dict) \
            or not isinstance(row.get("properties_release"), dict) \
            or not row["properties_release"].get("layers"):
        raise WorkError(f"the ELN answered no released form for {text!r}")
    return row


def _find(rows: list, wanted: str, key: str, what: str) -> dict:
    """The one row whose key or label is ``wanted``."""
    exact = [r for r in rows if str(r.get(key)) == wanted]
    found = exact or [r for r in rows if str(r.get("label")) == wanted]
    if len(found) != 1:
        raise WorkError(f"{what} {wanted!r} names {len(found)} of: " + ", ".join(
            str(r.get("label") or r.get(key)) for r in rows))
    return found[0]


def _set_field(field: dict, value: Any, options: dict, where: str) -> str:
    """Set one field of the form; the line that says so."""
    kind = field.get("type")
    if kind not in _FILLABLE:
        raise WorkError(f"{where} is a {kind} field, which is filled in the "
                        "notebook itself")
    if field.get("readonly"):
        raise WorkError(f"{where} is read-only")
    if value in (None, ""):
        raise WorkError(f"{where} cannot be emptied from here")
    old, shown = field.get("value"), value
    if kind == "checkbox":
        if not isinstance(value, bool):
            raise WorkError(f"{where} is true or false")
    elif kind == "integer":
        number = eln_work._number(value, where)
        if number != int(number):
            raise WorkError(f"{where} is a whole number, not {value!r}")
        value = shown = int(number)
    elif kind == "select":
        rows = (options.get(field.get("option_layers")) or {}).get("options")
        got = _find(rows or [], str(value).strip(), "key", where)
        value, shown = got["key"], got.get("label") or got["key"]
    elif kind == "system-defined":
        unit = str(field.get("value_system") or "")
        given = value.get("unit") if isinstance(value, dict) else None
        number = value.get("value") if isinstance(value, dict) else value
        if given not in (None, "", unit):
            # The unit keys live in the gem; only the field's own is known.
            raise WorkError(f"{where} is entered in {unit!r}; convert the "
                            "value, or change the unit in the notebook")
        value = eln_work._number(number, where)
        shown = f"{value:g} {unit}".strip()
    else:
        value = shown = str(value)
    field["value"] = value
    return io.replaced(where, old, shown)


def _fill_form(form: dict, options: dict, given: Any) -> list:
    """Write ``{"layer": {"field": value}}`` into ``form``; the lines."""
    if given in (None, {}):
        return []
    if not isinstance(given, dict) or any(
            not isinstance(v, dict) for v in given.values()):
        raise WorkError('values is {"<layer>": {"<field>": value}}')
    layers = [{**v, "key": k, "_of": v} for k, v in form["layers"].items()]
    lines = []
    for name, values in given.items():
        layer = _find(layers, str(name), "key", "layer")
        for title, value in values.items():
            field = _find(layer["_of"].get("fields") or [], str(title),
                          "field", f"field of {name!r}")
            lines.append(_set_field(field, value, options,
                                    f"{name} / {title}"))
    return lines


def _check_form(name: str, form: dict) -> Any:
    def values(properties: Any) -> dict:
        layers = (properties or {}).get("layers") or {}
        return {(key, f.get("field")): f.get("value")
                for key, layer in layers.items()
                for f in layer.get("fields") or []}

    def verify(row: dict) -> list:
        got = values(row.get("properties"))
        return io.differences(row, {"name": name}) + [
            f"{layer} / {field}: sent {eln_work._shown(value)!r}, the "
            f"notebook shows {eln_work._shown(got.get((layer, field)))!r}"
            for (layer, field), value in values(form).items()
            if got.get((layer, field)) != value]
    return verify


def create_generic_element(client: Any, fields: dict, collection: dict
                           ) -> ElementPlan:
    eln_work._known(fields, {"class", "name", "values"},
                    "create_generic_element")
    name = str(fields.get("name") or "").strip()
    if not name:
        raise WorkError("a generic element needs a name")
    klass = _class(client, fields.get("class"))
    io.demand_own_collection(client, collection, "a generic element")
    release = klass["properties_release"]
    form = {k: v for k, v in copy.deepcopy(release).items()
            if k not in _CLASS_ONLY}
    lines = _fill_form(form, release.get("select_options") or {},
                       fields.get("values"))
    body = {"name": name, "collection_id": collection["id"],
            "element_klass": {k: klass.get(k)
                              for k in ("id", "uuid", "identifier")},
            "properties": form, "properties_release": release,
            "user_labels": [], "container": root_container(fresh_id=False)}
    return ElementPlan(
        "create_generic_element", "generic_element", name,
        [Step("POST", "/api/v1/generic_elements", body,
              "generic_element.create")],
        [f"new {klass.get('label')!r} (class {klass.get('name')}) {name!r} "
         f"in collection {collection['label']!r}"] + lines,
        collection_id=collection["id"], verify=_check_form(name, form))


def update_generic_element(client: Any, element_id: int, fields: dict
                           ) -> ElementPlan:
    eln_work._known(fields, {"name", "values"}, "update_generic_element")
    row = io.load(client, "generic_element", element_id, change=True)
    if not isinstance(row.get("properties"), dict) \
            or not row["properties"].get("layers"):
        raise WorkError("the notebook answered no properties for this "
                        "element; an update would replace them")
    if _would_split(row["properties"]):
        raise WorkError("a sample link of this element is still marked new; "
                        "sending it back would split another sample")
    form = copy.deepcopy(row["properties"])
    options = (row.get("properties_release") or {}).get("select_options") or {}
    lines = _fill_form(form, options, fields.get("values"))
    name = str(fields.get("name") or "").strip() or row.get("name")
    if fields.get("name"):
        lines.insert(0, io.replaced("name", row.get("name"), name))
    if not lines:
        raise WorkError("nothing to change was given")
    body = {"name": name, "properties": form,
            "user_labels": row.get("user_labels") or [],
            "container": eln_work._same_root(row, f"element {element_id}")}
    return ElementPlan(
        "update_generic_element", "generic_element", io.label(row),
        [Step("PUT", f"/api/v1/generic_elements/{element_id}", body,
              "generic_element.update")],
        [f"change {row.get('type')} {io.label(row)!r} (id {element_id})"]
        + lines, element_id=element_id, verify=_check_form(name, form))


def _would_split(node: Any) -> bool:
    if isinstance(node, dict):
        return node.get("is_new") is True or any(
            _would_split(v) for v in node.values())
    return isinstance(node, list) and any(_would_split(v) for v in node)
