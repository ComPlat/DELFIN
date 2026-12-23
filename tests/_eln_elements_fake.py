"""The other element types of a Chemotion ELN, as its source treats them.

Added to :class:`_eln_fake.FakeELN`, transcribed from ComPlat/chemotion_ELN
``main`` @20e13f16 (2026-12-21) and LabIMotion/labimotion v2.3.0 @cbf25f80:
no answer here was seen from a running server. What a body leaves out is
destroyed, unlinked, emptied or kept exactly where the named file does so,
because that is what the tests are about.
"""

from __future__ import annotations

import copy
import re
import uuid

from _eln_fake import FakeELN

COLOUR = re.compile(r"#(?:[0-9a-fA-F]{3}|[0-9a-fA-F]{6})")

DEVICE_LISTS = {
    "operators": {"name", "phone", "email", "type", "comment"},
    "contact_for_maintenance": {"company", "contact", "email", "phone",
                                "comment"},
    "planned_maintenance": {"date", "type", "details", "status", "costs",
                            "time", "changes"},
    "unexpected_maintenance": {"date", "type", "details", "status", "costs",
                               "time", "changes"},
    "consumables_needed_for_maintenance": {"name", "type", "number",
                                           "status", "costs", "details"},
}

#: params_helpers.rb :sbmm_sample_params -- key -> (allowed, default)
PROTEIN = {
    **{k: (None, None) for k in (
        "name", "external_label", "function_or_application", "supplier",
        "purity", "purity_detection", "purification_method",
        "concentration_value", "concentration_rt_value", "molarity_value",
        "activity_per_volume_value", "activity_per_mass_value",
        "volume_as_used_value", "amount_as_used_mol_value",
        "amount_as_used_mass_value", "activity_value")},
    "inventory_sample": (None, False),
    "obtained_by": (("purchased", "self_produced"), None),
    "formulation": (("dissolved", "solid"), None),
    "concentration_unit": (("ng/L", "mg/L", "g/L"), "ng/L"),
    "concentration_rt_unit": (("mol/L", "mmol/L", "\u00b5mol/L", "nmol/L",
                               "pmol/L"), "mol/L"),
    "molarity_unit": (("mol/L", "mmol/L", "\u00b5mol/L", "nmol/L", "pmol/L"),
                      "mol/L"),
    "activity_per_volume_unit": (("U/L", "U/mL"), "U/L"),
    "activity_per_mass_unit": (("U/g", "U/mg"), "U/g"),
    "volume_as_used_unit": (("L", "mL", "\u00b5L", "nL"), "L"),
    "amount_as_used_mol_unit": (("mol", "mmol", "\u00b5mol", "nmol", "pmol"),
                                "mol"),
    "amount_as_used_mass_unit": (("g", "kg", "\u00b5g", "mg"), "g"),
    "activity_unit": (("U", "mU", "kat", "mkat", "\u00b5kat", "nkat"), "U"),
}

MATERIAL = {"growth_medium": "growth_medium", "cell_type": "cell_type",
            "organism": "organism", "tissue": "tissue", "disease": "disease",
            "mutation": "mutation", "biosafety_level": "biosafety_level",
            "variant": "variant", "optimal_growth_temp": "optimal_growth_temp",
            "cryo_pres_medium": "cryo_pres_medium", "gender": "gender",
            "description": "material_description"}

#: One class as an administrator designs it: a layer of fields, an option
#: list, and the parts the server drops from an element's own properties.
KLASS = {
    "id": 5, "uuid": "k-uuid", "identifier": "k-ident", "name": "mof",
    "label": "MOF", "is_active": True, "is_generic": True,
    "properties_release": {
        "uuid": "k-uuid", "klass": "ElementKlass", "flow": {"a": 1},
        "select_options": {"solv": {"options": [
            {"key": "dmf", "label": "DMF"}, {"key": "h2o", "label": "Water"}]}},
        "layers": {"synthesis": {"key": "synthesis", "label": "Synthesis",
                                 "fields": [
            {"field": "linker", "label": "Linker", "type": "text"},
            {"field": "steps", "label": "Steps", "type": "integer"},
            {"field": "solvent", "label": "Solvent", "type": "select",
             "option_layers": "solv"},
            {"field": "dry", "label": "Dry", "type": "checkbox"},
            {"field": "temp", "label": "Temperature", "type": "system-defined",
             "option_layers": "temperature", "value_system": "C"},
            {"field": "start", "label": "Start", "type": "drag_sample"}]}}}}


class ElementsELN(FakeELN):
    """``me`` is this account's user id; ``foreign`` marks others' records."""

    me = 7

    def __init__(self, **kwargs) -> None:
        super().__init__(**kwargs)
        self.plates: list = []
        self.screens: list = []
        self.materials: list = []
        self.cells: list = []
        self.devices: list = []
        self.vessels: list = []
        self.templates = [{"id": str(uuid.UUID(int=1)), "name": "Schlenk 50",
                           "volume_amount": 50, "volume_unit": "ml"}]
        self.proteins: list = []
        self.protein_samples: list = []
        self.generics: list = []
        self.klasses = [copy.deepcopy(KLASS)]
        self.links: list = []                    # (generic id, sample id)
        self.uniprot = {"P69905": "Hemoglobin subunit alpha"}

    # -- shared -----------------------------------------------------------

    def new(self, rows: list, **row) -> dict:
        self.next_id += 1
        out = {"id": self.next_id, "container": self._root(), **row}
        rows.append(out)
        return out

    def is_own(self, collection) -> bool:
        return any(str(c["id"]) == str(collection) for c in self.own)

    def _writable(self, collection_id) -> bool:
        return self.is_own(collection_id) or any(
            str(c["id"]) == str(collection_id)
            and c.get("permission_level", 0) >= 2 for c in self.shared)

    def _list(self, key: str, rows: list, query: dict) -> tuple:
        wanted = query.get("collection_id", [None])[0]
        rows = [r for r in rows if (
            str(r.get("collection_id")) == wanted if wanted
            else self.is_own(r.get("collection_id")))]
        per = int(query.get("per_page", ["5"])[0])
        pages = max(1, -(-len(rows) // per))
        page = int(query.get("page", ["1"])[0])
        page = page if page <= pages else 1       # reset_pagination_page
        status, headers, body = self._json(
            200, {key: rows[(page - 1) * per:page * per]})
        return status, {**headers, "x-total": str(len(rows))}, body

    @staticmethod
    def _missing(sent: dict, *needed: str) -> str:
        return ", ".join(f"{k} is missing" for k in needed if k not in sent)

    @staticmethod
    def _labels(row: dict, sent: dict) -> None:
        """``update_element_labels``: missing labels are removed."""
        row["user_labels"] = sent.get("user_labels") or []

    def _everyday(self, method, path, sent, query, upload):
        parts = path.split("/")[3:]
        served = {"wellplates": self._wellplates, "screens": self._screens,
                  "cell_lines": self._cell_lines,
                  "device_descriptions": self._devices,
                  "vessels": self._vessels,
                  "sequence_based_macromolecules": self._proteins,
                  "sequence_based_macromolecule_samples":
                      self._protein_samples,
                  "generic_elements": self._generics}.get(parts[0])
        if served:
            return served(method, parts[1:], sent, query) \
                or self._json(404, {"error": "404 Not Found"})
        return super()._everyday(method, path, sent, query, upload)

    @staticmethod
    def _by_id(rows: list, wanted) -> dict | None:
        return next((r for r in rows if str(r["id"]) == str(wanted)), None)

    def _remove(self, rows: list, wanted) -> tuple:
        row = self._by_id(rows, wanted)
        rows.remove(row)
        return self._json(200, {"id": row["id"]})

    # -- wellplates: wellplate_api.rb, usecases/wellplates/* ---------------

    def _wellplates(self, method, rest, sent, query):
        if method == "GET" and not rest:
            return self._list("wellplates", self.plates, query)
        if method == "POST" and not rest:
            missing = self._missing(sent, "name", "wells", "collection_id",
                                    "container")
            if missing:
                return self._json(400, {"error": missing})
            if not self._writable(sent["collection_id"]):
                return self._json(404, {"error": "404 Not Found"})
            row = self.new(
                self.plates, type="wellplate", is_restricted=False,
                can_update=True, name=sent["name"], short_label="WP1",
                description=sent.get("description"),
                collection_id=sent["collection_id"],
                width=sent.get("width", 12), height=sent.get("height", 8),
                readout_titles=sent.get("readout_titles", ["Readout"]),
                wells=[])
            self._labels(row, sent)
            self._wells(row, sent["wells"])
            return self._json(201, {"wellplate": row})
        row = self._by_id(self.plates, rest[-1])
        if row is None:
            return self._json(404, {"error": "404 Not Found"})
        if method == "GET":
            return self._json(200, {"wellplate": row, "attachments": []})
        if method == "DELETE":
            return self._remove(self.plates, rest[-1])
        if rest[0] == "resize":
            size = sent["width"], sent["height"]
            outside = [w for w in row["wells"] if w["position"]["x"] > size[0]
                       or w["position"]["y"] > size[1]]
            if any(w["sample"] for w in outside):
                return self._json(422, {"error": "occupied wells"})
            row["wells"] = [w for w in row["wells"] if w not in outside]
            row["width"], row["height"] = size
            return self._json(200, {"wellplate": row, "attachments": []})
        if "container" not in sent:
            return self._json(400, {"error": "container is missing"})
        if sent.get("wells") is None:
            return self._json(500, {"error": "undefined method 'each' for nil"})
        for key in ("name", "description", "readout_titles"):
            if key in sent:
                row[key] = sent[key]
        self._wells(row, sent["wells"])
        self._labels(row, sent)
        return self._json(200, {"wellplate": row, "attachments": []})

    def _wells(self, row: dict, given: list) -> None:
        """``WellplateUpdater#update_wells``."""
        before = {w["sample"]["id"] for w in row["wells"] if w["sample"]}
        named = set()
        for well in given:
            sample = well.get("sample")
            wanted = sample.get("id") if sample else None
            if sample:
                if sample.get("is_new") and sample.get("parent_id"):
                    parent = self._by_id(self.samples, sample["parent_id"])
                    self.next_id += 1
                    child = {**copy.deepcopy(parent), "id": self.next_id,
                             "ancestor_ids": [*parent.get("ancestor_ids", []),
                                              parent["id"]],
                             "short_label": parent["short_label"] + "-1",
                             "collection_id": row["collection_id"],
                             "container": self._root()}
                    self.samples.append(child)
                    wanted = child["id"]
                named.add(wanted)
                if float(sample.get("molarity_value") or 0) > 0:
                    self._by_id(self.samples, wanted).update(
                        molarity_value=sample["molarity_value"], density=0)
            values = {k: well.get(k) for k in ("readouts", "additive",
                                               "label")}
            values["position"] = well.get("position")
            values["sample"] = self._by_id(self.samples, wanted) \
                if wanted else None
            values = {k: v for k, v in values.items() if v is not None}
            colour = well.get("color_code") or None
            if colour and not COLOUR.fullmatch(colour):
                continue                         # the save fails, no error
            values["color_code"] = colour
            if well.get("is_new"):
                self.next_id += 1
                row["wells"].append({
                    "id": self.next_id, "type": "well", "sample": None,
                    "is_restricted": False, "additive": None,
                    "readouts": [{"unit": "", "value": ""}],
                    "label": "Molecular structure", **values})
            else:
                there = self._by_id(row["wells"], well["id"])
                if there:
                    there.update(values)
        gone = before - named
        self.samples[:] = [s for s in self.samples if s["id"] not in gone]
        for well in row["wells"]:
            if well["sample"] and well["sample"]["id"] in gone:
                well["sample"] = None

    # -- screens: screen_api.rb --------------------------------------------

    def _screens(self, method, rest, sent, query):
        if method == "GET" and not rest:
            return self._list("screens", self.screens, query)
        if method == "GET":
            row = self._by_id(self.screens, rest[0])
            return row and self._json(200, {"screen": row})
        missing = self._missing(sent, "wellplate_ids", "research_plan_ids",
                                "container",
                                *(("name",) if method == "POST" else ()))
        if missing:
            return self._json(400, {"error": missing})
        texts = {k: sent[k] for k in (
            "name", "collaborator", "requirements", "conditions", "result",
            "description", "component_graph_data") if k in sent}
        if method == "POST":
            row = self.new(self.screens, type="screen", is_restricted=False,
                           can_update=True, wellplates=[], research_plans=[],
                           collection_id=sent.get("collection_id"),
                           component_graph_data=None)
        else:
            row = self._by_id(self.screens, rest[0])
        row.update(texts)
        for key, rows in (("wellplate", self.plates),
                          ("research_plan", self.research_plans)):
            # An id that is not there is skipped without a word.
            row[f"{key}s"] = [r for r in rows if r["id"] in sent[f"{key}_ids"]]
        self._labels(row, sent)
        return self._json(200, {"screen": row})

    # -- cell lines: cell_line_api.rb, usecases/cell_lines/* ----------------

    def _cell_lines(self, method, rest, sent, query):
        if method == "GET":
            if not rest:
                return self._list("cell_lines", self.cells, query)
            if rest == ["names", "all"]:
                return self._json(200, [{k: m[k] for k in (
                    "name", "source", "id")} for m in self.materials])
            row = self._by_id(self.cells, rest[0])
            return row and self._json(200, row)
        for key in ("amount", "passage"):
            if not isinstance(sent.get(key), int) or sent[key] < 0:
                return self._json(500, {"error": f"{key} not valid"})
        for key in ("unit", "source", "material_names"):
            if not sent.get(key):
                return self._json(500, {"error": f"{key} not valid"})
        who = {"name": sent["material_names"], "source": sent["source"]}
        material = next((m for m in self.materials
                         if all(m[k] == v for k, v in who.items())), None)
        record = {column: sent.get(key) for column, key in MATERIAL.items()}
        fresh = material is None
        if fresh:
            self.next_id += 1
            material = {"id": self.next_id, **who, **record,
                        "created_by": self.me if method == "POST" else None}
            self.materials.append(material)
        if method == "POST":
            if not self._writable(sent.get("collection_id")):
                return self._json(403, {"error": "403 Forbidden"})
            row = self.new(self.cells, type="cell_line", can_copy=False,
                           short_label=sent.get("short_label"),
                           collection_id=sent["collection_id"])
        else:
            # Only read? is asked, so a read-only share may write here.
            row = self._by_id(self.cells, sent["cell_line_sample_id"])
            if material["created_by"] in (None, self.me):
                material.update(record)
        row["cellline_material"] = material
        for key in ("amount", "passage", "contamination", "name", "unit",
                    "description"):
            row[key] = sent.get(key)
        return self._json(200, row)

    # -- devices: device_description_api.rb ---------------------------------

    def _devices(self, method, rest, sent, query):
        if method == "GET" and not rest:
            return self._list("device_descriptions", self.devices, query)
        if method == "DELETE":
            return self._remove(self.devices, rest[0])
        if method == "GET":
            row = self._by_id(self.devices, rest[0])
            return row and self._json(200, {"device_description": row})
        if sent.get("name") == "refused by a validation":
            return self._json(200, {"errors": [{"name": "is refused"}]})
        values = copy.deepcopy(sent)
        for key, allowed in DEVICE_LISTS.items():
            for entry in values.get(key) or []:
                for extra in set(entry) - allowed:
                    del entry[extra]              # undeclared keys are dropped
        values.pop("container", None)
        if method == "POST":
            if not self._writable(sent.get("collection_id")):
                return self._json(404, {"error": "404 Not Found"})
            row = self.new(self.devices, type="device_description",
                           short_label="Dev1")
        else:
            row = self._by_id(self.devices, rest[0])
        row.update(values)
        return self._json(200, {"device_description": row})

    # -- vessels: vessel_api.rb ---------------------------------------------

    def _vessels(self, method, rest, sent, query):
        if method == "GET":
            if not rest:
                return self._list("vessels", self.vessels, query)
            if rest == ["names", "all"]:
                return self._json(200, self.templates)
            row = self._by_id(self.vessels, rest[0])
            return row and self._json(200, row)
        if method == "DELETE":
            return self._remove(self.vessels, rest[0])
        keys = ("name", "description", "qr_code", "weight_amount",
                "weight_unit")
        values = {k: sent[k] for k in keys if sent.get(k) is not None}
        if rest == ["instances", "create"]:
            template = self._by_id(self.templates, sent["vessel_template_id"])
            if not self._writable(sent.get("collection_id")):
                return self._json(403, {"error": "403 Forbidden"})
            self.next_id += 1
            row = {"id": str(uuid.UUID(int=self.next_id)), "bar_code": None,
                   "qr_code": None, "short_label": sent.get("short_label")
                   or "AB-V1", "vessel_template": template,
                   "collection_id": sent["collection_id"], **values}
            self.vessels.append(row)
        else:                                     # no permission is checked
            row = self._by_id(self.vessels, rest[0])
            row.update(values)
        return self._json(200, row)

    # -- proteins: sequence_based_macromolecule(_sample)_api.rb --------------

    def _proteins(self, method, rest, sent, query):
        if rest:
            row = self._by_id(self.proteins, rest[0])
            return row and self._json(
                200, {"sequence_based_macromolecule": row})
        term = query["search_term"][0]
        found = [{"id": p["id"], "full_name": p["full_name"],
                  "primary_accession": p["primary_accession"],
                  "available_sources": ["eln"]} for p in self.proteins
                 if p["primary_accession"] == term]
        found += [{"id": None, "full_name": name, "primary_accession": code,
                   "available_sources": ["uniprot"]}
                  for code, name in self.uniprot.items() if code == term]
        return self._json(200, {"search_results": found})

    def _protein_samples(self, method, rest, sent, query):
        if method == "GET" and not rest:
            return self._list("sequence_based_macromolecule_samples",
                              self.protein_samples, query)
        if method == "DELETE":
            return self._remove(self.protein_samples, rest[0])
        root = "sequence_based_macromolecule_sample"
        if method == "GET":
            row = self._by_id(self.protein_samples, rest[0])
            return row and self._json(200, {root: row})
        # declared(params): what is not sent is nil or its default.
        values = {k: sent.get(k, default) if k in sent else default
                  for k, (_, default) in PROTEIN.items()}
        for key, (allowed, _) in PROTEIN.items():
            if allowed and values[key] not in (*allowed, None):
                return self._json(422, [{"parameters": [key]}])
            if key.endswith("_unit") and values[key] is None:
                return self._json(422, [{"parameters": [key]}])
        given = sent["sequence_based_macromolecule_attributes"]
        code = given["primary_accession"]
        protein = next((p for p in self.proteins
                        if p["primary_accession"] == code), None)
        if protein is None:
            self.next_id += 1
            protein = {"id": self.next_id, "full_name": self.uniprot[code]}
            self.proteins.append(protein)
        protein.update({k: given.get(k) for k in (
            "sbmm_type", "sbmm_subtype", "uniprot_derivation",
            "other_identifier", "primary_accession")})
        if method == "POST":
            place = sent.get("collection_id")
            # A collection it may not write to is dropped without an error.
            row = self.new(self.protein_samples, type=root, can_update=True,
                           short_label="SBMM1", collection_id=place
                           if self._writable(place) else None)
        else:
            row = self._by_id(self.protein_samples, rest[0])
        row.update(values, sequence_based_macromolecule=protein)
        return self._json(200, {root: row})

    # -- generic elements: labimotion ----------------------------------------

    def _generics(self, method, rest, sent, query):
        if method == "GET":
            if not rest:
                return self._list("generic_elements", self.generics, query)
            if rest == ["klasses"]:
                return self._json(200, {"klass": [
                    {k: v for k, v in c.items() if k != "properties_release"}
                    for c in self.klasses]})
            if rest == ["klass"]:
                return self._json(200, {"klass": next(
                    (c for c in self.klasses
                     if c["name"] == query["name"][0]), None)})
            row = self._by_id(self.generics, rest[0])
            return row and self._json(200, {"element": row,
                                            "attachments": []})
        missing = self._missing(sent, "container", "properties", *(
            ("name", "element_klass") if method == "POST" else ()))
        if missing:
            return self._json(400, {"error": missing})
        form = {k: v for k, v in copy.deepcopy(sent["properties"]).items()
                if k not in ("flow", "flowObject", "select_options")}
        form.update(klass="Element", uuid=str(uuid.uuid4()),
                    pkg={"eln": "fake"})
        if method == "POST":
            if not self.is_own(sent.get("collection_id")):
                return self._json(404, {"error": "404 Not Found"})
            klass = self._by_id(self.klasses, sent["element_klass"]["id"])
            row = self.new(self.generics, type=klass["name"], can_update=True,
                           is_restricted=False, short_label="MOF1",
                           klass_uuid=sent["element_klass"]["uuid"],
                           collection_id=sent["collection_id"],
                           properties_release=sent.get("properties_release"))
        else:
            row = self._by_id(self.generics, rest[0])
        if sent.get("name"):
            row["name"] = sent["name"]
        row["properties"] = form
        self._labels(row, sent)
        linked = {f["value"]["el_id"] for layer in form["layers"].values()
                  for f in layer["fields"] if f["type"] == "drag_sample"
                  and isinstance(f.get("value"), dict)}
        self.links = [x for x in self.links if x[0] != row["id"]] + [
            (row["id"], s) for s in linked]
        return self._json(200, {"element": row, "attachments": []})


def register(monkeypatch) -> None:
    """Put the routes and shapes where the wiring will put them."""
    from delfin.lab import eln_api, eln_element_io, eln_probe, eln_routes

    known = {(r.verb, r.path) for r in eln_routes.ELN_ROUTES}
    monkeypatch.setattr(eln_routes, "ELN_ROUTES", eln_routes.ELN_ROUTES + tuple(
        r for r in eln_element_io.ROUTES if (r.verb, r.path) not in known))
    for shape, (verb, path, what) in eln_element_io.SHAPES.items():
        monkeypatch.setitem(eln_api.UNVERIFIED, shape, what)
        monkeypatch.setitem(eln_probe.SHAPE_ROUTES, shape, (verb, path))


def seed_element_captures(client, directory) -> dict:
    """Run the module's own probe against the fake, as an operator would."""
    from datetime import datetime, timezone
    from pathlib import Path

    from delfin.lab import eln_elements_probe, eln_probe

    Path(directory).mkdir(parents=True, exist_ok=True)
    run = eln_probe._Run(client, directory, allow_writes=True, confirm=None,
                         now=datetime(2026, 12, 22, tzinfo=timezone.utc))
    # `_Run.call` asks for a person's own terminal; the fake is the server.
    client.send_as_person = lambda method, path, body=None, **_: \
        client._transfer(method, path, query=None, body=body)
    out = eln_elements_probe.probe(
        client, {"id": 3, "label": "delfin-probe-2026-12-22"}, 11,
        lambda step: run.call(step.method, step.path, body=step.body,
                              shape=step.shape, as_person=True))
    return out
