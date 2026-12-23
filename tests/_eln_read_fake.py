"""The reading routes of a Chemotion ELN, in process, on top of ``FakeELN``.

Transcribed from ComPlat/chemotion_ELN at 20e13f1 (2026-12-21), NOT recorded
from a running server: ``search_api.rb``, ``usecases/search/*.rb``,
``report_api.rb``, ``attachment_api.rb``, ``inbox_api.rb``,
``literature_api.rb``, ``comment_api.rb`` and the entities beside them. What a
test proves with it is that the request fits that source and the answer is
read as that source writes it.

It refuses what Grape would refuse (a value outside ``values:``, a missing
``requires``) and what would be an SQL error there (a text operator on a
number column), so a wrong request fails here and not only on a server.
"""

from __future__ import annotations

import copy
import json
from urllib.parse import parse_qs, urlsplit

import pytest

from _eln_fake import FakeELN

MATCHES = ("=", "LIKE", "ILIKE", "NOT LIKE", "NOT ILIKE", ">", "<", ">=",
           "<=", "@>", "<@")
TABLES = ("samples", "reactions", "wellplates", "screens", "research_plans",
          "elements", "segments", "literatures", "device_descriptions",
          "cell_lines", "sequence_based_macromolecule_samples")
KINDS = ("All", "Samples", "Reactions", "Wellplates", "Screens", "all",
         "samples", "reactions", "wellplates", "screens", "elements",
         "cell_lines", "sequence_based_macromolecule_samples",
         "device_descriptions", "by_ids", "advanced", "structure")
#: API::WL_TABLES (api.rb), the types this fake answers for.
COLUMNS = {
    "samples": "name short_label external_label xref content is_top_secret "
               "decoupled stereo boiling_point melting_point density "
               "molarity_value target_amount_value description location "
               "purity solvent inventory_sample sum_formula molecular_mass "
               "dry_solvent",
    "reactions": "name short_label status conditions rxno content temperature "
                 "duration role reaction_type purification tlc_solvents "
                 "tlc_description rf_value dangerous_products "
                 "plain_text_description plain_text_observation",
    "wellplates": "name short_label readout_titles content "
                  "plain_text_description",
    "screens": "name collaborator requirements conditions result content "
               "plain_text_description",
    "research_plans": "name body content",
}
NUMBERS = ("density", "purity", "target_amount_value", "temperature",
           "duration")


@pytest.fixture(name="eln")
def eln_fixture(monkeypatch):
    """``(client, fake)`` with this change's rows in the route table."""
    from delfin.lab import eln_api, eln_files, eln_routes, eln_search

    rows = list(eln_routes.ELN_ROUTES)
    have = {(r.verb, r.path) for r in rows}
    for row in (*eln_search.ROUTES, *eln_files.ROUTES,
                *eln_files.WRITE_ROUTES):
        if (row.verb, row.path) not in have:
            rows.append(row)
    monkeypatch.setattr(eln_routes, "ELN_ROUTES", tuple(rows))
    fake = ReadELN()
    return eln_api.Client("http://127.0.0.1:8080", lambda name: fake.token,
                          transport=fake.send), fake


class ReadELN(FakeELN):
    def __init__(self, **kwargs) -> None:
        super().__init__(**kwargs)
        self.blobs: dict = {}
        self.direct: dict = {}          # (element, id) -> attachments
        self.unlinked: list = []
        self.boxes: list = []
        self.has_inbox = True
        self.comments: list = []
        self.literature: list = []
        self.export = b"PK\x03\x04 table"
        self.search_error = ""

    # -- building ---------------------------------------------------------

    def molecule(self, sid: int, name: str, smiles: str, collection: int = 3):
        from rdkit import Chem
        mol = Chem.MolFromSmiles(smiles)
        return self.sample_with_structure(
            sid, name, collection, Chem.MolToInchiKey(mol),
            Chem.MolToSmiles(mol))

    def store(self, number: int, name: str, data: bytes, size=None) -> dict:
        """One attachment as ``AttachmentEntity`` shows it."""
        self.blobs[number] = data
        return {"id": number, "filename": name, "identifier": f"uuid-{number}",
                "content_type": "application/octet-stream",
                "filesize": len(data) if size is None else size,
                "created_at": "20.12.2026, 10:00:00 +0000"}

    def analysis(self, sid: int, files: list, *, dataset: int = 700,
                 kind: str = "1H NMR", text: str = "7.2 ppm") -> None:
        row = next(s for s in self.samples if s["id"] == sid)
        row["container"]["children"] = [{
            "id": 600, "container_type": "analyses", "name": None,
            "children": [{
                "id": 650, "container_type": "analysis", "name": "NMR",
                "extended_metadata": {
                    "kind": kind, "status": "Confirmed",
                    "content": {"ops": [{"insert": text}]}},
                "children": [{
                    "id": dataset, "container_type": "dataset",
                    "name": "raw", "description": "",
                    "extended_metadata": {"instrument": "AV 400"},
                    "attachments": files}]}]}]

    # -- answering --------------------------------------------------------

    def send(self, method, url, body, headers, timeout, **more) -> tuple:
        parts = urlsplit(url)
        path = parts.path
        query = {k: v[0] for k, v in parse_qs(parts.query).items()}
        reader = self._reader(method, path)
        if reader is None:
            return super().send(method, url, body, headers, timeout)
        payload = json.loads(body) if body else {}
        self.calls.append({"method": method, "path": path, "query": query,
                           "body": payload, "url": url,
                           "auth": headers.get("Authorization", "")})
        if self.refuse_with is not None:
            return self._json(self.refuse_with["status"],
                              {"error": self.refuse_with["error"]})
        if not headers.get("Authorization", "").startswith(
                "Bearer chemtoken"):
            return self._json(401, {"error": "401 Unauthorized"})
        return reader(path, query, payload)

    def _reader(self, method: str, path: str):
        tail = path[len("/api/v1/"):]
        exact = {
            ("POST", "search/all"): self._all,
            ("POST", "search/samples"): self._samples,
            ("POST", "search/structure"): self._structure,
            ("POST", "search/advanced"): self._advanced,
            ("GET", "samples"): self._page_of, ("GET", "reactions"): self._page_of,
            ("GET", "comments"): self._get_comments,
            ("GET", "literatures"): self._get_literature,
            ("GET", "literatures/collection"): self._collection_literature,
            ("GET", "inbox"): self._get_inbox,
            ("GET", "inbox/unlinked_attachments"): self._get_unlinked,
            ("GET", "archives/all"): self._archives,
            ("POST", "reports"): self._make_report,
            ("GET", "reports/docx"): lambda *a: self._bytes(self.export),
            ("POST", "reports/export_samples_from_selections"): self._export,
            ("POST", "reports/export_reactions_from_selections"):
                self._export,
        }.get((method, tail))
        if exact is not None or method != "GET":
            return exact
        head, _, number = tail.rpartition("/")
        if not number.isdigit():
            return None
        if head == "attachments":
            return lambda *a: (
                self._bytes(self.blobs[int(number)])
                if int(number) in self.blobs
                else self._json(404, {"error": "Could not find attachment"}))
        if head == "inbox/containers":
            return lambda *a: self._box(int(number))
        if (head, int(number)) in self.direct:
            return lambda *a: self._json(200, {
                head[:-1]: {"id": int(number), "name": "plan",
                            "container": {"container_type": "root",
                                          "children": []}},
                "attachments": self.direct[head, int(number)]})
        return None

    @staticmethod
    def _bytes(data: bytes) -> tuple:
        return (200 if data else 204,
                {"content-type": "application/octet-stream"}, data)

    # -- searches ---------------------------------------------------------

    def _checked(self, body: dict) -> str:
        """What ``params :search_params`` refuses."""
        sel = body.get("selection")
        if not isinstance(sel, dict):
            return "selection is missing"
        # ``type: String``: Grape turns a JSON number into one.
        if not isinstance(body.get("collection_id"), (str, int)):
            return "collection_id is missing"
        if sel.get("elementType") not in KINDS:
            return "selection[elementType] does not have a valid value"
        if sel.get("search_type") not in (None, "similar", "sub"):
            return "selection[search_type] does not have a valid value"
        dates = sel.get("list_filter_params") or {}
        for key in ("from_date", "to_date"):
            if key in dates and not isinstance(dates[key], int):
                return f"{key} is invalid"
        for one in sel.get("advanced_params") or []:
            if one.get("link", "") not in ("", "AND", "OR"):
                return "link does not have a valid value"
            if one.get("match", "LIKE") not in MATCHES:
                return "match does not have a valid value"
            if one.get("table") not in TABLES:
                return "table does not have a valid value"
            if not isinstance(one.get("field"), dict):
                return "field is missing"
            if not isinstance(one.get("value"), str):
                return "value is missing"
        return ""

    def _mine(self, rows: list, body: dict) -> list:
        wanted = str(body["collection_id"])
        return [r for r in rows if self._is_all(wanted)
                or str(r["collection_id"]) == wanted]

    def _blocks(self, body: dict, samples: list, reactions: list) -> tuple:
        page, per = body["page"], body["per_page"]

        def block(rows: list) -> dict:
            part = rows[(page - 1) * per:page * per]
            shown = []
            for row in part:
                row = {k: v for k, v in copy.deepcopy(row).items()
                       if k != "container"}
                if row["id"] in self.molecule_withheld:
                    row["molecule"] = {"molecular_weight": 1.0}
                shown.append({**row, "molfile": "x" * 5000})
            return {"elements": shown, "ids": [r["id"] for r in rows],
                    "page": page, "perPage": per,
                    "pages": -(-len(rows) // per),
                    "totalElements": len(rows), "error": self.search_error}

        return self._json(201, {
            "samples": block(samples), "reactions": block(reactions),
            "wellplates": block([]), "screens": block([]),
            "research_plans": block([])})

    def _related(self, samples: list) -> list:
        ids = {s["id"] for s in samples}
        return [r for r in self.reactions
                if ids & {m["id"] for m in r["products"]}]

    def _structure(self, _path, _query, body) -> tuple:
        from rdkit import Chem, DataStructs
        why = self._checked(body)
        if why:
            return self._json(400, {"error": why})
        sel = body["selection"]
        drawn = Chem.MolFromMolBlock(sel["molfile"])
        if drawn is None:
            return self._json(500, {"error": "no structure"})
        found = []
        for row in self._mine(self.samples, body):
            mol = Chem.MolFromSmiles(row["molecule"].get("cano_smiles") or "")
            if mol is None or not mol.GetNumAtoms():
                continue
            if sel.get("search_type") == "similar":
                hit = DataStructs.TanimotoSimilarity(
                    Chem.RDKFingerprint(mol), Chem.RDKFingerprint(drawn)
                ) >= sel["tanimoto_threshold"]
            else:
                hit = mol.HasSubstructMatch(drawn)
            if hit:
                found.append(row)
        return self._blocks(body, found, self._related(found))

    def _all(self, _path, _query, body) -> tuple:
        why = self._checked(body)
        if why:
            return self._json(400, {"error": why})
        sel = body["selection"]
        text = str(sel.get("name") or "").lower()
        if not text:
            return self._json(201, None)
        how = sel["search_by_method"]
        samples = [s for s in self._mine(self.samples, body)
                   if how in ("substring", "sample_name")
                   and text in s["name"].lower()]
        reactions = [r for r in self._mine(self.reactions, body)
                     if how in ("substring", "reaction_name")
                     and text in r["name"].lower()]
        return self._blocks(body, samples, reactions)

    def _samples(self, _path, _query, body) -> tuple:
        why = self._checked(body)
        if why:
            return self._json(400, {"error": why})
        sel = body["selection"]
        if sel.get("search_by_method") != "inchikey":
            return self._search("samples", body)
        first = sel["name"].split("-")[0]
        found = [s for s in self._mine(self.samples, body)
                 if s["molecule"]["inchikey"].split("-")[0] == first]
        return self._blocks(body, found, [])

    def _advanced(self, _path, _query, body) -> tuple:
        why = self._checked(body)
        if why:
            return self._json(400, {"error": why})
        params = body["selection"]["advanced_params"]
        for one in params:
            column = one["field"]["column"]
            table = one["field"].get("table") or one["table"]
            if table == one["table"] \
                    and column not in COLUMNS[table].split():
                self.search_error = f"Your search for {column} is not allowed"
            text = one["match"] in ("LIKE", "ILIKE", "NOT LIKE", "NOT ILIKE")
            if column in NUMBERS and text:
                return self._json(500, {"error": "operator does not exist"})
        first = params[0]
        rows = [r for r in self._mine(getattr(self, first["table"], []), body)
                if first["value"].lower() in str(
                    r.get(first["field"]["column"]) or "").lower()]
        if self.search_error:
            rows = []
        return self._blocks(body,
                            rows if first["table"] == "samples" else [],
                            rows if first["table"] == "reactions" else [])

    def _page_of(self, path, query, _body) -> tuple:
        element = path.rsplit("/", 1)[-1]
        rows = self._mine(getattr(self, element), query)
        page, per = int(query["page"]), int(query["per_page"])
        status, headers, raw = self._json(200, {
            element: rows[(page - 1) * per:page * per]})
        return status, {**headers, "x-total": str(len(rows)),
                        "x-total-pages": str(-(-len(rows) // per))}, raw

    # -- the rest ---------------------------------------------------------

    def _get_comments(self, _path, query, _body) -> tuple:
        return self._json(200, {"comments": [
            c for c in self.comments
            if str(c["commentable_id"]) == query["commentable_id"]
            and c["commentable_type"] == query["commentable_type"]]})

    def _get_literature(self, _path, query, _body) -> tuple:
        if query["element_type"] not in ("sample", "reaction",
                                         "research_plan"):
            return self._json(400, {"error": "element_type"})
        return self._json(200, {"literatures": self.literature})

    def _collection_literature(self, _path, query, _body) -> tuple:
        return self._json(200, {"collectionRefs": [], "reactionRefs": [],
                                "researchPlanRefs": [],
                                "sampleRefs": self.literature})

    def _bare_record(self, entry: dict) -> dict:
        """The inbox shows the bare record: the size sits in the store data."""
        return {"id": entry["id"], "filename": entry["filename"],
                "filesize": None, "key": "secret-storage-key",
                "attachment_data": {"id": "store/path", "metadata": {
                    "size": entry["filesize"],
                    "mime_type": entry["content_type"]}}}

    def _get_unlinked(self, *_a) -> tuple:
        if not self.has_inbox:           # descendant_ids on nil
            return self._json(500, {"error": "undefined method"})
        return self._json(200, {"inbox": {
            "unlinked_attachments": [self._bare_record(a)
                                     for a in self.unlinked],
            "inbox_count": sum(len(b["files"]) for b in self.boxes)}})

    def _get_inbox(self, *_a) -> tuple:
        self.has_inbox = True            # Container.create ... unless
        return self._json(200, {"inbox": {
            "children": [{"inbox": {"id": b["id"], "name": b["name"],
                                    "children_count": 1}}
                         for b in self.boxes],
            "count": len(self.boxes), "unlinked_attachments": []}})

    def _box(self, number: int) -> tuple:
        box = next(b for b in self.boxes if b["id"] == number)
        return self._json(200, {"inbox": {
            "id": number, "name": box["name"], "children_count": 1,
            "children": [{"id": 1, "name": "run 1", "children": [],
                          "attachments": [self._bare_record(a)
                                          for a in box["files"]]}]}})

    def _archives(self, *_a) -> tuple:
        return self._json(200, {"archives": [
            {"id": 5, "file_name": "ELN_Report", "report_type": "standard",
             "downloadable": True, "objects": [{"id": 1, "type": "sample"}],
             "configs": {"Page Break": True}}]})

    def _make_report(self, _path, _query, body) -> tuple:
        """``post :reports``: its ``requires``, and the report as answer."""
        for name in ("objTags", "splSettings", "rxnSettings", "siRxnSettings",
                     "configs", "molSerials", "prdAtts"):
            if not isinstance(body.get(name), list):
                return self._json(400, {"error": f"{name} is missing"})
        if body.get("imgFormat") not in ("png", "eps", "emf") \
                or not isinstance(body.get("templateId"), str):
            return self._json(400, {"error": "imgFormat or templateId"})
        return self._json(201, {"report": {
            "id": 6, "file_name": body.get("fileName"),
            "objects": body["objTags"], "downloadable": False}})

    def _export(self, path, _query, body) -> tuple:
        """``params :export_params``: all three selections are required."""
        state = body.get("uiState") or {}
        for name in ("sample", "reaction", "wellplate"):
            if set(state.get(name) or {}) != {"checkedIds", "uncheckedIds",
                                              "checkedAll"}:
                return self._json(400, {"error": f"uiState[{name}]"})
        if not isinstance(state.get("currentCollection"), int) \
                or not isinstance(body.get("exportType"), int) \
                or not isinstance(body.get("columns"), dict):
            return self._json(400, {"error": "is missing"})
        return self._bytes(self.export)
