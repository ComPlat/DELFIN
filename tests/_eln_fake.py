"""A fake Chemotion ELN server, in process, answering the real shapes.

Where the shapes come from. NOT from a running server: every body below is
transcribed from the API's own source at ``ComPlat/chemotion_ELN@main``,
read on 2026-11-24, and each is annotated with the file it came from. A
shape invented here would make the client pass a test and fail on the real
thing, which is the defect this file exists to prevent.

The routes it serves, and the source of each answer:

=======================================  ===================================
``POST /api/v1/search/<plural>``         ``search_api.rb``:
                                         ``{<plural>: [...],
                                         total_elements: N}``, honouring
                                         ``page``/``per_page``
``GET /api/v1/collections``              ``collection_api.rb``:
                                         ``{own: [...], shared_with_me:
                                         [...]}``
``GET /api/v1/samples/<id>``              ``sample_api.rb`` +
                                         ``entities/sample_entity.rb``:
                                         ``{sample: {...}}`` with
                                         ``container.children`` holding the
                                         analyses (``container_entity.rb``)
``GET /api/v1/reactions/<id>``            ``reaction_api.rb`` +
                                         ``entities/reaction_entity.rb``:
                                         ``{reaction: {...}}``
``POST /api/v1/reactions``               ``reaction_api.rb``: creates under
                                         ``collection_id`` and answers
                                         ``{reaction: {...}}``
``POST /api/v1/samples``                 ``sample_api.rb``: answers
                                         ``{sample: {...}}``
``POST /api/v1/collections``             ``collection_api.rb``: ``post '/'``
                                         (``parent_id`` + ``label``) answers
                                         ``{collection: {...}}``
``DELETE /api/v1/samples/<id>``          ``sample_api.rb``'s ``delete``
``DELETE /api/v1/reactions/<id>``        ``reaction_api.rb``'s ``delete``
``DELETE /api/v1/collections/<id>``      ``collection_api.rb``'s
                                         ``delete '/:id'``
``POST /api/v1/authentication/token``    ``authentication_api.rb``:
                                         ``{token: "chemtoken_..."}``
=======================================  ===================================

Errors are the server's own forms: ``{"error": "403 Forbidden"}`` with
status 403 (the ``error!('403 Forbidden', 403)`` calls throughout
``sample_api.rb``), ``401 Unauthorized`` for a missing or wrong bearer
token (``api.rb``'s ``detect_current_user_from_api_token`` only accepts a
token that starts with ``chemtoken``).

What it is NOT. It is not a Chemotion instance and it does not claim to be:
``SHAPES_FROM`` states exactly which source file each answer comes from, and
:data:`NOT_MODELLED` lists what this fake does not reproduce (permission
detail levels, the paranoid-delete semantics, the analysis `dataset`
attachment wiring). A test that needs one of those is a test of the real
stack, not of this client.

The transport is a FUNCTION, not a socket: ``send(method, url, body,
headers, timeout) -> (status, headers, bytes)``, the contract
``delfin.lab.eln_api._urlopen_send`` implements. The tests inject
``FakeELN().send``; nothing here binds a port, so the suite cannot be
blocked by a firewall and cannot be aimed at anything real.
"""

from __future__ import annotations

import json
from urllib.parse import parse_qs, urlsplit

#: Which source file each served shape was transcribed from.
SHAPES_FROM = {
    "search": "app/api/chemotion/search_api.rb @main 2026-11-24",
    "collections": "app/api/chemotion/collection_api.rb @main 2026-11-24",
    "samples": "app/api/chemotion/sample_api.rb + app/api/entities/"
               "sample_entity.rb @main 2026-11-24",
    "reactions": "app/api/chemotion/reaction_api.rb + app/api/entities/"
                 "reaction_entity.rb @main 2026-11-24",
    "container": "app/api/entities/container_entity.rb @main 2026-11-24",
    "token": "app/api/chemotion/authentication_api.rb @main 2026-11-24",
    "auth": "app/api/api.rb detect_current_user_from_api_token @main "
            "2026-11-24",
}

#: What this fake deliberately does not reproduce. A client behaviour that
#: depends on one of these is verified against a real instance, not here.
NOT_MODELLED = (
    "collection share detail levels (an element below the detail level is "
    "served anonymised -- ElementDetailLevelCalculator)",
    "acts_as_paranoid: a delete is not undone by this fake because it serves "
    "no delete at all",
    "the analysis `dataset` container's attachment wiring",
    "reaction materials resolution (Usecases::Reactions::UpdateMaterials): "
    "the fake stores what was posted",
)

#: The bearer prefix ``api.rb`` requires (``current_token.start_with?
#: ('chemtoken')``).
TOKEN_PREFIX = "chemtoken"

#: What the fake names as its own version. A real instance states one in the
#: ``Server`` header, and a capture records it beside the shape -- so the
#: tests need a value that is recognisably NOT a real instance's.
SERVER = "chemotion-fake/0"


def _analysis(kind: str, name: str) -> dict:
    """One analysis, as ``ContainerEntity`` renders a child of a container.

    ``container_type: 'analysis'`` and ``extended_metadata.kind`` are the
    two fields :func:`delfin.lab.eln_tools._analysis_names` reads; both are
    from ``container_entity.rb`` (``expose :children``, and the
    ``extended_metadata[:kind]`` mapping).
    """
    return {
        "id": abs(hash((kind, name))) % 10_000,
        "name": name,
        "container_type": "analysis",
        "description": "",
        "extended_metadata": {"kind": kind, "status": "done", "report": False},
        "children": [],
    }


def _inchikey_matches(stored, wanted: str) -> bool:
    """Would ``Sample.search_by_inchikey(wanted)`` return this molecule?

    A ``pg_search`` scope matches tokens; for a hyphen-separated key the
    strongest reading of that is the whole key or its first block (the
    connectivity skeleton every stereoisomer and isotopologue shares --
    measured: ``JBVPKJLQZCENCU-SECBINFHSA-N`` (R-carvone) and
    ``JBVPKJLQZCENCU-VIFPVBQESA-N`` (S-carvone) share block one). So the
    fake returns CANDIDATES, which is what makes the client's own
    equality check the thing under test rather than the fake's filter.
    """
    stored = str(stored or "").strip().upper()
    if not stored or not wanted:
        return False
    return stored == wanted or stored.split("-")[0] == wanted.split("-")[0]


def _as_the_entity_renders(row: dict, withheld) -> dict:
    """One row as ``SampleEntity`` serialises it for this account.

    ``SampleEntity#molecule`` returns ``object.molecule`` above detail
    level 0 and exactly ``{molecular_weight, exact_molecular_weight}``
    below it -- so a sample whose level is too low arrives with a molecule
    that names NO structure. The match itself is unaffected: the search
    scope joins ``:molecule`` regardless (``Collectable#search_by``), which
    is why a caller must not read "no key in the answer" as "no such row".
    """
    if row.get("id") not in withheld:
        return row
    return {**row,
            "molecule": {"molecular_weight": 106.12,
                         "exact_molecular_weight": 106.0419}}


def _dataset() -> dict:
    """The ``dataset`` child every analysis container carries."""
    return {"id": 0, "name": "dataset", "container_type": "dataset",
            "description": "", "extended_metadata": {},
            "attachments": [], "children": []}


class FakeELN:
    """An in-process ELN with two collections and five samples.

    ``calls`` records every request the client made, so a test can assert
    what was SENT (verb, path, body, and whether a bearer token rode
    along) rather than only what came back. That is what makes the
    approval and credential tests measurable.
    """

    def __init__(self, *, token: str = "chemtoken_test123") -> None:
        self.token = token
        self.calls: list[dict] = []
        self.refuse_with: dict | None = None
        self.own = [
            {"id": 3, "label": "Synthesis 2026", "permission_level": 10,
             "is_shared": False, "shared_by_id": None},
            {"id": 4, "label": "Analysis", "permission_level": 10,
             "is_shared": False, "shared_by_id": None},
            # The account's locked root collection, which ``collection.rb``
            # keeps as ``label: 'All', is_locked: true`` and which
            # ``serialized_own_collections_for`` serves like any other own
            # collection. Last, so every test that names ``own[0]`` keeps
            # naming "Synthesis 2026".
            {"id": 2, "label": "All", "permission_level": 10,
             "is_shared": False, "shared_by_id": None, "is_locked": True},
        ]
        self.shared: list = []
        # Samples: two WITH an analysis, two WITHOUT, one in the other
        # collection. ``has_analysis`` is what the chemist asks about, so
        # both sides of it exist here.
        self.samples = [
            self._sample(11, "S-001", 3, [_analysis("nmr", "1H NMR")]),
            self._sample(12, "S-002", 3, [_analysis("ir", "IR")]),
            self._sample(13, "S-003", 3, []),
            self._sample(14, "S-004", 3, []),
            self._sample(15, "S-005", 4, [_analysis("ms", "MS")]),
        ]
        self.reactions = [
            self._reaction(21, "Oxidation of 4a", 3, "done"),
            self._reaction(22, "Boc deprotection", 3, "running"),
        ]
        self.next_id = 100
        # Attachment state: the chunked upload's own ledger, so a test can
        # assert the exporter's sequence arrived whole rather than that a
        # 200 came back.
        self.upload_chunks: dict = {}
        self.uploaded: list = []
        self.attached: list = []
        self.research_plans: list = []
        self.deleted: list = []
        # Samples whose MOLECULE the server withholds. `set_var` always
        # yields the collection's detail levels, and `Sample.includes_for_list_display`
        # joins :molecule so `search_by_inchikey` matches whatever the
        # detail level is -- what a low level changes is the ENTITY: it
        # renders only `{molecular_weight, exact_molecular_weight}`
        # (`sample_entity.rb`). So this set filters the ANSWER, never the
        # search, which is exactly the shape a caller must not mistake for
        # "no such sample".
        self.molecule_withheld: set = set()

    # -- fixtures ---------------------------------------------------------

    def _sample(self, sid: int, name: str, collection: int,
                analyses: list, *, inchikey: str = "",
                cano_smiles: str = "") -> dict:
        """One sample row, as ``SampleEntity`` renders it at a detail level
        above 0 -- which is the only level that carries ``molecule``.

        ``inchikey``/``cano_smiles`` are the two ``MoleculeEntity`` fields a
        structure search is about (``molecule_entity.rb`` exposes both). A
        sample built without them still carries a ``molecule``, because the
        entity always exposes one above detail level 0; it simply holds no
        InChIKey, which is the shape a sample whose structure the server
        could not compute arrives in.
        """
        children = list(analyses)
        if children:
            children.append(_dataset())
        return {
            "id": sid, "name": name, "short_label": f"{name}-lab",
            "external_label": "", "type": "sample",
            "sum_formula": "C10H12O2", "is_restricted": False,
            "collection_id": collection,
            "molecule": {"id": 50 + sid, "inchikey": inchikey,
                         "cano_smiles": cano_smiles,
                         "inchistring": "", "sum_formular": "C10H12O2"},
            "container": {"id": 900 + sid, "name": "root",
                          "container_type": "root",
                          "description": "",
                          "extended_metadata": {},
                          "children": children},
        }

    def sample_with_structure(self, sid: int, name: str, collection: int,
                              inchikey: str, cano_smiles: str = "",
                              *, analyses: list | None = None) -> dict:
        """Add ONE sample carrying a structure, and return its row.

        The seeding route a test (and the real-run probe) uses to put a
        molecule into the notebook under a name that does not spell it, so a
        structure search can be told apart from a name search.
        """
        row = self._sample(sid, name, collection, analyses or [],
                           inchikey=inchikey, cano_smiles=cano_smiles)
        self.samples.append(row)
        return row

    def hide_molecule(self, sid: int) -> None:
        """Drop one sample's molecule, as detail level 0 withholds it.

        ``SampleEntity#molecule`` returns only ``molecular_weight`` and
        ``exact_molecular_weight`` below detail level 0, so a row in that
        shape says NOTHING about its InChIKey.
        """
        for row in self.samples:
            if row.get("id") == sid:
                self.molecule_withheld.add(sid)
                return
        raise KeyError(sid)

    def _reaction(self, rid: int, name: str, collection: int,
                  status: str) -> dict:
        return {
            "id": rid, "name": name, "short_label": f"R{rid}",
            "type": "reaction", "status": status,
            "collection_id": collection,
            "reactants": [{"id": 1, "name": "4a", "short_label": "4a"}],
            "products": [{"id": 2, "name": "5a", "short_label": "5a"}],
            "solvents": [],
            "starting_materials": [],
        }

    # -- the transport ----------------------------------------------------

    def send(self, method, url, body, headers, timeout) -> tuple:
        """``(status, headers, bytes)`` -- the contract ``eln_api`` calls."""
        parts = urlsplit(url)
        path = parts.path
        query = parse_qs(parts.query)
        payload = {}
        if body:
            try:
                payload = json.loads(body.decode("utf-8"))
            except Exception:                           # noqa: BLE001
                payload = {}
        auth = (headers or {}).get("Authorization", "")
        self.calls.append({"method": method, "path": path,
                           "query": {k: v[0] for k, v in query.items()},
                           "body": payload, "auth": auth,
                           "url": url, "headers": dict(headers or {})})
        if self.refuse_with is not None:
            return (self.refuse_with["status"],
                    {"content-type": "application/json"},
                    json.dumps({"error": self.refuse_with["error"]}).encode())

        if path == "/api/v1/authentication/token" and method == "POST":
            return self._json(200, {"token": self.token})

        # Everything below needs the bearer the server's own helper demands.
        if not auth.startswith(f"Bearer {TOKEN_PREFIX}"):
            return self._json(401, {"error": "401 Unauthorized"})

        if path == "/api/v1/collections" and method == "GET":
            return self._json(200, {"own": self.own,
                                    "shared_with_me": self.shared})

        if path.startswith("/api/v1/search/") and method == "POST":
            return self._search(path.rsplit("/", 1)[-1], payload)

        if path.startswith("/api/v1/samples/") and method == "GET":
            return self._one("samples", self.samples, path)

        if path.startswith("/api/v1/reactions/") and method == "GET":
            return self._one("reactions", self.reactions, path)

        if path == "/api/v1/research_plans" and method == "POST":
            # research_plan_api.rb: creates under ``collection_id`` and
            # answers ``{research_plan: {...}}`` (research_plan_entity.rb).
            # Added for the run upload, which is the first caller to send
            # this create; without it the run's plan could only be asserted
            # on the request, never on a server that held it.
            collection = payload.get("collection_id")
            if collection is not None and not self._writable(collection):
                return self._json(403, {"error": "403 Forbidden"})
            self.next_id += 1
            row = {"id": self.next_id, "type": "research_plan",
                   "name": payload.get("name"),
                   "short_label": f"RP{self.next_id}",
                   "body": payload.get("body"),
                   "collection_id": collection}
            self.research_plans.append(row)
            return self._json(200, {"research_plan": row})

        if path == "/api/v1/reactions" and method == "POST":
            collection = payload.get("collection_id")
            if collection is not None and not self._writable(collection):
                return self._json(403, {"error": "403 Forbidden"})
            self.next_id += 1
            row = {"id": self.next_id, "type": "reaction",
                   "name": payload.get("name"),
                   "short_label": f"R{self.next_id}",
                   "status": "planned", "collection_id": collection,
                   "reactants": [], "products": [], "solvents": [],
                   "starting_materials": []}
            self.reactions.append(row)
            return self._json(200, {"reaction": row})

        if path == "/api/v1/samples" and method == "POST":
            collection = payload.get("collection_id")
            if collection is not None and not self._writable(collection):
                return self._json(403, {"error": "403 Forbidden"})
            self.next_id += 1
            row = self._sample(self.next_id, str(payload.get("name")), 0, [])
            row["collection_id"] = collection
            self.samples.append(row)
            return self._json(200, {"sample": row})

        if path == "/api/v1/attachments/upload_chunk" and method == "POST":
            # chemotion.build_import's chunk step. The server keeps the key
            # so the complete step can check one arrived.
            self.upload_chunks.setdefault(str(payload.get("key")), []).append(
                payload.get("counter"))
            return self._json(200, {"ok": True})

        if path == "/api/v1/attachments/upload_chunk_complete" \
                and method == "POST":
            key = str(payload.get("key"))
            if key not in self.upload_chunks:
                return self._json(422, {"error": "unknown upload key"})
            self.uploaded.append({"key": key,
                                  "filename": payload.get("filename"),
                                  "checksum": payload.get("checksum"),
                                  "chunks": len(self.upload_chunks[key])})
            return self._json(200, {"ok": True, "key": key})

        if path == "/api/v1/attachments" and method == "POST":
            self.attached.append({"element_type": payload.get("element_type"),
                                  "attachment_ids": payload.get(
                                      "attachment_ids")})
            return self._json(200, {"ok": True})

        if path == "/api/v1/collections" and method == "POST":
            # collection_api.rb `post '/'`: parent_id + label ->
            # {collection: {...}}. The new collection is OWN and writable.
            self.next_id += 1
            row = {"id": self.next_id,
                   "label": str(payload.get("label") or ""),
                   "permission_level": 10, "is_shared": False,
                   "shared_by_id": None}
            self.own.append(row)
            return self._json(200, {"collection": row})

        if method == "DELETE":
            return self._delete(path)

        return self._json(404, {"error": "404 Not Found"})

    def _delete(self, path: str) -> tuple:
        """The three deletes ``collection_api``/``sample_api``/``reaction_api``
        declare, by route shape. An id this fake does not hold answers the
        server's own ``Couldn't find`` text with 404."""
        for plural, rows in (("samples", self.samples),
                             ("reactions", self.reactions),
                             ("collections", self.own)):
            prefix = f"/api/v1/{plural}/"
            if not path.startswith(prefix):
                continue
            try:
                wanted = int(path.rstrip("/").rsplit("/", 1)[-1])
            except ValueError:
                break
            for index, row in enumerate(rows):
                if row["id"] == wanted:
                    del rows[index]
                    self.deleted.append({"element": plural, "id": wanted})
                    return self._json(200, {"ok": True})
            break
        return self._json(404, {"error": "Couldn't find element"})

    # -- helpers ----------------------------------------------------------

    def _writable(self, collection_id) -> bool:
        """``writable_collection_for``: own collections with full access."""
        return any(str(c["id"]) == str(collection_id) and
                   int(c.get("permission_level", 0)) >= 10 for c in self.own)

    def _one(self, element: str, rows: list, path: str) -> tuple:
        try:
            wanted = int(path.rstrip("/").rsplit("/", 1)[-1])
        except ValueError:
            return self._json(404, {"error": "404 Not Found"})
        for row in rows:
            if row["id"] == wanted:
                return self._json(200, {element[:-1]: row})
        # sample_api.rb / reaction_api.rb: `Sample.find(id)` raises and
        # collection_api.rb's rescue_from answers the text below.
        return self._json(404, {"error": "Couldn't find Sample"})

    def _is_all(self, collection_id) -> bool:
        """Is this id the account's locked root collection (label ``All``)?"""
        for row in self.own:
            if str(row.get("id")) == str(collection_id):
                return str(row.get("label") or "").strip().lower() == "all"
        return False

    def _search(self, element: str, body: dict) -> tuple:
        """``search_api.rb``: paginate by ``page``/``per_page``, and say the
        total as ``total_elements``.

        The id selection is the ``ui_state`` shape ``search_api.rb``'s
        ``:search_params`` declare (``checkedIds``/``included_ids``, with
        ``uncheckedIds``/``excluded_ids`` removing), which is how a caller
        asks for ONE row without a per-id GET (none is established from the
        source).
        """
        source = {"samples": self.samples,
                  "reactions": self.reactions}.get(element, [])
        included = {str(i) for i in (body.get("included_ids")
                                     or body.get("checkedIds") or [])}
        excluded = {str(i) for i in (body.get("excluded_ids")
                                     or body.get("uncheckedIds") or [])}
        if included:
            source = [r for r in source if str(r.get("id")) in included]
        if excluded:
            source = [r for r in source if str(r.get("id")) not in excluded]
        collection = body.get("collection_id")
        if collection is not None:
            # The locked root collection holds EVERY element of the account
            # -- that is what it is for (``collection.rb`` calls it the
            # root, ``label: 'All'``). A sample keeps the one collection it
            # was created under, so scoping by ``collection_id == All``
            # would find nothing, which is the opposite of what the
            # collection means.
            if not self._is_all(collection):
                source = [r for r in source
                          if str(r.get("collection_id")) == str(collection)]
        # The question is nested under ``selection`` exactly as
        # ``search_api.rb``'s ``:search_params`` declares it: that block is
        # ``requires :selection, type: Hash do ... optional
        # :search_by_method ... end`` and ``search_elements`` reads
        # ``params[:selection][:search_by_method]`` and
        # ``params[:selection][:name]``. Reading a FLAT ``search_by_method``
        # here (as this fake did until the structure search arrived) let a
        # body the real route would never see pass a test.
        selection = body.get("selection")
        selection = selection if isinstance(selection, dict) else {}
        conditions = str(selection.get("search_by_method") or "")
        value = str(selection.get("name") or "")
        if conditions == "substring" and not value:
            # ``SAMPLE_TEXT_SEARCHES`` builds its pattern with
            # ``websearch_to_tsquery``; an empty query string matches
            # everything the collection holds (the same answer a search
            # with no condition returns). DEFAULT_SELECTION rides with an
            # empty ``name`` when the caller gave no query of its own, so
            # the fake must model the empty pattern rather than call it
            # an unmodelled question.
            pass
        elif conditions == "substring" and value:
            source = [r for r in source
                      if value.lower() in str(r.get("name", "")).lower()]
        elif conditions == "inchikey" and value:
            # ``pg_search_scope :search_by_inchikey`` matches TOKENS on
            # ``molecule.inchikey``, not the whole column, so the fake
            # narrows by whole-key equality OR by the first InChIKey block
            # (the skeleton), which is the widest thing that scope can be
            # read to match -- the point being that the server's answer is a
            # CANDIDATE SET a caller must verify, never a proof.
            want = value.strip().upper()
            source = [r for r in source
                      if _inchikey_matches((r.get("molecule") or {}).get(
                          "inchikey"), want)]
        elif conditions:
            # A method this fake does not model matches nothing rather than
            # everything: an unmodelled question must not look like a hit.
            source = []
        if element == "samples":
            source = [_as_the_entity_renders(r, self.molecule_withheld)
                      for r in source]
        per_page = max(1, int(body.get("per_page") or 7))
        page = max(1, int(body.get("page") or 1))
        total = len(source)
        start = (page - 1) * per_page
        rows = source[start:start + per_page]
        headers = {"content-type": "application/json",
                   "server": SERVER,
                   "x-total": str(total),
                   "x-total-pages": str(max(1, -(-total // per_page))),
                   "x-page": str(page), "x-per-page": str(per_page)}
        return (200, headers,
                json.dumps({element: rows,
                            "total_elements": total}).encode())

    @staticmethod
    def _json(status: int, obj) -> tuple:
        return (status, {"content-type": "application/json",
                         "server": SERVER},
                json.dumps(obj).encode("utf-8"))


#: The local URL a test points a client at. Loopback, so
#: ``eln_api.is_loopback`` answers True and the proxy is skipped -- the
#: same path a Docker instance on this host takes. Nothing binds it: the
#: transport is the in-process function above.
FAKE_URL = "http://127.0.0.1:8080"


def seed_captures(directory, *, fake: "FakeELN | None" = None) -> str:
    """Run the REAL probe against this fake, leaving captures in ``directory``.

    A write is sent only once a capture of its shape exists
    (``delfin.lab.eln_probe``), so a test that reaches the send path has to
    establish the precondition the way an operator does: by probing. Calling
    the probe here rather than hand-writing a fixture is the point -- a
    hand-written one would keep passing after the probe stopped writing what
    the reader expects.

    Returns the directory as a string, ready for ``DELFIN_ELN_CAPTURE``.
    """
    from delfin.lab import eln_api, eln_probe

    server = fake or FakeELN()
    client = eln_api.Client(FAKE_URL, lambda name: server.token,
                            transport=server.send)
    eln_probe.run(client, directory, allow_writes=True,
                  confirm=lambda url: True)
    return str(directory)
