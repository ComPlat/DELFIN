"""The fake ELN with what linked entries, variations and references need.

Added to :class:`_eln_fake.FakeELN`, each from ComPlat/chemotion_ELN@20e13f16:

* ``GET``/``POST /api/v1/literatures`` (``literature_api.rb``): the same
  reference on the same element is stored once; the answer lists all of them.
* ``variations`` in ``PUT /reactions/:id`` (``reaction.rb``
  ``transform_variations``, ``reaction_variation_material_keys.rb``): the
  column is replaced, a row without uuid gets one, keys of materials the
  reaction does not have are dropped without a word.
* labels an update does not carry are taken off (``user_label_helpers.rb``).
* the molecule of a posted molfile, so that amounts read back make sense.

``faults`` makes a write fail: ``("refuse", method, path part)`` answers 422,
``"lost_before"`` loses the request, ``"lost_after"`` stores it and loses the
answer. Each fault is used up once.
"""
from __future__ import annotations

import uuid

from _eln_fake import FAKE_URL, FakeELN

_VARIATION_GROUPS = {"startingMaterials": "starting_materials",
                     "reactants": "reactants", "products": "products",
                     "solvents": "solvents"}


class EntriesELN(FakeELN):
    def __init__(self, **kw) -> None:
        super().__init__(**kw)
        self.literals: list = []
        self.faults: list = []
        self._drawn: dict = {}

    def send(self, method, url, body, headers, timeout) -> tuple:
        from delfin.lab import eln_api
        path = url.split("?")[0].split(FAKE_URL)[-1]
        fault = next((f for f in self.faults
                      if f[1] == method and f[2] in path), None)
        if fault is not None:
            self.faults.remove(fault)
            if fault[0] == "refuse":
                self.calls.append({"method": method, "path": path})
                return self._json(422, {"error": "Name is not allowed"})
            if fault[0] == "lost_after":
                super().send(method, url, body, headers, timeout)
                self._molecules()
            raise eln_api.ClientError(f"{method} {path}: TimeoutError",
                                      route=f"{method} {path}")
        out = super().send(method, url, body, headers, timeout)
        if method != "GET":
            self._molecules()
            if out[0] == 200 and path.startswith("/api/v1/samples"):
                row = next((s for s in self.samples if s["id"] ==
                            self.samples[-1]["id"]), None)
                if method == "POST":
                    out = self._json(200, {"sample": row})
        return out

    def _set_materials(self, reaction, sent) -> None:
        """``create_subsample``: a portion knows what it was taken from."""
        super()._set_materials(reaction, sent)
        for group in _VARIATION_GROUPS.values():
            for entry, row in zip(sent.get(group) or [], reaction[group]):
                if isinstance(entry, dict) and entry.get("is_new") \
                        and entry.get("parent_id"):
                    row["parent_id"] = entry["parent_id"]

    def _molecules(self) -> None:
        """``find_or_create_by_molfile``: the molecule of a drawn sample."""
        from rdkit import Chem
        from rdkit.Chem import Descriptors, rdMolDescriptors
        for row in self.samples:
            block = row.get("molfile")
            if not block or self._drawn.get(row["id"]) == block:
                continue
            mol = Chem.MolFromMolBlock(block)
            self._drawn[row["id"]] = block
            row["sum_formula"] = rdMolDescriptors.CalcMolFormula(mol)
            row["molecule"] = {
                "id": row["id"], "inchikey": Chem.MolToInchiKey(mol),
                "cano_smiles": Chem.MolToSmiles(mol),
                "sum_formular": row["sum_formula"],
                "molecular_weight": Descriptors.MolWt(mol)}
        fresh = {s["id"]: s for s in self.samples}
        for reaction in self.reactions:
            for group in _VARIATION_GROUPS.values():
                for entry in reaction.get(group) or []:
                    if entry.get("id") in fresh:
                        for key in ("molecule", "sum_formula"):
                            entry[key] = fresh[entry["id"]][key]

    def _everyday(self, method, path, sent, query, upload):
        if path == "/api/v1/literatures":
            element = (sent if method == "POST" else
                       {k: v[0] for k, v in query.items()})
            on = (element["element_type"], int(element["element_id"]))
            if method == "POST":
                ref = {k: sent["ref"].get(k)
                       for k in ("doi", "url", "title", "isbn", "litype")}
                if not any(ref[k] for k in ("doi", "url", "title")):
                    return self._json(422, {"error": "Validation failed"})
                if not any(r["on"] == on and r["ref"] == ref
                           for r in self.literals):
                    self.next_id += 1
                    self.literals.append({"on": on, "ref": ref,
                                          "id": self.next_id})
            return self._json(200, {"literatures": [
                {"id": r["id"], "literal_id": r["id"], "refs": {}, **r["ref"]}
                for r in self.literals if r["on"] == on]})
        out = super()._everyday(method, path, sent, query, upload)
        if method == "PUT" and "user_labels" not in sent:
            for row in self.reactions + self.research_plans:
                if path.endswith(f"s/{row['id']}"):
                    row["user_labels"] = []
        if method in ("PUT", "GET") and path.startswith("/api/v1/reactions/"):
            row = next((r for r in self.reactions
                        if str(r["id"]) == path.rsplit("/", 1)[-1]), None)
            if row is not None:
                self._vary(row)
                if out is not None:
                    return self._json(200, {"reaction": row})
        return out

    @staticmethod
    def _vary(row: dict) -> None:
        kept = []
        for item in row.get("variations") or []:
            item = {**item, "uuid": item.get("uuid") or str(uuid.uuid4())}
            for group, name in _VARIATION_GROUPS.items():
                own = {str(m.get("id")) for m in row.get(name) or []}
                item[group] = {k: v for k, v in (item.get(group) or {}).items()
                               if k in own}
            kept.append(item)
        row["variations"] = kept


def wire(monkeypatch) -> None:
    """The registration the shared files still need, for a test's duration."""
    from delfin.lab import eln_details, eln_entries, eln_routes, eln_tools
    monkeypatch.setattr(eln_routes, "ELN_ROUTES",
                        eln_routes.ELN_ROUTES + eln_details.ROUTES)
    single = eln_tools._change

    def change(args, permissions=None, transport=None):
        for module in (eln_entries, eln_details):
            if args.get("action") in module.ACTIONS:
                return module.change(eln_tools._client(transport), args,
                                     permissions)
        return single(args, permissions, transport)

    monkeypatch.setattr(eln_tools, "_change", change)


def seed_all_captures(directory) -> str:
    """The probe's own captures, and those of ``eln_details.SHAPES``."""
    from delfin.lab import eln_api, eln_details, eln_probe
    server = EntriesELN()
    client = eln_api.Client(FAKE_URL, lambda name: server.token,
                            transport=server.send)
    collections = eln_probe._collections

    def also(run_, sample_id, home):
        collections(run_, sample_id, home)
        eln_details.probe_shapes(run_, server.reactions[-1]["id"])

    eln_probe._collections = also
    try:
        eln_probe.run(client, directory, allow_writes=True,
                      confirm=lambda url: True)
    finally:
        eln_probe._collections = collections
    return str(directory)


class Lab:
    """A notebook, a person who approves, and the tool."""

    def __init__(self, fake=None) -> None:
        self.fake = fake or EntriesELN()

    def client(self):
        from delfin.lab import eln_api
        return eln_api.Client(FAKE_URL, lambda name: self.fake.token,
                              transport=self.fake.send)

    def call(self, tool="eln_change", **args):
        import json

        from delfin.lab import eln_tools
        return json.loads(eln_tools.execute(
            tool, {**args, "_transport": self.fake.send}, None))

    def writes(self) -> list:
        return [(c["method"], c["path"]) for c in self.fake.calls
                if c["method"] != "GET" and "/search/" not in c["path"]]

    def file(self, **args) -> dict:
        before = len(self.writes())
        filed = self.call(**args)
        assert filed.get("code") == "needs_approval", filed
        assert len(self.writes()) == before, "sent without an approval"
        return filed

    def approve(self, filed: dict) -> str:
        from delfin.lab import eln_write
        eln_write.grant(filed["request_id"], approver="alice")
        return filed["request_id"]

    def do(self, **args) -> tuple:
        """File, approve, send: ``(answer, lines shown)``."""
        filed = self.file(**args)
        sent = self.call(**args, approval=self.approve(filed))
        assert sent.get("ok") is True, sent
        assert sent["not_confirmed"] == [], sent
        return sent, filed["draft"]["changes"]

    def row(self, element: str, wanted) -> dict:
        """One element by id or name."""
        rows = {"sample": self.fake.samples, "reaction": self.fake.reactions,
                "plan": self.fake.research_plans}[element]
        return next(r for r in rows if wanted in (r["id"], r["name"]))


def lab_environment(home, monkeypatch) -> None:
    """The environment one test needs; ``home`` may be shared by a module."""
    monkeypatch.setenv("HOME", str(home / "home"))
    monkeypatch.setenv("DELFIN_LAB_DIR", str(home / "lab"))
    monkeypatch.setenv("DELFIN_PERSON", "alice")
    monkeypatch.setenv("DELFIN_ELN_URL", FAKE_URL)
    monkeypatch.setenv("DELFIN_ELN_CAPTURE", str(home / "captures"))
    monkeypatch.delenv("DELFIN_AGENT_SESSION", raising=False)
    from delfin.agent import credentials, trust_store
    trust_store.forget_cached_keys()
    credentials.set_credential("CHEMOTION_API_TOKEN", "chemtoken_secret_XYZ",
                               store="file")
    wire(monkeypatch)


def lab_home(directory):
    """``directory`` with every capture in it, for ``lab_environment``."""
    import pytest
    with pytest.MonkeyPatch.context() as patch:
        lab_environment(directory, patch)
        seed_all_captures(directory / "captures")
    return directory
