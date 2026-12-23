"""The parts of the ELN work are one: shared tables, one dispatch, one probe.

Each module names the routes and request shapes it needs. The gate, the
capture check and the probe read the shared tables, so a row that is missing
or differs there is a function no agent can use, or one nobody reviewed.
"""
from __future__ import annotations

import json
import re
from pathlib import Path
from types import SimpleNamespace

import pytest

from _eln_fake import FAKE_URL, seed_captures
from _eln_whole_fake import WholeELN
from delfin.agent import api_client as ac
from delfin.agent import mcp_client as mc
from delfin.agent.mcp_isolation import Isolation
from delfin.lab import (eln_api, eln_details, eln_element_io, eln_files,
                        eln_probe, eln_routes, eln_search, eln_tools)

HOME = "Synthesis 2026"


def test_every_modules_routes_are_in_the_shared_table():
    table = {(r.verb, r.path): r for r in eln_routes.ELN_ROUTES}
    assert len(table) == len(eln_routes.ELN_ROUTES), "a route is listed twice"
    for rows in (eln_element_io.ROUTES, eln_search.ROUTES, eln_files.ROUTES,
                 eln_files.WRITE_ROUTES, eln_details.ROUTES):
        for row in rows:
            shared = table[row.verb, row.path]
            assert shared.writes == row.writes, row
            assert not shared.person_only, row


def test_every_shape_is_known_to_the_check_and_to_the_probe():
    shapes = {s: (verb, path) for s, (verb, path, _)
              in eln_element_io.SHAPES.items()}
    shapes.update({"reaction.variations": ("PUT", "/api/v1/reactions/:id"),
                   "literature.add": ("POST", "/api/v1/literatures"),
                   "report.create": ("POST", "/api/v1/reports")})
    assert set(eln_details.SHAPES) <= set(shapes)
    for shape, route in shapes.items():
        assert shape in eln_api.UNVERIFIED, shape
        assert eln_probe.SHAPE_ROUTES[shape] == route
    assert set(eln_probe.SHAPE_ROUTES) == set(eln_api.UNVERIFIED)


def test_every_delete_is_the_persons_own():
    for row in eln_routes.ELN_ROUTES:
        assert row.verb != "DELETE" or row.person_only \
            or row.path in ("/api/v1/collection_elements/*",
                            "/api/v1/ui_state"), row


class _Registry:
    def __init__(self, derived=True):
        builtin = mc._BUILTIN_SERVERS["delfin-ops"]
        self.sent = []
        self.servers = {"delfin-ops": SimpleNamespace(
            transport="stdio", command=builtin["command"],
            args=list(builtin["args"]),
            isolation=Isolation((), (), derived=derived))}

    def call(self, name, arguments, agent_session_id=""):
        self.sent.append(name)
        return "FROM THE SERVER"


@pytest.fixture
def eln(tmp_path, monkeypatch):
    for key, value in (("HOME", tmp_path / "home"),
                       ("DELFIN_LAB_DIR", tmp_path / "lab"),
                       ("DELFIN_PERSON", "alice"),
                       ("DELFIN_ELN_URL", FAKE_URL),
                       ("CHEMOTION_API_TOKEN", "chemtoken_secret_XYZ")):
        monkeypatch.setenv(key, str(value))
    (tmp_path / "home").mkdir()
    (tmp_path / "ws").mkdir()
    monkeypatch.delenv("DELFIN_AGENT_SESSION", raising=False)
    monkeypatch.setenv("DELFIN_ELN_CAPTURE",
                       seed_captures(tmp_path / "captures"))
    from delfin.agent import trust_store
    trust_store.forget_cached_keys()
    fake = WholeELN(token="chemtoken_secret_XYZ")
    monkeypatch.setattr(eln_tools, "_client", lambda transport=None:
                        eln_api.Client(FAKE_URL, eln_tools._credential,
                                       transport=fake.send))

    def call(tool, args, mode="bypassPermissions", derived=True):
        registry = _Registry(derived)
        monkeypatch.setattr(mc, "get_registry", lambda ws=None: registry)
        perms = ac.KitToolPermissions(workspace=tmp_path / "ws")
        perms.mode = mode       # as the dashboard sets it on a live session
        out = ac.execute_mcp_call(f"mcp__delfin-ops__{tool}", args, perms,
                                  ac._doc_executor)
        return out, registry
    yield SimpleNamespace(call=call, fake=fake, ws=tmp_path / "ws")
    trust_store.forget_cached_keys()


def _approved(eln, args) -> dict:
    """File, approve as the person, send through ``eln_send``."""
    from delfin.lab import eln_write
    out, _ = eln.call("eln_change", args)
    found = re.search(r"eln-[0-9a-f]{8}", out)
    assert found and "needs_approval" in out, out
    before = len(eln.fake.calls)
    eln_write.grant(found.group(0))
    out, _ = eln.call("eln_send", {"approval": found.group(0)})
    assert any(c["method"] != "GET" for c in eln.fake.calls[before:]), out
    return out


@pytest.mark.parametrize("args", [
    {"action": "create_wellplate", "collection": HOME, "fields": json.dumps({
        "name": "P1", "size": "12x8", "readout_titles": ["absorbance"],
        "wells": {"A1": {"sample_id": 11,
                         "readouts": {"absorbance": "0.5 AU"}}}})},
    {"action": "create_screen", "collection": HOME, "fields": {"name": "S"}},
    {"action": "create_device_description", "collection": HOME,
     "fields": {"name": "NMR 400"}},
    {"action": "create_entries", "collection": HOME, "fields": {"entries": [
        {"ref": "acid", "action": "create_sample",
         "fields": {"name": "acid", "smiles": "OC(=O)c1ccccc1"}},
        {"ref": "rx", "action": "create_reaction", "fields": {
            "name": "ester", "materials": {"starting_materials": [
                {"sample_id": "@acid", "amount": "122 mg",
                 "reference": True}]}}}]}},
    {"action": "add_literature", "element": "sample", "id": 11,
     "fields": {"url": "https://example.org/paper", "title": "A paper"}},
    {"action": "create_report",
     "fields": {"name": "week 51", "samples": [11]}},
], ids=lambda a: a["action"])
def test_each_new_action_is_filed_approved_and_sent_once(eln, args):
    out = _approved(eln, args)
    assert '"error"' not in out, out


def test_an_amount_given_twice_is_compared_in_a_single_entry(eln):
    fields = {"name": "acid", "smiles": "OC(=O)c1ccccc1",
              "amount": ["122 mg", "1.0 mmol"]}
    out, _ = eln.call("eln_change", {"action": "create_sample",
                                     "collection": HOME, "fields": fields})
    assert "needs_approval" in out
    fields["amount"] = ["122 mg", "5.0 mmol"]
    out, _ = eln.call("eln_change", {"action": "create_sample",
                                     "collection": HOME, "fields": fields})
    assert "needs_approval" not in out and "refused_input" in out


def test_other_elements_are_listed_and_read(eln):
    _approved(eln, {"action": "create_device_description",
                    "collection": HOME, "fields": {"name": "NMR 400"}})
    out, _ = eln.call("eln_find", {"element": "device_descriptions",
                                   "collection": HOME})
    assert "NMR 400" in out
    out, _ = eln.call("eln_read", {"element": "device_descriptions",
                                   "id": str(eln.fake.devices[-1]["id"])})
    assert "NMR 400" in out


def test_the_search_answers_through_the_dispatch(eln):
    out, _ = eln.call("eln_search", {"mode": "list", "collection": HOME})
    assert "S-001" in out and "UNTRUSTED EXTERNAL CONTENT" in out


EXPORT = {"action": "export", "kind": "table", "ids": "11"}


def _saved(eln) -> list:
    return [p for p in Path(eln.ws).rglob("*") if p.is_file()]


@pytest.mark.parametrize("derived", [True, False])
def test_a_copy_is_saved_by_the_agents_process(eln, derived):
    out, registry = eln.call("eln_download", dict(EXPORT), derived=derived)
    assert registry.sent == [] and len(_saved(eln)) == 1, out


@pytest.mark.parametrize("mode", ["plan", "diff_approval"])
def test_a_mode_that_writes_no_files_saves_no_copy(eln, mode):
    out, registry = eln.call("eln_download", dict(EXPORT), mode=mode)
    assert "error" in out and _saved(eln) == [] and registry.sent == []


def test_the_read_tool_and_the_server_save_nothing(eln, monkeypatch):
    out, _ = eln.call("eln_files", dict(action="export"))
    assert "refused_input" in out
    from delfin.ops_server import server
    monkeypatch.chdir(eln.ws)
    assert "refused_no_workspace" in server.tool_eln_download(**EXPORT)
    assert _saved(eln) == []


def test_the_probe_establishes_every_shape_and_cleans_up(tmp_path):
    server = WholeELN()
    client = eln_api.Client(FAKE_URL, lambda name: server.token,
                            transport=server.send)
    out = eln_probe.run(client, tmp_path / "c", allow_writes=True,
                        confirm=lambda url: True)
    left = {s for s, row in out["shapes"].items() if not row["verified"]}
    assert left == set(), {s: out["shapes"][s] for s in left}
    assert server.plates == [] and server.devices == []
