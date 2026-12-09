"""Once a person has set up an ELN, its tools are offered in every folder.

The ELN tools are served by the ops server and so belonged to the chemistry
group, which follows the folder's FILES. A notebook request from an empty
office folder therefore reached an agent without them: it went looking for
the configuration with bash and was rightly blocked (the Pi, 2026-12-09).
With an address set they are core tools; without one they stay with the
chemistry group, as before.
"""
from __future__ import annotations

import pytest

from delfin.agent import toolsets
from delfin.lab import eln_tools

ELN = ["mcp__delfin-ops__eln_find", "mcp__delfin-ops__eln_read",
       "mcp__delfin-ops__eln_pending", "mcp__delfin-ops__eln_draft",
       "mcp__delfin-ops__eln_attach", "mcp__delfin-ops__eln_approve"]
OTHER_OPS = "mcp__delfin-ops__parse_orca_output"


def _tools(names):
    return [{"type": "function", "function": {"name": n}} for n in names]


def _names(tools):
    return [t["function"]["name"] for t in tools]


@pytest.fixture
def eln_set(monkeypatch):
    monkeypatch.setenv(eln_tools.BASE_URL_ENV, "https://eln.example.org")


@pytest.fixture
def eln_unset(monkeypatch):
    monkeypatch.delenv(eln_tools.BASE_URL_ENV, raising=False)
    monkeypatch.setattr(eln_tools, "base_url", lambda: "")


def test_with_an_eln_set_up_its_tools_survive_a_hidden_chemistry_group(eln_set):
    tools = _tools(ELN + [OTHER_OPS, "read_file"])
    kept = _names(toolsets.drop_hidden(tools, frozenset({toolsets.CHEMISTRY})))
    assert kept == ELN + ["read_file"]          # the other ops tool stays hidden
    assert all(toolsets.tool_group(n) is None for n in ELN)
    assert toolsets.tool_group(OTHER_OPS) == toolsets.CHEMISTRY


def test_without_an_eln_they_stay_with_the_chemistry_group(eln_unset):
    tools = _tools(ELN + [OTHER_OPS, "read_file"])
    kept = _names(toolsets.drop_hidden(tools, frozenset({toolsets.CHEMISTRY})))
    assert kept == ["read_file"]
    assert all(toolsets.tool_group(n) == toolsets.CHEMISTRY for n in ELN)


def test_an_empty_office_folder_gets_the_eln_tools(tmp_path, eln_set):
    office = tmp_path / "office"
    office.mkdir()
    ts = toolsets.WorkspaceToolsets(office)
    hidden = ts.hidden_groups()
    assert toolsets.CHEMISTRY in hidden                 # nothing chemical here
    kept = _names(toolsets.drop_hidden(_tools(ELN + [OTHER_OPS]), hidden))
    assert kept == ELN


def test_the_settings_are_read_once_per_listing_not_per_tool(monkeypatch):
    calls = []

    def fake_base_url():
        calls.append(1)
        return "https://eln.example.org"

    monkeypatch.setattr(eln_tools, "base_url", fake_base_url)
    toolsets.drop_hidden(_tools(ELN + [OTHER_OPS] * 5),
                         frozenset({toolsets.CHEMISTRY}))
    assert len(calls) == 1


# -- "which collections do I have?" ----------------------------------------------

class _FakeEln:
    def __init__(self):
        self.calls = []

    def send(self, method, url, body, headers, timeout):
        import json
        self.calls.append((method, url))
        if url.endswith("/api/v1/collections"):
            return 200, {}, json.dumps({
                "own": [{"id": 2, "label": "All"},
                        {"id": 7, "label": "Synthesis"}],
                "shared_with_me": [{"id": 9, "label": "Group"}]}).encode()
        return 400, {}, b'{"error": "collection_id is missing"}'


@pytest.fixture
def eln_with_token(monkeypatch, eln_set):
    monkeypatch.setattr(eln_tools, "_credential", lambda name: "tok")


def test_eln_find_lists_the_collections(eln_with_token):
    import json
    fake = _FakeEln()
    out = json.loads(eln_tools.execute(
        "eln_find", {"element": "collections", "_transport": fake.send}))
    assert [c["label"] for c in out["collections"]] == ["All", "Synthesis"]
    assert out["shared_with_me"] == [{"id": 9, "label": "Group"}]
    assert out["count"] == 3
    assert fake.calls == [("GET", "https://eln.example.org/api/v1/collections")]


def test_a_search_without_a_collection_is_refused_with_the_list(eln_with_token):
    import json
    fake = _FakeEln()
    out = json.loads(eln_tools.execute(
        "eln_find", {"element": "samples", "_transport": fake.send}))
    assert "needs a collection" in out["error"]
    assert [c["label"] for c in out["collections"]] == ["All", "Synthesis"]
    assert all(m == "GET" for m, _ in fake.calls)     # no search was sent


class _SearchingEln(_FakeEln):
    """Answers a search the way the server does: 400 without ``selection``."""

    def __init__(self):
        super().__init__()
        self.bodies = []
        self.samples = [{"id": 5, "name": "S1"}]

    def send(self, method, url, body, headers, timeout):
        import json
        if "/api/v1/search/" not in url:
            return super().send(method, url, body, headers, timeout)
        self.calls.append((method, url))
        sent = json.loads(body or b"{}")
        self.bodies.append(sent)
        if "selection" not in sent:
            return 400, {}, b'{"error": "selection is missing"}'
        # The answer's shape as a test instance gave it (2026-12-09): one
        # block per element type, the rows under ``elements``.
        def block(rows):
            return {"elements": rows, "totalElements": len(rows), "page": 1,
                    "pages": 1 if rows else 0, "perPage": 100,
                    "ids": [r["id"] for r in rows]}
        return 200, {}, json.dumps({
            "samples": block(self.samples), "reactions": block([]),
            "screens": block([]), "wellplates": block([]),
            "research_plans": block([]), "cell_lines": block([])}).encode()


def test_a_search_in_a_named_collection_sends_a_selection(eln_with_token):
    import json
    fake = _SearchingEln()
    out = json.loads(eln_tools.execute(
        "eln_find", {"element": "samples", "collection": "All",
                     "_transport": fake.send}))
    assert out.get("count") == 1, out
    assert fake.bodies[0]["collection_id"] == 2
    assert fake.bodies[0]["selection"]["elementType"] == "all"


def test_a_selection_the_caller_gave_is_kept(eln_with_token):
    import json
    fake = _SearchingEln()
    mine = {"elementType": "samples", "name": "benz",
            "search_by_method": "substring"}
    eln_tools.execute("eln_find", {
        "element": "samples", "collection": "All",
        "query": json.dumps({"selection": mine}), "_transport": fake.send})
    assert fake.bodies[0]["selection"] == mine


def test_an_empty_collection_is_reported_empty(eln_with_token):
    import json
    fake = _SearchingEln()
    fake.samples = []
    out = json.loads(eln_tools.execute(
        "eln_find", {"element": "samples", "collection": "All",
                     "_transport": fake.send}))
    assert out["count"] == 0, out          # not the six blocks' keys
    assert len([c for c in fake.calls if "/search/" in c[1]]) == 1
