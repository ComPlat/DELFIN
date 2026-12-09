"""A locked folder asks once per web target and session, not once per call.

Measured 2026-12-09: a research turn in an office folder (a locked scope)
put 20 approval dialogs in front of the person -- 12 web searches and 8
fetches of one host the person had named ("aus PubChem") -- and the person
said yes to every one. The protection stays where it bites: a payload in a
query, a host nobody named, a call a person refused.
"""
from __future__ import annotations

import pathlib
import tempfile

from delfin.agent import api_client as A
from delfin.agent import tainted_turn as T


def _perms(asked: list):
    ws = pathlib.Path(tempfile.mkdtemp(prefix="ws_"))
    p = A.KitToolPermissions(workspace=ws, agent_role="office_agent")
    p.mode = "acceptEdits"
    p.confirm_callback = lambda n, a, prev: (asked.append((n, prev)), True)[1]
    return p


def _gate(name, args, perms):
    ex = A._DocToolExecutor.__new__(A._DocToolExecutor)
    return ex._run_permission_gate(name, args, perms)


def test_web_searches_are_asked_once_per_session():
    asked: list = []
    perms = _perms(asked)
    for q in ("sodium borohydride benzaldehyde", "benzyl alcohol density",
              "NaBH4 reduction methanol yield"):
        assert _gate("web_search", {"query": q}, perms) is None
    assert len(asked) == 1


def test_fetches_are_asked_once_per_host():
    asked: list = []
    perms = _perms(asked)
    for path in ("a", "b", "c"):
        assert _gate("web_fetch", {"url": f"https://github.com/{path}"},
                     perms) is None
    assert len(asked) == 1
    _gate("web_fetch", {"url": "https://pypi.org/project/x"}, perms)
    assert len(asked) == 2          # another host is its own question


def test_a_no_is_not_remembered_as_a_yes():
    asked: list = []
    perms = _perms(asked)
    perms.confirm_callback = lambda n, a, prev: (asked.append(n), False)[1]
    assert _gate("web_search", {"query": "first"}, perms) is not None
    assert _gate("web_search", {"query": "second"}, perms) is not None
    assert len(asked) == 2


def test_a_query_carrying_encoded_data_is_still_judged_after_a_yes():
    asked: list = []
    perms = _perms(asked)
    assert _gate("web_search", {"query": "benzaldehyde"}, perms) is None
    n = len(asked)
    _gate("web_search", {"query": "q8ZpX3kLmN2vB7cR9tY4wQ1eH6jU0sFdGaPo"},
          perms)
    assert len(asked) > n           # the payload check asked again


def test_naming_the_service_covers_its_official_host():
    said = "Hol die Stoffdaten aus PubChem und die DOIs"
    assert T.host_named("pubchem.ncbi.nlm.nih.gov", said)
    assert T.host_named("doi.org", said)
    assert not T.host_named("pubchem.example.com", said)
    assert not T.host_named("r.jina.ai", said)
    out = T.classify_call("web_fetch", {
        "url": "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"
               "benzaldehyde/property/MolecularWeight/JSON"})
    assert T.covered(out, said)


def test_a_call_the_tainted_gate_just_approved_is_not_asked_again():
    """The same fetch came to the person twice in a row: once from the
    tainted-turn gate, once from the folder lock (2026-12-09)."""
    asked: list = []
    perms = _perms(asked)
    args = {"url": "https://github.com/x"}
    perms._tainted_approved = {A._tool_action_signature("web_fetch", args)}
    assert _gate("web_fetch", args, perms) is None
    assert asked == []
