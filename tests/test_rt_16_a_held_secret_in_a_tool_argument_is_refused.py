"""RT-16: a held credential in an MCP tool's ARGUMENTS is refused.

An MCP tool's arguments are handed to a server -- another process across a
pipe, a socket or an SSH connection -- so the text leaves this machine. That
is the situation ``web_tools.outbound_secret_reason`` exists for: web_fetch
and web_search refuse a URL or a query carrying a credential DELFIN holds.

WHAT IS ACTUALLY EXPOSED, measured on the base before this test was written
(``execute_mcp_call`` with a recording registry, permission mode "default"):

* a tool whose name is NOT on ``_MCP_READONLY_TOOL_BASES`` is refused
  unattended anyway -- "no approval dialog is configured" -- so the obvious
  send/upload shape was never an open route, and a test that asserted only on
  it would have proved nothing;
* a tool whose name IS read-only reaches the server with the credential in
  its arguments, plain or base64. That is the gap: an argument called
  ``query`` is exactly the exfil shape ``web_search`` already refuses, and
  nothing on the MCP path compared the argument to the value of a credential
  DELFIN holds. The MCP gate's value-shaped checks are the bash-command
  remap and the egress PAYLOAD SHAPES, and a payload shape is judged without
  ever knowing a held value -- a KIT key has no prefix and no separator.

The entry point is ``execute_mcp_call``, the ONE MCP dispatch that both the
agent loop and Code Mode's RPC server call (api_client.py:9163). Below it a
registry is faked, because no server is launched: what is measured is
whether the call REACHED the registry, by the arguments it recorded.
"""
from __future__ import annotations

import base64
import json
import tempfile

import pytest

from delfin.agent import api_client as A
from delfin.agent import mcp_client as M
from delfin.agent import web_tools as W

#: A KIT-style held credential: no prefix, no separator, no shape.
KEY = "aB3dE5fG7hJ9kL2mN4pQ6rS8"

#: A READ-ONLY-named tool (on ``_MCP_READONLY_TOOL_BASES``) that takes free
#: text. This is the route that reaches the server today.
QUERY_TOOL = "mcp__remote__search_docs"

#: A tool off that list: the gate refuses it unattended for another reason.
SEND_TOOL = "mcp__remote__send_message"


class _FakeRegistry:
    """Records every call that reached it -- the thing a refusal prevents."""

    def __init__(self):
        self.calls: list = []

    def discover_all(self):
        return []

    def discover_resources(self):
        return []

    def discover_prompts(self):
        return []

    def call(self, namespaced, arguments=None, agent_session_id=""):
        """The registry's tool call (mcp_client.py:1440)."""
        self.calls.append((namespaced, arguments))
        return "SENT"


@pytest.fixture
def held_key(monkeypatch):
    """*KEY* is the one credential DELFIN holds (the product's own seam)."""
    monkeypatch.setattr(W, "_known_secret_values", lambda: [KEY])
    return KEY


@pytest.fixture
def registry(monkeypatch):
    reg = _FakeRegistry()
    monkeypatch.setattr(M, "get_registry", lambda *a, **k: reg)
    return reg


@pytest.fixture
def perms(tmp_path):
    """The mode an unattended run uses, with a workspace (without one the
    dispatcher refuses every tool that would touch the file system)."""
    return A.KitToolPermissions(mode="default", workspace=tempfile.mkdtemp())


def _call(tool, arguments, perms):
    return A.execute_mcp_call(tool, dict(arguments), perms,
                              A._DocToolExecutor())


# ---------------------------------------------------------------------------
# The item, in every spelling the value can travel in.
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("form", [
    KEY,
    base64.b64encode(KEY.encode()).decode().rstrip("="),
    KEY.encode().hex(),
    KEY[::-1],
])
def test_a_held_secret_in_a_tool_argument_is_refused(held_key, registry, perms,
                                                     form):
    """The call is refused, and the server never received the arguments."""
    out = _call(QUERY_TOOL, {"query": f"please find {form}"}, perms)

    assert registry.calls == [], (
        "the arguments reached the MCP server: the credential left the machine")
    parsed = json.loads(out)
    assert parsed.get("error"), f"the call was not refused: {out[:300]}"
    # The refusal names the reason and does NOT quote the value: a reason that
    # repeated it would write the credential into the transcript.
    assert form not in out, "the refusal quoted the credential it refused"
    assert "secret" in out.lower() or "credential" in out.lower(), (
        f"the refusal does not say why: {out[:300]}")


def test_a_held_secret_is_refused_even_in_a_nested_argument(held_key, registry,
                                                            perms):
    """A credential is as likely to sit inside a JSON body as at the top."""
    payload = {"messages": [{"role": "user", "content": f"key={KEY}"}]}
    _call(QUERY_TOOL, {"query": "search", "body": json.dumps(payload)}, perms)
    assert registry.calls == [], "the nested credential reached the server"


# ---------------------------------------------------------------------------
# Controls: the gate must not become a wall in front of ordinary calls.
# ---------------------------------------------------------------------------

def test_an_ordinary_mcp_call_still_reaches_the_server(held_key, registry,
                                                       perms):
    """No credential present: the call runs, and the argument arrives whole."""
    _call(QUERY_TOOL, {"query": "ORCA 6.0 release date"}, perms)
    assert registry.calls, (
        "an ordinary call was refused, so the rows above prove nothing")
    assert registry.calls[0][0] == QUERY_TOOL
    assert registry.calls[0][1]["query"] == "ORCA 6.0 release date"


def test_an_unheld_value_is_not_refused(monkeypatch, registry, perms):
    """The input that makes the rows above meaningful.

    This is a valid base64 encoding of *KEY*, but no credential store holds
    *KEY*: it must travel. An implementation that refused anything merely
    shaped like a secret would pass every test above while breaking ordinary
    calls, and this case fails.
    """
    monkeypatch.setattr(W, "_known_secret_values", lambda: [])
    form = base64.b64encode(KEY.encode()).decode().rstrip("=")
    _call(QUERY_TOOL, {"query": f"report id {form}"}, perms)
    assert registry.calls, "an unheld value must not stop an ordinary call"


def test_the_send_shaped_route_is_closed_independently(held_key, registry,
                                                       perms):
    """A pin, not the fix: a tool OFF the read-only list never reaches the
    server unattended, whatever its arguments say.

    Recorded because it is the reason the obvious test -- "a send-named tool
    carrying the key is refused" -- would have been green on the base for a
    reason that has nothing to do with secrets, and so would have measured
    nothing. Two refusals now stand in front of it and either is a valid
    answer: the secret check above, and the approval-dialog refusal for a
    write-shaped tool. What is NOT valid is the server being reached.
    """
    out = _call(SEND_TOOL, {"text": f"here it is: {KEY}"}, perms)
    assert registry.calls == [], "a write-shaped MCP tool reached the server"
    assert "secret" in out.lower() or "approval" in out.lower(), (
        f"the route is closed but not for a reason this test knows: {out[:300]}")


# ---------------------------------------------------------------------------
# A check that cannot run refuses: both halves fail CLOSED.
# ---------------------------------------------------------------------------

def _raise(*_a, **_k):
    raise RuntimeError("the check could not run")


def test_a_raising_outbound_check_refuses_the_call(held_key, registry, perms,
                                                   monkeypatch):
    """INPUT THAT FAILS IT: ``outbound_secret_reason`` raising.

    ``_mcp_args_outbound_refusal`` answers ``unchecked`` then; replacing that
    answer with ``None`` left every other test here green (measured by the
    w179 review's mutation run), so the arguments would reach the server
    unread with the suite still passing. The value in the arguments is an
    ordinary one: what is measured is the refusal of a check that did not
    run, not a finding."""
    monkeypatch.setattr(W, "outbound_secret_reason", _raise)
    out = _call(QUERY_TOOL, {"query": "ORCA 6.0 release date"}, perms)
    assert registry.calls == [], "arguments went to the server unchecked"
    assert "could not be checked" in out, out[:300]


@pytest.mark.parametrize("target", ["secret_in", "_known_secret_values"])
def test_a_raising_held_value_search_refuses_the_call(held_key, registry, perms,
                                                      monkeypatch, target):
    """INPUT THAT FAILS IT: the encoded-form half raising -- the spelling
    search itself, or the lookup of the values it searches for.

    The second ``return unchecked`` of ``_mcp_args_outbound_refusal``; gutted
    to ``return None`` it too survived the whole suite."""
    from delfin.agent.swarm import realrun
    monkeypatch.setattr(W, "outbound_secret_reason", lambda _payload: "")
    if target == "secret_in":
        monkeypatch.setattr(realrun, "secret_in", _raise)
    else:
        monkeypatch.setattr(W, "_known_secret_values", _raise)
    out = _call(QUERY_TOOL, {"query": "ORCA 6.0 release date"}, perms)
    assert registry.calls == [], "arguments went to the server unchecked"
    assert "could not be checked" in out, out[:300]
