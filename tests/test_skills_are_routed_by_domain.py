"""Audit item 15: skills are routed by the DOMAIN of the work.

The catalogue is pasted into the ``skill`` tool's description on every
request, so its size is a per-request cost and its content is a per-request
claim about what the session can follow. Two measured defects live there:

* The curated set carries seven different ``domains:`` vocabularies
  (``code``, ``office``, ``data``, ``research``, ``web``, ``agent``,
  ``[descriptors, workflows]``, ``chemistry``), and matching is exact
  string membership against a session domain of ``office`` or ``code``.
  Fourteen of the seventy-two shipped playbooks therefore match NO
  session at all: ``ensemble-crestandcenso`` declares ``chemistry`` and is
  hidden from every session, including one running CREST.
* A ``code`` session is one bucket, so a session in a Python repository
  with no chemistry in it is offered the forty-odd ORCA/xTB playbooks it
  cannot execute a step of, and pays for the listing every turn.

The router: a skill declares one of four domains (``chemistry``, ``code``,
``office``, ``general``); a session is offered ``general`` plus its own.
Detection is the folder's kind -- a handful of ``exists()`` calls, no model
call -- and it fails OPEN: a workspace that cannot be inspected keeps the
wider catalogue, and every skill stays reachable by exact name.

Red on ``origin/main`` for the reasons named in each docstring; the two
``..._is_unchanged`` cases are the control that passes on both.
"""

from __future__ import annotations

import json
import threading
import types
from pathlib import Path

import pytest

from delfin.agent import skills as S

PACK = Path(S.__file__).resolve().parent / "pack" / "skills"

#: A chemistry workspace: what a DELFIN run directory or a DELFIN checkout
#: has and a plain repository does not.
CHEMISTRY_MARKERS = ("CONTROL.txt", "calc", "archive")
#: A plain code workspace: a Python repository with no chemistry in it.
CODE_MARKERS = (".git", "src")


def _workspace(tmp_path: Path, kind: str) -> Path:
    ws = tmp_path / kind
    ws.mkdir(parents=True)
    markers = CHEMISTRY_MARKERS if kind == "chemistry" else CODE_MARKERS
    for marker in markers:
        target = ws / marker
        if marker.endswith(".txt"):
            target.write_text("! PBE0 def2-SVP\n", encoding="utf-8")
        else:
            target.mkdir()
    return ws


def _names(skills) -> set[str]:
    return {s.name for s in skills}


def _offered(ws: Path) -> set[str]:
    """What the session gets told exists. api_client passes domain="code"
    for every technical session, whatever the folder holds, so that is the
    call the product actually makes."""
    return _names(S.discover_skills(ws, domain="code"))


# ---------------------------------------------------------------------------
# The declaration vocabulary is the four the router routes on
# ---------------------------------------------------------------------------

def test_no_shipped_skill_declares_a_domain_no_session_can_match():
    """RED on main: 14 of 72 shipped skills match no session at all.

    ``ensemble-crestandcenso`` declares ``domains: chemistry`` while every
    technical session arrives as ``domain="code"``, so the CREST playbook
    is offered to nobody -- not even to the session running CREST. On main
    this fails naming ``ensemble-crestandcenso``, ``web-cite``,
    ``descriptors-steric`` and eleven more.
    """
    routable = {"chemistry", "code", "office", "general"}
    stranded = sorted(
        s.name for s in S.discover_skills()
        if not (set(s.domains) & routable))
    assert not stranded, f"skills no session can be offered: {stranded}"


# ---------------------------------------------------------------------------
# A chemistry session
# ---------------------------------------------------------------------------

def test_a_chemistry_session_is_offered_the_chemistry_playbooks(tmp_path):
    """RED on main: the skills that declare ``chemistry`` are offered to no
    session, so a chemistry workspace does not get them either."""
    offered = _offered(_workspace(tmp_path, "chemistry"))
    assert "ensemble-crestandcenso" in offered
    assert "casscf-setup" in offered
    assert "orca-ts-workflow" in offered


def test_a_chemistry_session_is_not_offered_the_office_playbooks(tmp_path):
    """RED on main for the first assertion (``ensemble-crestandcenso`` is
    missing there); the office half is the control inside the same view."""
    offered = _offered(_workspace(tmp_path, "chemistry"))
    assert "ensemble-crestandcenso" in offered
    assert not offered & {"fill-form", "reconcile-tables",
                          "spreadsheet-report"}


def test_the_general_half_is_offered_in_every_domain(tmp_path):
    """RED on main: ``approach-a-task`` declares ``code, data, web,
    general`` and the web/research discipline playbooks (``web-cite``,
    ``verify-before-report``) match nothing, so they reach neither half."""
    chem = _offered(_workspace(tmp_path, "chemistry"))
    code = _offered(_workspace(tmp_path, "code"))
    office = _names(S.discover_skills(tmp_path, domain="office"))
    for name in ("approach-a-task", "verify-before-report", "web-cite"):
        assert name in chem, name
        assert name in code, name
        assert name in office, name


# ---------------------------------------------------------------------------
# A plain code session: the catalogue it is charged for shrinks
# ---------------------------------------------------------------------------

def test_a_plain_code_session_is_not_offered_the_chemistry_playbooks(tmp_path):
    """RED on main: one ``code`` bucket, so a Python repository with no
    chemistry in it is offered ``casscf-setup`` and thirty-nine more playbooks
    whose first step calls a tool that has nothing to work on there."""
    offered = _offered(_workspace(tmp_path, "code"))
    assert "casscf-setup" not in offered
    assert "orca-ts-workflow" not in offered
    # What a code session DOES work on stays.
    assert {"code-find-the-cause", "git-errors", "pr", "push"} <= offered


def test_a_code_session_is_offered_fewer_skills_than_a_chemistry_one(tmp_path):
    """RED on main: both folders resolve to the same bucket, so the two
    counts are equal there. This is the token claim in counts; the token
    claim itself is the request-level test below."""
    chem = _offered(_workspace(tmp_path, "chemistry"))
    code = _offered(_workspace(tmp_path, "code"))
    assert len(code) < len(chem)
    assert len(code) <= 35, f"code session still offered {len(code)} skills"


# ---------------------------------------------------------------------------
# Request level: what the model is actually charged
# ---------------------------------------------------------------------------

def _skill_description(client) -> str:
    """The ``skill`` tool description of the request the turn built."""
    for tool in client.captured["tools"] or ():
        fn = tool.get("function", {})
        if fn.get("name") == "skill":
            return fn.get("description", "")
    raise AssertionError("the turn advertised no `skill` tool")


def _client_for(workspace: Path):
    """A real OpenAIClient over a stub provider, driven one turn, with the
    provider request captured. Same construction as
    test_two_hundred_skills_through_the_public_path.py: the claim is about
    the request a session sends, not about a helper's return value."""
    from delfin.agent import api_client as A

    captured: dict = {}

    class _Stream:
        def __iter__(self):
            delta = types.SimpleNamespace(content="ok", tool_calls=None)
            yield types.SimpleNamespace(
                usage=types.SimpleNamespace(prompt_tokens=5,
                                            completion_tokens=1),
                choices=[types.SimpleNamespace(
                    delta=delta, finish_reason="stop")])

        def close(self):
            pass

    class _Stub:
        class chat:
            class completions:
                @staticmethod
                def create(**kw):
                    if kw.get("stream"):
                        captured["tools"] = kw.get("tools")
                        return _Stream()
                    raise AssertionError("the turn must stream")

    c = A.OpenAIClient.__new__(A.OpenAIClient)
    c.client = _Stub()
    c.model = "test.model"
    c._provider = "kit"
    c._base_url = "https://example.invalid/api/v1"
    c._api_key = "x"
    c.effort = ""
    c._permissions = A.KitToolPermissions(workspace=workspace, agent_role="")
    c.on_model_switched = None
    c._steer_lock = threading.Lock()
    c._steer_queue = []
    c._run_notes = []
    c.captured = captured
    return c


def _drive_turn(monkeypatch, workspace: Path) -> str:
    """One real turn through ``stream_message`` over a stub provider;
    returns the ``skill`` tool description of the request it built."""
    client = _client_for(workspace)
    client._stop_flag = False
    for ev in client.stream_message(
            system="s",
            messages=[{"role": "user", "content": "fix the failing test"}],
            max_tokens=32):
        if getattr(ev, "type", "") == "text_delta":
            break
    return _skill_description(client)


def test_the_skill_listing_costs_fewer_tokens_in_a_plain_code_session(
        monkeypatch, tmp_path):
    """RED on main: the same catalogue is advertised to both folders, so the
    two listings cost the same number of tokens there.

    Measured on the request the turn built, through the client that builds
    it -- the listing is appended to the ``skill`` schema per request, so a
    token saved here is saved on every turn of that session.
    """
    from delfin.agent.api_client import estimate_schema_tokens as est

    chem = _drive_turn(monkeypatch, _workspace(tmp_path, "chemistry"))
    code = _drive_turn(monkeypatch, _workspace(tmp_path, "code"))
    chem_tokens = est({"name": "skill", "description": chem})
    code_tokens = est({"name": "skill", "description": code})
    assert code_tokens < chem_tokens, (
        f"code listing {code_tokens} tokens, chemistry {chem_tokens}: "
        "a plain code session is still charged the whole catalogue")


# ---------------------------------------------------------------------------
# Reachability: routing narrows advertising, never the name
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("kind", ["code", "chemistry"])
def test_every_shipped_skill_is_reachable_by_its_name(tmp_path, kind):
    """RED on main for the fourteen stranded skills, which are refused there
    by name too -- ``applies_to("code")`` is false for a skill that declares
    ``research`` or ``data``, so a session cannot even ask for them.

    Routing decides what is ADVERTISED. A name said out loud is an
    instruction, and it still loads, in either technical workspace, for
    every non-office skill. The office half stays refused: those steps call
    tools the technical role is denied.
    """
    from delfin.agent import api_client as A

    perms = A.KitToolPermissions(workspace=_workspace(tmp_path, kind),
                                 agent_role="")
    client = A._DocToolExecutor.__new__(A._DocToolExecutor)
    shipped = S.discover_skills()
    assert shipped, "the shipped catalogue is empty"
    for sk in shipped:
        out = json.loads(client._execute_skill({"name": sk.name}, perms))
        if "office" in sk.domains and "general" not in sk.domains:
            assert "error" in out, f"{sk.name} ran in a technical session"
            continue
        assert out.get("status") == "ok", f"{sk.name}: {out}"


def test_a_technical_session_still_cannot_run_an_office_playbook(tmp_path):
    """Control: passes on main and on the branch. The half the role cannot
    execute stays refused, by name as well as by omission."""
    from delfin.agent import api_client as A

    perms = A.KitToolPermissions(workspace=_workspace(tmp_path, "code"),
                                 agent_role="")
    client = A._DocToolExecutor.__new__(A._DocToolExecutor)
    out = json.loads(client._execute_skill({"name": "fill-form"}, perms))
    assert "error" in out and "fill-form" in out["error"]


def test_an_office_session_is_still_not_offered_chemistry(tmp_path):
    """Control: passes on main and on the branch."""
    offered = _names(S.discover_skills(tmp_path, domain="office"))
    assert "casscf-setup" not in offered
    assert "reconcile-tables" in offered


# ---------------------------------------------------------------------------
# Cheap and deterministic: no model call, no clock, no host state
# ---------------------------------------------------------------------------

def test_detection_never_asks_a_model(monkeypatch, tmp_path):
    """RED on main is not the point here; the CONSTRAINT is: the routing
    decision must be pure folder inspection. Any provider client touched
    while deciding fails the test."""
    import delfin.agent.api_client as A

    def _no_client(*a, **k):
        raise AssertionError("domain detection must not build a client")

    monkeypatch.setattr(A, "OpenAIClient", _no_client)
    chem = _offered(_workspace(tmp_path, "chemistry"))
    code = _offered(_workspace(tmp_path, "code"))
    assert "ensemble-crestandcenso" in chem
    assert "ensemble-crestandcenso" not in code


def test_the_same_two_folders_always_route_the_same_way(tmp_path):
    """Deterministic: two runs over the same pair of folders agree exactly."""
    a, b = tmp_path / "a", tmp_path / "b"
    for root in (a, b):
        for kind in ("chemistry", "code"):
            sub = root / kind
            sub.mkdir(parents=True)
            (sub / "CONTROL.txt").write_text("! B3LYP\n", encoding="utf-8")
            (sub / "calc").mkdir()
            (sub / ".git").mkdir()
    assert _offered(a / "chemistry") == _offered(b / "chemistry")
    assert _offered(a / "code") == _offered(b / "code")


def test_an_uninspectable_workspace_keeps_the_wider_catalogue(tmp_path):
    """Fail OPEN. A caller that hands over no folder cannot be told its
    domain, and hiding a playbook it does have is worse than advertising one
    it will not use. This is also what the existing callers that pass
    ``domain="code"`` with no workspace rely on."""
    no_ws = _names(S.discover_skills(None, domain="code"))
    assert "casscf-setup" in no_ws
    missing = tmp_path / "does-not-exist"
    assert _names(S.discover_skills(missing, domain="code")) == no_ws


# ---------------------------------------------------------------------------
# One registry: the router lives with the matcher, not beside it
# ---------------------------------------------------------------------------

def test_the_router_is_the_pointer_module_not_a_second_one():
    """The audit names ``skill_pointers.py`` as the place. The domain
    vocabulary must be defined THERE and read by the loader, so there is one
    list of domains to keep true -- not a copy in the loader."""
    from delfin.agent import skill_pointers as P

    assert P.DOMAIN_CHEMISTRY == "chemistry"
    assert P.DOMAIN_CODE == "code"
    assert P.DOMAIN_OFFICE == "office"
    assert P.DOMAIN_GENERAL == "general"
    assert set(P.SKILL_DOMAINS) == {"chemistry", "code", "office", "general"}
    # The loader routes through it rather than carrying its own table.
    text = (Path(S.__file__)).read_text(encoding="utf-8")
    assert "skill_pointers" in text, "skills.py does not use the router"


def test_a_legacy_or_misspelt_domain_fails_open(tmp_path):
    """A user skill that declares a domain the router does not know must
    stay visible: hiding every session's skills because of one typo is the
    failure this module's whole front-matter history argues against."""
    ws = _workspace(tmp_path, "code")
    (ws / ".delfin" / "skills").mkdir(parents=True)
    (ws / ".delfin" / "skills" / "mine.md").write_text(
        "---\nname: mine\ndomains: [kitchen-sink]\n---\n# Mine\n> Body.\n",
        encoding="utf-8")
    assert "mine" in _names(S.discover_skills(ws, domain="code"))
    assert S.get_skill("mine", ws).applies_to("code")


pytestmark = pytest.mark.usefixtures("workspace_skills_trusted")


# --- mutant killers for skill_pointers.py:177,182 ---
# The land gate flips each decisive line of the router one at a time; a
# mutant survives when no test fails. These two cases kill the survivors
# in is_chemistry_workspace: the workspace is None branch and the
# except OSError branch. Each asserts the EXACT boolean, so flipping
# the return fails the test. RED on origin/main: the function does not
# exist there, so the call raises -- the reason the gate asks for.

import delfin.agent.skill_pointers as sp


def test_a_none_workspace_is_not_a_chemistry_workspace():
    """None is not a chemistry workspace: the None branch returns False.

    Killing the line-177 mutant (flip_return): with return True the
    call answers True and is False fails."""
    assert sp.is_chemistry_workspace(None) is False


def test_an_unreadable_workspace_is_not_a_chemistry_workspace():
    """A folder that cannot be looked at is not a chemistry workspace.

    Killing the line-182 mutant (flip_return on except OSError): the
    fake Path raises OSError inside the try, the mutant returns True and
    is False fails. Routing by an unreadable path would hide the
    technical catalogue behind a permission error."""
    import pytest as _pytest

    real_path = sp.Path

    def exploding_path(target):
        raise OSError("cage: unreadable")

    sp.Path = exploding_path
    try:
        assert sp.is_chemistry_workspace("/some/workspace") is False
    finally:
        sp.Path = real_path
