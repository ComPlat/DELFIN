"""The ELN playbooks' tools are callable by the preset, and a checked
scheme must cover the SMILES actually written (package f991, 2026-12-03).

Five retrospective-review findings; the three the product can close
without touching its own safety layer are pinned here, each through the
entry point the specialist actually runs:

* ``eln-take-over-scheme.md`` / ``eln-create-sample.md`` tell the
  specialist to run ``geometry_build_smiles`` (and to read a PDF or an
  image first), but the ``chemotion-eln`` preset's tool list did not
  contain those names -- the documented path could not be walked. The
  test derives the preset's real permission profile (the same
  ``_derive_perms`` the subagent spawner calls) and asks the same
  question the tool dispatch asks (``_session_tool_refusal``) for every
  tool each playbook names. Falsifying input: drop one tool from the
  preset's ``tools:`` line, or mention a tool in a playbook nobody
  grants. (item 1)
* A reaction draft carrying ``materials`` was certified by a check of
  the ``scheme`` argument only: a materials entry with a SMILES the
  checked scheme lacks sailed through with ``scheme_checked: true`` --
  the misread-ring scenario the check exists for. ``eln_draft`` now
  refuses with ``code: scheme_mismatch`` and files nothing. (item 3)
* ``fields`` passed unknown keys straight through, and one of those keys
  was ``scheme_check`` -- so the verdict dict went to Chemotion's create
  endpoint, and a caller could assert ``{"ok": true}`` in it without
  checking anything. ``draft_body`` refuses the key; the verdict reaches
  the ledger through a channel only the checked path can set. (item 4)

The two findings that live in the agent's own safety layer (the gate's
read-only allowlist) and in a playbook file (item 2) stay as the strict
xfail in test_a_scheme_read_from_a_page_is_checked_before_any_draft.py
and as patches named in scratch/PR.md -- applying them is a person's
call, by design.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import pytest

from _eln_fake import FAKE_URL, FakeELN

REPO = Path(__file__).resolve().parents[1]
SKILLS = REPO / "delfin" / "agent" / "pack" / "skills"
PRESET_FILE = (REPO / "delfin" / "agent" / "pack" / "agents"
               / "chemotion-eln_subagent.md")

VALID_SCHEME = {"reactants": ["c1ccccc1B(O)O", "CCl"],
                "reagents": ["[K+].[K+].O=C([O-])[O-]"],
                "products": ["CCc1ccccc1"],
                "source": "page 3, scheme 2"}


@pytest.fixture
def home(tmp_path, monkeypatch):
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("DELFIN_LAB_DIR", str(tmp_path / "lab"))
    monkeypatch.setenv("DELFIN_PERSON", "alice")
    monkeypatch.setenv("DELFIN_ELN_URL", FAKE_URL)
    monkeypatch.delenv("DELFIN_AGENT_SESSION", raising=False)
    from delfin.agent import trust_store
    trust_store.forget_cached_keys()
    from delfin.agent import credentials
    credentials.set_credential("CHEMOTION_API_TOKEN", "chemtoken_secret_XYZ",
                               store="file")
    # A create is SENT only once a capture of its shape exists
    # (delfin.lab.eln_probe), so the precondition is established the way an
    # operator establishes it: by probing the instance once.
    from _eln_fake import seed_captures
    monkeypatch.setenv("DELFIN_ELN_CAPTURE",
                       seed_captures(tmp_path / "captures"))
    return tmp_path


def _draft_call(fake: FakeELN, **extra) -> dict:
    """One eln_draft through the executor the ops server dispatches to.

    ``fake.send`` rides the documented ``_transport`` hook, so the fake server
    answers every read the draft makes. It has to: a draft that names a
    structure LOOKS IT UP before filing, and without the transport that
    lookup would leave the process for a URL nobody started.
    """
    from delfin.lab import eln_tools
    args = {"element": "reaction", "name": "t", "collection_id": 3,
            "_transport": fake.send}
    args.update(extra)
    return json.loads(eln_tools.execute("eln_draft", args, None))


# ---------------------------------------------------------------------------
# item 1 -- every tool an ELN playbook names is callable by the preset
# ---------------------------------------------------------------------------

def _preset_child_perms():
    """The chemotion-eln preset's REAL permission profile, as the spawner
    derives it (not a regex over the markdown)."""
    from delfin.agent import subagents as SA
    from delfin.agent.api_client import KitToolPermissions
    preset = SA._build_preset_registry()["chemotion-eln"]
    parent = KitToolPermissions(workspace=REPO)
    child = SA._derive_perms(parent, preset.mode, preset_tools=preset.tools,
                             preset_name=preset.name)
    return child.session_allowed_tools


def _playbook_tool_names() -> dict[str, set[str]]:
    """Tools each ELN playbook instructs the specialist to call: the
    backticked snake_case names that are real DELFIN tools."""
    from delfin.agent import subagents as SA
    known = SA._known_preset_tool_names()
    out = {}
    for p in sorted(SKILLS.glob("eln-*.md")):
        toks = set(re.findall(r"`([a-z_]{3,})`", p.read_text(encoding="utf-8")))
        out[p.name] = {t for t in toks if t in known}
    return out


def test_every_tool_an_eln_playbook_names_is_callable_by_the_preset():
    """One source of truth: the playbooks document tools, the preset must
    grant exactly those (plus its own).

    Falsifying input: remove geometry_build_smiles from the preset's
    tools: line -- eln-take-over-scheme.md names it, and the derived
    child refuses it, so this fails. Red on the base for exactly that
    reason (geometry_build_smiles, read_document, view_image missing).
    """
    from delfin.agent.api_client import _session_tool_refusal
    allowed = _preset_child_perms()
    playbooks = _playbook_tool_names()
    assert playbooks, "no ELN playbooks found -- the scan would pass empty"
    # the population this claims over: every eln-*.md playbook shipped
    assert {"eln-take-over-scheme.md", "eln-create-sample.md"} <= set(playbooks)
    for name, tools in playbooks.items():
        for tool in sorted(tools):
            refusal = _session_tool_refusal(tool, allowed, frozenset())
            assert refusal is None, (
                f"{name} instructs calling {tool!r}, but the chemotion-eln "
                f"preset refuses it: {refusal}")


def test_control_the_preset_still_refuses_a_tool_no_playbook_names():
    """The grant is bounded: a tool outside the preset (and named by no
    playbook) must stay refused -- if this passes only because everything
    is allowed, item 1 widened the preset past its purpose."""
    from delfin.agent.api_client import _session_tool_refusal
    allowed = _preset_child_perms()
    named = set().union(*_playbook_tool_names().values())
    assert "bash" not in named
    assert _session_tool_refusal("bash", allowed, frozenset()) is not None


# ---------------------------------------------------------------------------
# item 3 -- the check must cover the SMILES actually written
# ---------------------------------------------------------------------------

def test_materials_carrying_an_uncalled_smiles_are_refused_and_nothing_filed(home):
    """A passed scheme check that does not cover a written material is
    the rubber-stamp the check exists to prevent.

    Falsifying input: materials whose product SMILES (phenetole) is not
    in the checked scheme (biphenyl). The draft must be refused with
    code scheme_mismatch naming that SMILES, and the ledger must stay
    empty.
    """
    from delfin.lab import eln_write
    fake = FakeELN()
    out = _draft_call(
        fake, scheme=VALID_SCHEME,
        materials={"reactants": [{"smiles": "c1ccccc1B(O)O"},
                                 {"smiles": "CCl"}],
                   "products": [{"smiles": "CCOc1ccccc1"}]})
    assert out.get("code") == "scheme_mismatch", out
    assert "CCOc1ccccc1" in json.dumps(out)
    assert eln_write.pending() == []


def test_the_mismatch_refusal_needs_no_eln_server(home, monkeypatch):
    """The comparison is local (checked set vs written SMILES), so it
    fires before any connection: with no ELN address configured the
    answer is still scheme_mismatch, never a connection/config error.

    Falsifying input: DELFIN_ELN_URL unset. On the base this call died
    on 'no ELN address configured' BEFORE any materials comparison.
    """
    monkeypatch.delenv("DELFIN_ELN_URL")
    out = _draft_call(
        FakeELN(), scheme=VALID_SCHEME,
        materials={"products": [{"smiles": "CCOc1ccccc1"}]})
    assert out.get("code") == "scheme_mismatch", out


@pytest.mark.parametrize("materials", [
    {"products": [{"SMILES": "CCOc1ccccc1"}]},
    {"products": [{"molecule": {"smiles": "CCOc1ccccc1"}}]},
    {"products": [{"cano_smiles": "CCOc1ccccc1"}]},
    {"products": {"p1": {"smiles": "CCOc1ccccc1"}}},
], ids=["upper-case key", "nested molecule", "cano_smiles", "dict of dicts"])
def test_a_smiles_spelled_another_way_is_still_compared(home, materials):
    """The comparison read only the key ``smiles`` at the first level, so the
    same unchecked structure spelled any other way filed under the checked
    flag (measured in the review of #1018: needs_approval, scheme_checked
    true). Every spelling is compared."""
    out = _draft_call(FakeELN(), scheme=VALID_SCHEME, materials=materials)
    assert out.get("code") == "scheme_mismatch", out


def test_control_materials_the_scheme_covers_still_file_normally(home):
    """The behaviour every caller relies on: materials drawn from the
    checked scheme (here one re-ordered spelling, canonicalised to the
    same structure) pass the comparison and reach needs_approval."""
    out = _draft_call(
        FakeELN(), scheme=VALID_SCHEME,
        materials={"reactants": [{"smiles": "ClC"}],
                   "products": [{"smiles": "c1ccccc1CC"}]})
    assert out.get("code") == "needs_approval", out


def test_control_id_referenced_materials_add_no_obligation(home):
    """The shape the take-over route actually writes -- materials by ELN
    id, no SMILES at all -- carries nothing to compare and is untouched
    by the new check."""
    out = _draft_call(FakeELN(), scheme=VALID_SCHEME,
                      materials={"reactants": [12], "products": [34]})
    assert out.get("code") == "needs_approval", out


# ---------------------------------------------------------------------------
# item 2 -- the take-over playbook must send the specialist to check_scheme
# ---------------------------------------------------------------------------

def test_the_take_over_playbook_checks_the_scheme_before_any_draft():
    """The playbook that walks the take-over route must document the check.

    Falsifying input: eln-take-over-scheme.md as shipped -- it tells the
    specialist to build each structure but never to run check_scheme or
    pass eln_draft a scheme argument, so the documented path drafts
    without the guard the tool provides.
    """
    text = (SKILLS / "eln-take-over-scheme.md").read_text(encoding="utf-8")
    assert "check_scheme" in text, (
        "the take-over playbook never names the checker the product "
        "provides: the documented path drafts unchecked")
    assert "scheme" in text and "eln_draft" in text


# ---------------------------------------------------------------------------
# item 4 -- the verdict is not an API field and not forgeable via fields
# ---------------------------------------------------------------------------

def test_a_forgeable_verdict_in_fields_is_refused_and_nothing_filed(home):
    """fields used to pass unknown keys straight through, so a caller
    could put scheme_check {"ok": true} there and have the ledger stamp
    scheme_checked: true for a scheme nobody checked. draft_body now
    refuses the key outright.

    Falsifying input: a plain draft (no scheme argument -- nothing was
    checked) whose fields carry a hand-written scheme_check. On the base
    this reached needs_approval and the record said scheme_checked: true.
    """
    from delfin.lab import eln_write
    fake = FakeELN()
    out = _draft_call(fake, fields={
        "name": "t", "collection_id": 3,
        "scheme_check": {"ok": True, "source": "trust me"}})
    assert out.get("code") == "refused_not_api_field", out
    assert eln_write.pending() == []


def test_control_a_plain_draft_still_carries_only_api_fields(home):
    """No scheme argument, no scheme_check: the body the create endpoint
    receives holds name/collection_id/materials only -- the filter does
    not eat legitimate fields."""
    out = _draft_call(FakeELN(), fields={"name": "t", "collection_id": 3,
                                         "materials": {"reactants": [7]}})
    assert out.get("code") == "needs_approval", out
    body = out["draft"]["body"]
    assert body["name"] == "t" and body["collection_id"] == 3
    assert "scheme_check" not in body


# ---------------------------------------------------------------------------
# the documented JSON-string shape of `materials` through the MCP entry point
# ---------------------------------------------------------------------------

def test_materials_passed_as_the_documented_json_string_are_still_checked(home):
    """``tool_eln_draft`` documents ``materials`` as a JSON object STRING, so
    that is the shape a specialist sends. The mismatch check must see the
    SMILES in it and refuse; the draft must not be filed empty.

    Falsifying input: materials given as ``'{"products": [{"smiles":
    "CCOc1ccccc1"}]}'`` -- the documented shape -- against a scheme whose
    product is ``CCc1ccccc1``. Found by a real run of the product: the
    string reached ``_draft`` unparsed, ``_materials_beyond_checked_scheme``
    returned [] for it, and ``draft_body`` then dropped it, so the draft was
    filed with NO materials and NO refusal -- quieter than a wrong draft.
    """
    from delfin.ops_server import server
    out = json.loads(server.tool_eln_draft(
        element="reaction", name="t", collection_id=3,
        materials=json.dumps({"products": [{"smiles": "CCOc1ccccc1"}]}),
        scheme=json.dumps(VALID_SCHEME)))
    assert out.get("code") == "scheme_mismatch", out
    assert "CCOc1ccccc1" in json.dumps(out)


def test_control_materials_as_the_documented_json_string_still_file_normally(home):
    """The documented string shape that the scheme covers keeps working:
    the parse must not turn a legitimate string into a refusal, and the
    materials must reach the draft body."""
    from delfin.ops_server import server
    out = json.loads(server.tool_eln_draft(
        element="reaction", name="t", collection_id=3,
        materials=json.dumps({"reactants": [7, 8]}),
        scheme=json.dumps(VALID_SCHEME)))
    assert out.get("code") == "needs_approval", out
    assert out["draft"]["body"].get("materials") == {"reactants": [7, 8]}, out


def test_a_materials_string_that_is_not_json_is_refused_not_silently_dropped(home):
    """A malformed materials string is a caller error with an answer, like a
    malformed ``scheme`` (``code: bad_scheme``), never a draft filed without
    the materials the person was shown a count of."""
    from delfin.ops_server import server
    out = json.loads(server.tool_eln_draft(
        element="reaction", name="t", collection_id=3,
        materials="{not json", scheme=json.dumps(VALID_SCHEME)))
    assert out.get("code") == "bad_materials", out
    assert "draft" not in out, out


def test_the_writer_refuses_a_non_object_materials_from_any_route(home):
    """Defence in depth behind the entry point: a non-object ``materials``
    reaching ``draft_body`` directly is refused with ``bad_materials``, not
    dropped. This is the second route -- ``eln_tools.execute`` is public --
    and before the fix it silently produced an empty draft here.

    Falsifying input: ``materials='{"reactants": [7]}'`` as a STRING passed
    straight to the executor, bypassing ``tool_eln_draft``.
    """
    from delfin.lab import eln_tools
    out = json.loads(eln_tools.execute("eln_draft", {
        "element": "reaction", "name": "t", "collection_id": 3,
        "materials": '{"reactants": [7]}',
        "scheme": VALID_SCHEME}, None))
    assert out.get("code") == "bad_materials", out
    # The executor's refusal envelope always carries a ``draft`` key; the
    # contract is that no draft BODY was built, so nothing can be approved.
    assert not (out.get("draft") or {}).get("body"), out


def test_control_an_empty_vessel_draft_is_still_legal(home):
    """The behaviour the writer must keep: NO materials at all is a legal
    draft -- a person may want the empty vessel first -- so the new refusal
    must fire on a wrong shape only, never on absence."""
    from delfin.lab import eln_tools
    out = json.loads(eln_tools.execute("eln_draft", {
        "element": "reaction", "name": "t", "collection_id": 3}, None))
    assert out.get("code") == "needs_approval", out
    assert "materials" not in out["draft"]["body"], out
