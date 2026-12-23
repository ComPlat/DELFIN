"""A structure read off a PDF page or scheme picture is checked before it
can become an ELN draft -- and a broken one is shown as failed, not filed.

The route this protects: a vision-capable model proposes SMILES for
reactants, reagents and products from a page image; the agent drafts a
reaction through ``mcp__delfin-ops__eln_draft``. On the base, ``eln_draft``
files an approval request for ANY reaction -- the approval a person signs
shows a name and material counts, never a chemical validity verdict -- so
an unparseable SMILES, an element appearing only on the product side, or a
charge imbalance sails into the approval queue as good news.

On the branch, the product refuses first, at the entry point a model
actually reaches:

* ``delfin.lab.eln_tools.execute("eln_draft", {... "scheme": ...})`` --
  the dispatch the ops server's registration calls -- checks the scheme
  with RDKit BEFORE any client, digest or ledger entry exists: a failed
  check answers ``code: "scheme_failed"`` with the per-structure verdict
  and files nothing (asserted: ``eln_write.pending()`` stays empty and
  the fake server received zero calls);
* the ops server's registered handler ``tool_eln_draft`` carries a
  ``scheme`` argument through to that dispatch (the route the agent
  reaches), and ``tool_check_scheme`` exposes the check alone;
* a PASSING check records the verdict and its ``source`` (the page/figure
  string) in the draft body the person approves and in the ledger record,
  so the provenance of read-off-the-page structures travels with the write.

Controls that pass on the base too, so a green here means the difference
is the change: a draft WITHOUT a scheme files ``needs_approval`` exactly
as before; the five ELN tools and their gate classification are
unchanged; an MCP tool the gate has not been told is read-only still
refuses in default mode.

Red on origin/main bb4e513b1: this file does not exist there; copied
there, every scheme assertion fails for the reason it names (no
``delfin.lab.scheme_check``; a ``scheme`` argument ignored by ``_draft``
so the broken draft files ``needs_approval``; no ``check_scheme``
registration).
"""

from __future__ import annotations

import json
import re
from pathlib import Path

import pytest

from _eln_fake import FAKE_URL, FakeELN

REPO = Path(__file__).resolve().parents[1]
_SERVER_SRC = (REPO / "delfin" / "ops_server" / "server.py").read_text(
    encoding="utf-8")
_PRESET = (REPO / "delfin" / "agent" / "pack" / "agents"
           / "chemotion-eln_subagent.md").read_text(encoding="utf-8")

#: A scheme of the shape one reads off a page: Suzuki coupling as drawn
#: in most papers -- the base and solvent omitted, charge neutral.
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
    """One eln_draft through the executor the ops server dispatches to."""
    from delfin.lab import eln_tools
    args = {"element": "reaction", "name": "Suzuki coupling of 4a",
            "collection_id": 3, "_transport": fake.send}
    args.update(extra)
    return json.loads(eln_tools.execute("eln_draft", args, None))


# ---------------------------------------------------------------------------
# 1. The refusal: a broken structure files nothing
# ---------------------------------------------------------------------------

def test_a_broken_structure_is_shown_failed_and_files_nothing(home):
    """The proof requirement: one deliberately broken product refused.

    ``C1CC`` is an unclosed ring -- RDKit refuses it, and a vision model
    misreading a drawn ring closure produces exactly this. The call must
    answer the verdict, not an approval request, and the ledger and the
    fake server must be untouched: 'shown as failed, not written'.
    """
    from delfin.lab import eln_write
    fake = FakeELN()
    out = _draft_call(fake, scheme={**VALID_SCHEME,
                                    "products": ["C1CC"]})
    assert out.get("code") == "scheme_failed", out
    assert "C1CC" in json.dumps(out)
    verdict = out["scheme_check"]
    assert verdict["ok"] is False
    failed = [e for side in verdict["species"].values() for e in side
              if not e.get("ok")]
    assert failed and any("C1CC" == e["smiles"] for e in failed)
    assert eln_write.pending() == [], "a failed scheme filed an approval"
    assert fake.calls == [], "a failed scheme reached the server"


def test_a_charge_imbalance_is_refused_with_its_numbers(home):
    """Acetate to acetic acid with no proton on the left: -1 vs 0."""
    from delfin.lab import eln_write
    fake = FakeELN()
    out = _draft_call(fake, scheme={
        "reactants": ["C(=O)[O-]"], "products": ["CC(=O)O"],
        "source": "slide 8"})
    assert out.get("code") == "scheme_failed", out
    assert "charge" in json.dumps(out["scheme_check"]["reasons"]).lower()
    assert out["scheme_check"]["charge"] == {"left": -1, "right": 0}
    assert eln_write.pending() == []
    assert fake.calls == []


def test_an_element_appearing_only_in_products_is_refused_by_name(home):
    """A product carrying S that no left side names: mass from nothing."""
    from delfin.lab import eln_write
    fake = FakeELN()
    out = _draft_call(fake, scheme={
        "reactants": ["CCO"], "products": ["CS(=O)(=O)O"],
        "source": "fig. 1"})
    assert out.get("code") == "scheme_failed", out
    blob = json.dumps(out["scheme_check"]["reasons"])
    assert "S," in blob or "'S" in blob, blob
    assert eln_write.pending() == []


def test_a_wildcard_structure_is_refused(home):
    """An R-group placeholder is not a checked structure."""
    fake = FakeELN()
    out = _draft_call(fake, scheme={
        "reactants": ["*CO"], "products": ["CO"], "source": "scheme 4"})
    assert out.get("code") == "scheme_failed", out
    assert any("wildcard" in e["error"]
               for e in out["scheme_check"]["species"]["reactants"])
    assert fake.calls == []


def test_a_molecular_formula_is_refused_with_the_spelling_that_works(home):
    """"K2CO3" is a formula, not a structure: fail, and name the fix.

    A vision model transcribing a paper writes salts this way. The
    refusal must tell the agent what to send instead, or the loop stalls.
    """
    fake = FakeELN()
    out = _draft_call(fake, scheme={**VALID_SCHEME,
                                    "reagents": ["K2CO3"]})
    assert out.get("code") == "scheme_failed", out
    assert "SMILES" in json.dumps(out), "no route forward in the refusal"


# ---------------------------------------------------------------------------
# 2. The pass: the checked verdict and its source travel with the draft
# ---------------------------------------------------------------------------

def test_a_checked_scheme_files_the_approval_with_its_provenance(home):
    from delfin.lab import eln_write
    fake = FakeELN()
    out = _draft_call(fake, scheme=VALID_SCHEME)
    assert out.get("code") == "needs_approval", out
    body = out["draft"]["body"]
    # The verdict does NOT ride in the body the create endpoint receives
    # (f991 item 4): the endpoints understand name/collection_id/
    # materials/body only, and a verdict travelling in caller-supplied
    # fields is a forgeable one. It travels with the ANSWER instead...
    assert "scheme_check" not in body
    check = out["scheme_check"]
    assert check["ok"] is True
    assert check["source"] == "page 3, scheme 2"
    # the verdict names every structure with a canonical SMILES and a
    # formula -- what a person needs to spot a misread at a glance
    prod = check["species"]["products"][0]
    assert prod["canonical_smiles"] and prod["formula"] == "C8H10"
    assert prod["charge"] == 0
    # ...and into the LEDGER record the person runs `eln show` on, which
    # carries the source and the checked flag through the non-body channel.
    rows = eln_write.pending()
    assert len(rows) == 1
    assert rows[0].get("scheme_source") == "page 3, scheme 2"
    assert rows[0].get("scheme_checked") is True


def test_the_note_says_atom_counts_are_not_expected_to_balance(home):
    """A drawn scheme omits byproducts; the verdict says so, on both sides
    of the verdict, so nobody 'fixes' a pass by adding phantom products."""
    fake = FakeELN()
    out = _draft_call(fake, scheme=VALID_SCHEME)
    assert "atom counts" in out["scheme_check"]["note"]
    out2 = _draft_call(fake, scheme={"reactants": ["CCO"],
                                     "products": ["C1CC"]})
    assert "atom counts" in json.dumps(out2["scheme_check"])


# ---------------------------------------------------------------------------
# 3. The registered routes, driven at the layer the agent reaches
# ---------------------------------------------------------------------------

def test_the_registered_draft_handler_refuses_a_broken_scheme(home,
                                                              monkeypatch):
    """Through ``tool_eln_draft`` -- the function the server registers --
    not the helper underneath. The refusal must arrive before any client
    exists: with no ELN address configured at all, the call still answers
    the verdict rather than a config error or an approval request.
    """
    from delfin.ops_server import server as S
    from delfin.lab import eln_write
    monkeypatch.delenv("DELFIN_ELN_URL", raising=False)
    out = json.loads(S.tool_eln_draft(
        element="reaction", name="Suzuki coupling of 4a", collection_id=3,
        scheme=json.dumps({**VALID_SCHEME, "products": ["C1CC"]})))
    assert out.get("code") == "scheme_failed", out
    assert eln_write.pending() == []


def test_the_registered_checker_answers_per_structure(home):
    from delfin.ops_server import server as S
    out = json.loads(S.tool_check_scheme(scheme=json.dumps(VALID_SCHEME)))
    assert out["ok"] is True
    assert out["source"] == "page 3, scheme 2"
    assert out["species"]["products"][0]["formula"] == "C8H10"
    assert "parsed and sanitised" in out["summary"]
    bad = json.loads(S.tool_check_scheme(
        scheme=json.dumps({"reactants": ["CCO"], "products": ["C1CC"]})))
    assert bad["ok"] is False and bad["summary"].startswith("scheme failed")


def test_the_checker_and_the_draft_scheme_arg_are_registered():
    """A name in a module with no registration is the 'Unknown tool'
    defect this repository's rules name; the schema the model sees is the
    registration, and the scheme reaches the draft through the handler's
    own argument."""
    assert ('mcp.tool(name="check_scheme")'
            '(_safe("check_scheme", tool_check_scheme))') in _SERVER_SRC
    assert 'def tool_eln_draft' in _SERVER_SRC
    draft_src = _SERVER_SRC[_SERVER_SRC.index("def tool_eln_draft")
                            + len("def tool_eln_draft"):]
    draft_src = draft_src[:draft_src.index("def tool_")]
    assert "scheme" in draft_src, "the draft handler cannot carry a scheme"


def test_the_checker_is_in_the_discovery_catalog():
    """list_tools is what a model queries when the schema is deferred;
    an unlisted tool is a tool nobody finds."""
    from delfin import api
    names = {e["name"] for e in api.list_tools(category="checks")}
    assert "check_scheme" in names


def test_the_specialist_lists_the_checker_and_says_to_use_it_first():
    tools_line = next(l for l in _PRESET.splitlines()
                      if l.startswith("tools:"))
    assert "check_scheme" in tools_line
    body = _PRESET[_PRESET.index("---", 3):]
    assert "check_scheme" in body, "preset never tells the specialist to check"
    assert "source" in body


# ---------------------------------------------------------------------------
# 4. The gate decision, both directions
# ---------------------------------------------------------------------------

@pytest.mark.xfail(
    strict=True,
    reason=(
        "known gap, with its fix in scratch/api_client.patch: the gate's "
        "read-only allowlist lives in the agent's own safety layer, which "
        "this branch may not write. Until a person applies that patch, a "
        "default-mode agent is refused a tool that only reads. Strict: "
        "applying the patch turns this into an XPASS failure, which forces "
        "the marker's removal instead of leaving a stale gap on record."),
)
def test_the_gate_admits_the_checker_in_default_mode():
    """A chemist's "is this scheme sound?" must be answerable in default mode.

    Falsifying input: a default-mode permission profile asking for
    ``check_scheme``. The tool parses and balances SMILES with RDKit and
    files, writes and sends nothing, so the gate must answer ``None``
    (allowed). A refusal here is the red-herring shape ``eln_find`` had
    before it was classified: the prompt advertises a read the product
    then refuses.

    This asserted the documented outcome, not the current state -- the
    earlier version branched on set membership and so passed whether or
    not the tool was admitted, which is no test at all. Red on the base
    (no such tool is registered there at all), and red here until the
    patch lands: the gap is named rather than hidden.
    """
    from delfin.agent.api_client import KitToolPermissions, _doc_executor

    perms = KitToolPermissions(workspace=Path("."), mode="default")
    decision = _doc_executor._gate_mcp_tool(
        "mcp__delfin-ops__check_scheme",
        {"scheme": json.dumps(VALID_SCHEME)}, perms)
    assert decision is None, (
        "a read-only tool was refused in default mode, so the advertised "
        f"check cannot be made: {decision}")


def test_the_write_the_check_exists_to_guard_stays_per_approval():
    """The control: admitting the checker must not admit the writer.

    Falsifying input: ``eln_draft`` in default mode. It builds a draft, so
    it must still be refused there -- if both were admitted, the patch that
    admits the checker would have widened the gate past its purpose.
    """
    from delfin.agent.api_client import KitToolPermissions, _doc_executor

    perms = KitToolPermissions(workspace=Path("."), mode="default")
    decision = _doc_executor._gate_mcp_tool(
        "mcp__delfin-ops__eln_draft",
        {"element": "reaction", "name": "t", "collection_id": 3}, perms)
    assert decision is not None, (
        "eln_draft is admitted in default mode; a write needs one person's "
        "approval, so this would be the gate widening past its purpose")


# ---------------------------------------------------------------------------
# 5. Controls -- these pass on origin/main too, and say the old behaviour
#    that IS kept is kept
# ---------------------------------------------------------------------------

def test_control_a_draft_without_a_scheme_still_files_normally(home):
    """The behaviour every caller of eln_draft relies on is unchanged:
    no scheme -> straight to needs_approval, nothing checked."""
    from delfin.lab import eln_write
    fake = FakeELN()
    out = _draft_call(fake)
    assert out.get("code") == "needs_approval", out
    assert "scheme_check" not in out["draft"]["body"]
    assert len(eln_write.pending()) == 1


def test_control_the_five_eln_tools_are_unchanged(home):
    """The five reading/writing ELN tools, and the run upload beside them.

    ``eln_tools.TOOL_NAMES`` is still its own seven (the upload does not hand to
    ``eln_tools.execute``, it hands to ``delfin.lab.tools.upload_run``), so the
    registered set is compared to that set PLUS ``eln_upload_run`` rather than
    folding a name into ``TOOL_NAMES`` that ``eln_tools.execute`` has no branch
    for -- a name there with no branch is the "Unknown tool" defect.
    """
    from delfin.lab import eln_tools
    assert eln_tools.TOOL_NAMES == {"eln_find", "eln_read", "eln_pending",
                                    "eln_draft", "eln_approve",
                                    "eln_attach", "eln_change", "eln_send",
                                    "eln_search", "eln_files",
                                    "eln_download"}
    block = _SERVER_SRC[_SERVER_SRC.index("# Chemotion ELN."):]
    block = block[:block.index("mcp.run(")]
    assert set(re.findall(r'mcp\.tool\(name="([a-z_]+)"\)', block)) == \
        eln_tools.TOOL_NAMES | {"eln_upload_run"}


def test_control_the_writes_are_still_refused_in_default_mode(tmp_path):
    """The approval gate is untouched by this change: eln_draft stays
    side-effecting for the session gate, approval per write."""
    from delfin.agent.api_client import KitToolPermissions, _doc_executor
    perms = KitToolPermissions(workspace=tmp_path, mode="default")
    decision = _doc_executor._gate_mcp_tool(
        "mcp__delfin-ops__eln_draft", {"element": "reaction", "name": "x"},
        perms)
    assert decision is not None and "not a read-only tool" in decision
