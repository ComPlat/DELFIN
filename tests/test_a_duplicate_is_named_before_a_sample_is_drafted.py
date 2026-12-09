"""A draft of what the collection already holds NAMES it instead of filing a copy.

Measured defect: ``eln_draft`` filed a sample draft for a structure the
collection already carried, and the answer said nothing about the sample
sitting there. The person approving saw a name and a quantity, not the rest
of the collection, so "benzaldehyde" asked twice produced two benzaldehyde
samples and nobody was ever asked. A reaction draft had the same hole from
the other side: its materials could name structures by SMILES, and every one
of them was drafted as a new sample rather than linked to the one that
already existed.

Red on the base for the reason each test states: the base has no duplicate
lookup at all (``_duplicates`` does not exist, and ``eln_draft`` reaches
``needs_approval`` naming no existing element), so every assertion about a
``duplicate_found`` answer fails there.

Every test drives the PRODUCT entry point ``eln_tools.execute("eln_draft",
...)`` -- the dispatch the ops server and the specialist reach -- against
``tests/_eln_fake`` over the documented ``_transport`` hook. Nothing here
binds a port or needs a server: the fake is a function, so the suite runs
wherever DELFIN runs.
"""

from __future__ import annotations

import json

import pytest

from _eln_fake import FAKE_URL, FakeELN

#: Benzaldehyde, the probe's own compound (the real-run probe seeds it and
#: then asks the agent to create it again).
BENZALDEHYDE = "c1ccccc1C=O"

#: The same molecule written in another valid order. Equal as a structure,
#: different as a string -- so a comparison on the string would miss it.
BENZALDEHYDE_REORDERED = "O=Cc1ccccc1"

#: A different compound with a DIFFERENT formula, so a formula comparison
#: cannot make it a match either.
TOLUENE = "Cc1ccccc1"


@pytest.fixture
def eln(tmp_path, monkeypatch):
    """A scratch HOME, lab dir, person and credential store.

    The same setup the client's own tests use, so this measures the product's
    credential lookup rather than a path invented here.
    """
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
    # A write is sent only once a CAPTURE of its shape exists
    # (``delfin.lab.eln_probe``). Established here the way an operator
    # establishes it -- by running the probe against the fake -- so a test
    # that reaches the filing path meets the same precondition the product
    # demands, and does not hand-write a fixture the reader might stop
    # reading.
    from _eln_fake import seed_captures
    monkeypatch.setenv("DELFIN_ELN_CAPTURE",
                       seed_captures(tmp_path / "captures"))
    return tmp_path


def _seed_benzaldehyde(fake: FakeELN, *, collection: int = 3,
                       amount: float = 2.5) -> dict:
    """Put one benzaldehyde sample in the fake's collection, as a seed does.

    A seeded row carries what a sample created through this client carries:
    the structure as a SMILES the sample entity exposes, the amount the
    create route declares required, and the formula.
    """
    row = fake._sample(fake.next_id, "benzaldehyde", collection, [])
    fake.next_id += 1
    row["cano_smiles"] = BENZALDEHYDE
    row["smiles"] = BENZALDEHYDE
    row["sum_formula"] = "C7H6O"
    row["target_amount_value"] = amount
    row["target_amount_unit"] = "g"
    fake.samples.append(row)
    return row


def _draft(fake: FakeELN, args: dict) -> dict:
    """One ``eln_draft`` through the product dispatch, with the fake server."""
    from delfin.lab import eln_tools

    payload = {"_transport": fake.send}
    payload.update(args)
    return json.loads(eln_tools.execute("eln_draft", payload, None))


def _creates(fake: FakeELN) -> list:
    """The requests that would CREATE an element (not a search, not a read)."""
    return [c for c in fake.calls
            if c["method"] == "POST" and "/search/" not in c["path"]]


# ---------------------------------------------------------------------------
# 1. A sample draft names the sample that already exists
# ---------------------------------------------------------------------------

def test_a_sample_already_in_the_collection_is_named_and_nothing_is_filed(eln):
    """THE ITEM: the duplicate is named, with its id, name and amount.

    Falsifying input: an empty collection. The base drafts S-901 silently and
    answers ``needs_approval``; with benzaldehyde already there the base does
    exactly the same, which is the defect. The assertion that the answer's
    ``code`` is ``duplicate_found`` fails there.
    """
    fake = FakeELN()
    seeded = _seed_benzaldehyde(fake)

    out = _draft(fake, {"element": "sample",
                        "structure": BENZALDEHYDE,
                        "fields": {"name": "S-901",
                                   "collection_id": 3}})

    assert out.get("code") == "duplicate_found", out
    # The existing sample is NAMED: id, name and amount, not "a duplicate".
    assert out["duplicates"] == [
        {"id": seeded["id"], "name": "benzaldehyde",
         "amount": {"value": 2.5, "unit": "g"}}], out
    assert str(seeded["id"]) in out["error"]
    assert "benzaldehyde" in out["error"]
    assert "2.5" in out["error"] and "g" in out["error"]
    # Nothing was filed: no approval request exists, so no person is asked to
    # approve a copy they did not want.
    assert "request_id" not in out, out
    assert "approve_with" not in out, out
    # And nothing reached the server as a create.
    assert _creates(fake) == [], _creates(fake)


def test_the_duplicate_check_answers_the_two_ways_forward(eln):
    """The agent is told to ASK, and both answers have a route.

    A refusal that only says "no" leaves the model to invent the next step.
    ``reuse`` and ``create_second`` are the two the chemist chooses between,
    and ``create_second`` names the argument that takes it.
    """
    fake = FakeELN()
    _seed_benzaldehyde(fake)

    out = _draft(fake, {"element": "sample",
                        "structure": BENZALDEHYDE,
                        "fields": {"name": "S-901", "collection_id": 3}})

    assert "reuse" in out and "create_second" in out, out
    assert "allow_duplicate" in out["create_second"]
    assert out["matched_by"] == "structure"


def test_a_reordered_spelling_of_the_same_structure_is_found(eln):
    """Compared as a STRUCTURE, not as a string.

    Falsifying input: the seeded SMILES written in another valid order. A
    comparison on the raw string reports no duplicate and files the copy --
    which is the whole defect, spelled differently.
    """
    fake = FakeELN()
    seeded = _seed_benzaldehyde(fake)

    out = _draft(fake, {"element": "sample",
                        "structure": BENZALDEHYDE_REORDERED,
                        "fields": {"name": "S-902", "collection_id": 3}})

    assert out.get("code") == "duplicate_found", out
    assert out["duplicates"][0]["id"] == seeded["id"]


def test_a_different_structure_in_the_collection_is_not_a_duplicate(eln):
    """The CONTROL: a new compound still drafts normally.

    Without this, a lookup that called every row a duplicate would pass the
    tests above and make the tool unable to create anything.
    """
    fake = FakeELN()
    _seed_benzaldehyde(fake)

    out = _draft(fake, {"element": "sample",
                        "structure": TOLUENE,
                        "fields": {"name": "S-903", "collection_id": 3}})

    assert out.get("code") == "needs_approval", out
    assert "duplicates" not in out


def test_a_sample_in_another_collection_is_not_a_duplicate(eln):
    """The lookup is scoped to the TARGET collection.

    Falsifying input: benzaldehyde in collection 4 only, the draft going to
    collection 3. A sample in a different collection is a different sample;
    reporting it would refuse a create the person asked for.
    """
    fake = FakeELN()
    _seed_benzaldehyde(fake, collection=4)

    out = _draft(fake, {"element": "sample",
                        "structure": BENZALDEHYDE,
                        "fields": {"name": "S-904", "collection_id": 3}})

    assert out.get("code") == "needs_approval", out


def test_a_name_only_draft_asks_the_server_nothing(eln):
    """A draft that names no structure has nothing to compare.

    The base answers ``needs_approval`` here, and so must this: a lookup on a
    draft with no SMILES could not answer anything, and one extra round-trip
    on every name-only draft is a cost with no question behind it.
    """
    fake = FakeELN()
    _seed_benzaldehyde(fake)

    out = _draft(fake, {"element": "sample",
                        "fields": {"name": "S-905", "collection_id": 3}})

    assert out.get("code") == "needs_approval", out
    assert fake.calls == [], f"the lookup asked the server anyway: {fake.calls}"


def test_create_second_files_the_draft_the_person_chose(eln):
    """``allow_duplicate`` is how "create a second one" is taken.

    Falsifying input: the same call without the flag. With it, the draft is
    filed exactly as the base filed it -- the check does not make a second
    copy impossible, it makes it a decision.
    """
    fake = FakeELN()
    _seed_benzaldehyde(fake)

    out = _draft(fake, {"element": "sample", "allow_duplicate": True,
                        "structure": BENZALDEHYDE,
                        "fields": {"name": "S-906", "collection_id": 3}})

    assert out.get("code") == "needs_approval", out
    assert "duplicates" not in out


# ---------------------------------------------------------------------------
# 2. A reaction draft links the samples that already exist
# ---------------------------------------------------------------------------

def test_a_reaction_material_already_in_the_collection_is_named(eln):
    """The reaction side of the same item.

    A reaction draft whose materials carry a SMILES is, in the product's own
    words, how a material that does not exist yet is named. When the
    collection already holds that structure, the draft must say so and point
    at the existing sample's id, rather than create a copy of it.
    """
    fake = FakeELN()
    seeded = _seed_benzaldehyde(fake)

    out = _draft(fake, {"element": "reaction",
                        "fields": {"name": "oxidation of benzaldehyde",
                                   "collection_id": 3,
                                   "materials": {
                                       "reactants": [{"smiles": BENZALDEHYDE}],
                                       "products": [{"smiles": TOLUENE}]}}})

    assert out.get("code") == "duplicate_found", out
    assert [r["id"] for r in out["duplicates"]] == [seeded["id"]]
    assert "link" in out["reuse"].lower(), out["reuse"]
    assert _creates(fake) == [], _creates(fake)


def test_a_material_already_linked_by_id_is_not_called_a_duplicate(eln):
    """The CONTROL for the reaction side: linking is what reuse IS.

    Falsifying input: materials that reference an existing sample by id.
    That is the person's reuse, already expressed -- reporting it as a
    duplicate would refuse the very action the check recommends.
    """
    fake = FakeELN()
    seeded = _seed_benzaldehyde(fake)

    out = _draft(fake, {"element": "reaction",
                        "fields": {"name": "uses the existing sample",
                                   "collection_id": 3,
                                   "materials": {"reactants": [seeded["id"]]}}})

    assert out.get("code") == "needs_approval", out


def test_a_reaction_whose_materials_are_all_new_drafts_normally(eln):
    """The CONTROL: a reaction of two new compounds still drafts."""
    fake = FakeELN()
    _seed_benzaldehyde(fake)

    out = _draft(fake, {"element": "reaction",
                        "fields": {"name": "two new compounds",
                                   "collection_id": 3,
                                   "materials": {
                                       "reactants": [{"smiles": "CC(=O)Cl"}],
                                       "products": [{"smiles": "CC(=O)c1ccccc1"}]}}})

    assert out.get("code") == "needs_approval", out


# ---------------------------------------------------------------------------
# 3. The check never runs on the call that sends what a person approved
# ---------------------------------------------------------------------------

def test_the_approval_carrying_call_does_not_look_again(eln):
    """A person approved a draft; the check must not refuse it afterwards.

    Falsifying input: an approval id on a draft whose structure the
    collection does hold. If the lookup ran here it would answer
    ``duplicate_found`` instead of the ledger's own verdict about the
    approval -- a person's decision overruled by a read.

    The approval id is one the ledger never issued, so the answer is the
    ledger's refusal (``refused_approval``); what this asserts is that it is
    NOT a duplicate answer and that no lookup was made.
    """
    fake = FakeELN()
    _seed_benzaldehyde(fake)

    out = _draft(fake, {"element": "sample", "approval": "not-a-real-request",
                        "structure": BENZALDEHYDE,
                        "fields": {"name": "S-907", "collection_id": 3}})

    assert out.get("code") != "duplicate_found", out
    assert fake.calls == [], f"the lookup ran on the approving call: {fake.calls}"


# ---------------------------------------------------------------------------
# 4. A row the entity exposes no SMILES for is compared by formula, and says so
# ---------------------------------------------------------------------------

def test_a_row_with_only_a_formula_is_matched_and_the_answer_says_how(eln):
    """The weaker comparison is reported AS the weaker one.

    A server whose entity exposes no SMILES leaves only ``sum_formula``. That
    can still catch a duplicate, but it is not the same evidence, and an
    agent that told the chemist "same structure" would be overstating it.
    """
    fake = FakeELN()
    row = fake._sample(77, "benzaldehyde (no smiles exposed)", 3, [])
    row["sum_formula"] = "C7H6O"
    fake.samples.append(row)

    out = _draft(fake, {"element": "sample",
                        "structure": BENZALDEHYDE,
                        "fields": {"name": "S-908", "collection_id": 3}})

    assert out.get("code") == "duplicate_found", out
    assert out["duplicates"][0]["id"] == 77
    assert out["matched_by"] == "formula"
    assert "formula" in out["note"].lower()


# ---------------------------------------------------------------------------
# 5. The agent's own tool call reaches it
# ---------------------------------------------------------------------------

def _as_process_transport(monkeypatch, fake: FakeELN) -> FakeELN:
    """Make ``fake`` the transport a freshly built ``Client`` picks up.

    ``tool_eln_draft`` is the MCP handler the agent's model calls, and it
    takes no transport argument -- that is deliberate, a model may not choose
    a server. So this installs the fake where the client resolves its default
    (``eln_api._urlopen_send``), AFTER the fixture's own probe has run, and
    the handler under test is otherwise untouched.
    """
    from delfin.lab import eln_api

    monkeypatch.setattr(eln_api, "_urlopen_send", fake.send, raising=True)
    return fake


def test_the_registered_tool_carries_the_structure_to_the_lookup(eln, monkeypatch):
    """The MCP handler the agent's model actually calls, not the helper.

    ``tool_eln_draft`` is what ``mcp.tool(name="eln_draft")`` registers, and
    its signature is the model's whole vocabulary for this tool. A lookup
    keyed on an argument the wrapper does not forward is a capability no
    agent can reach: the connection works and every call still answers "no
    duplicate". The answer here changes only because the WRAPPER carries
    ``structure`` through to the executor.
    """
    from delfin.ops_server import server as S

    fake = _as_process_transport(monkeypatch, FakeELN())
    seeded = _seed_benzaldehyde(fake)

    out = json.loads(S.tool_eln_draft(
        element="sample", name="S-909", collection_id=3,
        structure=BENZALDEHYDE))

    assert out.get("code") == "duplicate_found", out
    assert out["duplicates"][0]["id"] == seeded["id"]


def test_the_registered_tool_carries_allow_duplicate_through(eln, monkeypatch):
    """The chemist's "create a second one" also has to survive the wrapper."""
    from delfin.ops_server import server as S

    fake = _as_process_transport(monkeypatch, FakeELN())
    _seed_benzaldehyde(fake)

    out = json.loads(S.tool_eln_draft(
        element="sample", name="S-910", collection_id=3,
        structure=BENZALDEHYDE, allow_duplicate=True))

    assert out.get("code") == "needs_approval", out
    assert "duplicates" not in out
