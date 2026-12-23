"""A request about the lab notebook reaches the ELN specialist, not a guess.

WHAT THIS PROTECTS. The ELN specialist (`chemotion-eln`) shipped with the
right tools and the right prompt -- read tools free, every write a draft a
person approves -- and was still never reached. Measured on origin/main
9efc11bfe, on this repository:

    slash_commands.builtin_subagent_command(
        "delegate", "find sample X and add a reaction draft for it")
      -> subagent_type='general-purpose'   (router said "unsure")

    slash_commands.builtin_subagent_command(
        "delegate", "find the sample in the ELN and add a reaction draft")
      -> subagent_type='ts-finder'         (shared: find, reaction)

A request about samples and drafts was routed to a transition-state finder
or to the catch-all, because the specialist's routable cue was
"Reads and writes a Chemotion ELN through its REST API." -- of whose words
a person writes only "eln". The cue is the FIRST CLAUSE of the preset's
description, cut at ``subagents._CUE_LIMIT`` (64 chars), and it is the one
thing the deterministic router and the model's own table both read.

Three claims, each with the input that would falsify it:

* The product entry point routes the request to `chemotion-eln` and says
  why. FALSIFIED by `builtin_subagent_command` emitting any other type --
  which is what it does on the base, for this exact input.
* The specialist's surface keeps the rule the role exists for: the read
  tools run against a fake ELN with no approval, and a write with no
  approval sends NOTHING and comes back as a pending draft naming the
  person's own command. FALSIFIED by a create reaching the fake, or by a
  draft answering anything but ``needs_approval``.
* With no base URL or no credential the specialist answers with the exact
  thing to configure, never with a guess about the notebook. FALSIFIED by
  an empty answer, or by an error that names the person instead of the key.

The entry points driven are the product's, not a helper's:
``slash_commands.builtin_subagent_command`` (the function the REPL builtin
and the dashboard's slash handler both call) and ``eln_tools.execute`` (the
dispatch the tool server calls). The far end is ``tests/_eln_fake.py``: an
in-process function, no socket, so nothing here can reach a real ELN.
"""

from __future__ import annotations

import json
import re
from pathlib import Path

import pytest

from _eln_fake import FAKE_URL, FakeELN

TYPE_RE = re.compile(r"subagent_type='([^']+)'")

#: The sentence of the package's Proof item, verbatim.
PROOF_PROMPT = "find sample X and add a reaction draft for it"


def _type_of(directive: str) -> str:
    match = TYPE_RE.search(directive)
    assert match, f"no subagent_type named in: {directive[:200]!r}"
    return match.group(1)


@pytest.fixture
def eln(tmp_path, monkeypatch):
    """A scratch HOME, lab dir, person and credential store -- as the
    client's own tests set it up, so this measures the product's credential
    lookup and not a path invented here."""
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
    # operator establishes it: by probing the instance once. Without it the
    # end-to-end case below would measure the shape gate instead of the
    # approval gate it names.
    from _eln_fake import seed_captures
    monkeypatch.setenv("DELFIN_ELN_CAPTURE",
                       seed_captures(tmp_path / "captures"))
    return tmp_path


# ---------------------------------------------------------------------------
# 1. The request reaches the specialist, through the product's own router
# ---------------------------------------------------------------------------

def test_the_proof_request_is_routed_to_the_eln_specialist():
    """The request of the package's Proof item, through the entry point.

    RED on the base: the same call emits 'general-purpose' (the router
    answered "unsure"). This is not a helper underneath the entry point --
    ``repl_commands.dispatch`` and the dashboard's slash handler both call
    this function.
    """
    from delfin.agent.slash_commands import builtin_subagent_command

    out = builtin_subagent_command("delegate", PROOF_PROMPT)
    assert out is not None
    assert _type_of(out) == "chemotion-eln", out[:300]
    # And it says WHY, naming the words it matched -- a pick with no reason
    # cannot be argued with by the person reading it.
    assert "matched" in out


def test_the_specialist_answers_its_own_documented_example():
    """`chemotion-eln` exists to answer "which samples have no analysis?".

    Its own description quotes that question, so a router that cannot send
    it there is not routing to this specialist at all. RED on the base: the
    request tied 1-1 with `friction-analyst` and the router declined.
    """
    from delfin.agent import subagents

    name, reason, _ranked = subagents.suggest_specialist(
        "which samples have no analysis?")
    assert name == "chemotion-eln", (name, reason)


def test_the_eln_word_alone_no_longer_loses_to_a_transition_state_finder():
    """The measured base defect, narrowed to the two words that collided.

    "find ... reaction" scored `ts-finder` (whose cue is "Finds and verifies
    a reaction transition state") at 2 and the ELN specialist at 1. The ELN
    request must win now; `ts-finder` keeps its own requests (asserted by
    the shared labelled set, which includes TS rows and does not fall).
    """
    from delfin.agent import subagents

    name, _reason, _ranked = subagents.suggest_specialist(
        "find the sample in the ELN and add a reaction draft for it")
    assert name == "chemotion-eln", name
    # The control: `ts-finder` still answers a transition-state request.
    ts, _r, _ranked = subagents.suggest_specialist(
        "find and verify the reaction transition state for the mechanism")
    assert ts == "ts-finder", ts


def test_the_labelled_routing_set_does_not_get_worse():
    """The 30-row labelled set is the measurement this change must not spend.

    Recorded baseline at origin/main 9efc11bfe: 17 of 30 correct. The
    change is one preset's cue, and the failure mode it must avoid is
    buying recall by spending the rows that correctly reach no specialist
    or another one. Two rows were already wrong on the base (a request
    wanting no specialist claimed one); they are named here so a future
    change cannot quietly count them as this one's regressions.
    """
    import yaml

    from delfin.agent import subagents

    path = Path(__file__).parent / "fixtures" / "specialist_routing_w43s1.yaml"
    rows = yaml.safe_load(path.read_text(encoding="utf-8"))["requests"]
    correct = 0
    wrong: list[str] = []
    for row in rows:
        got = subagents.suggest_specialist(row["text"])[0]
        alts = row.get("also_ok") or []
        if got == row["expect"] or got in alts or (
                row["expect"] == "none" and got == ""):
            correct += 1
        else:
            wrong.append(row["id"])
    assert correct >= 17, (
        f"the labelled set fell to {correct}/30 from the base's 17; "
        f"wrong rows: {wrong}")
    # The rows that were already wrong at the base, still wrong -- this
    # change neither fixes nor worsens them, and saying so keeps a later
    # reader from attributing them to it.
    for row_id in ("w02", "n01"):
        assert row_id in wrong, (
            f"{row_id} is expected to be wrong on BOTH sides; if it now "
            "passes, the baseline in this docstring is stale, not better")


# ---------------------------------------------------------------------------
# 2. The surface: reads are free, a write is only a draft
# ---------------------------------------------------------------------------

def test_the_read_tools_answer_from_the_eln_and_send_no_approval(eln):
    """`eln_find` and `eln_read` run without any approval at all.

    The package's rule is "the eln read tools free; every write only as a
    draft". A read that needed a grant would make the specialist useless for
    the question it exists to answer.
    """
    from delfin.lab import eln_tools

    fake = FakeELN()
    found = json.loads(eln_tools.execute(
        "eln_find", {"element": "samples", "collection": "Synthesis 2026",
                     "in_full": True, "_transport": fake.send}))
    assert found["count"] == 4, found
    assert found["collection"]["id"] == 3
    # S-003 and S-004 are the rows the fake ships without an analysis.
    assert {r["name"] for r in found["rows"] if r.get("has_analysis") is False} \
        == {"S-003", "S-004"}

    read = json.loads(eln_tools.execute(
        "eln_read", {"id": 11, "_transport": fake.send}))
    assert read.get("error") is None, read
    # Nothing above asked anybody for anything.
    assert not any("approv" in json.dumps(c).lower().replace(
        "/api/v1/", "") for c in fake.calls if c["method"] == "POST" and
        "/search/" not in c["path"])


def test_the_end_to_end_proof_reads_then_files_one_draft_and_sends_nothing(eln):
    """THE PROOF ITEM: read the sample, file a reaction draft, send nothing.

    The specialist's own two steps are driven through the product dispatch:
    `eln_find` for "sample X", then `eln_draft` for the reaction with the
    collection that read returned. The draft must come back as
    `needs_approval` with the person's own command, and NOT ONE create may
    reach the server.
    """
    from delfin.lab import eln_tools

    fake = FakeELN()
    found = json.loads(eln_tools.execute(
        "eln_find", {"element": "samples", "collection": "Synthesis 2026",
                     "_transport": fake.send}))
    sample = next(r for r in found["rows"] if r["name"] == "S-003")
    collection_id = found["collection"]["id"]

    submitted = json.loads(eln_tools.execute(
        "eln_draft",
        {"element": "reaction",
         "name": f"Reaction of {sample['name']}",
         "collection_id": collection_id,
         "materials": {"reactants": [sample["id"]]},
         "_transport": fake.send},
        None))

    assert submitted["code"] == "needs_approval", submitted
    # It names the person's own next step, which is the only way a write
    # ever happens in this role.
    assert f"delfin-agent eln approve {submitted['request_id']}" in \
        submitted["error"]
    # It says what it WOULD write: the element, the name, the collection.
    assert "reaction draft" in submitted["error"]
    assert sample["name"] in submitted["error"]
    assert f"collection {collection_id}" in submitted["error"]

    # And the create never left: the only POSTs are searches.
    creates = [c for c in fake.calls
               if c["method"] == "POST" and "/search/" not in c["path"]]
    assert creates == [], f"a draft reached the server: {creates}"


def test_an_agent_session_cannot_approve_its_own_draft(eln):
    """The approval is the person's, not the specialist's.

    `eln_approve` is on the preset's tool list, so what it answers matters:
    it must refuse as person-only and name the command, whatever the mode.
    FALSIFIED by any answer that approves, and by an answer that does not
    name the person's own route.
    """
    from delfin.lab import eln_tools

    fake = FakeELN()
    out = json.loads(eln_tools.execute("eln_approve", {"request_id": "x"},
                                       None))
    assert out["code"] == "refused_person_only", out
    assert "delfin-agent eln approve" in out["person_command"]
    assert fake.calls == []


# ---------------------------------------------------------------------------
# 3. Unconfigured: it says exactly what to set, and invents nothing
# ---------------------------------------------------------------------------

def test_with_no_base_url_the_specialist_says_what_to_configure(
        tmp_path, monkeypatch):
    """No address configured -> the setting's name, not a guess.

    A missing address must not read as "the notebook is empty" -- those two
    answers differ completely for the person asking, and only one of them
    is true. The message names both routes for the address and the
    credential store's own key.
    """
    home = tmp_path / "home2"
    home.mkdir()
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.delenv("DELFIN_ELN_URL", raising=False)
    from delfin.lab import eln_tools

    fake = FakeELN()
    out = json.loads(eln_tools.execute(
        "eln_find", {"element": "samples", "_transport": fake.send}))
    assert "no ELN address configured" in out["error"]
    assert eln_tools.BASE_URL_SETTING in out["error"]          # lab.eln.base_url
    assert eln_tools.BASE_URL_ENV in out["error"]              # DELFIN_ELN_URL
    assert "CHEMOTION_API_TOKEN" in out["error"]
    assert fake.calls == [], "nothing can be sent without an address"


def test_with_no_credential_the_error_names_the_key_and_not_the_person(
        tmp_path, monkeypatch):
    """Configured address, missing token -> the KEY, from the store's own
    lookup, and the token itself appears nowhere."""
    home = tmp_path / "home3"
    home.mkdir()
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("DELFIN_ELN_URL", FAKE_URL)
    from delfin.agent import trust_store
    trust_store.forget_cached_keys()
    from delfin.lab import eln_tools

    fake = FakeELN()
    out = json.loads(eln_tools.execute(
        "eln_find", {"element": "samples", "_transport": fake.send}))
    assert "CHEMOTION_API_TOKEN" in out["error"], out
    assert "in the credential store" in out["error"]
    # The person is not in it: the store's answer is keyed by NAME.
    assert "alice" not in out["error"]


# ---------------------------------------------------------------------------
# 4. The playbook: the rules the package names are actually in the prompt
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("phrase", [
    "find it first",            # find before create
    "duplicate",                # never duplicate a sample
    "unit",                     # units and amounts are quoted
    "amount",
    "unverified",               # say what is unverified instead of guessing
    "lab.eln.base_url",         # exactly what to configure
    "DELFIN_ELN_URL",
    "CHEMOTION_API_TOKEN",
    "CHEMOTION_USER",
    "check_scheme",             # the scheme check is the draft's gate
])
def test_the_role_prompt_carries_the_rule_it_names(phrase):
    """The playbook half of the package, asserted on the LIVE registry.

    A rule that exists only in scratch/ is not a rule the specialist is
    given: this reads the prompt the product would send, after the pack's
    own loader, so a typo in the frontmatter that drops the body fails here.
    """
    from delfin.agent import subagents

    subagents.reload_subagent_presets()
    body = subagents.SUBAGENT_PRESETS["chemotion-eln"].system_prompt
    assert phrase.lower() in body.lower(), (
        f"{phrase!r} is not in the chemotion-eln prompt the product sends")


def test_the_prompt_forbids_guessing_a_number_it_did_not_read():
    """The one error this role cannot recover from, stated as a rule.

    `check_scheme` judges structures and the element/charge balance; it says
    nothing about how much of anything was weighed. A prompt that lets the
    two be confused is how a plausible, invented amount reaches a draft a
    person then approves. Both halves are asserted, because the rule is the
    sentence that keeps them apart.
    """
    from delfin.agent import subagents

    subagents.reload_subagent_presets()
    body = subagents.SUBAGENT_PRESETS["chemotion-eln"].system_prompt
    assert "not a source for an amount" in body.lower(), body[-900:]
    assert "never invent" in body.lower() or "invent" in body.lower()


def test_the_specialist_can_never_reach_past_a_read_plus_a_draft():
    """A write tool that is not `eln_draft`/`eln_attach` would be a write by
    another route. The surface is asserted, not the prompt: an added tool is
    the way this role would gain a capability nobody reviewed."""
    from delfin.agent import subagents

    subagents.reload_subagent_presets()
    tools = set(subagents.SUBAGENT_PRESETS["chemotion-eln"].tools)
    assert {"eln_find", "eln_read", "eln_pending"} <= tools
    assert {"eln_draft", "eln_attach", "check_scheme"} <= tools
    # `eln_approve` is present so it can REFUSE with the person's command
    # (asserted above); it is not a way to approve.
    assert not tools & {"write_file", "edit_file", "bash", "notebook_edit"}
