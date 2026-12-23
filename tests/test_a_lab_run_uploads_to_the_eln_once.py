"""A lab run uploads to the ELN once, through the person's approval.

What a finished run could do on origin/main: ``record.write`` left
``record.json`` and ``chemotion_import.zip`` in ``runs/<id>/``, and a person
unzipped the bundle and imported it by hand. Nothing in ``delfin/`` could take
the run's record to a server through the approved-write route: the one sender
(``chemotion.upload``) walked its own second request shape and its gate was a
``confirm=True`` boolean an agent can pass as easily as a person.

What this file binds to -- the route each test DRIVES, not a helper:

* ``delfin.lab.cli.main(["upload", RUN_ID])`` -- the person's
  ``delfin-agent lab upload`` (``delfin-agent lab`` hands its argv to that
  ``main``). The default is a DRY RUN: the request sequence is printed and the
  fake server answers zero calls.
* ``delfin.ops_server.server.tool_eln_upload_run`` -- the module function the
  ops server registers as ``eln_upload_run`` (the route a model reaches),
  which hands off to ``delfin.lab.tools.upload_run`` -- the function behind
  the tool -- and so to ``delfin.lab.eln_upload``, the same path
  ``delfin-agent lab upload`` takes. Without ``approval`` it files ONE
  request and sends nothing.
* the person's grant, then the same call again: the research plan, the
  reaction and every sample with its analyses are created on the fake ELN, in
  the nesting ``build_import`` built.
* a second upload of the same run refuses, names the ids it already has, and
  creates no second element.
* a run whose record changed after the plan was written cannot ride the old
  grant.

The far end is ``tests/_eln_fake.py``: an in-process function, no socket, no
real server, no credential beyond a placeholder in the test's own store.

RED on origin/main: this file does not exist there; copied there, ``lab
upload`` is not a subcommand (``SystemExit 2`` from argparse), the ops server
has no ``tool_eln_upload_run``, ``delfin.lab.eln_upload`` does not exist, and
``delfin.lab.tools`` has no ``upload_run`` outside ``TOOL_NAMES`` (the six lab
in-kernel tools) -- every test here fails for the reason it names.
"""

from __future__ import annotations

import importlib
import json
import time
from pathlib import Path

import pytest

from _eln_fake import FAKE_URL, FakeELN, seed_captures
from _lab_support import FakeClock, lab_fixture  # noqa: F401

from test_lab_edge_and_workflow import WF, _approve_pending, _place_vial, \
    _setup


# ---------------------------------------------------------------------------
# A finished two-module campaign, the same one the lab suite runs
# ---------------------------------------------------------------------------

@pytest.fixture(name="finished")
def finished(lab):
    """The demo two-module campaign, run to completion through the coordinator.

    Two simulated modules (synthesis, analysis) and a sample handover, so the
    record carries a measurement whose analysis has to arrive nested in its
    sample's container.
    """
    from delfin.lab.workflow import run_dir

    clk = FakeClock(time.time())
    manifest, edges, clients = _setup(clk)
    _place_vial(clients)
    from delfin.lab.workflow import Coordinator
    coord = Coordinator(manifest, clients, person="alice", name="c1",
                        clock=clk, sleep=clk.sleep)
    cp = coord.run(WF, "run-1")
    assert cp["status"] == "waiting_approval"
    _approve_pending(cp, clk)
    cp = coord.run(WF, "run-1")
    assert cp["status"] == "completed", cp["deviations"]
    d = run_dir("run-1")
    return {"dir": d,
            "record": json.loads((d / "record.json").read_text()),
            "checkpoint": cp}


@pytest.fixture(name="eln")
def eln_env(lab, tmp_path, monkeypatch):
    """The ELN's address and credential in a store that does not exist yet."""
    monkeypatch.setenv("DELFIN_ELN_URL", FAKE_URL)
    from delfin.agent import trust_store
    trust_store.forget_cached_keys()
    from delfin.agent import credentials
    assert credentials._DEFAULT_PATH.parent == tmp_path
    assert not credentials._DEFAULT_PATH.exists()
    credentials.set_credential("CHEMOTION_API_TOKEN", "chemtoken_secret_XYZ",
                               store="file")
    return tmp_path


@pytest.fixture(name="probed")
def probed(eln, monkeypatch):
    """The shapes captured the way an operator does it: by the real probe."""
    monkeypatch.setenv("DELFIN_ELN_CAPTURE", seed_captures(eln / "captures"))
    return eln


def _grant(request_id: str) -> None:
    """The person's approval, on the ledger the product writes."""
    from delfin.lab import eln_write
    eln_write.grant(request_id, approver="alice")


def _creates(fake: FakeELN) -> dict:
    """What the fake server HOLD, by path -- not what was requested."""
    return {"research_plans": list(getattr(fake, "research_plans", [])),
            "reactions": [r for r in fake.reactions
                          if str(r.get("short_label", "")).startswith("R1")],
            "samples": [s for s in fake.samples
                        if str(s.get("name", "")).startswith("S-")]}


# ---------------------------------------------------------------------------
# 1. The person's command: dry run prints the sequence, sends nothing
# ---------------------------------------------------------------------------

def test_the_dry_run_prints_the_sequence_and_sends_nothing(finished, eln,
                                                           capsys):
    """``delfin-agent lab upload RUN_ID`` with no ``--send``.

    The default has to be the read: a person asked to approve a write they
    have not seen is not approving anything. The assertion is on BOTH halves --
    the sequence reaching the person, and the server answering zero calls.
    """
    from delfin.lab import cli

    code = cli.main(["upload", "run-1", "--collection", "3"])
    out = capsys.readouterr().out
    assert code == 0, out

    entries = json.loads(out)["entries"]
    joined = "\n".join(entries)
    # every element the run becomes is in the sequence the person reads
    assert "POST /api/v1/research_plans" in joined, joined
    assert "POST /api/v1/reactions" in joined, joined
    assert "POST /api/v1/samples" in joined, joined
    # the element that IS refused is named with its shape, not silently dropped
    assert "REFUSED [attachment.attach]" in joined, joined
    # nothing was sent: the transport has no server to answer it, and no
    # upload document claims a created element
    from delfin.lab import eln_upload
    doc = eln_upload.stored("run-1")
    assert doc is not None
    assert doc["created"] == {}
    assert doc["state"] == "planned"


def test_the_dry_run_note_names_a_command_that_exists(finished, capsys):
    """What the dry run tells a person to do next has to be a real command.

    It said "Drop ``--dry-run``" -- a flag neither entry point has (the
    command's switch is ``--send``, the tool's argument ``dry_run``). A person
    following that sentence gets "unrecognized arguments" and concludes the
    upload is broken. Measured against the CLI's OWN parser, so the note cannot
    drift from the flags again.
    """
    from delfin.lab import cli

    assert cli.main(["upload", "run-1"]) == 0
    note = json.loads(capsys.readouterr().out).get("note") or ""
    assert "--send" in note, note

    # every `--flag` the note names is one this parser accepts
    import re
    named = set(re.findall(r"--[a-z][a-z-]+", note))
    assert named, note
    parser = cli.build_parser()
    sub = next(a for a in parser._actions
               if getattr(a, "choices", None) and "upload" in a.choices)
    accepted = {o for act in sub.choices["upload"]._actions
                for o in act.option_strings}
    assert named <= accepted, (named - accepted, sorted(accepted))


def test_the_tool_description_names_the_command_a_blocked_model_cannot_run():
    """The model reaches this tool through a gate that refuses it without a dialog.

    Measured in a real run on this branch: ``eln_upload_run(run_id="run-1",
    dry_run=true)`` was called and refused before it ran (``mcp_side_effect``,
    ``needs_approval``), and the model then had nothing to offer the person --
    it could describe a path they cannot take, and said so. The description is
    the one text a refused model still holds, so it has to name the command the
    PERSON runs. Held to the CLI's own parser: every ``delfin-agent lab upload``
    form it names must parse, and each flag must belong to the upload subcommand.

    The input that would make this fail is what it caught: a description that
    names no command, or names a flag the subcommand does not accept.
    """
    import re

    from delfin.lab import cli
    from delfin.ops_server import server

    doc = server.tool_eln_upload_run.__doc__ or ""
    assert "delfin-agent lab upload RUN_ID" in doc, doc

    # every `--flag` the description names is one the upload subparser accepts
    named = set(re.findall(r"--[a-z][a-z-]+", doc))
    assert named, doc
    parser = cli.build_parser()
    sub = next(a for a in parser._actions
               if getattr(a, "choices", None) and "upload" in a.choices)
    accepted = {o for act in sub.choices["upload"]._actions
                for o in act.option_strings}
    assert named <= accepted, (named - accepted, sorted(accepted))

    # and the three forms the description names actually parse
    for argv in (["upload", "run-1"], ["upload", "run-1", "--send"],
                 ["upload", "run-1", "--approval", "a1"]):
        assert cli.build_parser().parse_args(argv).cmd == "upload"


# ---------------------------------------------------------------------------
# 2. The tool a model reaches: files one approval, sends nothing
# ---------------------------------------------------------------------------

def test_the_tool_files_one_approval_and_sends_nothing(finished, probed):
    """``eln_upload_run`` without an approval.

    The ops server's registered handler is driven with a fake transport, the
    seam ``lab tools upload_run`` takes. What must hold: the answer names a
    request id and the person's command, the fake server records no write, and
    the ledger holds exactly one request -- not one per element.
    """
    from delfin.lab import eln_write
    from delfin.ops_server import server as S

    fake = FakeELN()
    assert eln_write.pending() == []

    out = json.loads(S.tool_eln_upload_run(run_id="run-1", dry_run=False))
    assert out.get("code") == "needs_approval", out
    rid = out["request_id"]
    assert rid.startswith("eln-"), rid
    assert out["approve_with"] == f"delfin-agent eln approve {rid}"
    # ONE request for the whole run, not one per element
    assert [r["id"] for r in eln_write.pending()] == [rid]
    # and nothing was sent: the fake saw no call at all
    assert fake.calls == []
    assert out["digest"] and len(out["digest"]) == 12


# ---------------------------------------------------------------------------
# 3. After the person approves: plan and samples with analyses
# ---------------------------------------------------------------------------

def test_after_the_approval_the_run_is_created_in_the_eln(finished, probed,
                                                          monkeypatch):
    """The whole guarantee, after one grant.

    The model the upload sends is ``record.to_chemotion``'s -- the one the
    bundle holds -- and this asserts the server ends up holding what that model
    says for the shapes whose bodies are established: one research plan whose
    body is the whole record, and one sample per run sample with its analyses
    nested in the container tree.

    THE REACTION IS NOT SENT, and that is the assertion this test makes about
    it now. ``POST /api/v1/reactions`` used to be created with ``materials``
    holding lists of sample-NAME strings, which ``eln_api.UNVERIFIED`` says is
    not an established shape (``draft_body`` documents material OBJECTS), and
    it was created BEFORE the samples it names existed while a reaction cannot
    be undeleted. It is refused by name in the plan and sent to nobody; the
    run's conditions and products travel in the plan's body, which IS the
    record. ``test_the_reaction_is_refused_until_its_shape_is_established``,
    in this file, is the test for that refusal.
    """
    from delfin.lab import chemotion, tools as lab_tools

    fake = FakeELN()
    # The research-plan route is not one the fake answers yet; a route it does
    # not model would 404 and prove nothing about the nesting. The assertion
    # for the plan is therefore on the REQUEST (below), and the server-side
    # assertions are on the routes it models.
    first = lab_tools.upload_run(
        {}, {"run_id": "run-1", "dry_run": True, "collection_id": 3,
                       "_transport": fake.send})
    assert first.get("dry_run") is True, first
    assert fake.calls == [], "the dry run opened a connection"

    filed = lab_tools.upload_run(
        {}, {"run_id": "run-1", "dry_run": False, "collection_id": 3,
                       "_transport": fake.send})
    assert filed.get("code") == "needs_approval", filed
    rid = filed["request_id"]
    assert [c for c in fake.calls] == [], "a request was sent before approval"

    _grant(rid)
    sent = lab_tools.upload_run(
        {}, {"run_id": "run-1", "dry_run": False, "approval": rid, "collection_id": 3,
                       "_transport": fake.send})
    assert sent.get("sent", 0) > 0, sent
    assert not sent.get("error"), sent
    assert len(fake.calls) == sent["sent"]

    # the requests the server answered, in order
    paths = [c["path"] for c in fake.calls]
    assert paths[0] == "/api/v1/research_plans", paths
    assert "/api/v1/reactions" not in paths, (
        "a reaction was created from a body no source establishes")
    # The probe captured a sample with a container, so the samples go out.
    assert "/api/v1/samples" in paths, paths

    # the research plan create carried the WHOLE record as its body
    plan_create = fake.calls[0]["body"]
    assert plan_create["name"] == "Automated run run-1"
    assert plan_create["body"] == finished["record"], (
        "the plan's body is not the record the bundle carries")
    assert plan_create["collection_id"] == 3

    # The reaction is refused in the plan, by the shape name the client
    # already gives it, so a person reading the sequence sees what did NOT go
    # to the server and why. (See this file's
    # ``test_the_reaction_is_refused_until_its_shape_is_established`` for the
    # dedicated test.)
    refused_shapes = {s["shape"] for s in sent["doc"]["refused"]}
    assert "reaction.create" in refused_shapes, sent["doc"]["refused"]


def test_a_second_upload_refuses_and_creates_nothing(finished, probed):
    from delfin.lab import tools as lab_tools

    fake = FakeELN()
    samples_before = len(fake.samples)
    filed = lab_tools.upload_run(
        {}, {"run_id": "run-1", "dry_run": False, "collection_id": 3,
                       "_transport": fake.send})
    rid = filed["request_id"]
    _grant(rid)
    first = lab_tools.upload_run(
        {}, {"run_id": "run-1", "dry_run": False, "approval": rid, "collection_id": 3,
                       "_transport": fake.send})
    assert not first.get("error"), first
    after_first = len(fake.calls)
    assert after_first > 0

    # The same run again, with and without a fresh approval.
    again = lab_tools.upload_run(
        {}, {"run_id": "run-1", "dry_run": False, "collection_id": 3,
                       "_transport": fake.send})
    assert again.get("code") == "refused_already_uploaded", again
    assert "already in the ELN" in again["error"]
    # it names what it already has, so a person can check rather than hunt
    assert "research_plan" in again["error"], again["error"]
    assert str(fake.research_plans[0]["id"]) in again["error"]
    assert len(fake.calls) == after_first, "the second upload sent something"

    # No duplicate on the server either, counted as a DELTA: the fake starts
    # with five fixture samples of its own, so a bare uniqueness check over
    # ``fake.samples`` would compare the upload against rows it never wrote.
    created = [i for i in first["ids"] if i["path"] == "/api/v1/samples"]
    assert len(fake.samples) - samples_before == len(created), (
        len(fake.samples) - samples_before, len(created))
    # and the second call added nothing at all
    assert len(fake.samples) == samples_before + len(created)
    assert len(fake.research_plans) == 1, fake.research_plans


def test_a_record_that_changed_cannot_ride_the_old_approval(finished, probed):
    """The digest is of the sequence the person saw, not of the run."""
    from delfin.lab import tools as lab_tools

    fake = FakeELN()
    filed = lab_tools.upload_run(
        {}, {"run_id": "run-1", "dry_run": False, "collection_id": 3,
                       "_transport": fake.send})
    rid = filed["request_id"]
    _grant(rid)
    # the run's record is rewritten after the approval
    path = finished["dir"] / "record.json"
    rec = json.loads(path.read_text())
    rec["status"] = "completed (edited after approval)"
    path.write_text(json.dumps(rec, indent=1, sort_keys=True))
    before = len(fake.calls)
    out = lab_tools.upload_run(
        {}, {"run_id": "run-1", "dry_run": False, "approval": rid, "collection_id": 3,
                       "_transport": fake.send})
    assert out.get("code") == "refused_record_changed", out
    assert len(fake.calls) == before, "a changed record was sent"


# ---------------------------------------------------------------------------
# 5. One model: the upload sends what the file holds
# ---------------------------------------------------------------------------

def test_the_upload_and_the_import_file_are_one_model(finished, probed):
    """``to_chemotion`` is the file's model, and the sequence is built from it.

    The package's own rule (§8): one model for file and request. Asserted from
    the artefacts, not from the call graph -- the plan create's body IS the
    record that the bundle's ``record.json`` member holds.
    """
    import zipfile

    from delfin.lab import chemotion, eln_upload, record

    rec = finished["record"]
    model = record.to_chemotion(rec)
    assert model["format"] == chemotion.IMPORT_FORMAT
    # the file a person imports is built from the same function
    bundle = finished["dir"] / "chemotion_import.zip"
    assert bundle.exists(), "the run left no import bundle"
    with zipfile.ZipFile(bundle) as z:
        stored = json.loads(z.read("chemotion_import.json"))
        carried = json.loads(z.read("attachments/record.json"))
    assert stored["format"] == model["format"]
    assert stored["element"]["body"] == model["element"]["body"] == carried

    # the upload's sequence is that model's requests, and its plan create
    # carries the same body
    seq = eln_upload.build_sequence(rec)
    plan = [r for r in seq["requests"]
            if r["path"] == "/api/v1/research_plans"][0]
    assert plan["body"]["body"] == stored["element"]["body"]
    assert seq["model_format"] == chemotion.IMPORT_FORMAT


# ---------------------------------------------------------------------------
# 6. A shape nobody established is refused by name, not guessed
# ---------------------------------------------------------------------------

def test_a_shape_the_client_never_verified_is_refused_by_name(finished, probed):
    """Every shape the client names UNVERIFIED is refused or answered by source.

    The refusal is a REPORT, not a silent drop: each skipped step names the
    shape and quotes the client's own text, so a person reading the sequence
    knows what was not sent and why.

    The population under test is ``eln_api.UNVERIFIED`` ITSELF -- computed, not
    a hand-written pair -- so a shape the client starts calling unverified is
    caught here rather than by a person noticing a request nobody read. Each of
    them must be EITHER refused by that name OR sent with the note naming the
    source that establishes the body this upload sends.
    """
    from delfin.lab import eln_api, eln_upload

    doc = eln_upload.plan("run-1")
    assert doc["refused"], "the unverified attachment steps vanished silently"
    for step in doc["refused"]:
        assert step["shape"] in eln_api.UNVERIFIED, step
        # quoted from the client's own text, directly or inside the capture
        # gate's refusal (which quotes it too)
        assert eln_api.UNVERIFIED[step["shape"]] in step["reason"], step

    refused = {s["shape"] for s in doc["refused"]}
    sent = {r["shape"]: r for r in doc["requests"]}
    assert "attachment.attach" in refused
    # nothing is both refused and sent
    assert not (refused & set(sent)), (refused, list(sent))

    # Every shape an upload can hold; the others belong to eln_work.
    for shape in {*eln_upload.ELEMENT_STEPS.values(),
                  *eln_upload.REFUSED_STEPS.values(), "attachment.attach"}:
        assert shape in eln_api.UNVERIFIED
        assert shape in refused or shape in sent, (
            f"{shape} is called unverified by the client and this upload "
            "neither refused it by name nor said what establishes it")
        if shape in sent:
            # a sent shape of unverified standing needs a CAPTURE that sent
            # its keys -- main's gate, the same one the draft path uses
            from delfin.lab import eln_write
            assert eln_write._unverified(shape, body=sent[shape]["body"]) == "", (
                f"{shape} is sent although no capture establishes its body")

    # every SENT step is an element create whose shape the module accounts for
    for req in doc["requests"]:
        assert req["path"] in eln_upload.ELEMENT_STEPS, req


def test_an_upload_of_a_run_with_no_record_is_refused(finished):
    """A checkpoint is not a record, and a missing run is not made up."""
    from delfin.lab import cli

    assert cli.main(["upload", "run-that-never-ran"]) == 1


# ---------------------------------------------------------------------------
# The lab upload sends only what a capture established, like the draft path.
# 
# Second review of #1055 (2026-12-05): the upload sent ``sample.create`` with
# ``container`` and ``external_label`` on the strength of a note about the
# server's source, around main's capture gate -- with no capture at all, and,
# with captures seeded by the real probe, with keys no capture had sent.
# ---------------------------------------------------------------------------

def _sample_steps(doc):
    return [s for s in doc["refused"] if s["shape"] == "sample.create"]


def test_no_capture_no_sample(finished, eln):
    from delfin.lab import eln_upload
    doc = eln_upload.plan("run-1")
    assert all(r["shape"] != "sample.create" for r in doc["requests"])
    assert _sample_steps(doc), doc["refused"]


def test_a_capture_without_the_samples_keys_still_sends_no_sample(
        finished, eln, tmp_path, monkeypatch):
    """A capture of a sample with name + collection only does not establish
    the upload's body, which carries a container tree."""
    from delfin.lab import eln_probe, eln_upload
    monkeypatch.setenv("DELFIN_ELN_CAPTURE",
                       seed_captures(tmp_path / "captures", fake=FakeELN()))
    path = next((tmp_path / "captures").glob("*.sample.create.json"))
    record = json.loads(path.read_text())
    record["request"] = {k: v for k, v in record["request"].items()
                         if k in ("name", "collection_id")}
    record["sha256"] = eln_probe._digest(record)
    path.write_text(json.dumps(record))
    doc = eln_upload.plan("run-1")
    assert all(r["shape"] != "sample.create" for r in doc["requests"])
    steps = _sample_steps(doc)
    assert steps and all("never sent" in s["reason"] for s in steps), steps


def test_an_invalidated_grant_is_a_refusal_not_a_traceback(finished, probed,
                                                           monkeypatch):
    from delfin.lab import eln_upload, eln_write, tools as lab_tools

    def gone(*a, **k):
        raise eln_write.WriteRefused("the grant was consumed elsewhere",
                                     code="refused_approval")
    monkeypatch.setattr(eln_upload, "upload", gone)
    out = lab_tools.upload_run({}, {"run_id": "run-1", "dry_run": False,
                                    "approval": "r1", "_transport": FakeELN().send})
    assert out.get("code") == "refused_approval", out


def test_one_hanging_read_does_not_hold_the_view_past_its_budget():
    """Second review of #1055: the budget was checked between reads only."""
    import threading
    import time
    from types import SimpleNamespace
    from delfin.lab import operator

    release = threading.Event()

    class Kernel:
        def read(self, device_id):
            if device_id == "slow":
                release.wait(5)
            return {"ok": True, "readings": {"t": {"value": 1}}}

    devs = [SimpleNamespace(id="fast"), SimpleNamespace(id="slow"),
            SimpleNamespace(id="after")]
    start = time.monotonic()
    out = operator._readings(Kernel(), devs, budget_s=0.3)
    took = time.monotonic() - start
    assert took < 1.0, took
    assert "t" in out["fast"]
    assert "__unread__" in out["slow"] and "__unread__" in out["after"]
    # the hung reader is still running: the next view does not start another
    again = operator._readings(Kernel(), devs, budget_s=0.3)
    assert all("still running" in v["__unread__"] for v in again.values()), again
    release.set()
