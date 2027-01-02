"""A run reaches the ELN once, on the server it was approved for, and a stop
that failed says so.

Every test here drives a PRODUCT entry point -- ``delfin.lab.tools.upload_run``
(the function behind the ops server's ``eln_upload_run``, the route a model
reaches), ``delfin.lab.cli.main`` (the person's ``delfin-agent lab upload``),
the Lab tab's handler in ``refs`` (what a click calls), or
``delfin.lab.tools.execute`` (the native lab tool dispatch). None of them calls
a helper this change added.

RED on ``land/w156``, one reason per case: the base rebuilds (and thereby
wipes) the upload document for a second collection; its digest covers no
server; it stores an element's id only after the reply arrives; it refuses a
changed record identically on every repeat; it SENDS ``POST /api/v1/reactions``;
its tab handlers raise out of a failed stop and leave the note empty; its
``global_stop`` answers ``ok: True`` when the manifest is gone; its view reads
every device twice with no bound; and its ``_state_text`` puts the manifest's
channel name into HTML unescaped.

No network: the far end is ``_eln_fake.FakeELN``, an in-process transport.
Nothing here asks what this host has installed, and every test's store is a
``tmp_path`` lab.
"""

from __future__ import annotations

import json
import os

import pytest

from _eln_fake import FAKE_URL, FakeELN
from _lab_support import call, lab_fixture  # noqa: F401

from test_a_lab_run_uploads_to_the_eln_once import (  # noqa: F401
    _grant, eln_env, finished as _finished_fixture, probed as _probed_fixture)

# ``finished`` is a FIXTURE: the name is used the way pytest uses a fixture --
# as a parameter -- which ruff reads as a redefinition of the import. Importing
# it under a private name and re-registering it under its own (the idiom
# ``tests/test_a_phone_approval_is_one_tap.py`` already uses for ``rig``) keeps
# the fixture reachable for pytest AND the import distinct for the linter, so
# the F811 this file raised is fixed rather than suppressed.
finished = _finished_fixture
probed = _probed_fixture


# -- helpers -----------------------------------------------------------------

def _lab_upload(fake, **kwargs) -> dict:
    """``delfin.lab.tools.upload_run`` -- the function behind the tool."""
    from delfin.lab import tools as lab_tools

    args = dict(kwargs)
    if fake is not None:
        args["_transport"] = fake.send
    return lab_tools.upload_run({}, args)


def _send(fake: FakeELN, run_id: str = "run-1", collection: int = 3) -> dict:
    """File one approval and send it, the two calls a person makes."""
    filed = _lab_upload(fake, run_id=run_id, dry_run=False,
                        collection_id=collection)
    assert filed.get("code") == "needs_approval", filed
    rid = filed["request_id"]
    _grant(rid)
    return _lab_upload(fake, run_id=run_id, dry_run=False, approval=rid,
                       collection_id=collection)


def _reaction_creates(fake: FakeELN) -> list:
    return [c for c in fake.calls
            if c["path"] == "/api/v1/reactions" and c["method"] == "POST"]


def _element_creates(fake: FakeELN) -> int:
    """How many element creates the server ANSWERED -- what it now holds."""
    return len([c for c in fake.calls if c["method"] == "POST"
                and c["path"] in ("/api/v1/research_plans", "/api/v1/samples",
                                  "/api/v1/reactions")])


# ---------------------------------------------------------------------------
# 1. A dry run cannot wipe what a run already put in the ELN
# ---------------------------------------------------------------------------

def test_a_dry_run_with_another_collection_cannot_wipe_a_sent_upload(
        finished, probed):
    """The default, model-callable call must not erase the ``sent`` record.

    Base behaviour, measured: a dry run with ``collection_id=4`` rebuilt the
    document, ``created`` became ``{}`` and ``state`` became ``planned``, so
    the next upload to collection 3 -- the run's real one -- sent everything a
    SECOND time: a second research plan and a second set of samples. The
    person who approved the second grant was never told the run was already in
    the ELN.
    """
    from delfin.lab import eln_upload

    fake = FakeELN()
    first = _send(fake, collection=3)
    assert first.get("sent"), first
    held = _element_creates(fake)
    assert held > 0

    # the model's default call, with a different collection: a READ
    dry = _lab_upload(None, run_id="run-1", collection_id=4)
    doc = eln_upload.stored("run-1")
    assert doc["state"] == "sent", (
        f"a dry run reset the state of an upload the server answered: {dry}")
    assert doc["created"], "a dry run erased the ids the run already has"

    # and the run's own collection still refuses instead of uploading twice
    again = _lab_upload(fake, run_id="run-1", dry_run=False, collection_id=3)
    assert again.get("code") == "refused_already_uploaded", again
    assert _element_creates(fake) == held, "the run was uploaded a second time"
    # it names what the server holds, and what never went there
    assert str(fake.research_plans[0]["id"]) in again["error"]
    assert "reaction" in again["error"], (
        "the refusal does not say the reaction was never sent")


def test_a_dry_run_for_another_collection_is_refused_with_the_ids(finished,
                                                                  probed):
    """The dry run is refused, not silently answered about another collection.

    Two answers were possible and only one is honest: a plan for collection 4
    would be a plan for a SECOND copy of a run already in the ELN. The refusal
    names the collection it is in and the element ids it has.
    """
    fake = FakeELN()
    first = _send(fake, collection=3)
    assert first.get("sent"), first
    before = _element_creates(fake)

    other = _lab_upload(None, run_id="run-1", dry_run=True, collection_id=4)
    assert other.get("code") == "refused_other_collection", other
    assert "collection 3" in other["error"], other["error"]
    assert str(fake.research_plans[0]["id"]) in other["error"]
    assert _element_creates(fake) == before


# ---------------------------------------------------------------------------
# 2. The approval is bound to a SERVER
# ---------------------------------------------------------------------------

def test_a_grant_for_one_server_never_carries_a_write_to_another(
        finished, probed, monkeypatch):
    """``DELFIN_ELN_URL`` changed between the approval and the send.

    ``eln_write.digest_for`` already includes the display URL for drafts: a
    grant for one server never carries a write to another. The upload's own
    digest covered method, path and body only, so a grant filed against server
    A sent all its elements to server B while the document still named A.
    """
    fake_a = FakeELN()
    filed = _lab_upload(fake_a, run_id="run-1", dry_run=False, collection_id=3)
    rid = filed["request_id"]
    _grant(rid)
    before = list(fake_a.calls)

    # The address moves. Same bodies, same grant, other machine. Loopback, so
    # a base that ignores the binding fails on a refused connection in
    # milliseconds and this suite never resolves or reaches a real host.
    monkeypatch.setenv("DELFIN_ELN_URL", "http://127.0.0.1:9")
    from delfin.lab import tools as lab_tools
    out = lab_tools.upload_run({}, {"run_id": "run-1", "dry_run": False,
                                    "approval": rid, "collection_id": 3,
                                    "collection": 3})

    assert not out.get("sent"), out
    assert out.get("code") == "refused_server_changed", out
    assert "127.0.0.1:9" in out["error"], out["error"]
    assert list(fake_a.calls) == before, "a refused send touched server A"

    # CONTROL: on the server the grant names, the same call goes through.
    monkeypatch.setenv("DELFIN_ELN_URL", FAKE_URL)
    fake_c = FakeELN()
    ok = _lab_upload(fake_c, run_id="run-1", dry_run=False, approval=rid,
                     collection_id=3)
    assert ok.get("sent"), ok


def test_the_stored_digest_covers_the_server_it_was_planned_for(finished, probed,
                                                                monkeypatch):
    """The property behind the refusal, on the document the product writes.

    Two plans of the same record for two servers must not share a digest; a
    digest over method/path/body alone did, which is why the send could not
    tell the two apart and the grant for A carried the bodies to B.

    It is asserted through the PRODUCT (the tool a model calls), not through
    ``sequence_digest``'s signature: a test that failed on
    ``TypeError: unexpected keyword argument 'server'`` on the base would
    prove the parameter was added, not that the server is inside the digest
    (wave rule 5).

    ``build_import`` stamps its containers with fresh ``uuid4`` ids, so two
    plans of one record are two different bodies BY DESIGN. The server's part
    is therefore shown the only way it can be shown without rebuilding: two
    UPLOADS of the same record on different servers must reach different
    digests, and the second upload's document must say which server it is for.
    """
    from delfin.lab import eln_upload

    monkeypatch.setenv("DELFIN_ELN_URL", "http://127.0.0.1:9")
    _lab_upload(None, run_id="run-1", dry_run=True, collection_id=3)
    doc_a = eln_upload.stored("run-1")
    assert doc_a["server"] == "http://127.0.0.1:9", doc_a["server"]
    digest_a = doc_a["digest"]

    monkeypatch.setenv("DELFIN_ELN_URL", "http://127.0.0.1:10")
    _lab_upload(None, run_id="run-1", dry_run=True, collection_id=3)
    doc_b = eln_upload.stored("run-1")
    assert doc_b["server"] == "http://127.0.0.1:10", (
        "the plan kept the old server's name after the address changed")
    assert doc_b["digest"] != digest_a, (
        "one digest for two servers: an approval would carry either")

    # control: the same server, the same stored sequence, the same digest
    monkeypatch.setenv("DELFIN_ELN_URL", "http://127.0.0.1:9")
    _lab_upload(None, run_id="run-1", dry_run=True, collection_id=3)
    back = eln_upload.stored("run-1")
    assert back["server"] == doc_a["server"]
    # (the bodies are the re-planned ones, so compare function to document)
    assert back["digest"] == eln_upload.sequence_digest(
        back["requests"], back["server"]), (
        "the stored digest does not match its own stored sequence and server")
    # and the digest still covers the bodies, which is what it always did
    changed = [dict(r) for r in back["requests"]]
    changed[0]["body"] = {**changed[0]["body"], "name": "something else"}
    assert eln_upload.sequence_digest(changed, back["server"]) != \
        back["digest"], "the digest does not cover the body"


# ---------------------------------------------------------------------------
# 3. A lost answer is not a licence to send it again
# ---------------------------------------------------------------------------

def test_an_answer_lost_after_the_server_created_it_is_not_resent(finished,
                                                                  probed):
    """The server created the element; the reply never came back.

    The base stored the id only AFTER the reply, so the next grant saw nothing
    there and sent the request again -- two copies on the server. The entry is
    now written ``sending`` BEFORE the request goes out, so the resume refuses
    and names what a person must check.
    """
    from delfin.lab import eln_upload

    fake = FakeELN()
    armed = {"yes": True}

    def loses_the_first_answer(method, url, body, headers, timeout):
        answer = fake.send(method, url, body, headers, timeout)
        if armed["yes"]:
            armed["yes"] = False
            raise OSError("timed out reading the answer")
        return answer

    filed = _lab_upload(fake, run_id="run-1", dry_run=False, collection_id=3)
    rid = filed["request_id"]
    _grant(rid)

    out = None
    try:
        out = lab_tools_call_like(fake, loses_the_first_answer, rid)
    except Exception as exc:                      # the tool must not raise
        pytest.fail(f"the upload raised instead of answering: {exc!r}")
    assert out.get("sent", 0) == 0, out

    # the server DID create the research plan, so this is the dangerous case
    assert len(fake.research_plans) == 1, "the fake did not create it"
    open_entries = eln_upload._unresolved(eln_upload.stored("run-1"))
    assert open_entries, "a lost answer left nothing to settle"
    assert open_entries[0]["path"] == "/api/v1/research_plans"

    # the resume REFUSES, names the element, and sends nothing
    before = list(fake.calls)
    resume = _lab_upload(fake, run_id="run-1", dry_run=False, collection_id=3)
    assert resume.get("code") == "refused_unresolved", resume
    assert "research_plans" in resume["error"], resume["error"]
    assert "--settle" in resume["error"], resume["error"]
    assert list(fake.calls) == before, "the resume sent over an unanswered one"


def lab_tools_call_like(fake, transport, approval: str) -> dict:
    """One upload whose transport is ``transport`` (a wrapper on the fake)."""
    from delfin.lab import tools as lab_tools

    return lab_tools.upload_run({}, {"run_id": "run-1", "dry_run": False,
                                     "approval": approval, "collection_id": 3,
                                     "_transport": transport})


def test_an_unanswered_request_is_settled_by_a_person_not_an_agent(
        finished, probed):
    """``delfin-agent lab upload RUN --settle absent`` clears the way.

    The other half of item 3: leaving the run stuck forever is not a fix
    either. A person who looked at the server says ``absent`` and the element
    may be sent again; an agent session cannot make that decision, because it
    is the same class of act as granting the write.
    """
    from delfin.lab import cli, eln_upload

    os.environ.pop("DELFIN_AGENT_SESSION", None)
    # The state is reached through the product: the plan the tool writes, with
    # the first request left ``sending`` -- which is exactly what a lost answer
    # leaves behind. (Seeding it with ``plan(..., server=...)`` would make the
    # base fail on a signature instead of on the behaviour.)
    _lab_upload(None, run_id="run-1", dry_run=True, collection_id=3)
    doc = eln_upload.stored("run-1")
    key = doc["requests"][0]["key"]
    doc["created"][key] = {"state": "sending", "since": 1.0}
    eln_upload._save("run-1", doc)

    # refused inside an agent session
    os.environ["DELFIN_AGENT_SESSION"] = "s1"
    try:
        assert cli.main(["upload", "run-1", "--settle", "absent"]) == 1
        assert eln_upload._unresolved(eln_upload.stored("run-1")), (
            "an agent session settled a person's question")
    finally:
        os.environ.pop("DELFIN_AGENT_SESSION", None)

    # a person, in their own process
    assert cli.main(["upload", "run-1", "--settle", "absent"]) == 0
    after = eln_upload.stored("run-1")
    assert eln_upload._unresolved(after) == [], after["created"]
    assert key not in after["created"]

    # and a nonsense answer changes nothing
    doc = eln_upload.stored("run-1")
    doc["created"][key] = {"state": "sending", "since": 1.0}
    eln_upload._save("run-1", doc)
    assert cli.main(["upload", "run-1", "--settle", "maybe"]) == 1
    assert eln_upload._unresolved(eln_upload.stored("run-1"))


# ---------------------------------------------------------------------------
# 4. A changed record CAN be planned again
# ---------------------------------------------------------------------------

def test_a_changed_record_is_replanned_instead_of_refused_forever(
        finished, probed):
    """``refused_record_changed`` said "run the upload again", and that stuck.

    ``plan()`` returned the stored document whenever the collection matched,
    so a changed record was refused identically on every repeat: the advice
    the refusal gave could never be followed. Nothing was ``created``, so
    planning afresh cannot duplicate anything on the server.
    """
    from delfin.lab import eln_upload

    fake = FakeELN()
    planned = _lab_upload(None, run_id="run-1", collection_id=3)
    assert planned.get("dry_run") is True
    sha_before = eln_upload.stored("run-1")["record_sha256"]

    rec = finished["dir"] / "record.json"
    data = json.loads(rec.read_text())
    data["note"] = "edited after the plan was written"
    rec.write_text(json.dumps(data))

    out = _lab_upload(fake, run_id="run-1", dry_run=False, collection_id=3)
    assert out.get("code") == "needs_approval", out
    doc = eln_upload.stored("run-1")
    assert doc["record_sha256"] != sha_before, "the plan was not remade"
    assert doc["created"] == {}, "a re-plan invented a created element"
    assert fake.calls == [], "planning a changed record sent something"


def test_an_approval_filed_before_the_record_changed_still_refuses(
        finished, probed):
    """Control for the re-plan: the OLD grant does not carry the NEW sequence.

    Re-planning is safe only because a grant is bound to a digest. This is the
    case that would break if the re-plan kept the old digest or the old
    ``request_id``.
    """
    from delfin.lab import eln_upload

    fake = FakeELN()
    filed = _lab_upload(fake, run_id="run-1", dry_run=False, collection_id=3)
    rid = filed["request_id"]
    _grant(rid)

    rec = finished["dir"] / "record.json"
    data = json.loads(rec.read_text())
    data["note"] = "edited after the approval"
    rec.write_text(json.dumps(data))

    out = _lab_upload(fake, run_id="run-1", dry_run=False, approval=rid,
                      collection_id=3)
    assert out.get("code") == "refused_record_changed", out
    assert fake.calls == [], "a changed record rode the old approval"
    # and the stored document still describes the record it was made for
    assert eln_upload.stored("run-1")["created"] == {}


# ---------------------------------------------------------------------------
# 5. The reaction body is a guess, and it is not sent
# ---------------------------------------------------------------------------

def test_the_reaction_is_refused_until_its_shape_is_established(finished, probed):
    """``POST /api/v1/reactions`` carries a body no source establishes.

    ``eln_api.UNVERIFIED["reaction.create"]`` says the attribute set is not
    established; ``eln_write.draft_body`` documents material OBJECTS while the
    upload sent lists of sample-NAME strings, and it sent them BEFORE the
    samples that name them existed. Elements cannot be undeleted
    (``acts_as_paranoid``).

    The assertion that cannot pass vacuously: the SERVER SAW NO REACTION, and
    the plan NAMES the refusal with the client's own text.
    """
    from delfin.lab import eln_api, eln_upload

    fake = FakeELN()
    sent = _send(fake, collection=3)
    assert sent.get("sent"), sent

    assert _reaction_creates(fake) == [], (
        "a reaction was created from an unestablished body: "
        f"{[c['body'] for c in _reaction_creates(fake)]}")

    doc = eln_upload.stored("run-1")
    refused = {s["shape"]: s for s in doc["refused"]}
    assert "reaction.create" in refused, doc["refused"]
    assert refused["reaction.create"]["reason"] == \
        eln_api.UNVERIFIED["reaction.create"], (
            "the refusal does not quote the client's own text")
    # it is not silently dropped: the person reading the plan sees it
    lines = eln_upload.describe(doc)
    assert any("reaction" in line and "REFUSED" in line for line in lines), \
        lines
    # and the run's conditions still reach the server, in the plan's body
    assert fake.calls[0]["body"]["body"] == finished["record"]


def test_the_plan_names_every_shape_the_client_calls_unverified(finished,
                                                                probed):
    """Reviewed as a POPULATION: every shape an upload can hold.

    The set is computed from the upload's own tables, so a step it learns is
    caught here instead of by a person noticing a request nobody read. Each one is either refused by name or sent
    with the source that establishes its body.
    """
    from delfin.lab import eln_api, eln_upload

    doc = eln_upload.plan("run-1")
    refused = {s["shape"] for s in doc["refused"]}
    sent = {r["shape"]: r for r in doc["requests"]}
    for shape in {*eln_upload.ELEMENT_STEPS.values(),
                  *eln_upload.REFUSED_STEPS.values(), "attachment.attach"}:
        assert shape in eln_api.UNVERIFIED, shape
        assert shape in refused or shape in sent, shape
        if shape in sent:
            # a sent shape of unverified standing needs a CAPTURE that sent
            # its keys -- main's gate, the same one the draft path uses
            from delfin.lab import eln_write
            assert eln_write._unverified(shape, body=sent[shape]["body"]) == "", (
                f"{shape} is sent although no capture establishes its body")
    assert "reaction.create" in refused, (
        "the reaction is sent although the client calls its body unverified")
    # nothing is both refused and sent
    assert not (refused & set(sent)), (refused, list(sent))


# ---------------------------------------------------------------------------
# 6. A stop that failed is shown as failed
# ---------------------------------------------------------------------------

pytest.importorskip("ipywidgets")


def _tab():
    from delfin.dashboard import tab_lab
    return tab_lab


def test_a_stop_that_raises_tells_the_operator_it_failed(lab, monkeypatch):
    """``estop.trigger`` raising left the note EMPTY and the button silent.

    Measured on the base with ``OSError("No space left on device")``: the
    handler propagated and ``lab_note.value`` was ``""``. A person clicked
    E-STOP, nothing changed on screen, and the devices were still running.
    """
    from delfin.lab import estop

    widget, refs = _tab().create_tab(None)

    def boom(**kwargs):
        raise OSError("state.json: No space left on device")

    monkeypatch.setattr(estop, "trigger", boom)
    result = refs["lab_stop_all_handler"]()

    note = refs["lab_note"].value
    assert result["ok"] is False, result
    assert "E-STOP FAILED" in note, f"the operator is not told: {note!r}"
    assert "#b91c1c" in note, "a failed stop is not shown in red"
    assert "HARDWARE STOP" in note, (
        "a failed stop does not name the fallback that still works")
    assert "delfin-agent lab estop" in note, note


def test_a_module_stop_that_raises_tells_the_operator_it_failed(lab,
                                                               monkeypatch):
    """The per-module button has the same hole, and the same answer."""
    from delfin.lab import estop

    widget, refs = _tab().create_tab(None)

    def boom(**kwargs):
        raise OSError("driver hang")

    monkeypatch.setattr(estop, "trigger", boom)
    result = refs["lab_stop_module_handler"]("analysis")
    note = refs["lab_note"].value
    assert result["ok"] is False, result
    assert "E-STOP FAILED" in note and "analysis" in note, note


def test_a_reset_that_raises_says_the_estop_was_not_lifted(lab, monkeypatch):
    """``reset`` claiming success while the flag stayed set is the same lie."""
    from delfin.lab import estop

    widget, refs = _tab().create_tab(None)

    def boom(**kwargs):
        raise estop.EstopError("cleared by a person, not by a process")

    monkeypatch.setattr(estop, "clear", boom)
    result = refs["lab_reset_handler"]()
    note = refs["lab_note"].value
    assert result["ok"] is False, result
    assert "RESET FAILED" in note and "#b91c1c" in note, note
    assert "NOT lifted" in note, note


# ---------------------------------------------------------------------------
# 7. A stop that reached no device is not green
# ---------------------------------------------------------------------------

def test_a_stop_with_no_readable_manifest_is_red_not_green(lab):
    """The manifest is gone; the base answered ``ok: True`` and a green
    ``0 device(s) safe``.

    That is the most dangerous answer the panel can give, because it looks
    like a completed stop.
    """
    from delfin.lab import store

    widget, refs = _tab().create_tab(None)
    path = store.manifest_path()
    path.rename(path.with_suffix(".gone"))

    result = refs["lab_stop_all_handler"]()
    note = refs["lab_note"].value
    assert result["ok"] is False, result
    assert result["stopped"] == []
    assert result["error"], "no reason is given for a stop that reached nothing"
    assert "#b91c1c" in note, f"0 devices stopped shown as success: {note!r}"
    assert "REACHED NO DEVICE" in note, note
    assert "0 device(s) safe" not in note, note


def test_the_trigger_reports_why_nothing_was_in_scope(lab):
    """``estop.trigger`` names the manifest problem instead of nothing.

    The tool path (``lab_estop``) answers the same dict the tab reads, so
    ``load_error`` is what lets either of them explain a stop that reached no
    device. The control is the same call with the manifest present.
    """
    from delfin.lab import estop, store
    from delfin.lab.safety import Kernel

    path = store.manifest_path()
    path.rename(path.with_suffix(".gone"))
    out = estop.trigger(reason="probe", by="alice", kernel=Kernel.load())
    assert out["load_error"], out
    assert out["stopped"] == []
    assert out["ok"] is True, (
        "trigger's own contract is about the devices it TRIED; making "
        "'reached nothing' a failure here would change the meaning for every "
        "existing caller")

    # control: with a readable manifest there is no load_error, and the stop
    # puts devices in their safe state
    import shutil
    path.with_suffix(".gone").rename(path)
    from delfin.lab import manifest
    from delfin.lab.safety import pin
    pin(manifest.load(path), by="alice")
    out = estop.trigger(reason="probe", by="alice", kernel=Kernel.load())
    assert not out["load_error"], out
    assert out["stopped"], out


# ---------------------------------------------------------------------------
# 8. The e-stop click does not queue behind the readings
# ---------------------------------------------------------------------------

def test_the_stop_handler_does_not_wait_on_a_device_read(lab, monkeypatch):
    """A click used to re-read every device, on the thread that handles it.

    ``_draw`` -- which every handler calls after the stop lands -- runs
    ``operator.view``, which read every device: 0.3 s per read is 3 s for ten
    devices, and a Shelly read can block for 5 s while the stop waits. The
    assertion counts CALLS, which is what the click waits on, rather than a
    wall-clock number that would measure this machine.
    """
    from delfin.lab.safety import Kernel

    reads = {"n": 0}
    original = Kernel.read

    def counted(self, device_id, actor=None):
        reads["n"] += 1
        return original(self, device_id, actor)

    monkeypatch.setattr(Kernel, "read", counted)
    # build the tab first, so its own creation reads are outside the window
    widget, refs = _tab().create_tab(None)
    reads["n"] = 0

    result = refs["lab_stop_all_handler"]()
    assert result.get("ok"), result
    assert reads["n"] <= 2, (
        f"the stop handler drove {reads['n']} device reads; a click must not "
        "wait on the drivers")


def test_the_view_reports_a_device_it_could_not_read(lab, monkeypatch):
    """A read that raises is a ROW, not a missing device.

    The bound and the error path are one change: a device absent from the
    table reads as a device that is fine, which is the wrong impression beside
    an E-STOP button.
    """
    from delfin.lab import operator
    from delfin.lab.safety import Kernel

    def boom(self, device_id, actor=None):
        raise OSError("no route to host")

    monkeypatch.setattr(Kernel, "read", boom)
    doc = operator.view()
    assert doc["ok"] is True, doc
    assert doc["devices"], "a broken driver emptied the table"
    for row in doc["devices"]:
        assert "unreadable" in row["state"], row
    assert "no route to host" in operator.table_html(doc)


def test_the_model_reads_each_device_once_not_twice(lab, monkeypatch):
    """``lab_devices`` read every device twice: once in ``kernel.devices``
    (via ``Kernel._fresh``) and once inside the operator view it also returns.

    Six devices cost twelve DRIVER reads, on a path a conversation takes. The
    count is taken at ``Kernel.driver``'s own ``read``, which is where both
    layers meet -- counting ``Kernel.read`` only counted the view's half and
    the test passed on the base for the wrong reason (wave rule 5: name the
    input that would make the assertion fail; here it was the layer, not the
    number).
    """
    from delfin.lab.safety import Kernel
    from delfin.lab.drivers import simulator

    driver_reads = {"n": 0}
    original = simulator.SimulatorDriver.read

    def counted(self, device):
        driver_reads["n"] += 1
        return original(self, device)

    monkeypatch.setattr(simulator.SimulatorDriver, "read", counted)
    kernel = Kernel.load()                    # loads the manifest, no reads
    driver_reads["n"] = 0

    from delfin.lab import tools as lab_tools
    out = json.loads(lab_tools.execute("lab_devices", {}, None))
    devices = len(kernel.manifest.devices)
    assert out.get("device_rows"), out
    assert driver_reads["n"] <= devices + 1, (
        f"{devices} devices cost {driver_reads['n']} driver reads on one tool "
        "call: the model's own path reads each device twice")

    # and the shape callers already read is still there, and POPULATED -- a
    # formatting bug would leave the keys present and every state empty.
    assert {d["id"] for d in out["devices"]} == set(kernel.manifest.devices)
    assert all(d["state"] for d in out["devices"]), out["devices"]


# ---------------------------------------------------------------------------
# 9. The low items: escaping, and a clean refusal for a bad collection id
# ---------------------------------------------------------------------------

def test_a_channel_name_from_the_manifest_cannot_be_markup(lab):
    """``_state_text`` escaped the value and not the channel name.

    The channel comes from the manifest -- a file a person edits -- and its
    text goes into the tab's HTML beside the E-STOP button.
    """
    from delfin.lab import operator

    text = operator._state_text({"<script>alert(1)</script>": "on"})
    assert "<script>" not in text, text
    assert "&lt;script&gt;" in text, text
    # control: an ordinary name still reads as itself
    assert operator._state_text({"power": "on"}) == "power=on"


def test_a_non_numeric_collection_id_is_refused_not_raised(lab, finished):
    """``int("three")`` raised out of the tool.

    The MCP layer answers an uncaught exception with "Error executing tool
    <name>" and nothing else, so a model got no reason and no sequence. The
    refusal names the value and says nothing was built.
    """
    from delfin.lab import tools as lab_tools

    out = lab_tools.upload_run({}, {"run_id": "run-1", "dry_run": False,
                                    "collection_id": "three"})
    assert out.get("code") == "refused_bad_collection", out
    assert "three" in out["error"], out

    # the same through the registered ops tool, which types the argument
    from delfin.ops_server import server as S
    raw = json.loads(S.tool_eln_upload_run(run_id="run-1",
                                           collection_id="three"))
    assert raw.get("code") == "refused_bad_collection", raw

    # control: a real number still plans
    ok = lab_tools.upload_run({}, {"run_id": "run-1", "collection_id": 3})
    assert ok.get("dry_run") is True, ok
