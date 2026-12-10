"""The approval model lists a job's ELN/lab requests, and an ended job's
request is marked stale.

The defect this protects (measured 2026-12-09, single-board box): a remote
job filed an ELN-write approval; ``delfin-agent approvals ls`` held it; no
listing a person reads showed it and the job waited until it was stopped.
The model behind ``ops_interface.pending_approvals()`` read only the
session-facing sources (terminal_confirm, file_confirm) -- the ELN-write
ledger and the lab approval ledger were invisible to it.

Every claim here is driven through the product entry point
``cli.main(["ops", "approvals"])`` -- the verb that renders those rows, and
the only caller of that model in the tree -- never through a helper the
test defined itself. The dashboard's own approval panel is a different
surface: it renders the live session's requests (``live_tab``'s
``_sync_approvals``), and a request filed by a job carries no session, so
this model's rows do not reach it.
"""

from __future__ import annotations

import json
import sys

import pytest

MAIN = "delfin.agent.cli:main"


@pytest.fixture()
def lab_home(tmp_path, monkeypatch):
    """A scratch HOME with the lab store under it and no agent-session
    marker, so the request filed below is a real record in the real
    ledger."""
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.delenv("DELFIN_AGENT_SESSION", raising=False)
    return home


def _file_eln_write(tmp_path, monkeypatch, name="draft-from-a-job"):
    """File one real ELN-write request through the ledger's own filing
    route, so the row the dashboard must show is a real record.

    *name* varies the request's name because filing is idempotent per
    digest: two calls with the same body return the SAME record, so a
    test that needs a second, distinct request must differ here.
    """
    from delfin.lab import eln_write

    monkeypatch.setenv("DELFIN_PERSON", "person-1")
    digest_ = eln_write.digest_for("https://eln.example.org", "sample",
                    {"name": name})
    rec = eln_write.file_request(digest_=digest_, person="person-1",
                 session="", element="sample",
                                 body={"name": name},
                    base_url="https://eln.example.org")
    return rec


def test_a_job_eln_write_request_is_listed(lab_home, monkeypatch, capsys):
    """RED on base: the ELN-write request exists in the ledger, but the
    approval model does not list it -- the model read only
    terminal_confirm + file_confirm."""
    rec = _file_eln_write(lab_home.parent, monkeypatch)
    from delfin.agent import cli

    monkeypatch.setattr(sys, "argv", ["delfin-agent", "ops", "approvals"])
    try:
        cli.main(["ops", "approvals"])
    except SystemExit:
        pass
    rows = [json.loads(line) for line in capsys.readouterr().out.splitlines()
            if line.strip().startswith("{")]
    listed = [r for r in rows if r.get("id") == rec["id"]]
    assert listed, (f"the ELN-write request {rec['id']} filed by a job is "
                    f"not in the approval model; rows={rows!r}")
    row = listed[0]
    assert row.get("source_kind") == "eln_write", (
        "the row must say what it is, so the person can decide")
    assert row.get("summary"), "the row must say what the request writes"


def test_a_request_of_an_ended_job_is_marked_stale(lab_home, monkeypatch, capsys):
    """A request whose FILER has ended carries ``job_ended`` and is offered
    for removal -- it is never granted automatically.

    The identity is the one the filing path records (``store.filer_identity``),
    rewritten to a process that cannot be there; nothing here invents a
    field the product does not write, which is what an earlier version of
    this test did -- it set a pid on a record whose real filer was this
    test process, so it measured a shape no job produces.
    """
    rec = _file_eln_write(lab_home.parent, monkeypatch)
    from delfin.lab import store

    assert rec.get("pid"), (
        "the filing path must record who filed the request, or no reader "
        "can ever tell that its job ended")
    with store.state() as doc:
        doc.setdefault("eln_writes", {})[rec["id"]].update(
            {"pid": 999999999, "proc_start": "", "host": ""})
    from delfin.agent import cli

    monkeypatch.setattr(sys, "argv", ["delfin-agent", "ops", "approvals"])
    try:
        cli.main(["ops", "approvals"])
    except SystemExit:
        pass
    rows = [json.loads(line) for line in capsys.readouterr().out.splitlines()
            if line.strip().startswith("{")]
    row = [r for r in rows if r.get("id") == rec["id"]][0]
    assert row.get("job_ended") is True, (
        "a request whose filing process is provably gone must be marked "
        "job ended")
    assert row.get("offer") == "remove", (
        "a stale request is offered for removal, never granted")
    ledger_rec = store.snapshot().get("eln_writes", {}).get(rec["id"])
    assert ledger_rec is not None and ledger_rec.get("status") == "pending", (
        "the stale mark never grants the request: the ledger still holds "
        "it as pending")


def test_a_living_job_request_is_not_marked_stale(lab_home, monkeypatch, capsys):
    """Control for the mark: a request filed by a process that is still
    here is listed and NOT offered for removal."""
    rec = _file_eln_write(lab_home.parent, monkeypatch)
    from delfin.agent import cli

    monkeypatch.setattr(sys, "argv", ["delfin-agent", "ops", "approvals"])
    try:
        cli.main(["ops", "approvals"])
    except SystemExit:
        pass
    rows = [json.loads(line) for line in capsys.readouterr().out.splitlines()
            if line.strip().startswith("{")]
    row = [r for r in rows if r.get("id") == rec["id"]][0]
    assert row.get("job_ended") is False, (
        "this process filed it and is still running; nothing may call it "
        "ended -- a wrong 'ended' offers to remove a request the job waits on")
    assert row.get("offer") == "", "a live request is not offered for removal"


def test_the_listed_eln_rows_are_exactly_what_the_grant_offers(lab_home, monkeypatch, capsys):
    """The model lists exactly the requests the grant's own reader offers.

    Including the ``expires`` filter: a copy of that filter which forgot it
    listed a request whose grant refuses as ``refused_expired`` -- a click
    the person cannot make succeed. Comparing against the ledgers' own
    ``pending()`` rather than against "an expired one is absent", because
    on the base an expired request is also absent (nothing is listed at
    all), so that form passes without measuring the filter.
    """
    live = _file_eln_write(lab_home.parent, monkeypatch, name="still-open")
    expired = _file_eln_write(lab_home.parent, monkeypatch, name="ran-out")
    from delfin.lab import eln_write, store

    with store.state() as doc:
        doc.setdefault("eln_writes", {})[expired["id"]].update({"expires": 1.0})
    from delfin.agent import cli

    monkeypatch.setattr(sys, "argv", ["delfin-agent", "ops", "approvals"])
    try:
        cli.main(["ops", "approvals"])
    except SystemExit:
        pass
    rows = [json.loads(line) for line in capsys.readouterr().out.splitlines()
            if line.strip().startswith("{")]
    listed = {r["id"] for r in rows if r.get("source_kind") == "eln_write"}
    offered = {r["id"] for r in eln_write.pending()}
    assert listed == offered, (
        "the model must list exactly the ELN requests the grant offers; "
        f"model={sorted(listed)} grant={sorted(offered)}")
    assert expired["id"] not in listed, (
        "an expired request must not be listed: its grant refuses")
    assert live["id"] in listed, "a live request must be listed"


def test_a_lab_request_is_listed_with_its_own_kind(lab_home, monkeypatch, capsys):
    """The lab ledger is read too, and says which kind of request it is."""
    from delfin.lab import approvals, store

    monkeypatch.setenv("DELFIN_PERSON", "person-1")
    with store.state() as doc:
        rec = approvals.file_request(
            doc, digest_="d" * 64, person="person-1", session="",
            device="stirrer", channel="rpm", value=200, unit="rpm",
            now=store.now())
    from delfin.agent import cli

    monkeypatch.setattr(sys, "argv", ["delfin-agent", "ops", "approvals"])
    try:
        cli.main(["ops", "approvals"])
    except SystemExit:
        pass
    rows = [json.loads(line) for line in capsys.readouterr().out.splitlines()
            if line.strip().startswith("{")]
    listed = [r for r in rows if r.get("id") == rec["id"]]
    assert listed, "the lab ledger's request must reach the model too"
    assert listed[0].get("source_kind") == "lab", listed[0]


def _a_session_facing_question(tmp_path, monkeypatch):
    """Publish one real session-facing question -- the kind of row the model
    already listed before this change.

    Driven through ``terminal_confirm.publish_waiting``, the product's own
    writer for a question a session parks in the room, so the record has the
    shape its three readers agree on. The room is redirected because
    ``_PENDING_DIR`` is fixed at import: setting HOME alone would leave the
    record in the developer's real directory.
    """
    from delfin.agent import terminal_confirm as tc

    room = tmp_path / "pending"
    monkeypatch.setattr(tc, "_PENDING_DIR", room)
    path = tc.publish_waiting(surface="terminal", kind="ask", tool="bash",
                              command="ls -l", payload={"text": "allow ls?"})
    assert path is not None, "the question must be published"
    return tc.request_id_of(path)


def _approval_rows(capsys, monkeypatch):
    """Run the product verb and read the rows it printed, as a person does."""
    from delfin.agent import cli

    monkeypatch.setattr(sys, "argv", ["delfin-agent", "ops", "approvals"])
    try:
        cli.main(["ops", "approvals"])
    except SystemExit:
        pass
    return [json.loads(line) for line in capsys.readouterr().out.splitlines()
            if line.strip().startswith("{")]


def test_a_job_request_is_offered_for_removal_and_never_granted_by_a_session(
        lab_home, tmp_path, monkeypatch, capsys):
    """RED on base: a job's request reaches the model, is offered the removal
    click when its filer is gone, and the grant still refuses inside a
    session -- the person's click is the approval.

    Two halves in one test on purpose: the base lists no job row at all, so
    the grant half cannot be reached there either. A test that only asserted
    the refusal would pass on the base without ever exercising the change.
    """
    rec = _file_eln_write(lab_home.parent, monkeypatch)
    from delfin.lab import eln_write, store

    with store.state() as doc:
        doc.setdefault("eln_writes", {})[rec["id"]].update(
            {"pid": 999999999, "proc_start": "", "host": ""})
    rows = _approval_rows(capsys, monkeypatch)
    listed = [r for r in rows if r.get("id") == rec["id"]]
    assert listed, (
        f"the request {rec['id']} filed by a job is not in the model; "
        f"rows={rows!r}")
    assert listed[0].get("offer") == "remove", (
        "a request whose filing process is provably gone is offered the "
        "removal click, never granted automatically")

    monkeypatch.setenv("DELFIN_AGENT_SESSION", "sess-1")
    with pytest.raises(eln_write.WriteRefused):
        eln_write.grant(rec["id"])


def test_a_row_is_not_called_ended_when_the_question_cannot_be_answered(
        lab_home, monkeypatch, capsys):
    """RED on base: when the process check itself fails, the row is listed
    and NOT offered for removal -- the mark fails closed.

    ``_job_ended`` answers False wherever the question cannot be asked, and
    that is the direction to keep: a check that raised and answered "ended"
    would offer to remove a request whose job is still waiting on it.
    """
    rec = _file_eln_write(lab_home.parent, monkeypatch)
    from delfin.agent import terminal_confirm as tc

    def _cannot_say(_rec):
        raise OSError("the kernel will not say")

    monkeypatch.setattr(tc, "_asker_is_gone", _cannot_say)
    rows = _approval_rows(capsys, monkeypatch)
    listed = [r for r in rows if r.get("id") == rec["id"]]
    assert listed, (f"the job's request {rec['id']} is not listed; "
                    f"rows={rows!r}")
    assert listed[0].get("job_ended") is False, (
        "a check that could not answer must not call the job ended")
    assert listed[0].get("offer") == "", (
        "nothing may be offered for removal on a guess")


def test_the_control_row_is_still_listed(lab_home, tmp_path, monkeypatch, capsys):
    """Control, green on base too: a session-facing question -- the kind of
    row the model already read before this change -- is still listed, with
    its tool and summary, and is not offered the removal click.

    It passes on both trees because it protects what must NOT change: the
    two session-facing sources still feed the model, and the job-ended mark
    is not widened onto a row whose filer is this live process. It would
    fail the moment either source was dropped or every row were offered for
    removal.
    """
    qid = _a_session_facing_question(tmp_path, monkeypatch)
    _file_eln_write(lab_home.parent, monkeypatch, name="a-job-row")
    rows = _approval_rows(capsys, monkeypatch)
    listed = [r for r in rows if r.get("id") == qid]
    assert listed, (f"the session-facing question {qid} is no longer listed; "
                    f"rows={rows!r}")
    row = listed[0]
    assert row.get("tool") == "bash", row
    assert row.get("summary") == "ls -l", row
    assert row.get("offer", "") == "", (
        "this process filed it and is still running: a live request is never "
        "offered for removal -- a wrong 'ended' would remove a question the "
        "session waits on")
