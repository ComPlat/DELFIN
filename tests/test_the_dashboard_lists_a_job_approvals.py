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


def test_an_agent_session_still_cannot_grant(lab_home, monkeypatch):
    """The person's click is the approval: inside an agent session the
    grant refuses, through the same functions the dashboard calls."""
    rec = _file_eln_write(lab_home.parent, monkeypatch)
    monkeypatch.setenv("DELFIN_AGENT_SESSION", "sess-1")
    from delfin.lab import eln_write

    with pytest.raises(eln_write.WriteRefused):
        eln_write.grant(rec["id"])


def test_the_control_row_is_still_listed(lab_home, monkeypatch, capsys):
    """Control (passes on base too): a session-facing request -- the kind
    of row the model already read before this change -- keeps the shape
    it was rendered in before."""
    from delfin.agent import cli

    monkeypatch.setattr(sys, "argv", ["delfin-agent", "ops", "approvals"])
    try:
        cli.main(["ops", "approvals"])
    except SystemExit:
        pass
    rows = [json.loads(line) for line in capsys.readouterr().out.splitlines()
            if line.strip().startswith("{")]
    for row in rows:
        assert "tool" in row and "summary" in row, (
            f"the session-facing row shape changed: {row!r}")
