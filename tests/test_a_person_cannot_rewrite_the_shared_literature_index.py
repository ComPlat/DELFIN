"""A person cannot rewrite the literature index every other person reads.

People mode (one account, ~/people/<name>) links each person's
``~/.delfin/doc_index.json`` to the account owner's index
(tools/windows-launcher/remote_bootstrap.sh). Measured on the lab Pi on
2026-11-30: a person's contained ops server had the owner's index bound
WRITABLE, and ``index_new_pdf`` wrote through the link -- one person's
agent could change what every other person's agent reads as manuals.

The link is read-only from the person's side; the owner's own file and a
person's own copy stay writable.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from delfin.agent import mcp_isolation
from delfin.doc_server import indexer


def _accounts(tmp_path: Path) -> tuple[Path, Path, Path]:
    owner = tmp_path / "account"
    shared = owner / ".delfin" / "doc_index.json"
    shared.parent.mkdir(parents=True)
    shared.write_text(json.dumps({"version": 1, "documents": {"orca": {}}}))
    person = owner / "people" / "alice"
    (person / ".delfin").mkdir(parents=True)
    (person / "agent_workspace").mkdir()
    (person / ".delfin" / "doc_index.json").symlink_to(shared)
    return owner, shared, person


def test_the_contained_server_gets_the_shared_index_read_only(tmp_path):
    _, shared, person = _accounts(tmp_path)
    iso = mcp_isolation.delfin_roots(settings={}, home=person, interpreter="/nonexistent")
    assert str(shared.resolve()) not in iso.write_roots
    assert str(shared.resolve()) in iso.read_roots


def test_the_owners_own_index_stays_writable(tmp_path):
    owner, shared, _ = _accounts(tmp_path)
    (owner / "agent_workspace").mkdir()
    iso = mcp_isolation.delfin_roots(settings={}, home=owner, interpreter="/nonexistent")
    assert str(shared.resolve()) in iso.write_roots


def test_index_new_pdf_does_not_write_through_the_link(tmp_path, monkeypatch):
    _, shared, person = _accounts(tmp_path)
    before = shared.read_bytes()
    monkeypatch.setenv("HOME", str(person))
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: person))
    monkeypatch.setattr(indexer, "build_index",
                        lambda *a, **k: {"version": 1, "documents": {"planted": {}}})
    pdf = person / "agent_workspace" / "paper.pdf"
    pdf.write_bytes(b"%PDF-1.4\n")
    from delfin import api
    out = api.index_new_pdf(str(pdf))
    assert out["ok"] is False and "read-only" in out["error"]
    assert shared.read_bytes() == before
    assert (person / ".delfin" / "doc_index.json").is_symlink()


def test_the_indexer_command_does_not_write_through_the_link(tmp_path, monkeypatch):
    _, shared, person = _accounts(tmp_path)
    before = shared.read_bytes()
    lit = tmp_path / "literature"
    lit.mkdir()
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: person))
    monkeypatch.setattr(indexer, "build_index",
                        lambda *a, **k: {"version": 1, "documents": {}, "document_count": 0})
    with pytest.raises(SystemExit):
        indexer.main(["--path", str(lit)])
    assert shared.read_bytes() == before


@pytest.mark.parametrize("target", ["own", "inside"])
def test_a_persons_own_index_is_writable(tmp_path, target):
    _, _, person = _accounts(tmp_path)
    link = person / ".delfin" / "doc_index.json"
    link.unlink()
    if target == "own":
        link.write_text("{}")
    else:
        own = person / "agent_workspace" / "index.json"
        own.write_text("{}")
        link.symlink_to(own)
    assert indexer.shared_index_reason(link, person) == ""
