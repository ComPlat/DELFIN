"""An ELN write carries only what a capture sent, and a probe never strands.

Four review findings on the capture gate (2026-12-05), each measured:

1. The gate compared the shape NAME only. A capture of ``reaction.create``
   that sent ``{name, collection_id}`` let a draft with ``materials`` and a
   key nobody probed be filed, approved and sent.
2. A probe whose create phase raised (a refused capture write, a disk error)
   left its collection and sample on the server and wrote no run record.
3. An older passing capture outlived a newer failed one, and a fixture whose
   recorded shape differed from its file name verified that other shape.
4. A person called "per" made every probe fail: the leak gate matched the
   name inside keys such as ``per_page``.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from _eln_fake import FAKE_URL, FakeELN, seed_captures


@pytest.fixture
def person(tmp_path, monkeypatch):
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("DELFIN_LAB_DIR", str(tmp_path / "lab"))
    monkeypatch.setenv("DELFIN_PERSON", "alice")
    monkeypatch.setenv("DELFIN_ELN_URL", FAKE_URL)
    monkeypatch.setenv("DELFIN_ELN_CAPTURE", str(tmp_path / "no-captures"))
    monkeypatch.delenv("DELFIN_AGENT_SESSION", raising=False)
    from delfin.agent import trust_store
    trust_store.forget_cached_keys()
    return tmp_path


def _client(fake: FakeELN):
    from delfin.lab import eln_api
    return eln_api.Client(FAKE_URL, lambda name: fake.token,
                          transport=fake.send)


def _captured(tmp_path: Path, monkeypatch, fake: FakeELN) -> Path:
    directory = tmp_path / "captures"
    monkeypatch.setenv("DELFIN_ELN_CAPTURE", seed_captures(directory, fake=fake))
    return directory


# 1 -------------------------------------------------------------------------

def test_a_key_no_capture_sent_is_refused_before_anything_is_filed(
        person, monkeypatch):
    """Red on the base: the draft below was filed as ``needs_approval``."""
    from delfin.lab import eln_write

    fake = FakeELN()
    _captured(person, monkeypatch, fake)
    fake.calls.clear()
    fields = {"name": "r1", "collection_id": fake.own[0]["id"],
              "totally_unseen_key": {"deep": [1, 2]}}
    with pytest.raises(eln_write.WriteRefused) as exc:
        eln_write.create_draft(_client(fake), "reaction", fields)
    assert exc.value.code == "refused_shape_unverified", exc.value.code
    assert "totally_unseen_key" in str(exc.value)
    assert eln_write.pending() == []
    assert fake.calls == []


def test_a_reaction_with_materials_is_filed_because_the_probe_sent_them(
        person, monkeypatch):
    """The control: the probe's reaction create carries ``materials``."""
    from delfin.lab import eln_probe, eln_write

    fake = FakeELN()
    _captured(person, monkeypatch, fake)
    assert "materials" in eln_probe.verified("reaction.create")["request_keys"]
    fields = {"name": "r1", "collection_id": fake.own[0]["id"],
              "materials": {"starting_materials": [{"smiles": "CCO"}]}}
    with pytest.raises(eln_write.WriteRefused) as exc:
        eln_write.create_draft(_client(fake), "reaction", fields)
    assert exc.value.code == "needs_approval", exc.value.code


# 2 -------------------------------------------------------------------------

def test_a_failing_create_phase_still_removes_what_it_made_and_keeps_a_record(
        person, monkeypatch):
    """Red on the base: nothing was deleted and no run record was written."""
    from delfin.lab import eln_probe

    fake = FakeELN()

    def broken_attach(run_, sample_id):
        raise OSError("disk full while writing a fixture")

    monkeypatch.setattr(eln_probe, "_attach", broken_attach)
    directory = person / "captures"
    with pytest.raises(OSError):
        eln_probe.run(_client(fake), directory, allow_writes=True,
                      confirm=lambda url: True)
    removed = {row["element"] for row in fake.deleted}
    assert {"samples", "reactions", "collections"} <= removed, fake.deleted
    record = json.loads(next(directory.glob("*.capture.json")).read_text())
    assert "disk full" in record["error"]
    assert {row["what"] for row in record["removed"]} >= {"sample",
                                                          "collection"}


# 3 -------------------------------------------------------------------------

def _rewrite(path: Path, **changes) -> None:
    from delfin.lab import eln_probe
    record = json.loads(path.read_text())
    record.update(changes)
    record["sha256"] = eln_probe._digest(record)
    path.write_text(json.dumps(record))


def test_a_newer_failed_capture_closes_the_gate_an_older_one_opened(
        person, monkeypatch):
    from delfin.lab import eln_probe

    fake = FakeELN()
    directory = _captured(person, monkeypatch, fake)
    old = next(directory.glob("*.sample.create.json"))
    newer = directory / ("9" + old.name)      # sorts after: the newest
    newer.write_text(old.read_text())
    _rewrite(newer, status=422, verified=False)
    assert eln_probe.verified("sample.create") is None
    assert newer.name in eln_probe.unverified_reason("sample.create")


def test_a_capture_renamed_into_another_shape_verifies_nothing(
        person, monkeypatch):
    from delfin.lab import eln_probe

    fake = FakeELN()
    directory = _captured(person, monkeypatch, fake)
    sample = next(directory.glob("*.sample.create.json"))
    for path in directory.glob("*.reaction.create.json"):
        path.unlink()
    (directory / sample.name.replace("sample.create",
                                     "reaction.create")).write_text(
        sample.read_text())
    assert eln_probe.verified("reaction.create") is None
    assert "records the shape" in eln_probe.unverified_reason(
        "reaction.create")


# 4 -------------------------------------------------------------------------

def test_a_short_person_name_inside_a_key_does_not_stop_the_probe(
        person, monkeypatch):
    """Red on the base: "per" matched ``per_page`` and the read probe raised."""
    from delfin.lab import eln_probe

    monkeypatch.setenv("DELFIN_PERSON", "per")
    fake = FakeELN()
    out = eln_probe.run(_client(fake), person / "captures")
    assert Path(out["capture_file"]).exists()


def test_the_same_name_as_a_value_is_still_refused():
    from delfin.lab import eln_probe

    with pytest.raises(RuntimeError):
        eln_probe._refuse_to_leak({"detail": "owned by per"}, ["per"])
    eln_probe._refuse_to_leak({"per_page": 1, "samples": []}, ["per", "sam"])
