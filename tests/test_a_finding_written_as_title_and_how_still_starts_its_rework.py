"""A reviewer's {title, how} finding is the recipe's {failure, fix}.

``delfin-agent swarm wave review-record`` takes the reviewer's findings
as JSON and refuses a record the recipe cannot compose from — with good
reason, a half-empty finding makes a package a member cannot work. But
the refusal also hit complete findings written in the other spelling
reviewers actually use: ``{"title": ..., "how": ...}`` names the same
two halves the recipe calls ``failure`` and ``fix``. On main the verb
answered ``finding 'f1' is missing failure, fix`` and wrote nothing, so
a sound review started no wave.

``validate_record`` now maps title->failure and how->fix before the
checks. An alias moves only when it fills an empty canonical half; when
the canonical key is there it wins and the alias stays as written. The
caller's finding dicts are not changed: the mapped record is returned. These tests drive
``cli.main`` -- the same entry ``review-record`` reaches -- and read the
record the verb wrote, then compose the package brief from it, because
the claim is that a {title, how} review reaches the member's brief.

Controls that must stay true on main and here: the canonical shape
composes, and a finding still missing either half is refused and writes
nothing.
"""

from __future__ import annotations

import json

from delfin.agent import cli
from delfin.agent.swarm import rework


def _finding(**over):
    base = {"id": "f1", "severity": "blocks", "verdict": "REWORK",
            "file": "delfin/agent/swarm/guard.py", "line": 404}
    base.update(over)
    return base


def _verb(tmp_path, findings, pr="1042"):
    src = tmp_path / "findings.json"
    src.write_text(json.dumps({"findings": findings}))
    dst = tmp_path / f"record-{pr}.json"
    rc = cli.main(["swarm", "wave", "review-record", pr, "--verdict",
                   "REWORK", "--branch", "wave/t/a1", "--findings", str(src),
                   "--path", str(dst)])
    return rc, dst


# ------------------------------------------------ red on main: the alias


def test_title_and_how_compose_a_record_the_recipe_can_read(tmp_path):
    """red on main: the verb refused this record (missing failure, fix)."""
    rc, dst = _verb(tmp_path, [
        _finding(title="the tick never looks at a review verdict",
                 how="a tick hook keyed on the record, idempotent")])
    assert rc == 0, "a complete finding written as {title, how} was refused"
    rec = json.loads(dst.read_text())
    f = rec["findings"][0]
    assert f["failure"] == "the tick never looks at a review verdict"
    assert f["fix"] == "a tick hook keyed on the record, idempotent"
    # One spelling lands on disk: no alias left for a later reader to
    # trip over.
    assert "title" not in f and "how" not in f


def test_the_composed_brief_carries_the_mapped_halves(tmp_path):
    """red on main: nothing was written, so no brief existed at all.

    The package brief is what the member reads (rework._brief formats
    f['failure'] and f['fix']); a mapped record must reach it.
    """
    rc, dst = _verb(tmp_path, [
        _finding(title="two verdicts start two waves",
                 how="read the attempt count first")])
    assert rc == 0
    rec = json.loads(dst.read_text())
    packages = rework.plan(rec)
    body = packages[0]["body"]
    assert "Failure: two verdicts start two waves" in body
    assert "Fix asked: read the attempt count first" in body


def test_the_canonical_key_wins_when_both_spellings_are_present(tmp_path):
    """A finding carrying both halves keeps the canonical words, and the
    title the reviewer wrote next to them is kept, not silently dropped.

    On main such a finding kept every key; the alias must neither
    overwrite a real failure/fix nor cost the record its title.
    """
    rc, dst = _verb(tmp_path, [
        _finding(failure="canonical failure", fix="canonical fix",
                 title="alias title", how="alias how")])
    assert rc == 0
    f = json.loads(dst.read_text())["findings"][0]
    assert f["failure"] == "canonical failure"
    assert f["fix"] == "canonical fix"
    assert f["title"] == "alias title" and f["how"] == "alias how"


def test_a_stored_title_survives_the_next_review(tmp_path):
    """write_record re-validates the stored findings when a later verdict
    is appended; a {title, failure, fix} finding must come out of that
    second pass with its title."""
    first = _finding(title="short name", failure="it breaks", fix="mend it")
    rc, dst = _verb(tmp_path, [first])
    assert rc == 0
    rec = json.loads(dst.read_text())
    again = rework.validate_record(rec)
    assert again["findings"][0]["title"] == "short name"
    assert again["findings"][0]["failure"] == "it breaks"


def test_validate_record_does_not_change_the_callers_findings():
    """The mapping works on copies: the dicts the caller passed in are the
    same after the call, and the returned record carries the mapped ones."""
    finding = _finding(title="the tick never looks", how="key it on the record")
    rec = {"pr": 7, "branch": "wave/t/a1", "verdicts": ["REWORK"],
           "findings": [finding]}
    before = json.loads(json.dumps(rec))
    out = rework.validate_record(rec)
    assert rec == before, "validate_record changed the caller's record"
    got = out["findings"][0]
    assert got["failure"] == "the tick never looks"
    assert got["fix"] == "key it on the record"
    assert "title" not in got and "how" not in got


def test_a_blank_canonical_half_is_filled_by_the_alias(tmp_path):
    """``"failure": ""`` alongside a title is the alias's case, not a
    reviewer choosing emptiness: the missing-field check exists to stop
    a finding nobody can work, and a blank canonical half says nothing
    the alias does not already say."""
    rc, dst = _verb(tmp_path, [
        _finding(failure="", title="alias failure", how="alias how")])
    assert rc == 0, "a blank canonical half refused an alias-filled finding"
    f = json.loads(dst.read_text())["findings"][0]
    assert f["failure"] == "alias failure"


# ------------------------------------------- controls green on main too


def test_control_the_canonical_shape_still_composes(tmp_path):
    """CONTROL (green on main too): {failure, fix} is untouched."""
    rc, dst = _verb(tmp_path, [
        _finding(failure="it breaks", fix="mend it")])
    assert rc == 0
    rec = json.loads(dst.read_text())
    assert rec["findings"][0]["failure"] == "it breaks"
    assert rec["findings"][0]["fix"] == "mend it"


def test_control_a_finding_missing_both_halves_is_still_refused(tmp_path):
    """CONTROL (green on main too): a half-empty finding writes nothing.

    The mapping must not become a repair: with neither failure nor fix
    (nor their aliases) the record is still refused and no file appears.
    """
    rc, dst = _verb(tmp_path, [_finding()], pr="1043")
    assert rc != 0, "a finding with no failure and no fix was accepted"
    assert not dst.exists()


def test_control_a_non_text_alias_is_refused_not_carried(tmp_path):
    """The alias travels through the same type check: a dict title is
    refused, never written into the record as a failure."""
    rc, dst = _verb(tmp_path, [
        _finding(title={"nested": "no"}, how="alias how")], pr="1044")
    assert rc != 0
    assert not dst.exists()
