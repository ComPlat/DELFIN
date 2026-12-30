"""A ``findings_seen.json`` that holds no list is REFUSED, never read as clean.

``findings.seen_signatures`` is the dedup memory of the debrief queue: a
signature in it stops the same finding being queued twice. The guard raises
``DebriefError`` when the file's body is not a list of signatures, because a
seen file this module cannot read is its own record -- guessing an answer
(empty set) from a shape it does not recognise would re-queue everything the
person already saw, silently, on exactly the run where the state is broken.

RED on a tree without ``delfin/agent/swarm/findings.py``: the module does not
exist there, so the import is guarded and EACH test fails for its own reason
(a collection-time import would make pytest exit before any test runs, and
"red on the base" would never be measured). The control test is skipped on
such a tree -- it pins the happy path, which a tree without the module has
nothing to pin -- and the refusal test fails, which is the reason this names.
"""

from __future__ import annotations

import json

import pytest

try:
    from delfin.agent.swarm import findings
except ImportError:  # the base has no findings module: fail per test, not at collection
    findings = None


def _requires_findings():
    if findings is None:
        pytest.fail("delfin.agent.swarm.findings does not exist on this tree: "
                    "the seen-file guard this test pins is not there either")


def test_a_seen_file_that_holds_no_list_is_refused(tmp_path) -> None:
    """The guard fails closed: a malformed seen file is a refusal.

    The mutation this pins: ``if not isinstance(got, list): return set()``
    in ``seen_signatures`` -- the guard that answers "nothing seen yet" when
    the file's shape is wrong. With that mutant the dedup memory silently
    resets on every broken read and the same finding is queued again.
    """
    _requires_findings()
    seen_path = tmp_path / "ops" / "queue" / "findings_seen.json"
    seen_path.parent.mkdir(parents=True, exist_ok=True)
    seen_path.write_text(
        json.dumps({"signatures": {"sig:not-a-list": True}}),
        encoding="utf-8",
    )
    with pytest.raises(findings.DebriefError) as err:
        findings.seen_signatures(tmp_path)
    assert "holds no list of" in str(err.value)


def test_a_seen_file_that_is_a_list_is_read(tmp_path) -> None:
    """The control: a well-formed seen file reads back its signatures.

    Passes on the base too -- it pins the happy path the guard must keep
    working, not the refusal -- so the red test above is the one that shows
    the change. On a tree without the module it is skipped: there is no happy
    path to pin, and a skip here hides no claim the refusal test makes.
    """
    if findings is None:
        pytest.skip("no findings module on this tree: nothing to pin")
    seen_path = tmp_path / "ops" / "queue" / "findings_seen.json"
    seen_path.parent.mkdir(parents=True, exist_ok=True)
    seen_path.write_text(
        json.dumps(["sig:aaaaaaaaaaaaaaaa", "sig:bbbbbbbbbbbbbbbb"]),
        encoding="utf-8",
    )
    got = findings.seen_signatures(tmp_path)
    assert got == {"sig:aaaaaaaaaaaaaaaa", "sig:bbbbbbbbbbbbbbbb"}