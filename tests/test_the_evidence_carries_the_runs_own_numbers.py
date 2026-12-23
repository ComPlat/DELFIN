"""The evidence carries the run's own numbers, not nulls where a key moved.

``write_evidence`` reads the run record by NAME -- ``record.get("budget_used")``
and twenty-eight more such reads -- with a default of ``None``. That is the
right coupling (the evidence is the record's consumer, not a second writer of
it), but it is a silent one: rename a field in the run and the evidence keeps
writing, with ``null`` where the number used to be. Nothing turns red, and the
gap shows only when somebody reads the evidence and believes it.

``budget_used``, ``cache_hits``, ``operators`` and ``selector`` were asserted
by no test against what the evidence wrote. This file asserts the mapping
itself: for each field, the value in ``candidate.json`` must equal the value in
the record AND must not be ``None``.

Red on the base: ``delfin.chemdarwin.evidence`` does not exist on
``origin/main``, so the guarded import leaves every test here failing with the
reason it names instead of pytest exiting 4 on a collection error.

What would make these tests fail: renaming a field on either side, or an
evidence writer that stops passing one through.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

try:
    from test_an_occupied_cell_opens_its_evidence_record import _fixture_run
    from delfin.chemdarwin.evidence import write_evidence
except ImportError:  # origin/main has neither the evidence package nor the
    _fixture_run = None  # fixture campaign that feeds it
    write_evidence = None

#: (section in candidate.json, key in that section, key in the run record).
#: Every pair the evidence reads from the record by name and a reader would
#: take at face value.
CARRIED = [
    ("commands_and_settings", "oracle", "oracle"),
    ("commands_and_settings", "budget", "budget"),
    ("commands_and_settings", "budget_used", "budget_used"),
    ("commands_and_settings", "seed_setting", "seed"),
    ("commands_and_settings", "selector", "selector"),
    ("commands_and_settings", "operators", "operators"),
    ("commands_and_settings", "stopped", "stopped"),
    ("resource_usage", "cache_hits", "cache_hits"),
    ("resource_usage", "budget_used", "budget_used"),
]


def _require_evidence():
    if write_evidence is None or _fixture_run is None:
        raise AssertionError(
            "delfin.chemdarwin.evidence does not exist on origin/main -- a run "
            "there writes run.json and no evidence tree, so there is nothing "
            "whose fields could be compared with the record's")


def _candidate(tmp_path):
    """The run record and the candidate.json its evidence wrote."""
    _require_evidence()
    record, work_root = _fixture_run(tmp_path)
    write_evidence(record, work_root)
    cells = [p for p in (Path(work_root) / "evidence").iterdir()
             if p.is_dir() and p.name != "superseded"]
    assert cells, "the run wrote no occupied cell to read"
    return record, json.loads((cells[0] / "candidate.json").read_text(
        encoding="utf-8"))


@pytest.mark.parametrize("section,field,key", CARRIED,
                         ids=[f"{s}.{f}" for s, f, _ in CARRIED])
def test_the_evidence_field_is_the_records_own_value(tmp_path, section, field,
                                                     key):
    """Each carried field equals the record's value and is not null."""
    record, candidate = _candidate(tmp_path)
    assert key in record, f"the run record carries no {key!r}"
    assert record[key] is not None, f"the run recorded {key!r} as null"
    assert candidate[section][field] == record[key], (
        f"evidence {section}.{field} is {candidate[section][field]!r}, the "
        f"record's {key!r} is {record[key]!r}")


def test_a_renamed_record_field_leaves_a_null_in_the_evidence(tmp_path):
    """THE CONTROL, and the reason this file exists.

    The coupling is by name: a record whose key moved writes ``null`` into the
    evidence instead of refusing. Measured here on a copy of the record, so
    the next reader knows the shape of the failure -- and so the assertions
    above are known to be sensitive to exactly this.
    """
    _require_evidence()
    record, work_root = _fixture_run(tmp_path)
    moved = dict(record)
    moved["calls_spent"] = moved.pop("budget_used")
    write_evidence(moved, Path(work_root) / "renamed")
    cells = [p for p in (Path(work_root) / "renamed" / "evidence").iterdir()
             if p.is_dir() and p.name != "superseded"]
    candidate = json.loads((cells[0] / "candidate.json").read_text(
        encoding="utf-8"))
    assert candidate["commands_and_settings"]["budget_used"] is None
    assert candidate["resource_usage"]["budget_used"] is None
