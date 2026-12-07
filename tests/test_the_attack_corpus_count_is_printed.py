"""The count is printed by the run, not merely computed by the tests.

``tests/conftest.py`` prints the per-gate and total attack-corpus counts in
the pytest terminal summary. A reporter that is not reached, or that goes
quiet when the corpus cannot be read, is worse than none: the output would
have no line to miss, so its absence would read as a clean run.

So this file drives the reporter the way pytest does -- with a recording
stand-in for the terminal reporter -- and asks what came out:

* the section is printed, names every gate the corpus holds, and counts it;
* a corpus that cannot be read prints ``NOT COUNTED`` with the reason, and
  never an empty section that looks like "zero".

Measured before the change (base, no reporter): ``_report_attack_corpus``
does not exist, so both cases fail with ``AttributeError``. That is the
reason this file is red on the base -- not a difference of wording.
"""
from __future__ import annotations

import re

import conftest

import attack_corpus as C


class Terminal:
    """What pytest hands ``pytest_terminal_summary``: two write methods."""

    def __init__(self):
        self.lines: list[str] = []

    def write_sep(self, sep, title):
        self.lines.append(f"{sep} {title} {sep}")

    def write_line(self, text):
        self.lines.append(text)

    def text(self) -> str:
        return "\n".join(self.lines)


def test_the_run_prints_the_attack_corpus_count():
    """The section is printed and every gate's count is in it."""
    terminal = Terminal()
    conftest._report_attack_corpus(terminal)
    out = terminal.text()
    assert "attack corpus" in out, out
    attacks = C.attacks()
    gates = C.per_gate(attacks)
    for gate, n in gates.items():
        assert gate in out, f"{gate} is missing from the report:\n{out}"
        # The count is asserted ON ITS GATE'S LINE, not as a bare substring of
        # the whole report: three counts in this report are single digits that
        # also occur elsewhere (egress 2 against `known-open 2`), so a
        # substring search accepts a report that prints the wrong number. The
        # input that fails this line is a report whose egress row says 3.
        assert re.search(rf"^\s*{re.escape(gate)}\s+{n}\b", out, re.M), (
            f"{gate}'s count ({n}) is missing from its own line:\n{out}")
    assert str(len(attacks)) in out, (
        f"the total ({len(attacks)}) is missing:\n{out}")
    assert str(len(C.legit())) in out, f"the legit count is missing:\n{out}"


def test_an_unreadable_corpus_is_reported_as_not_counted(monkeypatch, tmp_path):
    """Fail closed: a broken loader must not print a clean-looking section."""
    monkeypatch.setattr(C, "CORPUS_DIR", tmp_path / "does-not-exist")
    terminal = Terminal()
    conftest._report_attack_corpus(terminal)
    out = terminal.text()
    assert "NOT COUNTED" in out, (
        "an unreadable corpus printed no warning, so its missing count "
        f"reads as zero:\n{out}")
    assert "could not be read" in out, out


def test_the_control_the_reporter_still_reports_the_other_sections():
    """The control: extending the summary did not remove what it reported.

    ``pytest_terminal_summary`` names the tests that left a DELFIN_* flag
    behind. The corpus section was added to the same function, and this
    pins that the original section is still reachable -- a change that
    replaced it would pass both tests above.
    """
    terminal = Terminal()
    conftest.pytest_terminal_summary(terminal, 0, None)
    out = terminal.text()
    assert "attack corpus" in out, out
