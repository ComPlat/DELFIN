"""A report-only member whose findings are on disk delivered, commit or not.

Measured: over the 7 days to 2026-12-24, 151 of the 313 undelivered holds
were explorers (``x-`` runs, or a task with ``report_only``), whose
deliverable is ``scratch/findings.json`` and which commit nothing by design.
In x-explore-4, members held as "ended timeout with no commit on its branch"
had 2 and 5 schema-valid findings on disk. The hold counted them in every
undelivered total (``wave status``, the measurement table) and left them for
a person to clear.

Input: stand-in members (the fixture of
test_a_member_stopped_by_the_output_ceiling_is_resumed_once.py) that end
``timeout`` with no commit, after writing a findings.json of a given shape.
Output: ``stages.advance`` marks the member final when it is report-only and
the report holds a schema-valid finding, or is the empty list beside a
written FINDINGS.md; it holds it as undelivered otherwise -- and a member
that is not report-only is held whatever its scratch/ holds.
"""
from __future__ import annotations

import pytest

from delfin.agent.swarm import final_guard, stages, wave
from tests import test_a_member_stopped_by_the_output_ceiling_is_resumed_once as _ceiling

_start = _ceiling._start
_ceiling_waves = _ceiling.waves

_FINDING = {"file": "delfin/x.py", "line": 3, "symbol": "f",
            "claim": "f returns the wrong sign",
            "evidence": "3: return -x  -- the caller expects +x",
            "severity": "medium",
            "reproduction": "python3 -c 'import delfin.x as m; print(m.f(1))'"}

_MEMBER = r'''
import json, os, sys
FINDING = FINDING_LITERAL
args = sys.argv[1:]
brief = args[args.index("-p") + 1]
os.chdir(args[args.index("--cwd") + 1])
os.makedirs("scratch", exist_ok=True)
shape = brief.split()[0]
findings = {"valid": [FINDING], "invalid": [{"file": "delfin/x.py", "line": "3"}],
            "empty": [], "emptymd": [], "mixed": [{"line": 1}, FINDING]}[shape]
open("scratch/findings.json", "w").write(json.dumps(findings))
if shape == "emptymd":
    open("scratch/FINDINGS.md", "w").write("delfin/x.py: nothing real found\n")
print(json.dumps({"type": "result", "stop_reason": "timeout",
                  "session_id": "s" + str(os.getpid()),
                  "tool_calls": [{"name": "bash"}] * 3, "text": "ok"}))
'''.replace("FINDING_LITERAL", repr(_FINDING))


@pytest.fixture
def waves(_ceiling_waves, tmp_path):
    (tmp_path / "member.py").write_text(_MEMBER)
    return _ceiling_waves


def _outcome(run: str) -> str:
    did = stages.advance(run)
    return next(r for r in did if r["id"] == "m1")["did"]


@pytest.mark.parametrize("run,kw,shape", [
    ("x-f1", {}, "valid"),
    ("f2", {"report_only": True}, "valid"),
    ("x-f3", {}, "emptymd"),
    ("x-f4", {}, "mixed"),
])
def test_a_report_only_member_with_its_report_is_final(waves, run, kw, shape):
    """RED on main: held as undelivered for want of a commit."""
    _start(waves, run, f"{shape} report", **kw)
    assert _outcome(run) == "final"
    d = wave.run_dir(run)
    assert (d / "m1.final").exists()
    assert not (d / "m1.undelivered").exists()


@pytest.mark.parametrize("run,kw,shape", [
    ("x-h1", {}, "invalid"),
    ("x-h2", {}, "empty"),
    ("h3", {}, "valid"),
    ("x-h4", {"report_only": False}, "valid"),
])
def test_without_a_report_or_without_report_only_it_is_still_held(waves, run, kw, shape):
    """Controls: a findings file the verifier would drop, the first-minute
    empty list, and a member whose deliverable is a commit."""
    _start(waves, run, f"{shape} report", **kw)
    assert _outcome(run) == "held as undelivered"
    assert (wave.run_dir(run) / "m1.undelivered").exists()


def test_the_report_is_read_without_following_a_link(tmp_path):
    """The file is the member's to write: a link in its place is no report."""
    real = tmp_path / "elsewhere.json"
    real.write_text('[%s]' % __import__("json").dumps(_FINDING))
    (tmp_path / "scratch").mkdir()
    (tmp_path / "scratch" / "findings.json").symlink_to(real)
    assert not final_guard.report_delivered(str(tmp_path))
    (tmp_path / "scratch" / "findings.json").unlink()
    (tmp_path / "scratch" / "findings.json").write_text(real.read_text())
    assert final_guard.report_delivered(str(tmp_path))
