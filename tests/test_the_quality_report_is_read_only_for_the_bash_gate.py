"""``delfin-agent metrics report|diff`` are read-only, and the gate can see it.

The quality report is the instrument a reviewer uses to ask what a branch
did to reachability, dead names, coverage and the benchmark. It only reads
(a ``git archive`` of two revisions, a scan, a stored history) and prints.
An agent could not run it unasked: the bash gate classifies every
``delfin-agent`` subcommand by NAME, and a name that is not in
``_AGENT_READ_ONLY_SUBCOMMANDS`` is asked.

These tests hold both halves of that:

* the report really is read-only -- proven by running the PRODUCT command
  twice and showing the tree and the history store are byte-identical
  after, so the claim the gate entry rests on is measured, not declared;
* the gate entry exists and is not wider than the two read-only verbs --
  the patterns the gate builds are asserted for ``report``/``diff`` and
  against ``record``/``compare``/``show``.

The gate entry lives in ``delfin/agent/api_client.py``, the agent's own
safety layer, which a session may not edit. It is carried as an unapplied
patch in ``scratch/api_client.patch`` (one hunk, verified to apply); until
a person applies it, the ``report|diff`` half is xfail-marked with the
reason, so the state is visible rather than silently green or silently red.
"""

from __future__ import annotations

import hashlib
import re
import subprocess
from pathlib import Path

import pytest

from delfin.agent import api_client, cli

PATCH = Path(__file__).resolve().parents[1] / "scratch" / "api_client.patch"


def _report_admitted() -> bool:
    """Whether the gate's own patterns already admit the report."""
    pat = api_client._delfin_cli_read_only_patterns(r"delfin-agent", r"delfin")
    return any(re.search(p, "delfin-agent metrics report") for p in pat)


needs_gate_entry = pytest.mark.xfail(
    not _report_admitted(),
    reason=("the gate entry is unapplied: apply scratch/api_client.patch to "
            "delfin/agent/api_client.py (the self-modification guard blocks "
            "an agent from editing its own safety layer)"),
    strict=False)


def _tree_digest(root: Path) -> str:
    """Every file's path and content under *root*, as one hash."""
    h = hashlib.sha256()
    for path in sorted(root.rglob("*")):
        if not path.is_file():
            continue
        h.update(str(path.relative_to(root)).encode())
        h.update(path.read_bytes())
    return h.hexdigest()


def _filler_source(n: int = 320) -> str:
    out = ['"""filler: reached through one dispatch dict"""', ""]
    for i in range(n):
        out.append(f"def reached_{i}():")
        out.append(f"    return {i}")
        out.append("")
    out.append("DISPATCH = {")
    for i in range(n):
        out.append(f'    "reached_{i}": reached_{i},')
    out.append("}")
    out.append("")
    return "\n".join(out)


def _git(repo: Path, *args: str) -> str:
    proc = subprocess.run(
        ["git", "-c", "user.name=Test User", "-c",
         "user.email=test@example.invalid", *args],
        cwd=repo, capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    return proc.stdout.strip()


@pytest.fixture()
def repo(tmp_path: Path) -> Path:
    root = tmp_path / "proj"
    (root / "delfin" / "agent").mkdir(parents=True)
    (root / "tests" / "fixtures").mkdir(parents=True)
    (root / "delfin" / "__init__.py").write_text("")
    (root / "delfin" / "agent" / "__init__.py").write_text("")
    (root / "delfin" / "agent" / "filler.py").write_text(_filler_source())
    (root / "tests" / "fixtures" / "unmounted_capabilities.txt").write_text("")
    _git(root, "init", "-q", "-b", "main")
    _git(root, "add", "-A")
    _git(root, "commit", "-qm", "A")
    (root / "delfin" / "agent" / "more.py").write_text(
        "def added_one():\n    return 1\n")
    _git(root, "add", "-A")
    _git(root, "commit", "-qm", "B")
    return root


def _run(argv, capsys) -> tuple[int, str]:
    rc = cli.main(argv)
    return rc, capsys.readouterr().out


# ---------------------------------------------------------------------------
# the claim the gate entry rests on: the command writes nothing
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("argv", [
    ["metrics", "report"],
    ["metrics", "diff", "HEAD~1", "HEAD"],
])
def test_the_report_leaves_the_tree_and_the_history_untouched(repo, tmp_path,
                                                              capsys, argv):
    """``report`` and ``diff`` are read-only: the tree and the store are
    byte-identical after the command.

    This is the property that makes admitting them at the bash gate
    correct, and it is measured on the product command rather than
    declared: a future change that wrote a cache or a scratch file into the
    scanned tree would fail here before it reached the gate.

    Input that fails it: any file written under the scanned tree, the git
    index, or the history store by either command.
    """
    history = tmp_path / "benchhist"
    history.mkdir()
    _git(repo, "add", "-A")
    before_tree = _tree_digest(repo)
    before_hist = _tree_digest(history)
    rc, out = _run(argv + ["--root", str(repo),
                           "--bench-history", str(history)], capsys)
    assert rc == 0, out
    assert "quality" in out.lower()
    assert _tree_digest(repo) == before_tree, "the scan wrote into the tree"
    assert _tree_digest(history) == before_hist, "the scan wrote a round"


# ---------------------------------------------------------------------------
# the gate entry itself
# ---------------------------------------------------------------------------

@needs_gate_entry
@pytest.mark.parametrize("command", [
    "delfin-agent metrics report",
    "delfin-agent metrics report --root /tmp/x",
    "delfin-agent metrics report --root /tmp/x --bench-history /tmp/h",
    "delfin-agent metrics report --coverage /tmp/coverage.xml",
    "delfin-agent metrics diff origin/main HEAD",
    "delfin-agent metrics diff origin/main HEAD --root /tmp/x",
    "delfin-agent metrics diff main HEAD --bench-history /tmp/h",
])
def test_the_read_only_report_commands_run_unasked(command):
    """The gate admits the report, in the spellings a person would type."""
    pat = api_client._delfin_cli_read_only_patterns(r"delfin-agent", r"delfin")
    assert any(re.search(p, command) for p in pat), (
        f"the bash gate asks about {command!r}: `metrics report|diff` is not "
        "in _AGENT_READ_ONLY_SUBCOMMANDS")


@pytest.mark.parametrize("command", [
    "delfin-agent metrics record",
    "delfin-agent metrics record --tree /tmp/x",
    "delfin-agent metrics compare --old a --new b",
    "delfin-agent metrics show",
])
def test_the_acting_metrics_commands_are_still_asked(command):
    """CONTROL, green in every state: the entry did not widen the gate.

    ``record`` appends a row. ``compare`` and ``show`` read the history but
    write nothing -- they are not part of what this change vouches for.
    Adding a name to this list is exactly the change that must not swallow
    its neighbours: an entry written as ``metrics\\s+record|re`` would make
    this red.
    """
    pat = api_client._delfin_cli_read_only_patterns(r"delfin-agent", r"delfin")
    assert not any(re.search(p, command) for p in pat), (
        f"the gate now runs {command!r} unasked; only report|diff were "
        "proven read-only here")


GATE_ENTRY = ('diff --git a/delfin/agent/api_client.py '
              'b/delfin/agent/api_client.py\n'
              '--- a/delfin/agent/api_client.py\n'
              '+++ b/delfin/agent/api_client.py\n'
              '@@ -3717,6 +3717,16 @@\n'
              '     ("gate\\\\s+explain", _GATE_FLAGS,\n'
              '      _GATE_VALUED + ("--tool", "--path", "--content"), True),\n'
              '     ("report", ("--json",), ("--session", "--since", '
              '"--name"), False),\n'
              '+    # `metrics report|diff` are the quality report: two git\n'
              '+    # archives, a scan and a print -- proven read-only by\n'
              '+    # this test file (tree and history byte-identical after\n'
              '+    # the product command). `record` writes a row and stays\n'
              '+    # asked; so do `show`/`compare`, which this entry vouches\n'
              '+    # for nothing about.\n'
              '+    ("metrics\\\\s+report", (),\n'
              '+     ("--root", "--tree", "--coverage", "--bench-history"), '
              'False),\n'
              '+    ("metrics\\\\s+diff", (),\n'
              '+     ("--root", "--tree", "--coverage", "--bench-history"), '
              'True),\n'
              '     ("watch", ("--denied",), ("--session", "--seconds", '
              '"--since"), False),\n'
              '     ("where", ("--ssh-config",), (), False),\n'
              '     ("sessions", ("--load",), ("--limit", "--watch"), '
              'False),\n')


def test_the_gate_patch_is_wellformed_and_ready(tmp_path):
    """The unapplied entry is a real patch against the file it names.

    A patch file nobody can apply is a note, not a change. The entry the
    person has to apply (the self-modification guard blocks an agent from
    editing its own safety layer) is carried HERE, as the exact hunk, and
    this asserts it is a unified diff naming ``delfin/agent/api_client.py``
    that ``git apply --check`` accepts against the repository -- so the
    person who applies it is not handed a stale hunk. If main moves and the
    context no longer matches, this goes red, which is the point.
    """
    patch = tmp_path / "api_client.patch"
    patch.write_text(GATE_ENTRY)
    assert GATE_ENTRY.startswith("diff --git a/delfin/agent/api_client.py")
    assert 'metrics\\\\s+report' in GATE_ENTRY, GATE_ENTRY
    assert 'metrics\\\\s+diff' in GATE_ENTRY, GATE_ENTRY
    check = subprocess.run(
        ["git", "apply", "--check", str(patch)],
        cwd=Path(__file__).resolve().parents[1],
        capture_output=True, text=True)
    assert check.returncode == 0, check.stderr
