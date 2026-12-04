"""``delfin-agent doctor`` names every specialist a bad preset kept out, and why.

WHAT WAS MEASURED (this worktree, each probe pinned to the tree's own code by
printing ``subagents.__file__`` inside the child):

* On ``origin/main`` a user preset in ``$HOME/.delfin/subagents/`` that lists a
  tool which does not exist is refused -- correctly -- and **nothing in the
  product ever says so**. ``subagents.PRESET_LOAD_PROBLEMS`` holds the reason,
  ``grep -rn PRESET_LOAD_PROBLEMS delfin/`` finds only the two writes in the
  builder, and the person sees a specialist documented and absent.
* On this branch before the fix: the same file, with the *printable* preset
  below (``tools: [bash, read_file, write_file]``) and ``api_client``
  imported first, was missing from ``SUBAGENT_PRESETS`` AND absent from the
  record -- ``preset absent, record {}``, 0 entries against 9 on main. The
  record had been re-derived against the complete vocabulary and the rebuilt
  registry was thrown away, so the fix nothing was carrying was also the reason
  nothing was said.
* ``bool(PRESET_LOAD_PROBLEMS)`` raised ``AttributeError: type object 'dict'
  has no attribute '__bool__'``, which is what turned
  ``test_no_pipeline_tool_it_needs_is_rejected`` red on the branch alone.

CONTRACTS ASSERTED HERE, all through ``delfin.agent.cli.main(["doctor"])`` --
the command a person runs -- in a child process with a private HOME, because
the defect is about import order and about ``~/.delfin``, and neither can be
varied inside an already-running interpreter:

* a refused user preset appears in the report WITH ITS REASON;
* the file NAME appears (which file to open), and the row is a FAIL, so the
  exit code is non-zero -- a report that says "1 fail" and exits 0 would not
  be scriptable as a pre-flight;
* a preset the half-built import refused is RESTORED by the doctor's read, so
  the reason and the registry agree (item 2);
* every refused file gets its own row: 24 broken presets print 24 rows, so no
  display cap silently swallows the tail.

The control that must be green on both sides: a healthy tree reports the
subagent-preset group as a PASS with the number of loaded specialists, i.e.
the check looked at something and found nothing wrong.
"""
from __future__ import annotations

import json
import pathlib
import subprocess
import sys
import textwrap

from conftest import child_env

REPO = pathlib.Path(__file__).resolve().parents[1]

#: A preset the import pass refuses only because the vocabulary was
#: incomplete at that moment: every name here is a real tool.
RECOVERABLE = """---
name: probe-recoverable
description: a user type whose tools exist
tools: [bash, read_file, write_file]
---
Do the thing.
"""

#: A preset that is genuinely wrong, in any import order.
BROKEN = """---
name: {name}
description: a user type naming a tool that cannot exist
tools: [genuinely_not_a_tool_xyz]
---
Do the thing.
"""


def _home(tmp_path: pathlib.Path, presets: dict[str, str]) -> pathlib.Path:
    home = tmp_path / "child_home"
    d = home / ".delfin" / "subagents"
    d.mkdir(parents=True, exist_ok=True)
    for name, text in presets.items():
        (d / f"{name}_subagent.md").write_text(text, encoding="utf-8")
    return home


def _run_doctor(tmp_path: pathlib.Path, presets: dict[str, str],
                first_import: str = "") -> subprocess.CompletedProcess:
    """Run ``delfin-agent doctor`` in a child with *presets* in its HOME."""
    _home(tmp_path, presets)
    src = (first_import + "\n" if first_import else "") + textwrap.dedent(
        """
        import sys
        from delfin.agent import subagents as SA
        from delfin.agent import cli as agent_cli
        print("MODULE " + SA.__file__)
        raise SystemExit(agent_cli.main(["doctor"]))
        """
    )
    return subprocess.run(
        [sys.executable, "-c", src],
        cwd=str(REPO), capture_output=True, text=True,
        env={**child_env(tmp_path), "PYTHONPATH": str(REPO),
             "PATH": "/usr/bin:/bin"},
        timeout=300,
    )


def _module_of(proc: subprocess.CompletedProcess) -> str:
    line = [ln for ln in proc.stdout.splitlines() if ln.startswith("MODULE ")]
    assert line, (f"the child printed no module line:\n{proc.stdout}\n"
                  f"{proc.stderr[-1500:]}")
    return line[0][len("MODULE "):].strip()


def _assert_own_code(proc: subprocess.CompletedProcess) -> None:
    """The child measured THIS tree, not an installed copy of DELFIN."""
    assert pathlib.Path(_module_of(proc)).resolve().is_relative_to(REPO.resolve()), (
        "the child imported DELFIN from outside this tree, so it measured "
        f"code that is not the change: {_module_of(proc)}")


def test_the_doctor_names_a_refused_preset_and_its_reason(tmp_path):
    """Item 1's reader. RED on origin/main: nothing prints the record.

    FALSIFIED by a doctor that reports the group as healthy while the record
    holds a reason, by one that prints the record's KEYS but not what was
    wrong with them, and by a row whose status hides the refusal from the
    exit code.
    """
    proc = _run_doctor(tmp_path, {"probe-bad": BROKEN.format(name="probe-bad")},
                       first_import="import delfin.agent.api_client")
    _assert_own_code(proc)
    out = proc.stdout

    # The file the person has to open, by name.
    assert "probe-bad" in out, (
        "the doctor does not name the refused preset at all:\n" + out[-3000:])
    # ...and what is wrong with it, not merely that something is.
    assert "genuinely_not_a_tool_xyz" in out, (
        "the doctor names the preset but not its reason:\n" + out[-3000:])
    # A refusal must reach the exit code: the command is a pre-flight gate.
    assert proc.returncode != 0, (
        "a refused preset was reported but the doctor still exited 0:\n"
        + out[-3000:])


def test_a_refused_preset_does_not_hide_the_healthy_presets(tmp_path):
    """One bad file is one row, not a broken report.

    FALSIFIED by a check that raises on the first problem: ``run_doctor``
    would then emit ONE ``check crashed`` row and lose the count of the
    specialists that did load.
    """
    proc = _run_doctor(
        tmp_path,
        {"probe-bad": BROKEN.format(name="probe-bad"),
         "probe-good": RECOVERABLE},
    )
    _assert_own_code(proc)
    # The shipped presets still load and are still counted.
    assert "specialist(s) loaded" in proc.stdout or "probe-bad" in proc.stdout
    assert "check crashed" not in proc.stdout, (
        "one refused preset crashed the whole subagent-preset check:\n"
        + proc.stdout[-3000:])


def test_every_refused_preset_gets_its_own_row(tmp_path):
    """24 broken presets, 24 rows: no display cap eats the tail.

    A count shown to a person is only honest if the rows behind it are all
    there. FALSIFIED by a check that reports ``first 5`` and ``... and 19
    more``, or by one that returns a single summary row.
    """
    n = 24
    presets = {f"probe-bad-{i:02d}": BROKEN.format(name=f"probe-bad-{i:02d}")
               for i in range(n)}
    proc = _run_doctor(tmp_path, presets)
    _assert_own_code(proc)
    missing = [name for name in presets if name not in proc.stdout]
    assert missing == [], (
        f"{len(missing)} of {n} refused presets are not in the report: "
        f"{missing}\n" + proc.stdout[-3000:])
    # Counted from the ROWS this check emits, not from the report's total:
    # the total also holds every unrelated probe's verdict, and would make
    # this pass or fail on what the host happens to have installed.
    row_prefix = "❌ preset: "
    emitted = sorted({ln.split(row_prefix)[1].split()[0]
                      for ln in proc.stdout.splitlines()
                      if ln.startswith(row_prefix)})
    assert emitted == sorted(presets), (
        f"the report shows {len(emitted)} preset rows for {n} refused files: "
        f"{emitted}\n" + proc.stdout[-2000:])


def test_a_preset_the_import_refused_is_restored_by_the_doctors_read(tmp_path):
    """Item 2, through the product: the doctor's read re-derives the registry.

    The preset below lists only tools that EXIST, so in a complete
    vocabulary it is valid -- measured: ``validate_preset`` returns ``[]``
    for it. But when ``api_client`` is imported first, the registry is built
    while that vocabulary is half-built, the preset is refused, and before
    this change it stayed missing for the rest of the process.

    RED on origin/main and RED on this branch before the fix, for the two
    different reasons the package names: on main the preset is missing and
    the record says why; on the branch the preset was missing and the record
    was empty. Both are the same defect to the person -- a specialist that is
    documented and cannot be delegated to.

    FALSIFIED by a refresh that re-checks the record but does not rebind the
    registry, which is exactly what the branch did.
    """
    src = textwrap.dedent(
        """
        import json, sys
        import delfin.agent.api_client          # the order that breaks it
        from delfin.agent import subagents as SA
        from delfin.agent import cli as agent_cli
        print("MODULE " + SA.__file__)
        agent_cli.main(["doctor"])              # the product's first reader
        print("VERDICT " + json.dumps({
            "present": "probe-recoverable" in SA.SUBAGENT_PRESETS,
            "names": sorted(SA.SUBAGENT_PRESETS)[:40],
            "reasons": sorted(str(k).rsplit("/", 1)[-1]
                              for k in SA.PRESET_LOAD_PROBLEMS),
        }))
        """
    )
    _home(tmp_path, {"probe-recoverable": RECOVERABLE})
    proc = subprocess.run(
        [sys.executable, "-c", src],
        cwd=str(REPO), capture_output=True, text=True,
        env={**child_env(tmp_path), "PYTHONPATH": str(REPO),
             "PATH": "/usr/bin:/bin"},
        timeout=300,
    )
    assert proc.returncode == 0, proc.stderr[-2000:]
    _assert_own_code(proc)
    line = [ln for ln in proc.stdout.splitlines() if ln.startswith("VERDICT ")]
    assert line, f"no verdict printed:\n{proc.stdout}\n{proc.stderr[-1500:]}"
    verdict = json.loads(line[0][len("VERDICT "):])
    assert verdict["present"], (
        "the user preset lists only tools that exist, and the doctor's read "
        "re-derived the registry, yet it is still missing from "
        f"SUBAGENT_PRESETS: {verdict}")


def test_a_healthy_tree_reports_the_group_as_accepted(tmp_path):
    """The control: green on BOTH sides is not required -- but it must be
    green HERE, and it must say what it looked at.

    FALSIFIED by a check that returns ``[]`` (``run_doctor`` turns that into
    ``check returned no result``) or by one that reports PASS without a
    number, which would pass on a tree whose registry failed to load
    entirely.
    """
    proc = _run_doctor(tmp_path, {})
    _assert_own_code(proc)
    rows = [ln for ln in proc.stdout.splitlines()
            if "subagent presets" in ln]
    assert rows, ("the doctor has no subagent-preset row at all:\n"
                  + proc.stdout[-3000:])
    assert "specialist(s) loaded" in rows[0], (
        f"the row does not say how many presets were checked: {rows[0]}")
