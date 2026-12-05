"""The acceptance report is a gate, not a tripwire: unrelated changes pass.

``docs/SPECIALIST_ACCEPTANCE.md`` is compared by ``--check``, and this file
pins what that comparison is allowed to depend on.

THE DEFECT THESE TESTS EXIST FOR. The checked file printed every specialist's
``native``/``mcp`` tool counts, the accept-wrapper total and the labelled-set
precision/recall. Each of those moves when something the report does not
describe changes, so each one turned the file red for a change that left every
specialist exactly as capable as before. Measured on the package's base
``b07c1badc``, with the report's own entry point run on a copy of the tree:

    + one file in delfin/agent/pack/benchmark/accept/   -> --check exit 1
    + one mcp.tool registration in the ops server       -> --check exit 1
    + one row in the routing fixture                    -> --check exit 1

and every one of them exits 0 now, while a real change to a shipped
specialist's file still exits 1.

WHY EACH CASE HAS A CONTROL. A test whose only assertion is "exit != 0" is
satisfied by any failure at all -- including an unknown flag. So each refusal
here is paired with the SAME copy left alone, which must exit 0, and the
refusal must name staleness rather than a crash.

DRIVEN THROUGH ``main()``: every case runs the command a person runs, on a
copy, so no tracked file is ever written.
"""
from __future__ import annotations

import importlib.util
import pathlib
import re
import shutil
import subprocess
import sys

import pytest

REPO = pathlib.Path(__file__).resolve().parent.parent
SCRIPT = REPO / "scripts" / "specialist_acceptance.py"
DOC = REPO / "docs" / "SPECIALIST_ACCEPTANCE.md"


def _copy_tree(root: pathlib.Path) -> pathlib.Path:
    """A faithful copy of everything the report reads, and the tracked doc.

    Faithful matters: the ``mcp`` half is read from the two servers' SOURCE
    in the measured tree, so a copy without them reports 0 and would make a
    clean control fail for a reason that has nothing to do with this test.
    """
    pack = root / "delfin" / "agent" / "pack"
    (pack / "agents").mkdir(parents=True)
    for p in sorted((REPO / "delfin/agent/pack/agents").glob("*_subagent.md")):
        shutil.copy2(p, pack / "agents" / p.name)
    shutil.copytree(REPO / "delfin/agent/pack/benchmark/accept",
                    pack / "benchmark" / "accept")
    (root / "scripts").mkdir()
    shutil.copy2(REPO / "scripts/routing_matrix_w43s1.py",
                 root / "scripts/routing_matrix_w43s1.py")
    (root / "tests/fixtures").mkdir(parents=True)
    for p in sorted((REPO / "tests/fixtures").glob("specialist_routing_*.yaml")):
        shutil.copy2(p, root / "tests/fixtures" / p.name)
    for rel, name in (("delfin/tools", "mcp_server.py"),
                      ("delfin/ops_server", "server.py")):
        (root / rel).mkdir(parents=True)
        shutil.copy2(REPO / rel / name, root / rel / name)
    (root / "docs").mkdir()
    shutil.copy2(DOC, root / "docs" / DOC.name)
    return root / "docs" / DOC.name


def _child(path: pathlib.Path, *args: str) -> subprocess.CompletedProcess:
    """Run the command over the COPIED tree, in a private home.

    ``env`` is filtered on purpose: the child must not inherit a provider
    key, and its ``HOME`` must not be the operator's, so what it resolves is
    this copy and not anything on this machine.
    """
    from conftest import child_env
    env = child_env(path.parent.parent)
    env["PYTHONPATH"] = str(REPO)
    return subprocess.run([sys.executable, str(path), *args],
                          cwd=str(REPO), capture_output=True, text=True,
                          timeout=600, env=env)


def _check(module_path: pathlib.Path, doc: pathlib.Path) -> int:
    """``--check`` against *doc*, through the script's own ``main()``.

    The script is loaded from *module_path* so the base version and this one
    are measured the same way, and ``ROOT`` points at the copy so nothing it
    reads or writes is the real tree's.
    """
    spec = importlib.util.spec_from_file_location("_acceptance", module_path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    mod.ROOT = doc.parent.parent
    mod.OUT = doc
    return mod.main(["--check"])


@pytest.fixture()
def copy(tmp_path):
    """A private copy of the tree the report measures, and its doc."""
    return _copy_tree(tmp_path / "tree")


def test_the_checked_report_passes_on_an_untouched_copy(copy):
    """The control every refusal below is measured against.

    FALSIFIED by a copy that is not faithful (the MCP servers are the field
    this caught while it was being written) or by a report that depends on
    where it runs.
    """
    assert _check(SCRIPT, copy) == 0


def test_a_new_accept_wrapper_does_not_turn_the_report_red(copy):
    """An unrelated checkpoint file must not cost a specialist a row.

    FALSIFIED on the base: the wrapper count was printed in the checked
    file, so this exits 1 there and 0 here.
    """
    before = _check(SCRIPT, copy)
    accept = copy.parent.parent / "delfin/agent/pack/benchmark/accept"
    (accept / "zz_an_unrelated_checkpoint.py").write_text(
        "# a checkpoint added by someone else's package\n", encoding="utf-8")
    assert _check(SCRIPT, copy) == before == 0


def test_a_new_mcp_tool_does_not_turn_the_report_red(copy):
    """The per-specialist ``mcp`` count is a measurement, not a contract.

    FALSIFIED on the base: a single registration in the ops server changed
    the printed count of the presets that may use it.
    """
    before = _check(SCRIPT, copy)
    server = copy.parent.parent / "delfin/ops_server/server.py"
    server.write_text(
        server.read_text(encoding="utf-8")
        + '\n\n@mcp.tool(name="zz_probe_tool")\ndef zz_probe():\n'
          '    """Added by a test."""\n    return {}\n',
        encoding="utf-8")
    assert _check(SCRIPT, copy) == before == 0


def test_a_new_routing_row_does_not_turn_the_report_red(copy):
    """The labelled set may grow without regenerating the checked file.

    FALSIFIED on the base: the P/R tables were printed, so one row moved a
    recall denominator in a file that is supposed to describe the product.
    """
    before = _check(SCRIPT, copy)
    fixture = copy.parent.parent / "tests/fixtures/specialist_routing_w43s1.yaml"
    text = fixture.read_text(encoding="utf-8")
    match = re.search(r"^requests:\s*$", text, re.M)
    assert match, "the routing fixture lost its requests: block"
    extra = ("  - id: zz98\n    lang: de\n    domain: writing\n"
             '    text: "Bitte pruefe den Mechanismus, den ich gefunden habe."\n'
             "    expect: verifier\n")
    at = match.end() + 1
    fixture.write_text(text[:at] + extra + text[at:], encoding="utf-8")
    assert _check(SCRIPT, copy) == before == 0


def test_a_broken_shipped_preset_still_turns_the_report_red(copy):
    """The gate still gates: a real change to a shipped file is refused.

    This is the other half of the four cases above. Without it, "never goes
    red" would be satisfied by a ``--check`` that always exits 0, and the
    file would be a description of nothing.

    FALSIFIED by a report that ignores its own input -- which is exactly
    what the assertion above would otherwise reward.
    """
    assert _check(SCRIPT, copy) == 0
    preset = (copy.parent.parent
              / "delfin/agent/pack/agents/chemistry-reviewer_subagent.md")
    preset.write_text(
        "---\nname: chemistry-reviewer\ndescription: a reviewer\n"
        "mode: plan\ntools: [this_tool_does_not_exist]\n---\n\nReview it.\n",
        encoding="utf-8")
    assert _check(SCRIPT, copy) == 1
