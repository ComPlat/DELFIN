"""``delfin-agent doctor`` names every specialist preset that did not load.

THE DEFECT. ``subagents._build_preset_registry`` validates each markdown
preset and records the ones it refuses in ``PRESET_LOAD_PROBLEMS`` (path ->
reasons). A user preset with a field that makes it unresolvable is refused
outright: it is NOT a type, the model is never offered it, and the record
is the only place the reason exists. Nothing in the product read that
record, so the person saw a specialist documented and absent with no
reason anywhere -- the reason was reachable only from a test, which is why
the previous attempt did not land: a green test around unreachable code
measures nothing.

THE FIX, and the one thing this file is for. ``_check_specialist_presets``
in ``delfin/agent/doctor.py`` reads the record and the doctor prints one
row per recorded problem. Reading it is also what makes the record right:
it is derived data, re-derived on first read
(``_LoadProblemRecord._refresh``), and that read rebinds the live
``SUBAGENT_PRESETS`` from a rebuild with the complete tool vocabulary. So
the first read of the record is a REPAIR, and the product now has one.

RED ON THE BASELINE: the base has no such check, so the doctor's output
does not contain the reason at all. GREEN AFTER: the reason appears,
verbatim, on a line that names the preset file.

Driven through ``cli.main(["doctor"])`` -- the real entry point a person
runs as ``delfin-agent doctor`` -- never the check function directly. The
seam is the state root: ``subagents`` resolves ``state_root()`` per call
from ``$DELFIN_STATE``, so pointing that at a temporary directory puts the
stand-in preset where the product looks, without touching the real home.
"""
from __future__ import annotations

import contextlib
import io
import json
import pathlib
import subprocess
import sys
import textwrap

from conftest import child_env

import delfin.agent.cli as agent_cli
from delfin.agent import subagents as SA

REPO = pathlib.Path(__file__).resolve().parents[1]

#: ``tools:`` names a tool the preset may not have. ``validate_preset``
#: refuses it, and a USER preset that is refused does not become a type.
BAD_TOOL = """---
name: mytype
description: A stand-in user preset whose tool list cannot resolve.
mode: plan
tools: [no_such_tool_anywhere]
---

Body text.
"""

VALID = """---
name: myothertype
description: A stand-in user preset that loads.
mode: plan
tools: [bash]
---

Body text.
"""


def _write(root: pathlib.Path, stem: str, text: str) -> pathlib.Path:
    d = root / "subagents"
    d.mkdir(parents=True, exist_ok=True)
    p = d / f"{stem}_subagent.md"
    p.write_text(text, encoding="utf-8")
    return p


def _doctor_output(monkeypatch, state: pathlib.Path) -> tuple[int, str]:
    """Run ``delfin-agent doctor`` with the preset state root redirected.

    The redirect has to be a fresh interpreter-level fact for a MODULE
    BOUND AT IMPORT: none of the preset paths are import-time constants
    (``_md_preset_search_dirs`` calls ``state_root()`` per build), but the
    registry was built at import, so the rebuild the doctor's first read
    triggers is what has to see the new root. Both halves are therefore
    arranged here: the environment, and the reset of the "already
    refreshed" latch so the next read derives rather than replaying the
    import-time verdict.

    ``DELFIN_STATE`` (not HOME) because that is the variable
    ``state_paths.state_root`` documents.
    """
    monkeypatch.setenv("DELFIN_STATE", str(state))
    with _derived_again():
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            rc = agent_cli.main(["doctor"])
    return rc, buf.getvalue()


@contextlib.contextmanager
def _derived_again():
    """Make the next read of the record derive, and leave no trace after.

    Two module-level facts have to be arranged for a doctor run in THIS
    interpreter to read the redirected root: the "already refreshed" latch
    (or the import-time verdict is replayed) and the record itself. Both
    are the product's own state, so they are put back afterwards --
    measured: without the restore, the preset the doctor's read rebinds
    stayed in ``SUBAGENT_PRESETS`` for every later test in the run, and
    the acceptance-report test then demanded a row for a fixture preset.
    """
    saved_registry = dict(SA.SUBAGENT_PRESETS)
    saved_problems = dict(SA.PRESET_LOAD_PROBLEMS)
    saved_latch = type(SA.PRESET_LOAD_PROBLEMS)._refreshed
    type(SA.PRESET_LOAD_PROBLEMS)._refreshed = False
    dict.clear(SA.PRESET_LOAD_PROBLEMS)
    try:
        yield
    finally:
        dict.clear(SA.PRESET_LOAD_PROBLEMS)
        dict.update(SA.PRESET_LOAD_PROBLEMS, saved_problems)
        type(SA.PRESET_LOAD_PROBLEMS)._refreshed = saved_latch
        # Through the one installer, so the subagent tool's enum follows:
        # a bare clear/update put the registry back and left the catalogue
        # with the fixture preset, two tokens over the schema budget in
        # whichever CI shard ran tests/test_tool_schema_budget.py next.
        SA._install_registry(saved_registry)


def test_the_doctor_names_the_preset_and_its_reason(monkeypatch, tmp_path):
    """The reason the preset was refused is printed by the product.

    FALSIFIED by: a doctor without the check (the base — no line names the
    file, so this assertion cannot pass there), or by a check that prints
    only a count.
    """
    state = tmp_path / "state"
    path = _write(state, "mytype", BAD_TOOL)

    rc, out = _doctor_output(monkeypatch, state)

    named = [ln for ln in out.splitlines() if "mytype_subagent.md" in ln]
    assert named, (
        "the doctor printed no line naming the refused preset file "
        f"{path.name}:\n{out}")
    assert any("not a known tool" in ln for ln in named), (
        "the doctor named the preset but not the reason it was refused:\n"
        + "\n".join(named))
    assert any("no_such_tool_anywhere" in ln for ln in named), (
        "the row does not name the offending tool, which is the part the "
        "person has to change:\n" + "\n".join(named))
    # A WARN, not a FAIL: the rest of the doctor is still a usable report,
    # and a broken optional preset is not a broken installation.
    assert rc in (0, 1)
    assert "specialist presets" in out


def test_a_clean_tree_says_so(monkeypatch, tmp_path):
    """Control, green on BOTH sides: a valid preset is not reported broken.

    Deliberately asserts nothing the new check adds, so it is green on the
    base too: what it protects is the never-worse direction -- a check that
    reported every preset, or every doctor run that crashed, would show up
    here as the valid file's name or a refusal reason in the output.
    """
    state = tmp_path / "state"
    _write(state, "myothertype", VALID)

    rc, out = _doctor_output(monkeypatch, state)

    assert "myothertype_subagent.md" not in out, (
        f"a valid preset was reported as a problem:\n{out}")
    assert "not a known tool" not in out, (
        f"the doctor reported a load problem for a tree with none:\n{out}")


PROBE = textwrap.dedent(
    """
    import json
    import pathlib

    # The import order that leaves the vocabulary half-built: this is the
    # order under which a valid user preset is refused at import time.
    import delfin.agent.api_client  # noqa: F401

    from delfin.agent import cli as agent_cli
    from delfin.agent import subagents as SA

    before = "myothertype" in SA.SUBAGENT_PRESETS
    agent_cli.main(["doctor"])
    after = "myothertype" in SA.SUBAGENT_PRESETS
    print("VERDICT " + json.dumps({
        "before": before,
        "after": after,
        "record": {pathlib.Path(k).name: list(v)
                   for k, v in SA.PRESET_LOAD_PROBLEMS.items()},
    }))
    """
)


def _doctor_child(tmp_path: pathlib.Path, state: pathlib.Path) -> dict:
    """Run ``delfin-agent doctor`` in a child, with api_client imported first.

    A child process because the defect is about IMPORT ORDER, which cannot
    be varied inside an interpreter that has already imported the module
    (the suite has). The entry point is still the product's own:
    ``cli.main(["doctor"])`` inside that child.
    """
    proc = subprocess.run(
        [sys.executable, "-c", PROBE],
        cwd=str(REPO), capture_output=True, text=True,
        env={**child_env(tmp_path), "PYTHONPATH": str(REPO),
             "DELFIN_STATE": str(state), "PATH": "/usr/bin:/bin"},
        timeout=300,
    )
    assert proc.returncode == 0, proc.stderr[-2000:]
    line = [ln for ln in proc.stdout.splitlines() if ln.startswith("VERDICT ")]
    assert line, f"the probe printed no verdict:\n{proc.stdout}\n{proc.stderr}"
    return json.loads(line[0][len("VERDICT "):])


def test_the_doctor_reading_the_record_repairs_the_registry(tmp_path):
    """The product reads the record, and that read is what fixes the registry.

    THE MECHANISM, measured through the entry point rather than asserted.
    ``api_client`` imported first leaves the import-time vocabulary
    incomplete, so the valid preset above is refused for a phantom unknown
    tool and is missing from ``SUBAGENT_PRESETS``. The doctor's read of the
    record re-derives it against the complete vocabulary and rebinds the
    live registry. So: absent before ``delfin-agent doctor`` ran, present
    after -- in the SAME process, which is what "a consumer catches
    something it did not before" means.

    FALSIFIED by: a reader that only copies the record (the registry stays
    short), or by no reader at all (the base: the doctor touches nothing).
    """
    state = tmp_path / "state"
    _write(state, "myothertype", VALID)

    verdict = _doctor_child(tmp_path, state)

    assert not verdict["before"], (
        "the import order did not leave the preset out, so this run cannot "
        f"measure the repair: {verdict}")
    assert verdict["after"], (
        "the preset was missing before the doctor ran and still missing "
        "after: the doctor reads the record but the rebuilt registry is not "
        f"carried over. Verdict: {verdict}")
