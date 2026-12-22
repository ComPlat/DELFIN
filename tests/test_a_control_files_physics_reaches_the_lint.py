"""A CONTROL.txt's physics reaches the same rules an agent-built workflow runs.

Audit item 9 (foundation list 2026-12-13): ``scientific_lint`` ran only for
agent-built workflows, so the 19 scientific-plausibility rules reached the
dashboard's workflow builder and never the ``delfin`` command a person runs
from a CONTROL.txt.  ``read_control_file`` answers "is this file well formed";
it does not answer "can this calculation run", and ``multiplicity_0=0`` passed
every check there.

Measured on ``origin/main`` (a CONTROL.txt from the shipped template with
``multiplicity_0=0`` and a three-atom water geometry)::

    $ delfin <workspace> --no-cleanup
    used Method: classic
    exit=0  phases=[('classic', 1)]          # the run STARTED

``cli.py:2155`` fills an empty ``multiplicity_0`` from the detected
multiplicity, so the ``0`` was not carried into ORCA -- it was silently
replaced by 1.  The file said one thing and the run did another, and nothing
said so.

These tests drive ``delfin.cli.main`` -- the console script's own entry, the
route ``delfin <workspace>`` and ``api.run`` both take -- and ask only whether
the run starts.  The classic phase is replaced by a recorder, so no ORCA or xTB
is launched; the question is dispatch, not chemistry.
"""

from __future__ import annotations

import os
import re

import pytest

#: A three-atom synthetic structure. Not from any project's data: these tests
#: are about the wiring, and no archive content belongs in the repository.
_GEOMETRY = (
    "O  0.0000  0.0000  0.1173\n"
    "H  0.0000  0.7572 -0.4692\n"
    "H  0.0000 -0.7572 -0.4692\n"
)

#: The shipped template with every placeholder a run needs filled in and every
#: optional module switched off.
_BASE = {
    "input_file": "input.txt",
    "charge": "0",
    "solvent": "water",
    "method": "classic",
    "smiles_converter": "NORMAL",
    "global_optimizer": "none",
    "XTB_preOPT": "no",
    "IMAG": "no",
    "calc_initial": "yes",
    "oxidation_steps": "",
    "reduction_steps": "",
    "ESD_modul": "no",
    "hyperpol_xTB": "no",
    "tadf_xTB": "no",
    "co2_coordination": "off",
    "thermodynamics": "no",
    "ESD_modus": "tddft",
}


def _control_text(**overrides: str) -> str:
    """The shipped template with *overrides* applied, key by key."""
    from delfin.define import TEMPLATE

    text = TEMPLATE
    for key, value in {**_BASE, **overrides}.items():
        # hyperpol_xTB, tadf_xTB and co2_coordination left the big template
        # (the calc types wave): their blocks live in the small/CO2 templates
        # now. A key the template no longer writes is simply absent -- the
        # run's config merge fills it from the template defaults.
        if not re.search(rf"(?m)^{re.escape(key)}\s*=.*$", text):
            continue
        text, count = re.subn(
            rf"(?m)^{re.escape(key)}\s*=.*$", f"{key}={value}", text
        )
        assert count == 1, f"{key} does not appear exactly once in the template"
    return text


def _workspace(tmp_path, **overrides):
    ws = tmp_path / (overrides.get("method", "classic") + "_"
                     + overrides.get("multiplicity_0", "x"))
    ws.mkdir(parents=True, exist_ok=True)
    (ws / "CONTROL.txt").write_text(_control_text(**overrides), encoding="utf-8")
    (ws / "input.txt").write_text(_GEOMETRY, encoding="utf-8")
    return ws


@pytest.fixture()
def run_control(tmp_path, monkeypatch):
    """Run ``delfin <workspace>`` with the classic phase replaced by a recorder.

    Returns ``(exit_code, dispatched)`` where ``dispatched`` lists the
    multiplicities the classic phase was called with -- empty when the run
    refused before reaching it.
    """
    import delfin.cli as cli

    dispatched: list = []

    def _record(ctx):
        dispatched.append(ctx.multiplicity)
        return True

    cli._load_full_cli_dependencies()
    monkeypatch.setattr(cli, "run_classic_phase", _record)
    monkeypatch.setattr(cli, "run_manual_phase", _record)
    # cli.main sets DELFIN_FFFREE_* construction flags from os.environ; a
    # leftover from another test would change what the next one builds.
    env_before = {k: v for k, v in os.environ.items() if k.startswith("DELFIN_")}

    def _run(**overrides) -> tuple:
        dispatched.clear()
        ws = _workspace(tmp_path, **overrides)
        try:
            rc = cli.main([str(ws), "--no-cleanup"])
        except SystemExit as exc:  # a refusal must not be a traceback
            rc = int(exc.code) if exc.code is not None else 0
        finally:
            for key in [k for k in os.environ if k.startswith("DELFIN_")]:
                if key not in env_before:
                    del os.environ[key]
            os.environ.update(env_before)
        return rc, list(dispatched)

    return _run


def test_an_impossible_multiplicity_stops_the_run_before_it_starts(run_control):
    """``multiplicity_0=0`` is not a spin state; the run must not dispatch.

    The input that must fail: ``multiplicity_0=0``.  On ``origin/main`` this
    exited 0 and reached ``run_classic_phase`` (measured above in the module
    docstring), which is what makes this test red on the base for the reason
    it states rather than because an import is missing: nothing here imports
    the new adapter.
    """
    rc, dispatched = run_control(multiplicity_0="0")
    assert dispatched == [], (
        "the classic phase ran for multiplicity_0=0; a multiplicity below 1 "
        "is not a spin state and no ORCA run can complete it")
    assert rc != 0, (
        "the run exited 0 for a CONTROL.txt that cannot run as written; a "
        "refusal has to be visible to a batch script, not only in the log")


def test_a_multiplicity_the_electrons_cannot_have_is_not_swallowed(run_control):
    """The other impossible value, and the one ``cli.py`` silently replaced.

    ``-1`` is refused too: the rule is ``mult >= 1``, not ``mult != 0``, so a
    negative value must not slip through a check written against zero alone.
    """
    rc, dispatched = run_control(multiplicity_0="-1")
    assert dispatched == []
    assert rc != 0


def test_a_valid_control_file_runs_exactly_as_before(run_control):
    """The control case: this passes on BOTH trees.

    Without it the two tests above could be satisfied by a check that refuses
    every CONTROL file.  ``multiplicity_0=1`` is the water singlet -- three
    atoms, 10 electrons -- so it is a real, runnable state.
    """
    rc, dispatched = run_control(multiplicity_0="1")
    assert rc == 0, "a valid CONTROL.txt must still start"
    assert dispatched == [1], (
        f"the classic phase was dispatched with {dispatched}; it must be "
        "reached once, with the multiplicity the file states")


def test_the_empty_multiplicity_of_the_shipped_template_still_runs(run_control):
    """Control case for the adapter, on both trees: empty is not a value.

    The shipped template writes ``multiplicity_0=`` and means "detect it from
    the electron count".  A rule that refused an empty slot would refuse every
    CONTROL.txt DELFIN itself writes, so the refusal must key on the values
    that are impossible, never on the absence of a choice.
    """
    rc, dispatched = run_control(multiplicity_0="")
    assert rc == 0, "the shipped template's empty multiplicity must still run"
    assert dispatched == [1], (
        "an empty multiplicity_0 is detected from the electrons (10 for "
        f"water -> singlet); the phase saw {dispatched}")
