"""The determinism master switch closes the T6.1 augmentation race.

``DELFIN_5G_T6_1_RACE_FIX`` defaults to 0, which selects the legacy
multi-metal augmentation path: ``_embed_multiple_confs_robust`` submitted
concurrently against the *shared* RDKit ``mol``.  Embedding mutates the
molecule (conformers, property cache, ring info), so under concurrency the
legacy path is a data race whose result depends on thread interleaving —
the textbook "3 runs bit-identical fails sometimes" signature of the slow
suite, because ``smiles_to_xyz_isomers`` forces ``DELFIN_DETERMINISTIC=1``
for its own body (``smiles_converter.py:738-740``) but the augmentation
gate did not follow it.

The fix (the pattern commit ``0c01fe706`` set for the Open Babel flags):
when the master determinism switch is on, the race fix follows it.

The behavioural reproduction of the race lives in the arm's probe record
(``scratch/arms/q-slow-suite-two-flaky-a1/PR.md``, ``scratch/work/uff_many.py``:
digest divergence at ``DELFIN_MAX_THREAD_WORKERS=32`` on the base), not
here — a race shows under load, so a sweep cannot be a deterministic red.
This test pins the gate itself.
"""
import inspect
import os

from delfin import smiles_converter as sc


def test_t61_gate_follows_the_determinism_switch():
    """The gate reads the master switch, not only its own env flag.

    Red on base for the reason stated: there the selection reads only
    ``DELFIN_5G_T6_1_RACE_FIX`` (default 0), so a determinism run — every
    ``smiles_to_xyz_isomers`` call — submits the shared mol concurrently.
    The failing input is the gate line itself: base has no ``_deterministic
    _mode()`` in the selection, the fix does.
    """
    source = inspect.getsource(sc)
    assert "_t61_race_fix_on = (" in source, "gate expression moved"
    selection = _gate_expr(sc)
    assert "_deterministic_mode()" in selection, (
        "T6.1 gate does not follow DELFIN_DETERMINISTIC; a determinism run "
        f"takes the legacy shared-mol augmentation path (selection: {selection})"
    )
    # The env flag stays the explicit opt-in, unchanged for its callers.
    assert "DELFIN_5G_T6_1_RACE_FIX" in selection, "env opt-in lost"


def _gate_expr(sc):
    """The augmentation gate expression exactly as the product writes it.

    Balanced-paren safe: the base writes the assignment on one line, the
    branch parenthesises it over three. Works for both, so a mutant of
    either shape is evaluated, not parsed apart.
    """
    source = inspect.getsource(sc)
    lines = source.splitlines()
    starts = [i for i, l in enumerate(lines) if "_t61_race_fix_on = " in l]
    assert starts, "gate assignment gone entirely"
    picked, depth = [], 0
    for line in lines[starts[0]:]:
        picked.append(line)
        depth += line.count("(") - line.count(")")
        if depth <= 0:
            break
    expr = " ".join("".join(picked).split())
    expr = expr.split("_t61_race_fix_on = ", 1)[1]
    expr = expr.replace("_delfin_env_int", "sc._delfin_env_int")
    expr = expr.replace("_deterministic_mode", "sc._deterministic_mode")
    return expr


def test_t61_gate_optin_selects_and_the_comparison_is_exact(monkeypatch):
    """The opt-in branch and the exact comparison the gate branches on.

    Leg 1 — control, passes on base AND branch: flag=1 with no master
    switch selects the race-fix path. Guards the other legs from passing
    vacuously.
    Leg 2 — red on the base for the reason stated: flag unset with
    ``DELFIN_DETERMINISTIC=1`` must select the race-fix path; the base
    gate ignores the master switch and stays False, so the base fails
    here.
    Leg 3 — the exact value the comparison flips: flag unset, no master
    switch, the gate is False. A mutant that loosens ``> 0`` to
    ``>= 0`` turns this leg; ``> 1`` turns leg 1; dropping the flag term
    turns leg 1; dropping or inverting the determinism term turns leg 2.
    """
    expr = _gate_expr(sc)

    # Leg 1: explicit opt-in alone (control — passes on both sides).
    monkeypatch.delenv("DELFIN_DETERMINISTIC", raising=False)
    monkeypatch.setenv("DELFIN_5G_T6_1_RACE_FIX", "1")
    assert eval(expr, {"sc": sc, "os": os}) is True, (
        "the env opt-in no longer selects the race-fix path on its own "
        f"(gate: {expr})"
    )

    # Leg 2: the master switch selects (red on the base — the reason).
    monkeypatch.setenv("DELFIN_DETERMINISTIC", "1")
    monkeypatch.delenv("DELFIN_5G_T6_1_RACE_FIX", raising=False)
    assert eval(expr, {"sc": sc, "os": os}) is True, (
        "under DELFIN_DETERMINISTIC=1 with the flag unset the gate must "
        f"select the race-fix path (gate: {expr})"
    )

    # Leg 3: the comparison is exact — 0 is not selected.
    monkeypatch.delenv("DELFIN_DETERMINISTIC", raising=False)
    monkeypatch.setenv("DELFIN_5G_T6_1_RACE_FIX", "0")
    assert eval(expr, {"sc": sc, "os": os}) is False, (
        "flag=0 with no master switch must not select the race-fix path; "
        f"the comparison mutated past > 0 (gate: {expr})"
    )


def test_t61_gate_evaluates_true_under_determinism(monkeypatch):
    """Behavioural mutant-killer: the gate itself, not its source text.

    Kills the mutation that deletes ``_deterministic_mode()`` from the
    selection (the gate then stays False with the flag unset — the base
    behaviour the race lives in) and the mutation that inverts it.
    """
    from delfin.manta.converter_flags import _deterministic_mode

    monkeypatch.delenv("DELFIN_5G_T6_1_RACE_FIX", raising=False)
    monkeypatch.setenv("DELFIN_DETERMINISTIC", "1")
    assert _deterministic_mode(), "master switch unread on this machine"

    # Rebuild the selection exactly as the product writes it and evaluate
    # it: this is the expression the augmentation block branches on.
    selection = _gate_expr(sc)
    gate = eval(selection, {"sc": sc, "os": os})
    assert gate is True, (
        "under DELFIN_DETERMINISTIC=1 with the flag unset the gate must "
        f"select the race-fix path (selection: {selection})"
    )

    # And the opt-in keeps working alone: flag set, master switch off.
    monkeypatch.setenv("DELFIN_5G_T6_1_RACE_FIX", "1")
    monkeypatch.delenv("DELFIN_DETERMINISTIC", raising=False)
    gate = eval(selection, {"sc": sc, "os": os})
    assert gate is True, "explicit env opt-in lost"
