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
    selection = source.split("_t61_race_fix_on = (", 1)[1].split(
                                "with concurrent.futures.ThreadPoolExecutor", 1)[0]
    assert "_deterministic_mode()" in selection, (
        "T6.1 gate does not follow DELFIN_DETERMINISTIC; a determinism run "
        f"takes the legacy shared-mol augmentation path (selection: {selection})"
    )
    # The env flag stays the explicit opt-in, unchanged for its callers.
    assert "DELFIN_5G_T6_1_RACE_FIX" in selection, "env opt-in lost"


def test_t61_gate_exists_and_reads_its_env_flag():
    """Control: passes on base AND on the branch.

    The gate line itself exists in both, and reads ``DELFIN_5G_T6_1_RACE_FIX``
    in both — so a red of the gate test above is attributable to the missing
    ``_deterministic_mode()`` term and not to the gate having moved or the
    flag having been renamed by another change.
    """
    source = inspect.getsource(sc)
    assert "_t61_race_fix_on" in source, "gate gone entirely"
    assert "DELFIN_5G_T6_1_RACE_FIX" in source, "env flag renamed"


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
    source = inspect.getsource(sc)
    selection = source.split("_t61_race_fix_on = (", 1)[1].split(
                                "with concurrent.futures.ThreadPoolExecutor", 1)[0]
    selection = selection.replace("_delfin_env_int", "sc._delfin_env_int")
    selection = selection.replace("_deterministic_mode()", "sc._deterministic_mode()")
    selection = " ".join(selection.split()).rstrip(")")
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
