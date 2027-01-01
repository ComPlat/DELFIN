"""The solvation-free-energy step must not surface E0 fields it never fills.

``OrcaSolvFreeOpiAdapter`` advertised "an ``E0`` and ``pKa`` each with the
reference named", and its result/data carried ``e0_ox_V``/``e0_red_V`` — but
nothing ever assigns them: ``read_solv_free`` derives ``dG_solv`` from the
gas/solvated pair only.  An E0 needs the free energies of TWO redox partners
(``E_ox = -((G0 - G+1) * conv)/F - E_ref``, ``delfin/cli_calculations.py:53``
— the live product mechanism); this verb computes ONE species at ONE charge,
so no E0 is derivable from its legs at all.  The fields were always ``None``
— a promise the data shape kept empty on every run.

The module's ``e0_ox``/``e0_red`` helpers and the live pKa cycle
(``delfin.pka.pka_from_cycle``, re-exported here) stay for callers that do
have both legs; the dead ``_REFERENCE_ACID_PKA`` constant goes — a second
copy of the live ``delfin.pka.KNOWN_ACIDS["acetic"]["pka"] = 4.756``, which
``pka_from_cycle`` itself reads (delfin/pka.py:203).

Red on main for exactly that reason: the fields and data keys exist there.
Driven through the registered tool's ``execute`` entry point.
"""
from delfin.tools.adapters.orca_solv_free_opi import (
    OrcaSolvFreeOpiAdapter,
    SolvFreeResult,
    read_solv_free,
)


def test_read_solv_free_keeps_what_it_computes():
    res = read_solv_free(-76.4, -76.5, solvent_model="CPCM", solvent="Water")
    assert res.meaningful
    assert res.dg_solv_Eh is not None
    # control, green before and after: the reference electrode is named.
    assert res.reference_electrode is not None
    assert res.reference_electrode[1] == "SHE"
    # The E0 promise: no field that is always None is carried.
    assert not hasattr(res, "e0_ox_V"), (
        "SolvFreeResult.e0_ox_V is never assigned by this module's own "
        "reader — a single species at a single charge has no E0 to report"
    )
    assert not hasattr(res, "e0_red_V")


def test_execute_data_has_no_never_filled_e0_keys(tmp_path, monkeypatch):
    # Product entry point: the registered tool's data surface.
    import delfin.tools.adapters.orca_solv_free_opi as mod

    fake = SolvFreeResult(
        ok=True, meaningful=True, work_dir=tmp_path,
        energy_gas_Eh=-76.4, energy_solv_Eh=-76.5,
        dg_solv_Eh=-0.1, dg_solv_kJ_per_mol=-262.55,
        solvent_model="CPCM", solvent="Water",
        reference_electrode=(4.345, "SHE"),
    )
    monkeypatch.setattr(mod, "run_solv_free_species",
                        lambda **k: fake)
    step = OrcaSolvFreeOpiAdapter().execute(
        tmp_path, cores=1, elements=["O"], coordinates=[[0.0, 0.0, 0.0]],
        charge=0, mult=3,
    )
    assert step.ok
    assert step.data["dg_solv_Eh"] == -0.1  # control: the real result
    assert "e0_ox_V" not in step.data, (
        "the step reports e0_ox_V, a value no code path assigns — every "
        "run answers None for a promised number"
    )
    assert "e0_red_V" not in step.data


def test_the_dead_reference_pka_copy_is_gone():
    # A second copy of the live constant (delfin.pka.KNOWN_ACIDS["acetic"]
    # ["pka"], which pka_from_cycle reads at delfin/pka.py:203) with no
    # reference anywhere in delfin/ or tests/ goes; the live one stays.
    import delfin.tools.adapters.orca_solv_free_opi as mod

    assert not hasattr(mod, "_REFERENCE_ACID_PKA")
    from delfin.pka import KNOWN_ACIDS, pka_from_cycle  # live mechanism

    assert KNOWN_ACIDS["acetic"]["pka"] == 4.756
    assert callable(pka_from_cycle)
