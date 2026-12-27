"""``j_coupling=True`` must not silently write an input that computes no J.

``validate_eprnmr``/``build_eprnmr_input``/``run_eprnmr`` accept a top-level
``j_coupling`` flag, but only ``nuclei.j_coupling`` ever reaches the input:
it sets ``ssall`` inside the ``Nuclei`` specification (orca_eprnmr_opi.py
flag_kwargs).  ORCA knows ``ssall`` only as a Nuclei flag (nmr.txt 5.21.11;
DELFIN's knowledge store answers ``known_block_option("eprnmr", "ssall") ==
False``), so there is no block-level flag the top-level request could set —
asking for J couplings without a nucleus selection wrote an input computing
none, silently.

Fix: refuse the request with the reason (the module's pattern: refuse
rather than silently change what gets computed).

Red on main for exactly that reason: ``validate_eprnmr(j_coupling=True,
nuclei=None, ...)`` returns no error there, and the adapter's ``execute``
reports ok=True for the request instead of refusing.
"""
import pytest

from delfin.tools.adapters.orca_eprnmr_opi import (
    NucleusSelection,
    OrcaEprNmrOpiAdapter,
    validate_eprnmr,
)

_XYZ = [[0.0, 0.0, 0.0], [0.0, 0.0, 0.75]]


def _errors(**kw):
    errors, _ = validate_eprnmr(
        elements=["H", "H"], mult=2, functional="PBE0", basis="def2-SVP", **kw
    )
    return errors


def test_top_level_j_coupling_without_nuclei_is_refused():
    errs = _errors(j_coupling=True, nuclei=None)
    jerrs = [e for e in errs if "j_coupling" in e or "ssall" in e]
    assert jerrs, (
        "j_coupling=True without a nuclei selection computes no J coupling "
        f"(ssall is a Nuclei flag), but validation accepted it: {errs}"
    )


def test_top_level_j_coupling_with_a_matching_selection_is_accepted():
    # control, green before and after: the working path stays working.
    errs = _errors(j_coupling=True,
                   nuclei=NucleusSelection(element="H", j_coupling=True))
    assert not [e for e in errs if "j_coupling" in e or "ssall" in e], errs


def test_no_j_coupling_request_still_accepted_without_nuclei():
    # control, green before and after: the flag defaults off.
    assert _errors(gtensor=True, nuclei=None) == []


def test_execute_refuses_before_writing_any_input(tmp_path):
    # Product entry point: the registered tool's execute() must refuse the
    # request (validation runs before anything is imported or written), so
    # this needs neither ORCA nor opi installed.
    res = OrcaEprNmrOpiAdapter().execute(
        tmp_path, cores=1, elements=["H", "H"], coordinates=_XYZ,
        charge=0, mult=2, j_coupling=True,
    )
    assert not res.ok, (
        "execute() accepted j_coupling=True without nuclei — an input "
        "computing no J coupling at all"
    )
    assert not (tmp_path / "eprnmr.inp").exists()
