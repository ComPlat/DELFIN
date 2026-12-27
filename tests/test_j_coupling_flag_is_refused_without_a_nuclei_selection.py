"""``j_coupling=True`` must not silently write an input that computes no J.

``validate_eprnmr``/``build_eprnmr_input``/``run_eprnmr`` accept a top-level
``j_coupling`` flag, but only ``nuclei.j_coupling`` ever reaches the input:
it sets ``ssall`` inside the ``Nuclei`` specification (orca_eprnmr_opi.py
flag_kwargs).  ORCA knows ``ssall`` only as a Nuclei flag (nmr.txt 5.21.11;
DELFIN's knowledge store answers ``known_block_option("eprnmr", "ssall") ==
False``), so there is no block-level flag the top-level request could set —
asking for J couplings without a nucleus selection wrote an input computing
none, silently.  Fix: refuse the request with the reason (the module's
pattern: refuse rather than silently change what gets computed).

Every test is red on main for exactly that reason (the request is accepted
and nothing names the j_coupling/ssall problem); the working paths — a
matching selection, and the default-off flag — are asserted inside the same
functions so a mutant that refuses valid requests fails too.
"""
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


def _j_errors(errs):
    return [e for e in errs if "j_coupling" in e or "ssall" in e]


def test_validation_refuses_j_coupling_without_a_carrier_and_keeps_valid_requests():
    # (RED on main: j_coupling=True with nuclei=None produced no error —
    # the request was accepted although nothing could write ssall.)
    errs = _errors(j_coupling=True, nuclei=None)
    assert _j_errors(errs), (
        "j_coupling=True without a nuclei selection computes no J coupling "
        f"(ssall is a Nuclei flag), but validation accepted it: {errs}"
    )
    # A selection of the same element must also refuse a top-level flag the
    # selection itself does not carry (kills a mutant checking only nuclei
    # is not None).
    errs = _errors(j_coupling=True,
                   nuclei=NucleusSelection(element="H", aiso=True))
    assert _j_errors(errs), errs
    # Valid requests stay valid (kills over-refusal mutants): a selection
    # that carries j_coupling, and the flag off by default.
    errs = _errors(j_coupling=True,
                   nuclei=NucleusSelection(element="H", j_coupling=True))
    assert not _j_errors(errs), errs
    assert _errors(gtensor=True, nuclei=None) == []


def test_execute_refuses_before_writing_any_input(tmp_path):
    # Product entry point: the registered tool's execute() must refuse the
    # request by NAME (validation runs before anything is imported or
    # written, so this needs neither ORCA nor opi installed).  (RED on
    # main: no refusal exists there — the request proceeds to input
    # building, which on a machine without opi dies on the import and on a
    # machine with opi writes an input computing no J coupling; either way
    # the error never names j_coupling.)
    res = OrcaEprNmrOpiAdapter().execute(
        tmp_path, cores=1, elements=["H", "H"], coordinates=_XYZ,
        charge=0, mult=2, j_coupling=True,
    )
    assert not res.ok, (
        "execute() accepted j_coupling=True without nuclei — an input "
        "computing no J coupling at all"
    )
    assert "j_coupling" in (res.error or ""), res.error
    assert not (tmp_path / "eprnmr.inp").exists()
