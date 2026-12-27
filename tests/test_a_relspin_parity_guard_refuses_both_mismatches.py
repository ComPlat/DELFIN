"""The relspin parity guard must refuse BOTH electron/multiplicity mismatches.

``_check_mult_triplet`` documents the rule "an even number of electrons must
give an odd multiplicity", which entails the complement: an ODD electron
count forces an EVEN multiplicity (M = 2S+1 with 2S an integer, so N and M
must have opposite parity — the same rule
``delfin/tools.adapters.orca_solv_free_opi._validate_spin`` enforces as
``(electrons + mult) % 2 != 0``).  Before the fix only the even-electron /
even-multiplicity case was rejected, so one H atom (1 electron) asked as a
singlet (mult=1 — an impossible state: a single electron cannot pair to
S=0) passed validation and would launch a meaningless job.

Red on main for exactly that reason: the H/mult=1 request carries no
multiplicity refusal.  Driven through the registered tool's ``execute``
entry point and the module's public ``validate_relspin``.
"""
import pytest

from delfin.tools.adapters.orca_relspin_opi import (
    OrcaRelSpinOpiAdapter,
    validate_relspin,
)

XYZ = [[0.0, 0.0, 0.0]]


def _parity_errors(elements, mult):
    errors, _warnings = validate_relspin(
        job="rel_sp", functional="PBE0", basis="def2-TZVP",
        elements=elements, charge=0, mult=mult,
    )
    return [e for e in errors if "multiplicity" in e]


def test_odd_electron_count_with_odd_multiplicity_is_refused():
    # 1 electron (H) with mult=1: N+M even -> impossible; must be refused.
    errs = _parity_errors(["H"], 1)
    assert errs, (
        "one electron forced into a singlet (mult=1) is physically "
        "impossible, but validation accepted it"
    )
    assert "even" in errs[0], (
        "the refusal must name the multiplicity parity the electron count "
        f"forces, got: {errs[0]}"
    )


def test_odd_electron_doublet_is_accepted():
    # control, green before and after: physically allowed states must stay
    # accepted — 1 electron with mult=2, and 2 electrons with mult=1 (He
    # singlet).  Kills any mutant that flips the parity test to reject
    # valid requests or always rejects.
    assert _parity_errors(["H"], 2) == []
    assert _parity_errors(["He"], 1) == []


def test_even_electron_count_with_even_multiplicity_still_refused():
    # control, green before and after: the case the guard already caught,
    # asserted on the exact refusal content so a mutant that keeps only the
    # odd-electron branch (or drops the forced-parity word) fails here.
    errs = _parity_errors(["He"], 2)
    assert errs, "2 electrons with mult=2 is impossible and must be refused"
    assert "2 electrons" in errs[0], errs[0]
    assert "force an odd" in errs[0], errs[0]
    assert "got 2" in errs[0], errs[0]


def test_execute_refuses_the_impossible_quartet_before_launching(tmp_path):
    # Product entry point: the registered tool's execute() must refuse the
    # impossible spin state with its reason, without an ORCA binary and
    # without writing an input.  The ZFS job takes 1 electron (H) with
    # mult=3: N+M even, and the parity guard fires before any OPI import,
    # so this needs neither ORCA nor opi installed.
    res = OrcaRelSpinOpiAdapter().execute(
        tmp_path, cores=1, job="zfs", functional="PBE0", basis="def2-TZVP",
        elements=["H"], coordinates=XYZ, charge=0, mult=3,
    )
    assert not res.ok
    assert "multiplicity is inconsistent with the electron count" in (
        res.error or ""
    ), res.error
    assert not (tmp_path / "zfs.inp").exists()
