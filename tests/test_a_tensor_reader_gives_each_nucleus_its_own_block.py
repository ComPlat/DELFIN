"""Each nucleus's A(Tot) row must be read inside its own printed block.

ORCA prints one ``Raw HFC matrix (all values in MHz)`` block per selected
nucleus, each preceded by its ``Nucleus  nX :`` header (epr.txt 5.22.2.2).
``_read_a_tensors`` searched for the first ``A(Tot)`` row in *everything
after* each header, so a nucleus whose own block carries no A(Tot) row was
handed the NEXT nucleus's tensor: an O header followed by an H block with
A(Tot) 1/2/3 produced an ATensor for O with H's values.

Every test is red on main for exactly that reason (a nucleus without its own
row receiving another nucleus's values); the well-formed two-nucleus case is
asserted inside the same functions so a reader that stops parsing blocks
entirely fails too.

The output text follows the layout of the fixture in
tests/test_opi_orca_eprnmr.py (itself transcribed from the ORCA 6.1 manual,
epr.txt 5.22.2.2 — "Raw HFC matrix" block per nucleus with the A(Tot) row);
no energies here are physical, only the block STRUCTURE matters for this
finding.
"""
import pytest

from delfin.tools.adapters.orca_eprnmr_opi import _read_a_tensors, read_eprnmr_output

# Probe from finding F5: nucleus 1O has a header but NO A(Tot) row of its
# own; nucleus 2H's block has one.  O must not receive H's tensor.
PROBE = (
    "Nucleus 1O : A:ISTP= 17 I= 2.5\n"
    "Raw HFC matrix (all values in MHz):\n"
    "Nucleus 2H : A:ISTP= 17 I= 0.5\n"
    "Raw HFC matrix (all values in MHz):\n"
    "A(Tot) 1.0000 2.0000 3.0000 A(iso)=2.0000\n"
)

# Both nuclei with their own A(Tot) rows (layout of the manual-derived
# fixture in tests/test_opi_orca_eprnmr.py): each must keep its own values.
BOTH = (
    "Nucleus 1O : A:ISTP= 17 I= 2.5\n"
    "Raw HFC matrix (all values in MHz):\n"
    "A(Tot)         13.2095        -45.6036        -45.6036  "
    "A(iso)=-25.9993\n"
    "Nucleus 2H : A:ISTP= 1 I= 0.5\n"
    "Raw HFC matrix (all values in MHz):\n"
    "A(Tot)          1.1000          2.2000          3.3000  "
    "A(iso)=2.2000\n"
)


def test_reader_bounds_each_nucleus_to_its_own_block():
    tensors = _read_a_tensors(PROBE)
    elements = [t.element for t in tensors]
    # (RED on main: O was in the list carrying H's values.)
    assert "O" not in elements, (
        "oxygen was given the hydrogen block's A(Tot) values: the reader "
        "must bound its search to each nucleus's own block — got "
        f"{[(t.atom_index, t.element, t.principal_MHz) for t in tensors]}"
    )
    h = [t for t in tensors if t.element == "H"]
    assert len(h) == 1
    assert h[0].principal_MHz == pytest.approx((1.0, 2.0, 3.0))
    assert h[0].iso_MHz == pytest.approx(2.0)
    # Complete blocks still parse, each nucleus from its own block (kills a
    # mutant that stops reading blocks after the first or drops valid ones).
    both = _read_a_tensors(BOTH)
    assert [t.element for t in both] == ["O", "H"]
    assert both[0].principal_MHz == pytest.approx(
        (13.2095, -45.6036, -45.6036))
    assert both[1].principal_MHz == pytest.approx((1.1, 2.2, 3.3))


def test_public_reader_does_not_steal_the_next_nucleus_tensor(tmp_path):
    # Same mis-bounded-block text through the module's public reader, on a
    # terminated + converged output (the structure of the manual-derived
    # fixture in tests/test_opi_orca_eprnmr.py, with nucleus 1O's A(Tot)
    # row removed).  (RED on main: O received H's A(Tot) here too.)
    (tmp_path / "eprnmr.out").write_text(
        "Nucleus   1O : A:ISTP=  17 I=  2.5 P= -12.4633 MHz.au**3\n"
        "Raw HFC matrix (all values in MHz):\n"
        "Nucleus   2H : A:ISTP=  1 I=  0.5\n"
        "Raw HFC matrix (all values in MHz):\n"
        "A(Tot)          1.1000          2.2000          3.3000  "
        "A(iso)=2.2000\n"
        "\nSCF CONVERGED AFTER  8 ITERATIONS\n"
        "FINAL SINGLE POINT ENERGY       -76.432386371456\n"
        "ORCA TERMINATED NORMALLY\n"
    )
    res = read_eprnmr_output(tmp_path, "eprnmr", elements=["O", "H"])
    assert res.ok
    assert [t.element for t in res.a_tensors] == ["H"], (
        "the O header received H's A(Tot): "
        f"{[(t.atom_index, t.element) for t in res.a_tensors]}"
    )
