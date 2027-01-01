"""The two chromophore axes grid the map on the conjugated core.

`conjugated_span` and `backbone_twist` existed as descriptors and as a
`chemdarwin describe` verb, and the archive could not be gridded on them:
`SUPPORTED_AXES` held the seven RDKit numbers alone, so a campaign on
chromophores had to map a push-pull system by weight and logP -- which moves
when an alkyl chain grows (nothing about the chromophore changed) and
barely moves when the bridge connectivity changes (everything did).

Every test here is on structures alone: no oracle, no binary.
"""
from __future__ import annotations

import pytest

from delfin.chemdarwin.archive import (
    SHAPE_AXES,
    SUPPORTED_AXES,
    NicheMap,
    descriptor_axes,
)

DANS = "CN(C)c1ccc(/C=C/c2ccc([N+](=O)[O-])cc2)cc1"
DCV = "CN(C)c1ccc(/C=C/c2ccc(C=C(C#N)C#N)cc2)cc1"
SHORT = "CN(C)c1ccc([N+](=O)[O-])cc1"


def test_both_axes_are_offered():
    for axis in ("conjugated_span", "backbone_twist"):
        assert axis in SUPPORTED_AXES
    assert set(SHAPE_AXES) == {"conjugated_span", "backbone_twist"}


def test_the_span_counts_the_pi_path_between_donor_and_acceptor():
    """The number is the descriptor's, unchanged -- this pins the wiring."""
    from delfin.chemdarwin.descriptors import conjugated_span

    coords = descriptor_axes(DANS, ("conjugated_span",))
    assert coords == (float(conjugated_span(DANS).value),)
    # Longer bridge, longer span: the dicyanovinyl analogue adds two pi
    # atoms to the same backbone.
    longer = descriptor_axes(DCV, ("conjugated_span",))
    shorter = descriptor_axes(SHORT, ("conjugated_span",))
    assert shorter[0] < coords[0] < longer[0], (
        f"{shorter}, {coords}, {longer} must increase with the bridge")


def test_the_twist_is_the_descriptor_in_degrees():
    from delfin.chemdarwin.descriptors import backbone_twist

    coords = descriptor_axes(DANS, ("backbone_twist",))
    assert coords == (float(backbone_twist(DANS).value),)
    assert 0.0 <= coords[0] <= 90.0


def test_a_molecule_without_a_backbone_is_undescribable_not_a_zero():
    """A zero here would bin ethanol with the coplanar chromophores.

    `None` is what the run counts as undescribable; a zero would make the
    archive claim a niche the molecule has no business in.
    """
    for axis in SHAPE_AXES:
        assert descriptor_axes("CCO", (axis,)) is None
        assert descriptor_axes("c1ccccc1", (axis,)) is None


def test_the_axes_mix_with_the_rdkit_ones():
    coords = descriptor_axes(DANS, ("heavy_atoms", "conjugated_span",
                                   "backbone_twist"))
    assert coords is not None and len(coords) == 3
    assert coords[0] == 20.0, "the heavy-atom axis is unchanged"


def test_one_refusing_axis_refuses_the_whole_coordinate():
    """Mixed axes, one of them unreadable: no partial coordinate.

    A tuple short of one axis would be binned against the wrong grid, so the
    candidate is undescribable as a whole.
    """
    assert descriptor_axes("CCO", ("heavy_atoms", "backbone_twist")) is None


def test_the_shape_value_is_cached_per_molecule():
    """A run asks up to three times per candidate; the twist costs 1.5 s.

    The cache is safe because the descriptors are a definition, not a
    measurement of the host: same SMILES, same seed, same number.
    """
    import time

    from delfin.chemdarwin.archive import _shape_axis

    _shape_axis.cache_clear()
    first_start = time.perf_counter()
    first = descriptor_axes(DANS, ("backbone_twist",))
    first_cost = time.perf_counter() - first_start
    second_start = time.perf_counter()
    second = descriptor_axes(DANS, ("backbone_twist",))
    second_cost = time.perf_counter() - second_start
    assert first == second
    assert second_cost < first_cost / 10.0 or first_cost < 0.05, (
        f"the second call cost {second_cost:.3f} s against {first_cost:.3f} s "
        f"-- the cache did not hold")
    assert _shape_axis.cache_info().hits >= 1


def test_the_bin_widths_are_the_stated_ones():
    """5 degrees sits above the twist's own 2.8 degree worst-case spread."""
    assert NicheMap.default_widths(("conjugated_span", "backbone_twist")) == \
        [1.0, 5.0]


def test_the_span_is_treated_as_an_integer_axis():
    """At width 1.0 every integer sits on a boundary, so "near the edge" is
    not a question for it -- the same reason heavy_atoms is on that list."""
    assert "conjugated_span" in NicheMap._INTEGER_AXES


def test_a_map_on_the_two_axes_bins_a_chromophore():
    grid = NicheMap(axes=("conjugated_span", "backbone_twist"), bins=32)
    coords = descriptor_axes(DANS, grid.axes)
    assert coords is not None
    assert grid.cell_of(coords) >= 0, (
        f"{coords} fell outside a 32x32 grid of 1 pi atom by 5 degrees")


def test_an_unknown_axis_is_still_refused():
    """The control: adding two names must not widen what the grid accepts."""
    assert descriptor_axes(DANS, ("conjugated_spam",)) is None
    with pytest.raises(ValueError, match="unknown archive axis"):
        from delfin.chemdarwin.run import RunConfig
        RunConfig(oracle="qed", budget=1, seed=1, seeds=["CCO"],
                  mode="archive", archive_axes=["conjugated_spam"])
