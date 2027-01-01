"""Adversarial tests: OCCUPIER sequence-reference parsers.

The selection edge cases that lived here ran against OccupierSelector, a copy
of the selection that nothing called; they now run against the live code in
tests/test_the_occupier_report_says_why.py.
"""
from delfin.occupier import (
    _parse_dependency_indices,
    _resolve_primary_source,
)


class TestResolvePrimarySource:
    def test_zero_means_geometry_start(self):
        # 0 means "start from the input geometry" — must be preserved, not
        # silently turned into a fallback.
        assert _resolve_primary_source(0, fallback=5) == 0

    def test_list_picks_first_nonnegative(self):
        assert _resolve_primary_source([0, 3], fallback=1) == 0

    def test_all_negative_list_falls_back(self):
        assert _resolve_primary_source([-1, -2], fallback=4) == 4

    def test_none_falls_back(self):
        assert _resolve_primary_source(None, fallback=7) == 7

    def test_string_with_spaces(self):
        assert _resolve_primary_source(" 3 ", fallback=0) == 3

    def test_garbage_string_falls_back(self):
        assert _resolve_primary_source("Fe", fallback=2) == 2


class TestParseDependencyIndices:
    def test_none_empty_zero(self):
        assert _parse_dependency_indices(None) == set()
        assert _parse_dependency_indices("") == set()
        assert _parse_dependency_indices(0) == set()

    def test_separated_string(self):
        assert _parse_dependency_indices("2;3|4") == {2, 3, 4}

    def test_zero_dependency_ignored(self):
        # 0 is the geometry start, not a FoB index; it must not enter deps.
        assert _parse_dependency_indices("0,2") == {2}

    def test_negative_ignored(self):
        assert _parse_dependency_indices("-1,2") == {2}
