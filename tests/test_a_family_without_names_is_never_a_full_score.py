"""M1: a family that enumerated no names must not score a full 100%.

coverage.m1 computed ``percent ... if total else 100.0``: a family whose
name list came back empty (an enumeration that found nothing) was scored
as perfectly covered — the same empty-denominator disease as the walk
failure F4, at the family level. An empty family is an error in the
report, never a 100%.
"""
from __future__ import annotations

import pytest

from scripts.docs_measure import coverage


def test_a_family_without_names_is_an_error_not_a_full_score(tmp_path):
    root = tmp_path
    (root / "docs").mkdir()
    (root / "docs/USER_MANUAL.md").write_text(
        "# M\n\n## 6. CLI Reference\n\nUse `delfin --pal`.\n", encoding="utf-8")
    # Red: on main this returns {"env": {"total": 0, "percent": 100.0, ...}}.
    with pytest.raises(RuntimeError, match="env"):
        coverage.m1(root, {"env": [], "cli": ["delfin --pal"]})


def test_families_with_names_still_score(tmp_path):
    # Green control: coverage and gaps are computed exactly as before.
    root = tmp_path
    (root / "docs").mkdir()
    (root / "docs/USER_MANUAL.md").write_text(
        "# M\n\n## 6. CLI Reference\n\nUse `delfin --pal`.\n", encoding="utf-8")
    res = coverage.m1(root, {"cli": ["delfin --pal", "delfin --missing"]})
    assert res["cli"] == {"covered": 1, "total": 2, "percent": 50.0,
                          "missing": ["delfin --missing"]}
