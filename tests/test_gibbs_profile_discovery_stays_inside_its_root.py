"""``discover`` reads only files whose real path lies inside its root.

The agent tool admits the root folder through the session's read gate and
then reads every output under it. A symbolic link inside the root that
points elsewhere, or an ``include`` of ``../other``, made discovery read a
file the gate had never seen.
"""
from __future__ import annotations

import pytest

from delfin.gibbs_profile.discover import discover_with_report
from delfin.gibbs_profile.types import GibbsProfileError

_XTB = ("xtb version 6.7.1\n$charge 0\n"
        "   TOTAL ENERGY      -5.07000000 Eh\n"
        "   TOTAL FREE ENERGY  -5.05000000 Eh\n"
        " final structure:\n1\nx\nH 0.0 0.0 0.0\n"
        "           normal end of the xtb program\n")


def _tree(tmp_path):
    root = tmp_path / "root"
    outside = tmp_path / "outside"
    root.mkdir()
    outside.mkdir()
    (root / "inside.out").write_text(_XTB)
    (outside / "secret.out").write_text(_XTB)
    return root, outside


def test_a_link_out_of_the_root_is_skipped_and_named(tmp_path):
    root, outside = _tree(tmp_path)
    (root / "link.out").symlink_to(outside / "secret.out")
    records, skipped = discover_with_report(root)
    assert [r.path for r in records] == ["inside.out"]
    assert any(p.endswith("link.out") and "outside" in why
               for p, why in skipped)


def test_an_include_outside_the_root_is_refused(tmp_path):
    root, _outside = _tree(tmp_path)
    with pytest.raises(GibbsProfileError, match="outside the root"):
        discover_with_report(root, include=["../outside"])


def test_a_link_that_stays_inside_the_root_is_read(tmp_path):
    root, _outside = _tree(tmp_path)
    (root / "sub").mkdir()
    (root / "sub" / "again.out").symlink_to(root / "inside.out")
    records, _ = discover_with_report(root)
    assert sorted(r.path for r in records) == ["inside.out", "sub/again.out"]
