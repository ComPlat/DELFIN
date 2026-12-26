"""``find_calculation_extreme`` reports a root every folder joins with.

Input: one ranked run under ``.../p/a/b/c1`` and a skipped (missing) sibling
``.../p/a/missing_folder`` -- the skipped folder sits one level shallower, so
the common root over rows+skipped is shallower than the root over the rows.
Output: joining the reported ``root`` with any row's or skipped folder's
``folder`` gives a path that EXISTS (for the ranked row) -- the tool's own
contract: "Folders are given relative to 'root'".

What was wrong: ``_grouped_by_method`` relativised the rows against the
common root of the ROWS, then the tool replaced ``root`` with the common
root over rows+skipped. When a skipped path shortened the common prefix the
row strings stayed relative to the deeper root, so ``root + row_folder``
named a folder that does not exist (the caller citing or re-opening it read
nothing there).
"""

from __future__ import annotations

import json
import os

from delfin.ops_server import server as ops


def _run(path):
    path.mkdir(parents=True)
    (path / "output.out").write_text(
        "\n                  * O   R   C   A *\n\n"
        "FINAL SINGLE POINT ENERGY       -113.302030000000\n\n"
        "****ORCA TERMINATED NORMALLY****\n",
        encoding="utf-8",
    )
    return path


def _row_folders(out):
    return [row["folder"] for g in out["groups"] for row in g["rows"]]


def test_root_and_folder_join_to_a_real_path_when_a_skipped_folder_is_shallower(
        tmp_path):
    real = _run(tmp_path / "p" / "a" / "b" / "c1")
    missing = tmp_path / "p" / "a" / "missing_folder"

    out = json.loads(ops.tool_find_calculation_extreme(
        f"{real},{missing}", property="single_point"))

    rows = _row_folders(out)
    assert len(rows) == 1
    joined = os.path.normpath(os.path.join(out["root"], rows[0]))
    assert os.path.normpath(str(real)) == joined
    assert os.path.isdir(joined)
    # The skipped folder joins too, and is relative to the shared root
    # (no ".." escape): the docstring says root is the directory they
    # ALL share.
    skipped = out["skipped"][0]["folder"]
    assert os.path.normpath(os.path.join(out["root"], skipped)) \
        == os.path.normpath(str(missing))
    assert not rows[0].startswith("..") and not skipped.startswith("..")


def test_the_normal_same_depth_case_is_unchanged(tmp_path):
    """Control: rows and skipped sharing one depth still join as before."""
    a = _run(tmp_path / "calc" / "a")
    b = _run(tmp_path / "calc" / "b")
    missing = tmp_path / "calc" / "nowhere"

    out = json.loads(ops.tool_find_calculation_extreme(
        f"{a},{b},{missing}", property="single_point", n=5))

    assert out["root"] == str(tmp_path / "calc")
    assert set(_row_folders(out)) <= {"a", "b"}
    for folder in _row_folders(out):
        assert os.path.isdir(os.path.join(out["root"], folder))
    assert out["skipped"][0]["folder"] == "nowhere"
