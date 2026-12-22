"""``imag.hessian_matrix``: the ``$hessian`` block as a matrix, whatever its width.

ORCA prints the second-derivative matrix in column blocks, and the width is
not fixed: ORCA itself writes 5 or 6 columns and orca-mlips writes 5.  A
parser with a hard-coded 5 reads a 6-column file as garbage -- the last value
of every row lands in the next block's first column, silently.  So the width
is read from each header line, and the last block (usually narrower) is
handled by its own header.

What this has to get right, because the callers depend on it:

* a symmetric matrix comes back symmetric and in the right places -- the
  symmetry check in ``mlip_hessian`` refuses the caller's Hessian on this;
* a truncated file raises instead of returning a half-filled matrix of
  zeros, because after a truncation every unread entry would read as 0.0 and
  the matrix would look perfectly plausible;
* the numbers are plain floats, in the file's own unit (Eh/bohr^2): the
  reader does not convert, and the callers do not want it to.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from delfin.imag import hessian_matrix


def _write(tmp_path: Path, size: int, block: int, value=lambda r, c: 0.0,
           drop_rows: int = 0) -> Path:
    """A .hess file with an ``size x size`` matrix printed in ``block`` columns."""
    lines = ['$orca_hessian_file', '', '$act_energy', '-76.400000000000', '',
             '$hessian', str(size)]
    for start in range(0, size, block):
        cols = list(range(start, min(start + block, size)))
        lines.append(''.join('%12d' % c for c in cols))
        for row in range(size):
            lines.append('%5d' % row
                         + ''.join('  %16.10f' % value(row, c) for c in cols))
        lines.append('')
    if drop_rows:
        # A truncation in the last block: the header is there, its rows are not.
        lines = lines[:-drop_rows]
    path = tmp_path / 'matrix.hess'
    path.write_text('\n'.join(lines) + '\n', encoding='utf-8')
    return path


@pytest.mark.parametrize('block', [5, 6])
def test_a_five_and_a_six_column_matrix_read_the_same(tmp_path, block):
    """ORCA writes either width; both have to land in the same place."""
    path = _write(tmp_path, 9, block, value=lambda r, c: 0.25 * (r + 1) - 0.1 * c)
    matrix = hessian_matrix(path)
    assert len(matrix) == 9
    assert all(len(row) == 9 for row in matrix)
    for r in range(9):
        for c in range(9):
            assert matrix[r][c] == pytest.approx(0.25 * (r + 1) - 0.1 * c, abs=1e-9)


def test_the_last_block_being_narrower_is_not_a_shift(tmp_path):
    """9 columns in blocks of 5: the second block names 5..8 only."""
    path = _write(tmp_path, 9, 5, value=lambda r, c: float(r * 9 + c))
    matrix = hessian_matrix(path)
    for r in range(9):
        for c in range(9):
            assert matrix[r][c] == pytest.approx(float(r * 9 + c), abs=1e-9)


def test_a_symmetric_file_comes_back_symmetric(tmp_path):
    """A real Hessian is symmetric, and the check downstream relies on it."""
    path = _write(tmp_path, 6, 6, value=lambda r, c: float(min(r, c) + 1))
    matrix = hessian_matrix(path)
    for r in range(6):
        for c in range(6):
            assert matrix[r][c] == matrix[c][r]


def test_a_truncated_matrix_raises_instead_of_filling_zeros(tmp_path):
    """Half a file must not read as 'the rest is zero': that is a valid matrix."""
    path = _write(tmp_path, 9, 5, drop_rows=4)
    with pytest.raises(ValueError):
        hessian_matrix(path)


def test_a_missing_hessian_block_is_named_in_the_error(tmp_path):
    path = tmp_path / 'nothing.hess'
    path.write_text('$orca_hessian_file\n\n$act_energy\n-76.4\n', encoding='utf-8')
    with pytest.raises(ValueError, match='hessian'):
        hessian_matrix(path)
