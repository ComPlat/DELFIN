"""A missing g-xTB names the places g-xTB is looked for, not xtb's.

``find_gxtb`` reads ``$DELFIN_GXTB_BINARY``, the tool directory and PATH;
the refusal used to name ``$DELFIN_XTB_BINARY`` and ``$XTBHOME/$XTBPATH``,
variables the g-xTB lookup never reads, so a user who followed it set the
wrong one. The test drives the refusal itself with no g-xTB anywhere.
"""
from __future__ import annotations

import pytest

from delfin.dashboard import gfn_optimize as gfn

WATER = '3\nwater\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n'


def test_the_g_xtb_places_are_the_ones_its_lookup_reads():
    places = gfn._where_it_looked('gxtb')
    assert '$DELFIN_GXTB_BINARY' in places and 'PATH' in places
    assert 'qm_tools' in places, "the framework's own directory has to be named"
    assert 'DELFIN_XTB_BINARY' not in places and 'XTBHOME' not in places


def test_an_ordinary_xtb_still_names_its_own_places():
    places = gfn._where_it_looked('gfn2')
    assert '$DELFIN_XTB_BINARY' in places and 'XTBHOME' in places
    assert 'GXTB' not in places
    assert gfn._where_it_looked() == places


def test_the_refusal_for_a_missing_g_xtb_names_its_variable(monkeypatch, tmp_path):
    monkeypatch.delenv('DELFIN_GXTB_BINARY', raising=False)
    monkeypatch.setenv('PATH', str(tmp_path))
    assert gfn.find_gxtb() is None
    result = gfn.optimize_with_gfn(WATER, method='gxtb')
    assert result['ok'] is False
    assert '$DELFIN_GXTB_BINARY' in result['status'], result['status']
    assert '$DELFIN_XTB_BINARY' not in result['status'], result['status']


if __name__ == '__main__':  # pragma: no cover
    raise SystemExit(pytest.main([__file__, '-q']))
