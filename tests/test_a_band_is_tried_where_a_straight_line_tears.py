"""A band is run even when the straight line between its ends tears.

ORCA starts a band from the image-dependent pair potential, not from a
straight line, and the straight-line test refused 9 of 22 Baker-Chan
reactions under GFN2 -- every hydrogen transfer and elimination among them.
The 5 of those tried without the refusal each reached the saddle an
independent judge accepted (one imaginary mode, both sides minimising to the
two ends).  The test now names the likely cause after a band fails.
"""

from __future__ import annotations

from delfin.dashboard import saddle

_FROM = """3
HF beside F
F 0.000 0.000 0.000
F 0.000 4.000 0.000
H 0.930 0.000 0.000
"""
_TO = """3
F beside HF
F 0.000 0.000 0.000
F 0.000 4.000 0.000
H 0.930 4.000 0.000
"""


def test_a_torn_straight_line_does_not_stop_the_band_before_it_starts(
        monkeypatch):
    assert saddle.path_comes_apart(_FROM, _TO)
    asked = []
    monkeypatch.setattr(saddle, 'find_orca', lambda: asked.append(1))
    monkeypatch.setattr('delfin.dashboard.surff.find_orca7', lambda: None)
    got = saddle.neb_to_saddle(_FROM, _TO, 'gfn2', charge=-1)
    assert asked, 'the band was refused before ORCA was looked for'
    assert 'comes apart' not in str(got.get('status'))
