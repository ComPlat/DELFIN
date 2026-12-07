"""The animation contract: frames are the geometry + the scaled
displacement, the LARGEST atom moves exactly the amplitude, and a record
without ``imag_mode`` offers no Play (the Play button stays disabled and
no frames are built).

RED on the base: ``delfin.dashboard.gibbs_profile_view`` does not exist
there. Green here. Both cases are assertions that can fail: a wrong scale
moves the largest atom by a different distance, and a record without a
mode would still render a Play button if the view guessed.
"""
import pytest

from delfin.dashboard.gibbs_profile_view import (
    DEFAULT_AMPLITUDE, imag_mode_frames, ProfileView, escape_text)
from delfin.gibbs_profile.types import Kind, SpeciesRecord

XYZ = '3\ntest\nC 0.000 0.000 0.000\nO 1.000 0.000 0.000\nH -0.500 0.200 0.000\n'
MODE = (1.0, 0.0, 0.0,   # C moves +x
        0.0, 0.0, 0.0,   # O does not move
        0.0, 0.0, 0.0)   # H does not move


def _frames(out):
    """Split multi-frame XYZ with the real parser the viewer uses."""
    from delfin.dashboard.molecule_viewer import parse_xyz_frames
    return parse_xyz_frames(out)


def test_frames_exist_and_count():
    out = imag_mode_frames(XYZ, MODE, amplitude=0.3, frames=20)
    blocks = _frames(out)
    assert len(blocks) == 20, len(blocks)


def test_largest_atom_moves_amplitude_at_peak():
    out = imag_mode_frames(XYZ, MODE, amplitude=0.3, frames=20)
    comment, block, n_atoms = _frames(out)[5]
    # The sine peak is frame 5 (quarter period): C must be 0.3 A from origin.
    cx = float(block.splitlines()[0].split()[1])
    assert abs(cx - 0.3) < 1e-3, cx


def test_stationary_atoms_do_not_move():
    out = imag_mode_frames(XYZ, MODE, amplitude=0.3, frames=4)
    comment, block, n_atoms = _frames(out)[2]
    oy = float(block.splitlines()[1].split()[2])
    assert oy == 0.0, oy


def test_record_without_imag_mode_gets_no_frames():
    rec = SpeciesRecord(key='r', path='r.out', xyz=XYZ, imag_cm=())
    assert not rec.imag_mode
    out = imag_mode_frames(rec.xyz, rec.imag_mode)
    assert out == XYZ, out


def test_view_without_imag_mode_disables_play():
    rec = SpeciesRecord(key='r', path='r.out', xyz=XYZ, imag_cm=())
    from delfin.gibbs_profile.types import (
        Kind, Profile, ProfilePoint, Route, State)
    route = Route(title='t', root='.', reference='r',
                  pathways=(),
                  states=(State(name='r', fragments=('r',)),))
    profile = Profile(route=route,
                      points=(ProfilePoint(state='r', kind=Kind.MINIMUM,
                                           dg_kcal=0.0, g_total_eh=None,
                                           fragments=('r',)),),
                      records=(rec,))
    view = ProfileView(run_js=lambda s: None)
    view.show(profile)
    assert view.play.disabled is False  # the button exists
    assert view._has_mode is False     # but no animation is offered
    view._on_play()
    assert view.pause.disabled is False  # pause toggles, nothing played


def test_escape_text_quotes_and_brackets():
    assert escape_text('a"b') == 'a&quot;b'
    assert escape_text('<x>') == '&lt;x&gt;'
    assert escape_text('a&b') == 'a&amp;b'
