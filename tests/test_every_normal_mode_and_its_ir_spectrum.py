"""Every normal mode of a Hessian, its picture and the IR spectrum.

"What is it?" pays for an xtb Hessian; xtb writes every vibration beside it
(g98.out, vibspectrum), and the editor read only the count of imaginary modes.
These pin the rest: the reading, the spectrum and what it says about itself,
and the panel that offers it only while it is about the structure in the box
and never writes to that box.

Measured against an independent reading of the same files and against ORCA's
numerical frequencies on the same Hamiltonian before this was wired in: the
frequencies agree to 0.005 and 0.8 cm-1 on five minima and a transition state.
"""
from __future__ import annotations

import json
import math

import pytest
from editor_source import EDITOR_SOURCE

from delfin.dashboard import gfn_thermo
from delfin.dashboard import normal_modes as nm

#: The vibration part of a g98.out xtb 6.7.1 wrote for water (GFN2, --hess),
#: with a second block appended by hand to exercise the multi-block reading.
_G98 = """                         Standard orientation:
 --------------------------------------------------------------------
  Center     Atomic     Atomic              Coordinates (Angstroms)
  Number     Number      Type              X           Y           Z
 --------------------------------------------------------------------
    1          8             0        0.000000    0.000000    0.105421
    2          1             0        0.000002    0.772495   -0.463262
    3          1             0       -0.000006   -0.772497   -0.463259
 --------------------------------------------------------------------
     1 basis functions        1 primitive gaussians

 Harmonic frequencies (cm**-1), IR intensities (km*mol⁻¹),
 Raman scattering activities (A**4/amu), Raman depolarization ratios,
 reduced masses (AMU), force constants (mDyne/A) and normal coordinates:
                      1                      2
                        a                      a
 Frequencies --  -312.5000              1539.0953
 Red. masses --     2.1462                 2.1462
 Frc consts  --     0.0000                 0.0000
 IR Inten    --    40.0000               133.2644
 Raman Activ --     0.0000                 0.0000
 Depolar     --     0.0000                 0.0000
 Atom AN      X      Y      Z        X      Y      Z
   1   8     0.00   0.00   0.10     0.00   0.00   0.28
   2   1    -0.00  -0.30  -0.20    -0.00  -0.40  -0.55
   3   1     0.00   0.30  -0.20     0.00   0.40  -0.55
                      3
                        a
 Frequencies --  3650.6914
 Red. masses --     2.1404
 Frc consts  --     0.0000
 IR Inten    --    16.6772
 Raman Activ --     0.0000
 Depolar     --     0.0000
 Atom AN      X      Y      Z
   1   8    -0.00  -0.27   0.00
   2   1     0.00   0.55  -0.40
   3   1     0.00   0.55   0.40
"""

_VIB = """$vibrational spectrum
#  mode     symmetry     wave number   IR intensity    selection rules
#                         cm**(-1)      (km*mol⁻¹)        IR
     1                      -0.00         0.00000          -
     2                       0.00         0.00000          -
     3        a          -312.50        40.00000         YES
     4        a           1539.10       133.26444         YES
     5        a           3650.69        16.67722         YES
$end
"""

_WATER = ("3\nwater\nO 0.000000 0.000000 0.105421\n"
          "H 0.000002 0.772495 -0.463262\nH -0.000006 -0.772497 -0.463259\n")


def _vib():
    return nm.read_g98(_G98)


def test_g98_is_read_whole_across_blocks():
    got = _vib()
    assert got['cm'] == [-312.5, 1539.0953, 3650.6914]
    assert got['ir'] == [40.0, 133.2644, 16.6772]
    assert got['numbers'] == [8, 1, 1]
    assert len(got['ways']) == 3 and all(len(w) == 3 for w in got['ways'])
    assert got['ways'][1][1] == [-0.0, -0.4, -0.55]
    assert got['ways'][2][0] == [-0.0, -0.27, 0.0]
    assert got['angstrom'][1] == [0.000002, 0.772495, -0.463262]


def test_vibspectrum_keeps_every_row_and_the_folder_drops_the_zeros(tmp_path):
    told = nm.read_vibspectrum(_VIB)
    assert told['cm'][:2] == [-0.0, 0.0] and told['ir'][3] == 133.26444
    (tmp_path / 'vibspectrum').write_text(_VIB)
    got = nm.read_folder(tmp_path)
    assert got['source'] == 'vibspectrum' and got['ways'] is None
    assert got['cm'] == [-312.5, 1539.1, 3650.69]
    (tmp_path / 'g98.out').write_text(_G98)
    assert nm.read_folder(tmp_path)['source'] == 'g98.out'
    assert nm.read_folder(tmp_path / 'nowhere') is None


def test_the_hessian_run_hands_its_modes_on_with_the_thermochemistry(tmp_path):
    (tmp_path / 'g98.out').write_text(_G98)
    out = ':: TOTAL FREE ENERGY        -5.000000000000 Eh   ::'
    _free, thermo, _wrong = gfn_thermo.read_thermo(out, 298.15, tmp_path)
    assert thermo['vibrations']['cm'][1] == 1539.0953
    _free, thermo, _wrong = gfn_thermo.read_thermo(out, 298.15)
    assert 'vibrations' not in thermo
    gfn_source = open(gfn_thermo.__file__.replace('gfn_thermo', 'gfn_optimize'),
                      encoding='utf-8').read()
    assert '_thermo.read_thermo(output, thermo_kelvin, folder)' in gfn_source


def test_an_imaginary_mode_is_written_negative_and_named():
    options = nm.mode_options(_vib())
    assert options[0] == ('1: -312.5 cm-1 imaginary', 0)
    assert options[1] == ('2: 1539.1 cm-1, 133.3 km/mol', 1)
    assert nm.imaginary(_vib()['cm']) == [0]


def test_the_line_shape_keeps_each_band_s_area_and_leaves_imaginary_out():
    grid = [k * 0.5 for k in range(0, 16001)]
    curve = nm.broadened([-312.5, 1539.0, 3650.0], [40.0, 100.0, 20.0], grid,
                         fwhm=20.0)
    area = sum(curve) * 0.5
    # Lorentzian tails beyond the grid hold a few percent; the imaginary
    # mode's 40 km/mol is not in it at all.
    assert 115.0 < area < 120.0
    peak = nm.broadened([1539.0], [100.0], [1539.0], fwhm=20.0)[0]
    assert peak == pytest.approx(100.0 / (math.pi * 10.0))


def test_the_spectrum_draws_real_sticks_only_and_marks_the_chosen_one():
    svg = nm.spectrum_svg(_vib(), chosen=1)
    assert svg.startswith('<svg') and svg.endswith('</svg>')
    assert svg.count('stroke="#d62728"') == 1          # the chosen stick
    assert svg.count('stroke-width="1.2"/>') == 1 + 1  # curve + one other stick
    assert 'wavenumber / cm-1 (harmonic, unscaled)' in svg
    # Nothing to scale against: positions only, no division by nought.
    flat = dict(_vib(), ir=[0.0, 0.0, 0.0])
    assert '<polyline' not in nm.spectrum_svg(flat, chosen=1)


def test_the_caption_says_what_the_picture_is():
    said = nm.caption(_vib(), 'GFN2-xTB', 'water (ALPB)')
    for words in ('GFN2-xTB', 'water (ALPB) as implicit solvent', 'harmonic',
                  'unscaled', 'cm-1', 'km/mol', 'FWHM 20 cm-1',
                  '1 imaginary mode(s) (-312.5 cm-1', 'not in the spectrum',
                  'No temperature enters'):
        assert words in said, words
    assert 'in the gas phase' in nm.caption(_vib(), 'GFN2-xTB', '')
    assert 'no IR intensity' in nm.caption(dict(_vib(), ir=[0, 0, 0]))


# ---------------------------------------------------------------------------
# The panel
# ---------------------------------------------------------------------------


class _Channel:
    value = ''


def _panel(box):
    pytest.importorskip('ipywidgets')
    from delfin.dashboard import editor_modes
    panel = editor_modes.ModesPanel()
    state, said, runs = {}, [], [0]
    channel = _Channel()

    def claim():
        if state.get('mode_showing'):
            stop(quietly=True)
        runs[0] += 1
        return runs[0]

    def stop(quietly=False):
        state.pop('mode_showing', None)
        panel.stopped()

    panel.wire(state=state, xyz=lambda: box[0],
               say=lambda *lines, **k: said.append(lines),
               schedule=lambda f, *a, **k: f(*a, **k),
               settings=lambda: ('gfn2', 0, 0, None), claim=claim,
               payload=lambda run, **f: json.dumps(dict(f, run=run)),
               current=lambda run: run == runs[0], channel=channel, stop=stop,
               start=lambda: None)
    return panel, state, said, channel


def test_the_panel_is_there_only_after_a_hessian_and_only_for_its_structure():
    box = [_WATER]
    panel, _state, _said, _channel = _panel(box)
    assert panel.panel.layout.display == 'none'
    assert panel.offer(_WATER, {'thermo': {}}) == []
    assert panel.panel.layout.display == 'none'
    lines = panel.offer(_WATER, {'thermo': {'vibrations': _vib()},
                                 'hamiltonian': 'GFN2-xTB'})
    assert lines and 'All 3 normal modes' in lines[0]
    assert panel.panel.layout.display == ''
    assert panel.dd.value == 0, 'opens on the imaginary mode'
    assert 'GFN2-xTB' in panel.caption.value
    box[0] = _WATER.replace('0.772495', '0.792495')     # an edit
    panel.refresh()
    assert panel.panel.layout.display == 'none'
    box[0] = _WATER                                      # Undo
    panel.refresh()
    assert panel.panel.layout.display == ''


def test_animating_is_a_picture_and_never_the_structure():
    box = [_WATER]
    panel, state, said, channel = _panel(box)
    panel.offer(_WATER, {'thermo': {'vibrations': _vib()},
                         'hamiltonian': 'GFN2-xTB'})
    panel.dd.value = 1
    panel.press()
    sent = json.loads(channel.value)
    assert box[0] == _WATER
    assert sent['loop'] == 1 and sent['final'] == 1
    rows = [float(v) for line in _WATER.splitlines()[2:]
            for v in line.split()[1:4]]
    assert sent['home'] == pytest.approx(rows, abs=1e-4)
    assert sent['frames'][0] == pytest.approx(rows, abs=1e-4)
    assert state['mode_showing'] == sent['run'] and panel.play.description == 'Stop'
    assert '1539.1 cm-1' in said[-1][0] and 'A picture only' in said[-1][1]
    panel.dd.value = 2                     # another mode while it runs
    again = json.loads(channel.value)
    assert again['run'] == sent['run'] + 1 and panel.play.description == 'Stop'
    panel.press()                          # Stop
    assert panel.play.description == 'Animate' and 'mode_showing' not in state
    assert box[0] == _WATER


def test_a_shape_in_another_frame_is_refused_not_drawn():
    from delfin.dashboard import editor_modes
    _symbols, rows = editor_modes.symbols_and_coordinates(_WATER)
    assert editor_modes.mode_shape(_vib(), 1, rows) is not None
    turned = [[r[1], r[0], r[2]] for r in rows]
    assert editor_modes.mode_shape(_vib(), 1, turned) is None
    assert editor_modes.mode_shape(dict(_vib(), ways=None), 1, rows) is None


def test_the_editor_wires_it_in_a_few_lines():
    src = EDITOR_SOURCE
    assert 'submit_modes = _modes.ModesPanel()' in src
    assert 'submit_map.panel, submit_modes.panel,' in src
    shape = src[src.index('    def on_submit_shape('):]
    shape = shape[:shape.index('\n    def ')]
    assert 'lines.extend(submit_modes.offer(xyz, found))' in shape
    stop = src[src.index('    def _stop_the_mode('):]
    stop = stop[:stop.index('\n    def ')]
    assert 'submit_modes.stopped()' in stop
    saddle = src[src.index('    def _refresh_saddle_controls('):]
    saddle = saddle[:saddle.index('\n    def ')]
    assert 'submit_modes.refresh()' in saddle
    assert src.count('submit_modes.') <= 8


@pytest.mark.slow
@pytest.mark.usefixtures('real_xtb')
def test_a_real_hessian_lists_every_mode_with_its_intensity():
    from delfin.dashboard import gfn_optimize as gfn
    got = gfn.optimize_with_gfn(_WATER, 'gfn2', charge=0, uhf=0,
                                optimise=False, free_energy=True,
                                thermo_kelvin=298.15)
    assert got['ok'], got['status']
    vib = got['thermo']['vibrations']
    assert len(vib['cm']) == 3 and all(c > 1000 for c in vib['cm'])
    assert all(i > 0 for i in vib['ir'])
