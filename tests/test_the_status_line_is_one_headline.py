"""The status line under the viewer: one headline, the rest folded away.

Measured on the real editor driven headless with xtb (GFN2): a climb from a
dragged HCN wrote six lines and 937 characters, a two-ended saddle search on a
Diels-Alder pair seven lines and 1282, and drawn on a 600 px viewer that was up
to 344 of its 560 px.  Drawn now as a headline with the verdict and its numbers
and a closed details section holding every original line.

The lines below are what those runs wrote, kept verbatim, so the headlines are
pinned against the producers' real wording.
"""

from __future__ import annotations

import html
import re

from delfin.dashboard import editor_text as text
from delfin.dashboard import saddle

_REAL = {
    "what_slope#0": [
        "It is not standing still: the gradient is 6.3e-03 Hartree per Bohr per coordinate, against the 1e-04 an optimiser converges on. A Hessian here describes a point on a slope, so this structure is neither a minimum nor a saddle -- relax it first, and ask again about what it settles on.",
        "Every mode there curves upwards, which is what the surface looks like on the way down into a well -- but which well, and how far, is what Optimise answers.",
        "G -3180.36 · H -3166.90 · T*S 13.45 · ZPE 12.33 kcal/mol at 298.15 K.",
        "GFN2-xTB, 0.0 s, 3 atoms, structure untouched."
    ],
    "optimise_what#1": [
        "The structure as it stands is a minimum, not a transition state: no mode goes the wrong way.",
        "G -3180.24 · H -3166.81 · T*S 13.43 · ZPE 12.63 kcal/mol at 298.15 K.",
        "GFN2-xTB, 0.0 s, 3 atoms, structure untouched."
    ],
    "refusals#0": [
        "A Hessian here is xtb's, so choose GFN-FF, GFN1, GFN2 or g-xTB. Anything with a basis set is a job for the ORCA Builder."
    ],
    "walk_up#0": [
        "It stopped on a point with one mode going the wrong way, but not on the reaction you pointed at: see what its two sides relax to below.",
        "Stepping down both sides of its imaginary mode joins CHN and CHN: from the first to the second it breaks N2-H3 and makes C1-H3.",
        "Neither side is the structure you started from (CHN), so it is the saddle of another reaction.",
        "Tap the atom you are aiming at before you drag another one at it, and the climb can check what it reaches against that contact -- and try two more searches when the first one misses.",
        "Show the mode draws it -- an imaginary mode is the reaction coordinate, so it says which bonds are forming and which are breaking -- and Follow it down says which two structures it joins.",
        "Drag an atom to point it at another one, or set the walk box to \"walks downhill\" to go back down to minima. Undo takes the whole climb back; refine it with OPTTS in the ORCA Builder at a level worth quoting."
    ],
    "walk_up_butane#0": [
        "The climb did not converge: it stopped where it had run out of tries rather than where the structure had stopped moving -- the gradient there is still 1.3e-03 Hartree per Bohr against the 3e-04 it converges on, so nothing there says it is a minimum. Pressing again starts a fresh climb from where it got to, with its tries counted from nought.",
        "Tap the atom you are aiming at before you drag another one at it, and the climb can check what it reaches against that contact -- and try two more searches when the first one misses.",
        "Drag an atom to point it at another one, or set the walk box to \"walks downhill\" to go back down to minima. Undo takes the whole climb back; refine it with OPTTS in the ORCA Builder at a level worth quoting."
    ],
    "climb_btn#0": [
        "The climb reached a transition state in 7 steps (0.6 s): one mode goes the wrong way, at -1426 cm-1. Nothing said which contact you meant, so whether it is the reaction you were after is for you to read off the mode.",
        "Stepping down both sides of its imaginary mode joins CHN and CHN: from the first to the second it breaks C1-H3 and makes N2-H3.",
        "Tap the atom you are aiming at before you drag another one at it, and the climb can check what it reaches against that contact -- and try two more searches when the first one misses.",
        "Show the mode draws it -- an imaginary mode is the reaction coordinate, so it says which bonds are forming and which are breaking -- and Follow it down says which two structures it joins.",
        "Drag an atom to point it at another one, or set the walk box to \"walks downhill\" to go back down to minima. Undo takes the whole climb back; refine it with OPTTS in the ORCA Builder at a level worth quoting."
    ],
    "climb_btn#1": [
        "Followed the mode at -1426 cm-1 down both ways in 0.1 s.",
        "One way it relaxed to a structure 73.2 kcal/mol below the saddle, one piece, without N1-H2 at 1.32 A that the saddle had, 0.58 A RMSD from the saddle.",
        "The other way it relaxed to a structure 53.2 kcal/mol below the saddle, one piece, without C0-H2 at 1.16 A that the saddle had, 0.67 A RMSD from the saddle.",
        "The two ends do not have the same bonds, so this mode goes between two different arrangements. Which of them is which way round is not something the saddle says.",
        "The saddle is still in the box. The box beside the press puts either end on screen and comes back to it."
    ],
    "band_hand#3": [
        "GFN2-xTB walked 26 points in 2.6 s · 8.9 kcal/mol forward, 72.6 back, -63.7 for the reaction · 0.01 A RMSD from what it aimed at",
        "needs ~122 K (-151 C) within an hour · you have 22.3 kcal/mol at 298.15 K",
        "The structure it estimates is a second-order saddle, not a transition state: 2 modes go the wrong way (-150, -75 cm-1). A transition state has exactly 1. A structure that is a maximum in more than one direction is not a point any single step passes through.",
        "The structure it estimates for the transition state is in the box; Undo takes it back.",
        "The climb did not converge: it stopped where it had run out of tries rather than where the structure had stopped moving -- the gradient there is still 5.1e-03 Hartree per Bohr against the 3e-04 it converges on, so nothing there says it is a minimum. Pressing again starts a fresh climb from where it got to, with its tries counted from nought.",
        "Tap the atom you are aiming at before you drag another one at it, and the climb can check what it reaches against that contact -- and try two more searches when the first one misses.",
        "Drag an atom to point it at another one, or set the walk box to \"walks downhill\" to go back down to minima. Undo takes the whole climb back; refine it with OPTTS in the ORCA Builder at a level worth quoting."
    ],
    "band_walk#3": [
        "GFN2-xTB walked 26 points in 2.5 s · 8.9 kcal/mol forward, 72.6 back, -63.7 for the reaction · 0.01 A RMSD from what it aimed at",
        "needs ~122 K (-151 C) within an hour · you have 22.3 kcal/mol at 298.15 K",
        "The structure it estimates is a second-order saddle, not a transition state: 2 modes go the wrong way (-150, -75 cm-1). A transition state has exactly 1. A structure that is a maximum in more than one direction is not a point any single step passes through.",
        "Set the box beside the press to \"through ORCA\" to sharpen it in seconds, or to \"by hand\" to walk onto it yourself -- measured on a sixteen-atom case, 3.6 s for the path and 12 s for the pair.",
        "The structure it estimates for the transition state is in the box; Undo takes it back."
    ],
    "band_orca#3": [
        "GFN2-xTB walked a path in 2.5 s · 8.9 kcal/mol forward, 72.6 back · 0.01 A RMSD from what it aimed at",
        "ORCA walked to a transition state on GFN2-xTB in 29.1 s but did not reach its gradient thresholds in the cycles it had. The structure it stopped at is a first-order saddle; tighten it as a job to converge it fully, or take this estimate. 31.7 s for the pair.",
        "What it reached is a transition state: one mode goes the wrong way, at -65 cm-1, and no others.",
        "It is a soft one: the inputs AutoMeKin ships ask for 200 cm-1 before they will take a saddle at all.",
        "Only one side of its imaginary mode leads to a marked structure: this is a saddle of another step, not the transition state between the marks (checked in 1.2 s).",
        "It is in the box; Undo takes it back.",
        "Show the mode draws it -- an imaginary mode is the reaction coordinate, so it says which bonds are forming and which are breaking -- and Follow it down says which two structures it joins.",
        "Refine it with OPTTS in the ORCA Builder at a level worth quoting."
    ]
}

_HEADLINES = {
    'what_slope#0': 'Not stationary: gradient 6.3e-03 Eh/bohr (threshold 1e-04), '
                    'not classified · GFN2-xTB',
    'optimise_what#1': 'Minimum: no imaginary modes; G -3180.24 kcal/mol at 298.15 K · GFN2-xTB',
    'refusals#0': "A Hessian here is xtb's, so choose GFN-FF, GFN1, GFN2 or g-xTB.",
    'walk_up#0': 'First-order saddle, not the targeted reaction: breaks N2-H3, makes C1-H3',
    'climb_btn#0': 'Transition state, -1426 cm-1: breaks C1-H3, makes N2-H3 (7 steps, 0.6 s)',
    'climb_btn#1': 'Mode -1426 cm-1 followed down: ends 73.2 and 53.2 kcal/mol below it; '
                   'different bonds',
}

_NUM = re.compile(r'[-+]?\d+(?:\.\d+)?(?:e[-+]?\d+)?')


def _plain(value):
    return html.unescape(re.sub('<[^>]+>', ' ', value))


def test_each_real_message_gets_its_headline():
    for key, want in _HEADLINES.items():
        assert text.compose(_REAL[key])[0] == want, key


def test_a_headline_is_short_and_invents_no_number():
    for key, lines in _REAL.items():
        head, _details = text.compose(lines)
        assert len(head) <= text.HEADLINE_TARGET, (key, head)
        said = {n.lstrip('+-') for n in _NUM.findall('\n'.join(lines))}
        for number in _NUM.findall(head):
            assert number.lstrip('+-') in said, (key, number, head)


def test_nothing_the_lines_said_is_lost_from_the_page():
    for key, lines in _REAL.items():
        drawn = text.render(lines)
        for number in _NUM.findall('\n'.join(lines)):
            assert number in _plain(drawn), (key, number)
        # Every line, whole -- in the details, or (where a long first line was
        # cut into a headline) as the headline followed by the rest of it.
        head, details = text.compose(lines)
        joined = ' '.join([head, *details])
        for line in lines:
            assert line in joined, (key, line)


def test_an_uncertain_result_says_so_in_the_headline():
    assert 'not converged' in text.compose(_REAL['walk_up_butane#0'])[0]
    assert 'not converged' in text.compose(_REAL['band_hand#3'])[0]
    assert 'second-order saddle' in text.compose(_REAL['band_walk#3'])[0]
    orca = text.compose(_REAL['band_orca#3'])[0]
    for word in ('soft', 'other reaction', 'ORCA not converged'):
        assert word in orca, orca


def test_the_details_are_closed_and_take_the_mouse_back():
    drawn = text.render(_REAL['climb_btn#0'])
    assert '<details' in drawn and ' open' not in drawn
    assert 'pointer-events: auto' in drawn
    assert 'max-height' in drawn and 'overflow-y: auto' in drawn
    # No newline between the tags: the box is pre-wrap and would draw it.
    assert '\n' not in drawn


def test_a_short_line_is_the_whole_message():
    assert text.compose(['Beginning marked (16 atoms).']) == (
        'Beginning marked (16 atoms).', [])
    assert '<details' not in text.render(['Optimised with UFF.'])


def test_a_long_unknown_message_falls_back_to_a_prefix_of_itself():
    line = 'The climb did something new: ' + 'x' * 150 + '. A second sentence.'
    head, details = text.compose([line, 'more'])
    assert line.startswith(head) and len(head) <= text.HEADLINE_TARGET
    assert details[-1] == 'more'


def test_a_fault_goes_on_the_end_of_the_headline():
    drawn = text.render(['g-xTB follows the drag, 15 steps, 973 ms'],
                        fault='setPositions did not draw')
    assert drawn.count('<br>') == 0
    assert '973 ms setPositions did not draw' in _plain(drawn)


def test_nothing_to_say_draws_nothing_and_a_spinner_alone_is_drawn():
    assert text.render([]) == ''
    assert 'delfin-busy' in text.render([], "<span class='delfin-busy'></span>")


def test_the_producers_wording_still_matches():
    """Pinned against the function that writes the verdict, not a copy of it."""
    ts = saddle.verdict({'count': 1, 'modes': [-394.0], 'real': [50.0]}, 'What it reached')
    assert text.compose(ts['lines'])[0].startswith('Transition state, -394 cm-1')
    soft = saddle.verdict({'count': 1, 'modes': [-120.0], 'real': [50.0]}, 'What it reached')
    assert '(soft)' in text.compose(soft['lines'])[0]
    second = saddle.verdict({'count': 2, 'modes': [-150.0, -75.0], 'real': []}, 'It')
    assert text.compose(second['lines'])[0].startswith('Second-order saddle, not a TS: 2')
    minimum = saddle.verdict({'count': 0, 'modes': [], 'real': [50.0]}, 'It')
    assert text.compose(minimum['lines'])[0].startswith('Minimum')
