"""A drag released past the barrier is answered by a band, not only a climb.

After a release the editor climbed from the released structure
(:func:`climb.reach_the_reaction`).  Measured on the Baker-Chan climb bench
(delfin-viewer-bench/climb/DRAGBAND_PREREG.md, GFN2, held-out half): 21 of 60
drags reached a judge-valid saddle that way.  Relaxing the release first and,
when it lands on another bond graph than the grabbed structure, running the
band between the two minima (:func:`push_ts.band_from_push`) brought that to
28 of 60, with the same 5 false accepts.  These tests pin the decision and the
editor's wiring with fakes: no xtb, no ORCA.
"""
from __future__ import annotations

import functools
from pathlib import Path

from delfin.dashboard import editor_saddle_press as P
from delfin.dashboard import push_ts

# H2 + H, and H + H2: the same three atoms, another bond graph.
LEFT = '3\n\nH 0 0 0\nH 0 0 0.74\nH 0 0 3.0\n'
RIGHT = '3\n\nH 0 0 0\nH 0 0 2.26\nH 0 0 3.0\n'
MIDDLE = '3\n\nH 0 0 0\nH 0 0 1.5\nH 0 0 3.0\n'
SADDLE = '3\n\nH 0 0 0\nH 0 0 1.4\nH 0 0 3.0\n'

# One carbon, four different neighbours, and its mirror image: one bond graph.
_CENTRE = [('C', (0, 0, 0)), ('H', (0.63, 0.63, 0.63)),
           ('F', (-0.8, -0.8, 0.8)), ('Cl', (-1.0, 1.0, -1.0)),
           ('Br', (1.1, -1.1, -1.1))]


def _doc(atoms, flip=1):
    return f'{len(atoms)}\n\n' + ''.join(
        f'{s} {flip * x} {y} {z}\n' for s, (x, y, z) in atoms)


R_CENTRE, S_CENTRE = _doc(_CENTRE), _doc(_CENTRE, flip=-1)


def _relax(table, failing=()):
    def relax(xyz, method, **ask):
        assert ask.get('level') == 'vtight'
        if xyz in failing:
            return {'ok': False}
        return {'ok': True, 'xyz': table.get(xyz, xyz)}
    return relax


class _Band:
    """The band's three expensive calls, recorded."""

    def __init__(self, joins='both', ok=True, count=1):
        self.joins, self.ok, self.count = joins, ok, count
        self.saddles, self.checks = [], []

    def to_saddle(self, reactant, product, how, on_frame=None, **ask):
        self.saddles.append((reactant, product))
        if on_frame is not None:
            on_frame([[0.0] * 9, [0.1] * 9], [0.0, 1.0])
        return {'ok': self.ok, 'xyz': SADDLE, 'status': 'The band converged.',
                'imaginary': {'count': self.count, 'modes': [-900.0]}}

    def joins_of(self, saddle, reactant, product, how, **ask):
        self.checks.append((reactant, product))
        return {'ok': True, 'joins': self.joins, 'ends': [reactant, product]}


def _band(fake, relax):
    return functools.partial(P.band_after_release, relax=relax,
                             to_saddle=fake.to_saddle, joins_of=fake.joins_of)


class _Climb:
    def __init__(self):
        self.calls = 0

    def __call__(self):
        self.calls += 1
        return {'ok': True, 'xyz': MIDDLE, 'status': 'The climb reached it.',
                'imaginary': {'count': 1}}


def _ask(state=None, grabbed=LEFT, released=MIDDLE, method='gfn2',
         lands=RIGHT, fake=None, stop=lambda: False, orca='/opt/orca'):
    fake = fake or _Band()
    climb, frames, stages = _Climb(), [], []
    relax = _relax({released: lands})
    got = P.band_or_climb(state or {}, grabbed, released, method,
                          climb=climb, on_path=lambda p, e: frames.append(p),
                          should_stop=stop, on_stage=stages.append,
                          band=_band(fake, relax), orca=lambda: orca)
    return got, climb, fake, frames, stages


def test_the_landing_is_read_against_where_the_atom_was_grabbed():
    relax = _relax({MIDDLE: RIGHT})
    got = P.release_landing(LEFT, MIDDLE, 'gfn2', relax=relax)
    assert got['ok'] and got['differs'] == 'bonds'
    assert got['start'] == LEFT and got['landing'] == RIGHT
    back = P.release_landing(LEFT, MIDDLE, 'gfn2',
                             relax=_relax({MIDDLE: LEFT}))
    assert back['ok'] and back['differs'] is None
    # The grabbed structure is minimised too: the hand may have held it off
    # its minimum, and what counts is which minimum it was.
    held_off = '3\n\nH 0 0 0\nH 0 0 1.2\nH 0 0 3.0\n'
    same = P.release_landing(held_off, MIDDLE, 'gfn2',
                             relax=_relax({held_off: LEFT, MIDDLE: LEFT}))
    assert same['ok'] and same['differs'] is None and same['start'] == LEFT
    failed = P.release_landing(LEFT, MIDDLE, 'gfn2',
                               relax=_relax({}, failing=(MIDDLE,)))
    assert not failed['ok'] and failed['differs'] is None


def test_a_turned_centre_counts_only_when_stereo_is_asked():
    relax = _relax({})
    assert P.release_landing(R_CENTRE, S_CENTRE, 'gfn2', relax=relax,
                             stereo=True)['differs'] == 'stereo'
    assert P.release_landing(R_CENTRE, S_CENTRE, 'gfn2', relax=relax,
                             stereo=False)['differs'] is None
    # Chosen on the bench's dev half: no release there differed in stereo
    # alone, and a tie keeps the bond graph.
    assert P.RELEASE_BAND_STEREO is False


def test_a_release_past_the_barrier_is_answered_by_the_band():
    got, climb, fake, frames, stages = _ask()
    assert got['ok'] and got['route'] == 'band' and got['xyz'] == SADDLE
    assert climb.calls == 0, 'the band answered; the climb must not run too'
    # From the grabbed minimum to the released minimum, checked between them.
    assert fake.saddles == [(LEFT, RIGHT)] and fake.checks == [(LEFT, RIGHT)]
    assert frames and frames[0] == [[0.0] * 9, [0.1] * 9], 'streamed'
    assert 'relaxes to' in got['status'] and 'A band from where you grabbed' \
        in got['status']
    assert any('Minimising where you let go' in one for one in stages)


def test_a_release_that_falls_back_climbs_as_before():
    got, climb, fake, _frames, _stages = _ask(lands=LEFT)
    assert climb.calls == 1 and fake.saddles == []
    assert got['status'] == 'The climb reached it.'


def test_a_band_that_does_not_join_hands_over_to_the_climb_and_says_so():
    for fake in (_Band(joins='one'), _Band(ok=False), _Band(count=2)):
        got, climb, _fake, frames, _stages = _ask(fake=fake)
        assert climb.calls == 1, 'a band that did not join is not the answer'
        assert got['xyz'] == MIDDLE
        assert 'so the climb answers instead' in got['status']
        assert frames[-1] == [], 'the climb starts its own trajectory afresh'


def test_no_band_beside_another_job_without_orca_or_a_drag():
    for state in ({'band_run': object()}, {'scan_run': 1},
                  {'optimize_run': object()}):
        got, climb, fake, _f, _s = _ask(state=state)
        assert climb.calls == 1 and fake.saddles == []
        assert 'Another job is running' in got['status']
    # The climb asking is itself running: that is not another job.
    got, climb, fake, _f, _s = _ask(state={'climb_run': object()})
    assert fake.saddles and climb.calls == 0
    for ask in ({'grabbed': None}, {'orca': None}, {'method': 'PBE0'}):
        got, climb, fake, _f, _s = _ask(**ask)
        assert climb.calls == 1 and fake.saddles == [], ask


def test_a_stop_during_the_band_ends_the_press():
    got, climb, fake, _f, _s = _ask(stop=lambda: True)
    assert climb.calls == 0 and not got['ok'] and not got.get('xyz')
    assert fake.saddles == [], 'stopped before the band started'


def test_the_band_onto_the_start_still_refuses_by_default():
    fake = _Band()
    got = push_ts.band_from_push(LEFT, MIDDLE, relax=_relax({MIDDLE: LEFT}),
                                 to_saddle=fake.to_saddle,
                                 joins_of=fake.joins_of)
    assert not got['ok'] and fake.saddles == []
    # A turned centre runs only when the caller says that is a difference.
    ran = push_ts.band_from_push(
        R_CENTRE, S_CENTRE, relax=_relax({}), to_saddle=fake.to_saddle,
        joins_of=fake.joins_of, same=lambda one, other: one == other)
    assert ran['ok'] and fake.saddles == [(R_CENTRE, S_CENTRE)]


def test_the_editor_release_asks_band_or_climb_with_its_own_stop_and_stream():
    from delfin.dashboard import structure_editor

    source = Path(structure_editor.__file__).read_text(encoding='utf-8')
    climbing = source.split('def _climb_now():', 1)[1].split(
        '\n    def on_submit_', 1)[0]
    asked = climbing.split('_press.band_or_climb(', 1)[1].split(
        'fallback_timeout=None))', 1)[0]
    assert 'state, aimed_from, xyz, method' in asked
    assert 'on_path=_walked' in asked and 'should_stop=_stopped' in asked
    assert 'on_stage=_route' in asked
    assert 'climb=lambda: _climb.reach_the_reaction(' in asked
    # One run, one Undo step: the history entry is taken once, before it.
    assert climbing.index("_remember('the climb to a transition state')") < \
        climbing.index('_press.band_or_climb(')
