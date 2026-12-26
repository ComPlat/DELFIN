"""The parts of the editor's saddle presses that need no widget.

The presses live in :func:`structure_editor.build`, a closure at its size
ceiling, so what they compute and what they say is kept here and handed
explicit values: the band's frame stream, the band's closing lines, a band run
from where a push landed (:func:`push_ts.band_from_push`), the product that
landing is, and the free-energy barrier of a saddle that has been checked to
join its two marks.

Each piece answers one question a press used to answer inline, and each is
tested without xtb or ORCA by handing it fakes for the expensive calls.
"""
from __future__ import annotations

import json
import math
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

from . import gfn_optimize as _gfn
from . import point_group as _pg
from . import push_ts as _push_ts
from . import saddle as _saddle
from . import saddle_joins as _joins
from . import thermal as _thermal

#: Radians within which every atom of a structure is taken to lie on one line:
#: xtb's thermochemistry treats a linear molecule with one rotation fewer, and
#: its free energy for one is off by 3-4 kcal/mol (see
#: :func:`thermal.free_energy_sentence`).
LINEAR_WITHIN = 1e-3


def _given(ask: Dict[str, Any], **more: Any) -> Dict[str, Any]:
    """*ask* with those of *more* that are set: a callee that takes no stop
    or no solvation model is not handed one it was never asked for."""
    return dict(ask, **{key: value for key, value in more.items()
                        if value is not None})


def frame_watch(state: Dict[str, Any], run_key: str, schedule: Callable,
                frame_box: Any, say: Callable, label: Callable[[int], str]):
    """A watcher that plays every accepted frame down the frame channel.

    Down the channel and not into the coordinate box: a write to the box
    rebuilds the viewer, and a band is a hundred and seventy frames.  Frames
    of a run the page has been told to forget (``state['gfn_run']`` moved
    on) are dropped.  *label* turns the number of frames so far into the
    status line.
    """
    sent = [0]

    def watch(walked, _energies=None):
        if state.get('gfn_run') != state.get(run_key):
            return
        for n in range(sent[0], len(walked)):
            text = json.dumps({'run': state.get(run_key), 'from': n,
                               'follow': 1,
                               'frames': [[round(float(v), 4)
                                           for v in walked[n]]]})
            schedule(lambda text=text: setattr(frame_box, 'value', text))
        sent[0] = len(walked)
        schedule(say, label(len(walked)), spinner=True)
    return watch


def band_outcome(found: Dict[str, Any], joins: Any, before: Sequence[str] = (),
                 after: Sequence[str] = ()) -> Tuple[List[str], Any]:
    """The band press's closing lines, and what goes into the box.

    Returns ``(lines, kept)`` where *kept* is None or ``(rows, comment)``
    for :func:`structure_editor.xyz_document`.  *before* opens the lines (a
    push's landing), *after* follows the joins check (the free-energy line).
    A band that did not finish still hands back where it got to, named as
    that.
    """
    lines = list(before)
    text = found.get('xyz') or ''
    rows = [line for line in text.splitlines()[2:] if line.strip()]
    if not found.get('ok'):
        lines.append(str(found.get('status') or 'The band did not run.'))
        return lines, ((rows, 'Where the band got to') if rows else None)
    said = _saddle.verdict(found.get('imaginary'), 'What it reached')
    lines.append(str(found.get('status') or ''))
    if found.get('reaction') is not None:
        lines[-1] += (f' The two ends are {found["reaction"]:+.1f} kcal/mol '
                      'apart along it.')
    lines.extend(said['lines'])
    lines.extend(_joins.lines_for(joins, said['first_order']))
    lines.extend(after)
    if not rows:
        return lines, None
    lines.append('It is in the box; Undo takes it back.')
    if said['first_order']:
        lines.append('Refine it with OPTTS in the ORCA Builder at a level '
                     'worth quoting.')
    return lines, (rows, f'From a band, optimised to {said["name"]}')


def _symbols(xyz: str) -> List[str]:
    return [line.split()[0] for line in _gfn.atom_lines(xyz or '')]


def _hill(symbols: Sequence[str]) -> str:
    counts: Dict[str, int] = {}
    for one in symbols:
        counts[one] = counts.get(one, 0) + 1
    order = ([one for one in ('C', 'H') if one in counts]
             + sorted(one for one in counts if one not in ('C', 'H')))
    return ''.join(one + (str(counts[one]) if counts[one] > 1 else '')
                   for one in order)


def pieces(xyz: str) -> str:
    """The molecules a structure holds, by formula: ``C2H4 + C4H6``.

    One formula per connected piece of the bond graph, so two molecules
    joined by a reaction read as one formula and two left apart as two --
    which is what tells a landing that made a bond from one that did not.
    """
    symbols = _symbols(xyz)
    parent = list(range(len(symbols)))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    for i, j in _gfn.bond_graph(xyz):
        parent[root(i)] = root(j)
    groups: Dict[int, List[str]] = {}
    for n, one in enumerate(symbols):
        groups.setdefault(root(n), []).append(one)
    # The largest piece first, so a reaction reads the way a chemist writes it.
    named = sorted(groups.values(), key=lambda group: (-len(group), _hill(group)))
    return ' + '.join(_hill(group) for group in named)


def crossed_push(start: str, last: str, legs: Sequence[Dict[str, Any]]):
    """What a push scan left, when it crossed: a bond changed on the way.

    ``{'ends': (start, last), 'pairs': [((i, j), 'together'|'apart')]}``
    with the distance legs it pushed, or None when no bond formed or broke
    between the start and the last point (a deformation, not a reaction,
    with no product to run a band to).
    """
    if not start or not last:
        return None
    if _gfn.bond_graph(start) == _gfn.bond_graph(last):
        return None
    pairs = []
    for leg in legs or ():
        atoms = [int(i) for i in (leg.get('atoms') or ())]
        if leg.get('kind') == 'distance' and len(atoms) == 2:
            way = ('together' if float(leg['to']) < float(leg['from'])
                   else 'apart')
            pairs.append((tuple(sorted(atoms)), way))
    return {'ends': (start, last), 'pairs': pairs}


def note_push(state: Dict[str, Any], start: str, last: str,
              legs: Any) -> None:
    """Keep a finished scan's push under ``'scan_push'`` when it crossed.

    *legs* are the pushed legs, falsy for a scan that did not push.  A crossing also puts the
    saddle press on the band from where the push landed, through the wish
    the press's box keeps (``'saddle_way_wish'``).
    """
    state['scan_push'] = crossed_push(start, last, legs) if legs else None
    if state['scan_push']:
        state['saddle_way_wish'] = 'pushband'


def pushed_to(state: Dict[str, Any], ends: Any) -> bool:
    """Whether *ends* are the two ends of a push that crossed."""
    return bool(ends) and (state.get('scan_push') or {}).get('ends') == ends


def landing_lines(start: str, product: Optional[str],
                  pushed: Optional[Dict[str, Any]]) -> List[str]:
    """Which product the push landed on, and whether it is the one pushed for.

    Measured on the Baker-Chan set, a push of one bond lands on another
    product than intended in about half of the failures; the band then
    finds the saddle to *that* product, so it is said before anything else.
    """
    if not product:
        return []
    symbols = _symbols(start)
    before, after = _gfn.bond_graph(start), _gfn.bond_graph(product)
    change = _gfn.graph_changed(before, after, symbols)
    lines = [f'The push landed on {pieces(product)} (it started as '
             f'{pieces(start)}), minimised: '
             + (f'it {change}.' if change else
                'no bond differs from the start, so the landing fell back '
                'to where the push began.')]
    missed, met = [], []
    for pair, way in (pushed or {}).get('pairs') or ():
        name = _gfn.pair_named(pair, symbols)
        bonded = tuple(sorted(pair)) in after
        ((met if bonded == (way == 'together') else missed)
         .append(f'{name} ({"formed" if way == "together" else "broken"})'))
    if missed:
        # A landing that fell back runs no band (push_ts.band_from_push).
        lines.append('Not the product that was pushed for: '
                     + ', '.join(missed) + ' did not happen there.'
                     + (' The band runs to the product the push reached.'
                        if change else ''))
    elif met:
        lines.append('Every pushed pair ended the way it was pushed: '
                     + ', '.join(met) + '.')
    return lines


def band_after_push(start: str, landing: str, method: str, *,
                    charge: int = 0, uhf: int = 0,
                    solvent: Optional[str] = None,
                    on_frame: Optional[Callable] = None,
                    should_stop: Optional[Callable[[], bool]] = None,
                    on_stage: Optional[Callable[[str], None]] = None,
                    run: Optional[Callable[..., Dict[str, Any]]] = None,
                    to_saddle: Optional[Callable[..., Dict[str, Any]]] = None,
                    joins_of: Optional[Callable[..., Dict[str, Any]]] = None,
                    relax: Optional[Callable[..., Dict[str, Any]]] = None,
                    solvation_model: Optional[str] = None):
    """:func:`push_ts.band_from_push` on a push the editor already walked.

    Nothing is pushed again: the landing is minimised, the band runs from
    the start to that minimum (streamed through *on_frame*, stopped by
    *should_stop*), and the saddle is checked against the start and the
    minimised landing.  Returns ``(found, joins, product)``: *found* in
    :func:`saddle.neb_to_saddle`'s shape, *joins* the
    :func:`saddle_joins.connects` dict or None, *product* the minimised
    landing or None.  *should_stop* also ends the landing's minimisation and
    the joins check; *solvation_model* goes to the joins check.
    """
    run = run or _push_ts.band_from_push
    to_saddle = to_saddle or _saddle.neb_to_saddle
    joins_of = joins_of or _joins.connects
    seen: Dict[str, Any] = {}

    def climb(reactant, product, how, **ask):
        if on_stage is not None:
            on_stage('Where the push landed is minimised; relaxing a band '
                     'from the start to it.')
        seen['found'] = to_saddle(reactant, product, how, on_frame=on_frame,
                                  timeout=None, should_stop=should_stop,
                                  on_stage=on_stage, **ask)
        return seen['found']

    def check(saddle_xyz, reactant, product, how, **ask):
        seen['joins'] = joins_of(saddle_xyz, reactant, product, how,
                                 **_given(ask, should_stop=should_stop,
                                          solvation_model=solvation_model))
        return seen['joins']

    def minimise(xyz, how, **ask):
        return (relax or _gfn.optimize_with_gfn)(
            xyz, how, **_given(ask, should_stop=should_stop))

    if on_stage is not None:
        on_stage('Minimising where the push landed...')
    got = run(start, landing, method, charge=charge, uhf=uhf,
              solvent=solvent, relax=minimise, to_saddle=climb, joins_of=check)
    found = seen.get('found') or {'ok': False, 'status': got.get('status')}
    return found, seen.get('joins'), got.get('product')


# -- a band from where a drag began --------------------------------------------

#: Whether a release that keeps its bonds but turns a clear centre or double
#: bond (:func:`saddle_joins.stereo`) also runs the band; chosen on the dev
#: half of the climb bench (DRAGBAND_PREREG.md).
RELEASE_BAND_STEREO = False     # dev: no release differed in stereo alone


def release_landing(grabbed: str, released: str, method: str, *,
                    charge: int = 0, uhf: int = 0,
                    solvent: Optional[str] = None,
                    stereo: Optional[bool] = None,
                    relax: Optional[Callable[..., Dict[str, Any]]] = None,
                    should_stop: Optional[Callable[[], bool]] = None,
                    ) -> Dict[str, Any]:
    """Where the structure a drag left relaxes to, against where it began.

    Both are minimised freely (:func:`gfn_optimize.optimize_with_gfn` at
    :data:`gfn_optimize.OPTIMISE_LEVEL`).  Returns ``{'ok', 'start',
    'landing', 'differs'}``: *differs* is ``'bonds'`` when the two minima
    have different bond graphs, ``'stereo'`` when they share them and a clear
    centre or double bond disagrees (only when *stereo*, default
    :data:`RELEASE_BAND_STEREO`), else None -- the release falls back to
    where it began.  Not *ok* when either does not minimise, or when
    *should_stop* (handed to both minimisations) says stop.
    """
    relax = relax or _gfn.optimize_with_gfn
    stereo = RELEASE_BAND_STEREO if stereo is None else stereo
    out: Dict[str, Any] = {'ok': False, 'start': None, 'landing': None,
                           'differs': None}
    for key, xyz in (('start', grabbed), ('landing', released)):
        if should_stop is not None and should_stop():
            return out
        got = relax(xyz, method, charge=charge, uhf=uhf, solvent=solvent,
                    level=_gfn.OPTIMISE_LEVEL,
                    **_given({}, should_stop=should_stop))
        if not got.get('ok') or not got.get('xyz'):
            return out
        out[key] = got['xyz']
    out['ok'] = True
    if _gfn.bond_graph(out['start']) != _gfn.bond_graph(out['landing']):
        out['differs'] = 'bonds'
    elif stereo and not _joins._same_stereo(out['start'], out['landing']):
        out['differs'] = 'stereo'
    return out


def band_after_release(grabbed: str, released: str, method: str, *,
                       charge: int = 0, uhf: int = 0,
                       solvent: Optional[str] = None,
                       stereo: Optional[bool] = None,
                       on_frame: Optional[Callable] = None,
                       should_stop: Optional[Callable[[], bool]] = None,
                       on_stage: Optional[Callable[[str], None]] = None,
                       relax: Optional[Callable[..., Dict[str, Any]]] = None,
                       run: Optional[Callable[..., Dict[str, Any]]] = None,
                       to_saddle: Optional[Callable[..., Dict[str, Any]]] = None,
                       joins_of: Optional[Callable[..., Dict[str, Any]]] = None,
                       ) -> Dict[str, Any]:
    """The band from where a drag began to where its release relaxes.

    :func:`release_landing` first; when the release falls back to where it
    began (or either does not minimise) nothing else runs and *route* is
    ``'climb'``: the climb answers as it did before.  Otherwise
    :func:`push_ts.band_from_push` from the grabbed minimum to the released
    one, through :func:`band_after_push` (streamed, stoppable, the joins
    check, no band onto the start, no second-order point called a saddle).

    Returns ``{'route', 'landed', 'found', 'joins'}``; *route* is
    ``'band'`` when the band joined the two (*found* ok), else
    ``'climb'`` -- a band that did not reach a checked saddle hands the
    release to the climb, *found* kept to be said.
    """
    if on_stage is not None:
        on_stage('Minimising where you let go and where you began...')
    landed = release_landing(grabbed, released, method, charge=charge,
                             uhf=uhf, solvent=solvent, stereo=stereo,
                             relax=relax, should_stop=should_stop)
    out: Dict[str, Any] = {'route': 'climb', 'landed': landed, 'found': None,
                           'joins': None}
    if not landed['ok'] or not landed['differs']:
        return out
    if should_stop is not None and should_stop():
        out['route'] = 'stopped'
        return out
    run = run or _push_ts.band_from_push
    if landed['differs'] == 'stereo':
        def run(start, landing, how, _run=run, **ask):
            return _run(start, landing, how, same=lambda one, other: (
                _gfn.bond_graph(one) == _gfn.bond_graph(other)
                and _joins._same_stereo(one, other)), **ask)
    kept = landed['landing']
    found, joins, _product = band_after_push(
        landed['start'], kept, method, charge=charge, uhf=uhf,
        solvent=solvent, on_frame=on_frame, should_stop=should_stop,
        on_stage=on_stage, run=run, to_saddle=to_saddle, joins_of=joins_of,
        relax=lambda *_a, **_k: {'ok': True, 'xyz': kept})
    out.update(found=found, joins=joins)
    if found.get('ok') and (joins or {}).get('joins') == 'both':
        out['route'] = 'band'
    elif should_stop is not None and should_stop():
        out['route'] = 'stopped'
    return out


def _others_busy(state: Dict[str, Any]) -> bool:
    """:func:`busy` without the climb itself: the climb that asks is running."""
    return (any(state.get(f'{name}_run') for name in PRESS_RUNS + ('path',
                                                                 'scan'))
            or state.get('optimize_run') is not None)


def band_or_climb(state: Dict[str, Any], grabbed: Optional[str],
                  released: str, method: str, *,
                  climb: Callable[[], Dict[str, Any]],
                  charge: int = 0, uhf: int = 0,
                  solvent: Optional[str] = None,
                  on_path: Optional[Callable] = None,
                  should_stop: Optional[Callable[[], bool]] = None,
                  on_stage: Optional[Callable[[str], None]] = None,
                  band: Optional[Callable[..., Dict[str, Any]]] = None,
                  orca: Optional[Callable[[], Any]] = None,
                  ) -> Dict[str, Any]:
    """What a release with Climb to TS answers: a band, or the climb.

    *grabbed* is the structure when the atom was grabbed (None for a press
    on an idle structure, which only climbs).  When the released structure
    minimises to another bond graph than the grabbed one, the band runs
    between the two minima (:func:`band_after_release`), streamed through
    *on_path* and stopped by *should_stop*; a band that joins them is the
    answer, in :func:`climb.reach_the_reaction`'s shape with the landing
    said first.  Anything else -- no drag, the release falls back to where
    it began, another job running, no ORCA, a band that does not join --
    runs *climb* as before, and a band that ran says why it was not kept.

    Measured on the Baker-Chan climb bench (DRAGBAND_PREREG.md): held-out
    drags 21/60 judge-valid by the climb alone, 28/60 with the band first,
    false accepts 5 and 5; a band costs 100-220 s on one ORCA process.
    """
    band = band or band_after_release
    orca = orca or _saddle.find_orca
    said = []
    if (grabbed and method.lower() in _saddle.SADDLE_METHODS
            and not _others_busy(state) and orca()):
        got = band(grabbed, released, method, charge=charge, uhf=uhf,
                   solvent=solvent, on_frame=on_path,
                   should_stop=should_stop, on_stage=on_stage)
        landed, found = got['landed'], got.get('found') or {}
        if got['route'] == 'stopped' or (should_stop and should_stop()):
            return {'ok': False, 'xyz': None, 'status': 'Stopped.'}
        if landed.get('differs'):
            change = _gfn.graph_changed(
                _gfn.bond_graph(landed['start']),
                _gfn.bond_graph(landed['landing']), _symbols(released))
            said.append(
                f'Where you let go relaxes to {pieces(landed["landing"])} '
                f'(it {change or "turns a centre"}), not back to where you '
                'grabbed the atom.')
        if got['route'] == 'band':
            return dict(found, ok=True, route='band', status=' '.join(said + [
                'A band from where you grabbed it to that minimum found a '
                'saddle joining the two:', str(found.get('status') or '')]))
        if landed.get('differs'):
            said.append('A band from where you grabbed it to that minimum '
                        'did not reach a saddle joining the two ('
                        + str(found.get('status') or 'no saddle').rstrip('.')
                        + '), so the climb answers instead.')
        if on_path is not None:
            on_path([], None)       # the climb's own trajectory starts afresh
    elif grabbed and _others_busy(state):
        said.append('Another job is running on this structure, so no band '
                    'was tried from where you grabbed the atom.')
    got = climb()
    if said and got.get('status'):
        got = dict(got, status=' '.join(said + [str(got['status'])]))
    return got


def is_linear(xyz: str, within: float = LINEAR_WITHIN) -> bool:
    """Every atom on one line, to *within* radians (two atoms always are)."""
    rows = _gfn.coordinates_of(xyz or '')
    at = [rows[3 * n:3 * n + 3] for n in range(len(rows) // 3)]
    if len(at) < 3:
        return bool(at)
    far = max(at[1:], key=lambda p: math.dist(p, at[0]))
    axis = [b - a for a, b in zip(at[0], far)]
    size = math.sqrt(sum(v * v for v in axis))
    if size < 1e-9:
        return False
    for p in at[1:]:
        off = [b - a for a, b in zip(at[0], p)]
        length = math.sqrt(sum(v * v for v in off))
        if length < 1e-6:
            continue
        cosine = abs(sum(a * b for a, b in zip(off, axis))) / (length * size)
        if math.acos(max(-1.0, min(1.0, cosine))) > within:
            return False
    return True


def _foot(joins: Dict[str, Any], reactant: str) -> Optional[str]:
    """The minimum the saddle's reactant side relaxed to in the joins check."""
    graph = _gfn.bond_graph(reactant)
    ends = [end for end in joins.get('ends') or () if end]
    same = [end for end in ends if _gfn.bond_graph(end) == graph]
    if not same:
        return None
    return min(same, key=lambda end: _joins._shape_rmsd(end, reactant))


def free_energy_lines(found: Dict[str, Any], joins: Any, reactant: str,
                      method: str, *, charge: int = 0, uhf: int = 0,
                      solvent: Optional[str] = None, kelvin: Any = 298.15,
                      optimize: Optional[Callable[..., Dict[str, Any]]] = None,
                      should_stop: Optional[Callable[[], bool]] = None,
                      solvation_model: Optional[str] = None,
                      ) -> List[str]:
    """The Eyring barrier of a checked saddle over the reactant mark, or [].

    Only for a first-order saddle that :mod:`saddle_joins` found joining
    both marks -- on anything else a barrier would belong to some other
    reaction.  Two xtb Hessians at the editor's temperature, one on the
    saddle and one on the reactant mark; when the mark is not standing still
    (xtb's gradient, :func:`gfn_optimize.not_a_stationary_point`) the
    minimum the saddle's reactant side relaxed to in the joins check is the
    anchor instead, and the line says so.  Runs off the page's thread;
    *should_stop* goes to both Hessians, and a stopped run says nothing.

    A reactant mark of two or more fragments is one xtb run, so it is one
    species (a complex, one translation and one rotation) and the barrier is
    complex-to-saddle: no molecule count changes, and it does not depend on
    the standard state (:func:`thermal.standard_state_shift` is for
    separately computed reactants).  The line says it is measured from the
    complex.
    """
    if not found.get('ok') or not found.get('xyz') or not joins:
        return []
    said = _saddle.verdict(found.get('imaginary'), 'What it reached')
    if not said['first_order'] or joins.get('joins') != 'both':
        return []
    optimize = optimize or _gfn.optimize_with_gfn
    temperature = float(kelvin or 298.15)

    def hessian(xyz):
        if should_stop is not None and should_stop():
            return {}
        return optimize(xyz, method, charge=charge, uhf=uhf, timeout=None,
                        solvent=solvent, optimise=False, free_energy=True,
                        thermo_kelvin=temperature, **_given(
                            {}, should_stop=should_stop,
                            solvation_model=solvation_model))

    def slope(got, xyz):
        return _gfn.not_a_stationary_point(got.get('gradient'),
                                           len(_gfn.atom_lines(xyz)))

    top = hessian(found['xyz'])
    stopped = lambda: should_stop is not None and should_stop()  # noqa: E731
    if stopped():
        return []
    if not top.get('ok') or not top.get('thermo'):
        return [f'No free-energy barrier: xtb gave no thermochemistry for '
                f'{method} on the saddle.']
    if slope(top, found['xyz']):
        return ['No free-energy barrier: under xtb the saddle is not '
                'standing still, so G is not defined there.']
    count = (top.get('imaginary') or {}).get('count')
    if count is not None and count != 1:
        return [f'No free-energy barrier: xtb\'s own Hessian at the saddle '
                f'has {count} imaginary modes, not one.']
    anchor, note = reactant, ''
    foot = hessian(anchor)
    if foot.get('ok') and slope(foot, anchor):
        anchor = _foot(joins, reactant)
        foot = hessian(anchor) if anchor else {}
        note = (' Measured from the minimum the saddle\'s reactant side '
                'relaxes to, because the reactant mark is not standing '
                'still.')
    if stopped():
        return []
    if not foot.get('ok') or not foot.get('thermo') or slope(foot, anchor):
        return ['No free-energy barrier: the reactant side has no '
                'stationary point with thermochemistry to measure from.']
    sentence = _thermal.free_energy_sentence(
        foot['thermo'], top['thermo'], stationary=True,
        imag_cm=((found.get('imaginary') or {}).get('modes') or [None])[0],
        linear=any(is_linear(one) for one in (found['xyz'], anchor)),
        groups=[('reactant', _pg.checked_against_xtb(anchor, foot['thermo'])),
                ('saddle', _pg.checked_against_xtb(found['xyz'],
                                                   top['thermo']))])
    fragments = len(pieces(anchor).split(' + '))
    if sentence and fragments > 1:
        sentence += (f'; measured from the complex of the {fragments} '
                     'molecules as one species (one Hessian), so it does not '
                     'depend on the standard state')
    return [sentence + '.' + note] if sentence else []


def walked_lines(found: Dict[str, Any], label: str) -> List[str]:
    """The chain's line for the path its walk found: how long, the barrier
    forward (and back), and how near it came to what it aimed at -- or none
    when the walk reported no barrier."""
    if found.get('barrier') is None:
        return []
    near = found.get('rmsd')
    return [f'{label} walked a path in {found["path_seconds"]:.1f} s \u00b7 '
            f'{found["barrier"]:.1f} kcal/mol forward'
            + (f', {found["back"]:.1f} back'
               if found.get('back') is not None else '')
            + ('' if near is None else
               f' \u00b7 {near:.2f} A RMSD from what it aimed at')]


def joins_and_barrier(found: Dict[str, Any], marks: Sequence[str],
                      method: str, *, kelvin: Any, check: bool = True,
                      joins: Any = None, **ask: Any) -> Tuple[Any, List[str]]:
    """``(joins, lines)`` after a press between two *marks*: the joins check
    (:func:`saddle_joins.checked`, unless *check* is False and *joins* was
    had already) and the free-energy line over the reactant mark.  *ask*
    (charge, uhf, solvent, solvation_model, should_stop) goes to both, so the
    press's Stop and Undo end their xtb runs too."""
    if check:
        joins = _joins.checked(found, marks, method, **ask)
    return joins, free_energy_lines(found, joins, marks[0], method,
                                    kelvin=kelvin, **ask)


# -- what a saddle joins -------------------------------------------------------

def ends_reading(got: Dict[str, Any], start: Optional[str] = None,
                 held: Any = None) -> Dict[str, Any]:
    """What the two minima of :func:`saddle_joins.ends_of` say, without words.

    ``{'kind', 'ends', 'start_side', 'held_changes', 'elsewhere'}``.
    *kind* is ``'reaction'`` when the two ends differ in bonds,
    ``'stereo'`` when they share the bonds and a clear centre or double bond
    disagrees (:func:`saddle_joins.stereo`), ``'conformers'`` when they
    share both and differ in shape by more than
    :data:`saddle_joins.SAME_SHAPE`, ``'same'`` when they are one minimum
    reached twice, and ``'unknown'`` when a side did not minimise.
    *start_side* is the index of the end that is *start* (the structure a
    drag began from: same bonds, and for ends that share their bonds also the
    same stereochemistry and shape), or None.  *held_changes* says whether
    the dragged pair *held* is bonded on one side and not the other, for a
    reaction only.  *elsewhere* is True when the ends contradict a claim of
    "the reaction pointed at": one minimum twice, no side that is the start,
    or a dragged contact that does not change.
    """
    out = {'kind': 'unknown', 'ends': list(got.get('ends') or ()),
           'start_side': None, 'held_changes': None, 'elsewhere': False}
    if not got.get('ok') or len(out['ends']) != 2:
        return out
    ends = out['ends']
    graphs = [_gfn.bond_graph(one) for one in ends]
    if graphs[0] != graphs[1]:
        kind = 'reaction'
    elif not _joins._same_stereo(*ends):
        kind = 'stereo'
    elif _joins._shape_rmsd(*ends) > _joins.SAME_SHAPE:
        kind = 'conformers'
    else:
        kind = 'same'
    out['kind'] = kind
    if start:
        first = _gfn.bond_graph(start)
        sides = [n for n in (0, 1) if graphs[n] == first and (
            kind == 'reaction' or (_joins._same_stereo(ends[n], start) and
                                   _joins._shape_rmsd(ends[n], start)
                                   <= _joins.SAME_SHAPE))]
        if sides:
            out['start_side'] = min(
                sides, key=lambda n: _joins._shape_rmsd(ends[n], start))
    if held is not None and kind == 'reaction':
        pair = tuple(sorted(int(n) for n in held))
        out['held_changes'] = (pair in graphs[0]) != (pair in graphs[1])
    out['elsewhere'] = (kind == 'same'
                        or (bool(start) and out['start_side'] is None)
                        or out['held_changes'] is False)
    return out


def ends_lines(read: Dict[str, Any], start: Optional[str] = None,
               held: Any = None) -> List[str]:
    """The status lines for :func:`ends_reading`: which two structures."""
    kind, ends = read['kind'], read['ends']
    start = read.get('start', start)    # the minimum named_ends matched with
    if kind == 'unknown':
        return ['Which two minima it joins could not be checked: a side of '
                'its imaginary mode did not minimise.']
    side = read['start_side']
    if side == 1:
        ends = ends[::-1]
    one, other = pieces(ends[0]), pieces(ends[1])
    symbols = _symbols(ends[0])
    lines = []
    if kind == 'same':
        lines.append(f'Both sides of its imaginary mode relax to the same '
                     f'minimum, {one}: it is no transition state of a '
                     'reaction.')
    elif kind == 'reaction':
        change = _gfn.graph_changed(_gfn.bond_graph(ends[0]),
                                    _gfn.bond_graph(ends[1]), symbols)
        lines.append('Stepping down both sides of its imaginary mode joins '
                     + (f'the structure you started from, {one}, ' if side
                        is not None else f'{one} ')
                     + f'and {other}: from the first to the second it '
                     f'{change}.')
    else:
        what = ('opposite stereochemistry (a centre inverts or a double bond '
                'turns cis/trans)' if kind == 'stereo' else
                f'the same stereochemistry, '
                f'{_joins._shape_rmsd(*ends):.2f} A apart in shape')
        lines.append(f'It is a conformational saddle: both sides relax to '
                     f'{one} with the same bonds and {what}'
                     + (', one of them the structure you started from.'
                        if side is not None else '.'))
    if start and side is None and kind != 'same':
        lines.append(f'Neither side is the structure you started from '
                     f'({pieces(start)}), so it is the saddle of another '
                     'reaction.')
    if read.get('unmatched'):
        lines.append('The structure you started from did not minimise, so it '
                     'could not be matched against either side.')
    if read['held_changes'] is not None:
        pair = tuple(sorted(int(n) for n in held))
        name = _gfn.pair_named(pair, symbols)
        bonded = [pair in _gfn.bond_graph(end) for end in ends]
        lines.append(
            f'The contact you dragged, {name}, '
            + (('forms on the way.' if bonded[1] else 'breaks on the way.')
               if read['held_changes'] else
               f'is {"bonded" if bonded[0] else "not bonded"} on both '
               'sides: this is not the reaction you pointed at.'))
    return lines


def ends_said(headline: str, found: Dict[str, Any], read: Any,
              start: Optional[str] = None,
              held: Any = None) -> Tuple[str, List[str]]:
    """The headline and lines a saddle press ends on, its ends named.

    *read* is :func:`ends_reading` or None (nothing stepped down: no
    first-order saddle).  A headline that claims a success the ends
    contradict is replaced, so a saddle between one minimum and itself, or
    of another reaction than the one dragged, is not called found.
    """
    if not read:
        return headline, []
    lines = ends_lines(read, start, held)
    if read['elsewhere'] and found.get('ok'):
        headline = (
            'It stopped on a point with one mode going the wrong way, but '
            + ('that is no transition state: ' if read['kind'] == 'same' else
               'not on the reaction you pointed at: ')
            + 'see what its two sides relax to below.')
    return headline, lines


def named_ends(found: Dict[str, Any], method: str, *,
               start: Optional[str] = None, held: Any = None,
               charge: int = 0, uhf: int = 0, solvent: Optional[str] = None,
               on_stage: Optional[Callable[[str], None]] = None,
               ends_of: Optional[Callable[..., Dict[str, Any]]] = None,
               should_stop: Optional[Callable[[], bool]] = None,
               relax: Optional[Callable[..., Dict[str, Any]]] = None,
               ) -> Optional[Dict[str, Any]]:
    """:func:`ends_reading` of what a climb or a press *found*, or None.

    Only for a geometry with exactly one mode going the wrong way: the two
    sides of that mode are stepped down and minimised
    (:func:`saddle_joins.ends_of`, the same steps
    :func:`saddle_joins.connects` takes).  Runs off the page's thread;
    *should_stop* goes to every minimisation.

    *start* is minimised first and the ends are matched against that
    minimum: a climb a grab interrupted hands over a mid-climb frame, which
    matches neither end and would call a correct saddle another reaction's.
    The reading keeps it as *start* (None, with *unmatched*, when it does not
    minimise), which :func:`ends_lines` reads in place of the raw one.
    """
    if not found.get('xyz') or (found.get('imaginary') or {}).get('count') != 1:
        return None
    if on_stage is not None:
        on_stage('Stepping down both sides of its imaginary mode, to name '
                 'the two structures it joins...')
    ask = dict(charge=charge, uhf=uhf, solvent=solvent)
    unmatched = False
    if start:
        low = (relax or _gfn.optimize_with_gfn)(
            start, method, level=_gfn.OPTIMISE_LEVEL,
            **_given(ask, should_stop=should_stop))
        start, unmatched = ((low['xyz'], False) if low.get('ok')
                            and low.get('xyz') else (None, True))
    got = (ends_of or _joins.ends_of)(found['xyz'], method, **_given(
        ask, should_stop=should_stop))
    return dict(ends_reading(got, start, held), start=start,
                unmatched=unmatched)


def climb_advice(held: Any) -> List[str]:
    """What a climb with no named contact adds: how to name one.

    The module has already said that nothing named the contact; how to name
    one is the editor's own gesture.  Said whether or not the press reached
    something: with no pair the other two searches are never tried, so it is
    the difference between one search and three either way.
    """
    if held is not None:
        return []
    return ['Tap the atom you are aiming at before you drag another one at '
            'it, and the climb can check what it reaches against that '
            'contact -- and try two more searches when the first one misses.']


# -- what runs, and what Undo stops ------------------------------------------

#: The presses beside the scan that run off the page's thread, by the state
#: key each holds while it runs; each is stopped through ``<name>_stop``.
PRESS_RUNS = ('band', 'chain', 'saddle', 'map', 'imd', 'imdcheck', 'imdhung')


def busy(state: Dict[str, Any]) -> bool:
    """Whether any job is running on the structure: a press, a scan, a walk,
    a minimisation or a climb.  A second job started beside it would write a
    second answer over the same structure."""
    return (any(state.get(f'{name}_run') for name in PRESS_RUNS + ('path',
                                                                 'scan'))
            or state.get('climb_run') is not None
            or state.get('optimize_run') is not None)


def stop_of(state: Dict[str, Any], name: str) -> Callable[[], bool]:
    """The *should_stop* of the press *name*: its ``<name>_stop`` flag,
    which its own press and Undo set (:func:`stop_the_presses`)."""
    return lambda: bool(state.get(f'{name}_stop'))


def stop_the_presses(state: Dict[str, Any]) -> bool:
    """Ask every running press to stop; True when one was running.  Undo and
    Reset call this: what a press reaches afterwards is about a structure
    that has been taken back."""
    ran = False
    for name in PRESS_RUNS:
        if state.get(f'{name}_run'):
            state[f'{name}_stop'] = True
            ran = True
    return ran


def unless_undone(state: Dict[str, Any], generation: Any, lines: List[str],
                  kept: Any, edited: bool = False) -> Tuple[List[str], Any]:
    """*lines* and *kept* of a press, or nothing to keep when the structure
    it was started for has since been replaced (Undo, Reset, a drag: the
    editor's generation counter moved on; or *edited*: the box no longer holds
    what the press began on -- a typed edit or a map cell, which move no
    counter).  Its barrier and its saddle belong to that structure, so
    neither is said over the one now in the box."""
    if state.get('gfn_generation') == generation and not edited:
        return lines, kept
    return (['What this press reached was about a structure that Undo or an '
             'edit has since replaced, so nothing it found was kept.'], None)


def as_it_stood(state: Dict[str, Any], before: Dict[str, Any]) -> None:
    """Make the newest history entry the state *before* a press began.

    A press that draws drops the scan's profile and walk points when it
    starts (the run is not the scan's), and keeps its step only at the end,
    when it knows it has something to keep -- so the entry it takes records
    the state after that drop, and Undo brought the structure back without
    the profile it had.  *before* is :func:`structure_editor._structure_marks`
    and the coordinates, taken as the press started.
    """
    history = state.get('history') or []
    if history:
        history[-1].update(before)
