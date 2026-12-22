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
from . import push_ts as _push_ts
from . import saddle as _saddle
from . import saddle_joins as _joins
from . import thermal as _thermal

#: Radians within which every atom of a structure is taken to lie on one line:
#: xtb's thermochemistry treats a linear molecule with one rotation fewer, and
#: its free energy for one is off by 3-4 kcal/mol (see
#: :func:`thermal.free_energy_sentence`).
LINEAR_WITHIN = 1e-3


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
        lines.append('Not the product that was pushed for: '
                     + ', '.join(missed) + ' did not happen there. The band '
                     'runs to the product the push reached.')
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
                    relax: Optional[Callable[..., Dict[str, Any]]] = None):
    """:func:`push_ts.band_from_push` on a push the editor already walked.

    Nothing is pushed again: the landing is minimised, the band runs from
    the start to that minimum (streamed through *on_frame*, stopped by
    *should_stop*), and the saddle is checked against the start and the
    minimised landing.  Returns ``(found, joins, product)``: *found* in
    :func:`saddle.neb_to_saddle`'s shape, *joins* the
    :func:`saddle_joins.connects` dict or None, *product* the minimised
    landing or None.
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
        seen['joins'] = joins_of(saddle_xyz, reactant, product, how, **ask)
        return seen['joins']

    if on_stage is not None:
        on_stage('Minimising where the push landed...')
    got = run(start, landing, method, charge=charge, uhf=uhf,
              solvent=solvent, relax=relax, to_saddle=climb, joins_of=check)
    found = seen.get('found') or {'ok': False, 'status': got.get('status')}
    return found, seen.get('joins'), got.get('product')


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
                      ) -> List[str]:
    """The Eyring barrier of a checked saddle over the reactant mark, or [].

    Only for a first-order saddle that :mod:`saddle_joins` found joining
    both marks -- on anything else a barrier would belong to some other
    reaction.  Two xtb Hessians at the editor's temperature, one on the
    saddle and one on the reactant mark; when the mark is not standing still
    (xtb's gradient, :func:`gfn_optimize.not_a_stationary_point`) the
    minimum the saddle's reactant side relaxed to in the joins check is the
    anchor instead, and the line says so.  Runs off the page's thread.
    """
    if not found.get('ok') or not found.get('xyz') or not joins:
        return []
    said = _saddle.verdict(found.get('imaginary'), 'What it reached')
    if not said['first_order'] or joins.get('joins') != 'both':
        return []
    optimize = optimize or _gfn.optimize_with_gfn
    temperature = float(kelvin or 298.15)

    def hessian(xyz):
        return optimize(xyz, method, charge=charge, uhf=uhf, timeout=None,
                        solvent=solvent, optimise=False, free_energy=True,
                        thermo_kelvin=temperature)

    def slope(got, xyz):
        return _gfn.not_a_stationary_point(got.get('gradient'),
                                           len(_gfn.atom_lines(xyz)))

    top = hessian(found['xyz'])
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
    if not foot.get('ok') or not foot.get('thermo') or slope(foot, anchor):
        return ['No free-energy barrier: the reactant side has no '
                'stationary point with thermochemistry to measure from.']
    sentence = _thermal.free_energy_sentence(
        foot['thermo'], top['thermo'], stationary=True,
        imag_cm=(found.get('imaginary') or {}).get('modes', [None])[0],
        linear=any(is_linear(one) for one in (found['xyz'], anchor)))
    return [sentence + '.' + note] if sentence else []
