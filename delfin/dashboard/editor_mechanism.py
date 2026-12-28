"""The mechanism of a session: checked stationary points and what joins them.

Every minimum Optimise or a release reaches and every first-order saddle a
search reports is collected, per molecule and per question (method, charge,
spin, solvent).  A saddle is connected to two minima only when its own check
named them: the joins check against the two marks said 'both'
(:func:`saddle_joins.connects`), or stepping down its imaginary mode reached
two distinct minima on the reaction that was pointed at
(:func:`editor_saddle_press.ends_reading`).  Anything else -- 'one',
'neither', a check that could not run, no check -- is kept as a point and
connected to nothing.

The strip under the toolbar draws the longest connected route as a reaction
profile (:mod:`reaction_profile`), E or G at the T/K box, kcal/mol from the
route's first minimum.  It is on screen only while a route of at least one
saddle between two minima exists for the molecule and question on screen.
A level's button loads that structure, and removing a point is an action:
both are one Undo step (:func:`kept` and :func:`put_back` carry the
mechanism in every history entry, by reference -- it is never edited in
place).  Export saves the frames as xyz and the energies as CSV and JSON
through :mod:`editor_download`.

Energies are single points (E) and xtb Hessians at the box's temperature (G)
on the stored geometries, computed off the page's thread and kept per
geometry, question and temperature.
"""
from __future__ import annotations

import base64
import csv
import html
import io
import json
import threading
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import ipywidgets as widgets

from delfin.common.units import HARTREE_TO_KCAL_MOL

from . import editor_download as _download
from . import editor_marks as _marks
from . import gfn_optimize as _gfn
from . import saddle_joins as _joins

#: State keys: the mechanisms by question, and the energies by geometry.
KEY = 'mechanism'
PRICES = 'mechanism_prices'
#: Aligned all-atom RMSD (A) under which two saddles are one.
SADDLE_SAME = 0.1
#: Readings of a stepped-down saddle that name two distinct minima.
_TWO_MINIMA = ('reaction', 'stereo', 'conformers')
#: How many partial routes the route search may extend before it settles.
_SEARCH_LIMIT = 20000
_MISSING = object()
_DRAWING = "<span style='color:#607d8b'>Drawing the profile...</span>"
_ARROW, _DAGGER, _DELTA, _DOT = '\u2192', '\u2021', '\u0394', '\u00b7'


# -- what a history entry carries ---------------------------------------------

def kept(state: Dict[str, Any]) -> Dict[str, Any]:
    """The marks and the mechanisms, as a history entry holds them."""
    return {**_marks.kept(state), KEY: state.get(KEY)}


def put_back(state: Dict[str, Any], entry: Dict[str, Any]) -> None:
    """Restore what :func:`kept` recorded; an entry without one has none."""
    _marks.put_back(state, entry)
    if entry.get(KEY):
        state[KEY] = entry[KEY]
    else:
        state.pop(KEY, None)


# -- the data, never edited in place -----------------------------------------

def symbols(xyz: str) -> List[str]:
    return [line.split()[0] for line in _gfn.atom_lines(xyz or '')]


def question(xyz: str, settings: Sequence[Any], model: Any = None,
             held: Any = None) -> Optional[Tuple[str, Dict[str, Any]]]:
    """``(key, settings)`` a point of *xyz* is filed under, or None.

    Only xtb methods and nothing held: a minimum under a held value is a
    minimum of another surface.
    """
    method, charge, uhf, solvent = (list(settings) + [None] * 4)[:4]
    atoms = symbols(xyz)
    if not atoms or held or not _gfn.is_gfn_method(str(method)):
        return None
    asked = {'method': str(method).lower(), 'charge': int(charge or 0),
             'uhf': int(uhf or 0), 'solvent': solvent or None,
             'solvation_model': (model or None) if solvent else None}
    return json.dumps([atoms, asked], sort_keys=True), asked


def fresh(xyz: str, asked: Dict[str, Any]) -> Dict[str, Any]:
    return {'atoms': symbols(xyz), 'settings': dict(asked), 'points': (),
            'edges': (), 'counts': {'minimum': 0, 'saddle': 0}}


def same_point(one: str, other: str, kind: str) -> bool:
    """One stationary point twice: same bonds, and for a minimum the same
    clear stereochemistry and a shape within :data:`saddle_joins.SAME_SHAPE`;
    a saddle within :data:`SADDLE_SAME`."""
    try:
        if symbols(one) != symbols(other):
            return False
        if _gfn.bond_graph(one) != _gfn.bond_graph(other):
            return False
        if kind == 'saddle':        # every atom: a hydrogen in flight counts
            from . import climb as _climb
            return _climb.turned_onto(_joins._rows(one),
                                      _joins._rows(other)) <= SADDLE_SAME
        return (_joins._same_stereo(one, other)
                and _joins._shape_rmsd(one, other) <= _joins.SAME_SHAPE)
    except Exception:                       # noqa: BLE001 - not the same then
        return False


def found_in(mech: Dict[str, Any], xyz: str, kind: str) -> Optional[str]:
    for one in mech['points']:
        if one['kind'] == kind and same_point(one['xyz'], xyz, kind):
            return one['id']
    return None


def with_point(mech: Dict[str, Any], xyz: str, kind: str,
               how: str = '') -> Tuple[Dict[str, Any], str]:
    """``(mechanism, id)``: the same object when the point is in it already."""
    have = found_in(mech, xyz, kind)
    if have:
        return mech, have
    counts = dict(mech['counts'])
    counts[kind] = counts.get(kind, 0) + 1
    pid = ('M' if kind == 'minimum' else 'TS') + str(counts[kind])
    rows = _gfn.atom_lines(xyz)
    text = f'{len(rows)}\n{pid}\n' + '\n'.join(rows) + '\n'
    point = {'id': pid, 'kind': kind, 'xyz': text, 'how': str(how or '')}
    return dict(mech, points=tuple(mech['points']) + (point,),
                counts=counts), pid


def proven_ends(proof: Any) -> Optional[Tuple[str, str, str]]:
    """``(end, end, how)`` when *proof* names the two minima a saddle joins.

    *proof* is a :func:`saddle_joins.connects` result (only 'both' counts) or
    an :func:`editor_saddle_press.ends_reading` (two distinct minima, not
    contradicting the reaction pointed at).  Anything else is None.
    """
    if not isinstance(proof, dict):
        return None
    if 'joins' in proof:
        ok = bool(proof.get('ok')) and proof.get('joins') == 'both'
        how = 'joins check: both marks'
    elif 'kind' in proof:
        ok = proof.get('kind') in _TWO_MINIMA and not proof.get('elsewhere')
        how = f"stepped down to two minima ({proof.get('kind')})"
    else:
        return None
    ends = [one for one in (proof.get('ends') or ()) if one]
    if not ok or len(ends) != 2:
        return None
    return ends[0], ends[1], how


def with_saddle(mech: Dict[str, Any], xyz: str, proof: Any = None,
                how: str = '') -> Dict[str, Any]:
    """The saddle as a point, joined to the two minima its proof names."""
    mech, sid = with_point(mech, xyz, 'saddle', how)
    got = proven_ends(proof)
    if not got:
        return mech
    mech, one = with_point(mech, got[0], 'minimum', 'a side of ' + sid)
    mech, other = with_point(mech, got[1], 'minimum', 'a side of ' + sid)
    if one == other:
        return mech
    pair = sorted((one, other))
    for edge in mech['edges']:
        if edge['saddle'] == sid and sorted(edge['between']) == pair:
            return mech
    edge = {'saddle': sid, 'between': (one, other), 'proof': got[2]}
    return dict(mech, edges=tuple(mech['edges']) + (edge,))


def without(mech: Dict[str, Any], pid: str) -> Dict[str, Any]:
    """The mechanism with one point and every edge through it removed."""
    return dict(mech,
                points=tuple(p for p in mech['points'] if p['id'] != pid),
                edges=tuple(e for e in mech['edges'] if pid != e['saddle']
                            and pid not in e['between']))


def point(mech: Dict[str, Any], pid: str) -> Optional[Dict[str, Any]]:
    for one in mech['points']:
        if one['id'] == pid:
            return one
    return None


def on_screen(mech: Optional[Dict[str, Any]], here: str) -> Optional[str]:
    """The id of the point whose geometry is the one on screen."""
    if not mech or not here:
        return None
    for one in mech['points']:
        try:
            if (symbols(one['xyz']) == symbols(here)
                    and _gfn.largest_shift(one['xyz'], here) <= 1e-4):
                return one['id']
        except Exception:                   # noqa: BLE001
            continue
    return None


def route(mech: Optional[Dict[str, Any]]) -> List[str]:
    """The longest connected route, minimum, saddle, minimum, ... or [].

    Longest by minima, ties to the route starting with the earliest point;
    read from its earlier-found end.
    """
    if not mech:
        return []
    order = {p['id']: n for n, p in enumerate(mech['points'])}
    near: Dict[str, List[Tuple[str, str]]] = {}
    for edge in mech['edges']:
        a, b = edge['between']
        if a in order and b in order and edge['saddle'] in order and a != b:
            near.setdefault(a, []).append((edge['saddle'], b))
            near.setdefault(b, []).append((edge['saddle'], a))
    for links in near.values():
        links.sort(key=lambda link: (order[link[1]], order[link[0]]))
    best: List[str] = []
    budget = [_SEARCH_LIMIT]

    def walk(path: List[str], seen: set) -> None:
        nonlocal best
        budget[0] -= 1
        if len(path) > len(best):
            best = list(path)
        if budget[0] <= 0:
            return
        for saddle, other in near.get(path[-1], ()):
            if other not in seen:
                walk(path + [saddle, other], seen | {other})

    for start in sorted(near, key=order.get):
        walk([start], {start})
    if best and order[best[-1]] < order[best[0]]:
        best.reverse()
    return best if len(best) >= 3 else []


def levels(mech: Dict[str, Any], path: Sequence[str],
           values: Dict[str, Any]) -> List[Dict[str, Any]]:
    """The route as :func:`reaction_profile.figure` reads it: kcal/mol from
    the first point, None where no energy is in hand."""
    first = values.get(path[0]) if path else None
    out = []
    for pid in path:
        value = values.get(pid)
        kcal = (None if not isinstance(value, float) or not isinstance(
            first, float) else (value - first) * HARTREE_TO_KCAL_MOL)
        out.append({'ref': pid, 'label': pid, 'kcal': kcal,
                    'kind': 'saddle' if point(mech, pid)['kind'] == 'saddle'
                    else 'state'})
    return out


def method_label(asked: Dict[str, Any]) -> str:
    method = str(asked.get('method'))
    label = (_gfn.GFN_METHODS.get(method) or {}).get('label') or method
    if asked.get('solvent'):
        label += f", {asked['solvent']}"
    return label


def price(xyz: str, asked: Dict[str, Any], quantity: str, kelvin: float,
          run: Optional[Callable[..., Dict[str, Any]]] = None) -> Optional[float]:
    """E (single point) or G (Hessian at *kelvin*) in hartree, or None."""
    ask: Dict[str, Any] = dict(charge=asked['charge'], uhf=asked['uhf'],
                               solvent=asked.get('solvent'), timeout=None,
                               optimise=False)
    if asked.get('solvation_model'):
        ask['solvation_model'] = asked['solvation_model']
    if quantity == 'G':
        ask.update(free_energy=True, thermo_kelvin=float(kelvin))
    try:
        got = (run or _gfn.optimize_with_gfn)(xyz, asked['method'], **ask)
    except Exception:                       # noqa: BLE001 - no number then
        return None
    value = got.get('free_energy' if quantity == 'G' else 'energy')
    return float(value) if got.get('ok') and value is not None else None


def price_key(xyz: str, asked: Dict[str, Any], quantity: str,
              kelvin: float) -> str:
    rows = [line.split() for line in _gfn.atom_lines(xyz)]
    at = None if quantity == 'E' else round(float(kelvin), 3)
    return json.dumps([quantity, at, asked, rows], sort_keys=True)


def table(mech: Dict[str, Any], path: Sequence[str], energies: Dict[str, Any],
          kelvin: float) -> List[Dict[str, Any]]:
    """One row per point, the route first: hartree and kcal/mol from the
    route's first point, for E and G (G None when not priced at *kelvin*)."""
    rows = []
    ids = list(path) + [p['id'] for p in mech['points'] if p['id'] not in path]
    for pid in ids:
        one = point(mech, pid)
        row = {'id': pid, 'kind': one['kind'], 'on_route': pid in path,
               'how': one['how'], 'T_K': float(kelvin)}
        for q in ('E', 'G'):
            value = energies[q].get(pid)
            first = energies[q].get(path[0]) if path else None
            row[f'{q}_Eh'] = value if isinstance(value, float) else None
            row[f'd{q}_kcal'] = ((value - first) * HARTREE_TO_KCAL_MOL
                                 if isinstance(value, float)
                                 and isinstance(first, float) else None)
        rows.append(row)
    return rows


def export_files(mech: Dict[str, Any], energies: Dict[str, Any],
                 kelvin: float) -> Dict[str, str]:
    """``{'xyz', 'csv', 'json'}``: the frames (route first) and the energies."""
    path = route(mech)
    rows = table(mech, path, energies, kelvin)
    frames = []
    for row in rows:
        body = _gfn.atom_lines(point(mech, row['id'])['xyz'])
        said = [row['id'], row['kind'], 'route' if row['on_route'] else 'off-route']
        said += [f"{q}={row[q + '_Eh']:.10f}Eh" for q in ('E', 'G')
                 if row[q + '_Eh'] is not None]
        frames.append(f'{len(body)}\n' + ' '.join(said) + '\n' + '\n'.join(body))
    table_text = io.StringIO()
    names = ['id', 'kind', 'on_route', 'E_Eh', 'dE_kcal', 'G_Eh', 'dG_kcal',
             'T_K', 'how']
    writer = csv.DictWriter(table_text, fieldnames=names, lineterminator='\n')
    writer.writeheader()
    for row in rows:
        writer.writerow({name: row[name] for name in names})
    document = {'method': method_label(mech['settings']),
                'settings': mech['settings'], 'kelvin': float(kelvin),
                'reference': path[0] if path else None, 'route': list(path),
                'points': rows,
                'edges': [dict(edge, between=list(edge['between']))
                          for edge in mech['edges']]}
    return {'xyz': '\n'.join(frames) + '\n', 'csv': table_text.getvalue(),
            'json': json.dumps(document, indent=1)}


# -- the strip ------------------------------------------------------------------

class MechanismStrip:
    """The headline row, the profile, a button per level, and the details."""

    def __init__(self) -> None:
        small = dict(height='28px')
        self.open = widgets.ToggleButton(
            value=True, icon='chevron-down', tooltip='Show or hide the profile',
            layout=widgets.Layout(width='32px', **small))
        self.headline = widgets.HTML('<b>Mechanism</b>',
                                     layout=widgets.Layout(min_width='0'))
        self.quantity = widgets.ToggleButtons(
            options=[('E', 'E'), ('G', 'G')], value='E',
            tooltips=['Electronic energy (single points)',
                      'Free energy at the T/K box (xtb Hessians)'],
            style={'button_width': '34px'}, layout=widgets.Layout(**small))
        self.export = widgets.Button(
            description='Export', icon='download', disabled=True,
            tooltip='Save the frames (xyz) and the energies (CSV, JSON)',
            layout=widgets.Layout(width='90px', **small))
        self.remove = widgets.Button(
            description='Remove', icon='times',
            tooltip='Take the point on screen out of the mechanism (Undo '
                    'brings it back)',
            layout=widgets.Layout(width='110px', display='none', **small))
        self.picture = widgets.HTML(_DRAWING)
        self.levels = widgets.HBox(layout=widgets.Layout(
            gap='4px', flex_flow='row wrap'))
        self.details = widgets.HTML('<details><summary>Points and proofs'
                                    '</summary></details>')
        self.body = widgets.VBox([self.picture, self.levels, self.details],
                                 layout=widgets.Layout(min_width='0',
                                                       flex_flow='column wrap'))
        self.panel = widgets.VBox(
            [widgets.HBox([self.open, self.headline, self.quantity,
                           self.export, self.remove],
                          layout=widgets.Layout(gap='6px', align_items='center',
                                                flex_flow='row wrap')),
             self.body],
            layout=widgets.Layout(width='100%', display='none',
                                  flex_flow='column wrap',
                                  border='1px solid #d9dee3', padding='4px'))
        self.hooks: Dict[str, Any] = {}
        self._drawn: Any = None
        self._buttons: Any = None
        self.open.observe(self._fold, names='value')
        self.quantity.observe(lambda _c: self._controls(), names='value')
        self.export.on_click(self.save)
        self.remove.on_click(self.take_out)

    def wire(self, **hooks: Any) -> None:
        """What the strip acts on: *state*, *xyz*, *settings*, *model*, *say*,
        *schedule*, *background*, *keep* (one Undo step and the box),
        *remember*, *run_js*, *temperature* (the T/K box) and *controls*
        (the editor's refresh of the row, which shows T/K when G is read)."""
        self.hooks = hooks
        box = hooks.get('temperature')
        if box is not None:
            box.observe(lambda _c: self.refresh(), names='value')

    # -- what is collected --------------------------------------------------

    def _question(self, xyz: str):
        h = self.hooks
        return question(xyz, h['settings'](), h.get('model', lambda: None)(),
                        h['state'].get('constraints'))

    def note(self, xyz: str, kind: str, proof: Any = None) -> None:
        """File a minimum or a first-order saddle (*kind* as the editor's
        point list names them), joined only as *proof* says."""
        if not self.hooks or not xyz:
            return
        state = self.hooks['state']
        asked = self._question(xyz)
        if not asked:
            return
        books = dict(state.get(KEY) or {})
        was = books.get(asked[0]) or fresh(xyz, asked[1])
        if kind == 'minimum':
            mech = with_point(was, xyz, 'minimum', 'optimised')[0]
        elif kind == 'transition state':
            mech = with_saddle(was, xyz, proof, 'saddle search')
        else:
            return
        if mech is was and asked[0] in books:
            return
        books[asked[0]] = mech
        state[KEY] = books
        self.hooks['schedule'](self.refresh)

    def shown(self) -> Optional[Dict[str, Any]]:
        """The mechanism of the molecule and question on screen."""
        if not self.hooks:
            return None
        here = self.hooks['xyz']() or ''
        asked = self._question(here) if here else None
        return (self.hooks['state'].get(KEY) or {}).get(asked[0]) if asked else None

    # -- energies -------------------------------------------------------------

    def kelvin(self) -> float:
        box = self.hooks.get('temperature')
        try:
            return float(box.value) if box is not None else 298.15
        except (TypeError, ValueError):
            return 298.15

    def energies(self, mech: Dict[str, Any]) -> Tuple[Dict[str, Any], list]:
        """``({'E': {id: Eh}, 'G': {...}}, jobs)``: what is in hand and what
        is still to compute (G only while G is shown)."""
        cache = self.hooks['state'].get(PRICES) or {}
        kelvin, out, jobs = self.kelvin(), {'E': {}, 'G': {}}, []
        wanted = ('E', 'G') if self.quantity.value == 'G' else ('E',)
        for one in mech['points']:
            for q in wanted:
                key = price_key(one['xyz'], mech['settings'], q, kelvin)
                value = cache.get(key, _MISSING)
                if value is _MISSING:
                    jobs.append((key, one['xyz'], q))
                else:
                    out[q][one['id']] = value
        return out, jobs

    def _price(self, mech: Dict[str, Any], jobs: list) -> None:
        """Compute what is missing off the page's thread, then draw again."""
        h = self.hooks
        state = h['state']
        if state.get('mechanism_run'):
            return                  # its end draws again and asks for the rest
        state['mechanism_run'] = True
        asked, kelvin = dict(mech['settings']), self.kelvin()

        def work():
            for key, xyz, q in jobs:
                value = price(xyz, asked, q, kelvin)
                cache = dict(state.get(PRICES) or {})
                cache[key] = value
                state[PRICES] = cache

            def done():
                state['mechanism_run'] = False
                self.refresh()
            h['schedule'](done)

        h['background'](work, 'Pricing the mechanism',
                        guards={'mechanism_run': False})

    # -- on screen -------------------------------------------------------------

    def refresh(self) -> None:
        """On screen exactly when a route of two minima and a saddle exists
        for what is on screen; drawn from the energies in hand."""
        h = self.hooks
        if not h:
            return
        state = h['state']
        mech = self.shown()
        path = route(mech)
        state['mechanism_reads_T'] = bool(path) and self.quantity.value == 'G'
        self.panel.layout.display = '' if path else 'none'
        if not path:
            return
        energies, jobs = self.energies(mech)
        drawn = levels(mech, path, energies[self.quantity.value])
        kelvin = self.kelvin()
        self._headline(mech, path, drawn, len(jobs), kelvin)
        self._draw(mech, drawn, kelvin)
        self._details(mech, path, energies, kelvin)
        self.export.disabled = any(one['kcal'] is None for one in drawn)
        here = on_screen(mech, h['xyz']() or '')
        self.remove.layout.display = '' if here else 'none'
        self.remove.description = f'Remove {here}' if here else 'Remove'
        if jobs:                    # last: its end draws again
            self._price(mech, jobs)

    def _headline(self, mech, path, drawn, pending, kelvin) -> None:
        q = self.quantity.value
        tops = [one['kcal'] for one in drawn
                if one['kind'] == 'saddle' and one['kcal'] is not None]
        last = drawn[-1]['kcal']
        said = [f' {_ARROW} '.join(path)]
        if pending:
            said.append(f'pricing {pending}...')
        if tops:
            said.append(f'{_DELTA}{q}{_DAGGER} {max(tops):+.1f}')
        if last is not None:
            said.append(f'{_DELTA}{q} {last:+.1f} kcal/mol')
        where = method_label(mech['settings']) + (
            f', {kelvin:g} K' if q == 'G' else '')
        self.headline.value = (
            '<b>Mechanism</b> ' + html.escape(f' {_DOT} '.join(said))
            + f' <span style="color:#607d8b">({html.escape(where)})</span>')

    def _draw(self, mech, drawn, kelvin) -> None:
        from . import reaction_profile
        q, label = self.quantity.value, method_label(mech['settings'])
        memo = (tuple((one['ref'], one['kcal']) for one in drawn), q, kelvin,
                label)
        if memo != self._drawn:
            self._drawn = memo

            def paint():            # off the page's thread: matplotlib is slow
                # Untitled: the headline above names the quantity, method, T.
                png = reaction_profile.profile_png(
                    list(drawn), level=label, title=' ', figsize=(5.0, 2.4))
                shown = ("<img alt='mechanism profile' style='display:block; "
                         "width:100%; max-width:520px; height:auto' src='data:"
                         f"image/png;base64,{base64.b64encode(png).decode()}'/>")
                if self._drawn == memo:
                    self.hooks['schedule'](setattr, self.picture, 'value', shown)
            threading.Thread(target=paint, daemon=True).start()
        labels = tuple((one['ref'], None if one['kcal'] is None
                        else round(one['kcal'], 1)) for one in drawn)
        if labels != self._buttons:
            self._buttons = labels
            buttons = []
            for ref, kcal in labels:
                button = widgets.Button(
                    description=ref + ('' if kcal is None else f' {kcal:+.1f}'),
                    tooltip=f'Load {ref} (one Undo step)',
                    layout=widgets.Layout(width='auto', height='26px'))
                button.on_click(lambda _b, ref=ref: self.load(ref))
                buttons.append(button)
            self.levels.children = buttons

    def _details(self, mech, path, energies, kelvin) -> None:
        rows = table(mech, path, energies, kelvin)

        def num(value):
            return '' if value is None else f'{value:+.2f}'
        lines = ''.join(
            f"<tr><td>{r['id']}</td><td>{r['kind']}</td>"
            f"<td>{num(r['dE_kcal'])}</td><td>{num(r['dG_kcal'])}</td>"
            f"<td>{'route' if r['on_route'] else 'not on the route'}</td>"
            f"<td>{html.escape(r['how'])}</td></tr>" for r in rows)
        joined = ''.join(
            f"<li>{e['saddle']}: {e['between'][0]} - {e['between'][1]} "
            f"({html.escape(e['proof'])})</li>" for e in mech['edges'])
        self.details.value = (
            '<details><summary style="cursor:pointer">Points and proofs'
            '</summary><table style="font-size:11px"><tr><th>id</th><th>kind'
            f'</th><th>{_DELTA}E</th><th>{_DELTA}G</th><th></th><th>found by'
            f'</th></tr>{lines}</table><ul style="font-size:11px; margin:2px 0">'
            f'{joined}</ul><div style="font-size:11px">A saddle is joined only '
            'to the two minima its own check named.</div></details>')

    def _fold(self, change) -> None:
        self.body.layout.display = '' if change['new'] else 'none'
        self.open.icon = 'chevron-down' if change['new'] else 'chevron-right'

    def _controls(self) -> None:
        (self.hooks.get('controls') or self.refresh)()

    # -- the presses ----------------------------------------------------------

    def load(self, pid: str) -> bool:
        """Put a point of the mechanism into the box, as one Undo step."""
        h = self.hooks
        mech = self.shown()
        one = point(mech, pid) if mech else None
        if not one or on_screen(mech, h['xyz']() or '') == pid:
            return False
        rows = [line for line in one['xyz'].splitlines()[2:] if line.strip()]
        h['keep'](rows, f'loading {pid} of the mechanism', f'Mechanism {pid}')
        h['say'](f'{pid} of the mechanism is on screen. Undo goes back.')
        return True

    def take_out(self, _button=None) -> bool:
        """Remove the point on screen from the mechanism, as one Undo step."""
        h = self.hooks
        state = h['state']
        mech = self.shown()
        pid = on_screen(mech, h['xyz']() or '')
        if not pid:
            return False
        asked = self._question(h['xyz']())
        h['remember'](f'removing {pid} from the mechanism')
        books = dict(state.get(KEY) or {})
        books[asked[0]] = without(mech, pid)
        state[KEY] = books
        self._controls()
        h['say'](f'{pid} is out of the mechanism. Undo brings it back.')
        return True

    def save(self, _button=None) -> Optional[Dict[str, str]]:
        """Download the frames and the energies of the mechanism on screen."""
        h = self.hooks
        mech = self.shown()
        if not mech:
            return None
        energies, _jobs = self.energies(mech)
        files = export_files(mech, energies, self.kelvin())
        for ext, mime in (('xyz', 'chemical/x-xyz'), ('csv', 'text/csv'),
                          ('json', 'application/json')):
            h['run_js'](_download.download_script(
                files[ext], stem='delfin_mechanism', ext=ext, mime=mime))
        h['say']('Mechanism saved: frames (xyz) and energies (CSV, JSON).')
        return files
