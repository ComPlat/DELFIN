"""The Check step of interactive MD: is what the hand did a reaction?

Asked for by the user, never on its own.  The MD stops; the two frames the
user names (before and after) are each quenched without the hand on a second
engine instance -- the MD's own engine, its restart state and the replay of
the session are not touched -- and their bond graphs compared
(``gfn_optimize.bond_graph``, covalent radii times 1.3).  Equal graphs: "no
change".  Different graphs: the two quenched structures go, with the MD's
method, charge, uhf and solvent, to
``editor_saddle_press.band_after_release``, then ``joins_and_barrier`` at the
run's temperature, which gives ``free_energy_lines(kelvin=T)``.  Only a
first-order saddle that joins both quenched ends reads "checked: ..."; anything
else is "not confirmed", with the tools' own reason.

The record keeps the time, the bonds formed and broken, both quenched
structures as the exact text handed on, a ledger snapshot (W, into the
molecule, T_kin) and two labels read off the MD log at the after frame:
*hand* (the hand down, coasting, or up for less than 200 fs) and *hot* (the
100 fs mean kinetic temperature above T + 2 T sqrt(2 / N_dof)).

Not under GFN-FF: its topology is fixed, so no bond can change.
"""
from __future__ import annotations

from typing import Any, Callable, Dict, List, Optional, Sequence

import numpy as np

from . import climb as _climb
from . import editor_saddle_press as _press
from . import gfn_optimize as _gfn
from . import imd as _imd
from . import saddle as _saddle
from . import saddle_joins as _joins

#: The engine's accuracy for the quench (the MD's).
ACCURACY = 0.1
#: The quench: L-BFGS until the largest gradient component is below this
#: (Hartree/Bohr), at most :data:`QUENCH_STEPS` iterations.
QUENCH_GRADIENT = 1e-4
QUENCH_STEPS = 2000
#: Methods whose topology is fixed: no Check step.
FIXED_TOPOLOGY = ('gfnff',)


def offered(method: str) -> bool:
    """Whether the Check step exists for *method*."""
    return str(method) not in FIXED_TOPOLOGY


def quench(engine: Callable[[np.ndarray], Any], bohr: np.ndarray
           ) -> Dict[str, Any]:
    """The nearest minimum of *bohr* on *engine*, without a hand:
    ``{'bohr', 'energy', 'converged', 'steps'}``."""
    from scipy.optimize import minimize
    shape = np.asarray(bohr, dtype=float).shape

    def value(flat):
        energy, gradient = engine(flat.reshape(shape))
        return float(energy), np.asarray(gradient, dtype=float).ravel()

    got = minimize(value, np.asarray(bohr, dtype=float).ravel(), jac=True,
                   method='L-BFGS-B',
                   options={'maxiter': QUENCH_STEPS, 'gtol': QUENCH_GRADIENT,
                            'ftol': 1e-14})
    _e, gradient = value(got.x)
    return {'bohr': got.x.reshape(shape), 'energy': float(got.fun),
            'converged': bool(np.abs(gradient).max() <= QUENCH_GRADIENT),
            'steps': int(got.nit)}


def _xyz(symbols: Sequence[str], bohr: np.ndarray, comment: str) -> str:
    return _climb.xyz_document(symbols, np.asarray(bohr) * _imd.BOHR, comment)


def _reason(out: Dict[str, Any]) -> str:
    """Why a band hand-off did not end in a checked saddle, in its tools' words."""
    landed = out.get('landed') or {}
    if out.get('route') == 'stopped':
        return 'stopped'
    if not landed.get('ok'):
        return 'the quenched ends did not minimise under xtb'
    if not landed.get('differs'):
        return 'under xtb both quenched ends relax to the same bonds'
    found = out.get('found') or {}
    if not found.get('ok'):
        return str(found.get('status') or 'the band did not run')
    said = _saddle.verdict(found.get('imaginary'), 'What it reached')
    if not said['first_order']:
        return ' '.join(said['lines'][:1]) or 'not a first-order saddle'
    lines = _joins.lines_for(out.get('joins'), True)
    return ' '.join(lines[:1]) or 'the saddle does not join both ends'


def check_frames(symbols: Sequence[str], numbers: Sequence[int],
                 before: np.ndarray, after: np.ndarray, *, method: str,
                 charge: int = 0, uhf: int = 0, solvent: Optional[str] = None,
                 kelvin: float = 298.15,
                 make_engine: Optional[Callable[..., Any]] = None,
                 band: Optional[Callable[..., Dict[str, Any]]] = None,
                 barrier: Optional[Callable[..., Any]] = None,
                 should_stop: Optional[Callable[[], bool]] = None,
                 ) -> Dict[str, Any]:
    """Quench *before* and *after* (Bohr) hand-free on a new engine, compare
    their graphs, and hand a changed pair to the band and barrier tools.
    *make_engine*, *band* and *barrier* default to the editor's
    (``climb._make_gradients`` on one thread, ``band_after_release``,
    ``joins_and_barrier``)."""
    settings = {'method': str(method), 'charge': int(charge),
                'uhf': int(uhf), 'solvent': solvent}
    record: Dict[str, Any] = {'settings': settings, 'kelvin': float(kelvin),
                              'result': None, 'reason': '', 'barrier': [],
                              'formed': [], 'broken': [],
                              'symbols': list(symbols)}
    if not offered(method):
        record.update(result='not offered',
                      reason='GFN-FF keeps its bonds fixed')
        return record
    make_engine = make_engine or _climb._make_gradients
    quenched = []
    for name, bohr in (('before', before), ('after', after)):
        bohr = np.asarray(bohr, dtype=float)
        engine = make_engine(list(numbers), bohr, method, charge, uhf,
                             solvent, 1, accuracy=ACCURACY)
        got = quench(engine, bohr)
        record[f'{name}_converged'] = got['converged']
        quenched.append(_xyz(symbols, got['bohr'],
                             f'MD {name} frame, quenched without the hand'))
        if should_stop is not None and should_stop():
            record.update(result='stopped', reason='stopped')
            return record
    record['quenched_before'], record['quenched_after'] = quenched
    first, second = (_gfn.bond_graph(one) for one in quenched)
    record['formed'] = sorted(tuple(p) for p in second - first)
    record['broken'] = sorted(tuple(p) for p in first - second)
    if first == second:
        record.update(result='no change',
                      reason='the quenched frames have the same bonds')
        return record
    band = band or _press.band_after_release
    barrier = barrier or _press.joins_and_barrier
    record['handed'] = (quenched[0], quenched[1])
    out = band(quenched[0], quenched[1], method, charge=charge, uhf=uhf,
               solvent=solvent, should_stop=should_stop)
    record['band'] = {'route': out.get('route')}
    found = out.get('found') or {}
    first_order = bool(found.get('ok')) and _saddle.verdict(
        found.get('imaginary'), 'What it reached')['first_order']
    if out.get('route') == 'band' and first_order:
        _joins, lines = barrier(found, quenched, method, kelvin=kelvin,
                                check=False, joins=out.get('joins'),
                                charge=charge, uhf=uhf, solvent=solvent,
                                should_stop=should_stop)
        record.update(result='checked', barrier=list(lines),
                      saddle=found.get('xyz'))
        return record
    record.update(result='not confirmed', reason=_reason(out))
    return record


def check_session(session: Any, symbols: Sequence[str],
                  numbers: Sequence[int], before_step: int, after_step: int,
                  **ask: Any) -> Dict[str, Any]:
    """:func:`check_frames` on two steps of an ``imd_hand.HandSession``'s
    log (the coordinates after that many steps), with the labels and the
    ledger snapshot of the after frame.  *ask*: as :func:`check_frames`;
    *kelvin* defaults to the run's."""
    ask.setdefault('kelvin', session.kelvin)
    record = check_frames(symbols, numbers, session.positions_at(before_step),
                          session.positions_at(after_step), **ask)
    record.update(record_labels(session, after_step))
    record['steps'] = (int(before_step), int(after_step))
    return record


def record_labels(session: Any, step: int) -> Dict[str, Any]:
    """Time, labels and ledger snapshot at *step* of the session's log."""
    at = session.records[int(step) - 1] if int(step) > 0 else None
    if at is None:
        return {'time_fs': 0.0, 'hand': False, 'hot': False,
                'ledger': {'W': 0.0, 'W_mol': 0.0, 'T_kin': None}}
    return {'time_fs': int(step) * session.dt_fs, 'hand': bool(at['hand']),
            'hot': bool(at['hot']),
            'ledger': {'W': at['W'], 'W_mol': at['W_mol'],
                       'T_kin': at['T_kin']}}


def headline(record: Dict[str, Any]) -> List[str]:
    """What the result reads: the line, then the details."""
    result = record.get('result')
    symbols = record.get('symbols')
    labels = [name for name in ('hand', 'hot') if record.get(name)]
    tag = f' [{", ".join(labels)}]' if labels else ''
    bonds = []
    for word, pairs in (('formed', record.get('formed')),
                        ('broken', record.get('broken'))):
        if pairs:
            bonds.append(f'{word} ' + ', '.join(_gfn.pair_named(p, symbols)
                                                for p in pairs))
    said = '; '.join(bonds)
    if result == 'checked':
        lines = record.get('barrier') or []
        head = 'checked: ' + (lines[0] if lines else 'a first-order saddle '
                              'joins both quenched ends')
    elif result == 'not confirmed':
        head = f'not confirmed: {record.get("reason")}'
    elif result == 'no change':
        head = 'no change: the quenched frames have the same bonds'
    else:
        head = f'Check step {result}: {record.get("reason")}'
    ledger = record.get('ledger') or {}
    details = [said] if said else []
    if ledger.get('T_kin') is not None:
        details.append(
            f'at {record.get("time_fs", 0.0) / 1000:.3f} ps: cursor work '
            f'{ledger["W"] * _imd.KCAL:+.2f} kcal/mol, '
            f'{ledger["W_mol"] * _imd.KCAL:+.2f} into the molecule, T_kin '
            f'{ledger["T_kin"]:.0f} K')
    if labels:
        details.append('labels: ' + ', '.join(labels))
    details.extend(record.get('barrier') or [])
    return [head + tag] + details
