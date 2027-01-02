"""The MD hand: a thermal carrier between the cursor and the held atom.

A hand that pulls with a capped spring is a force source: it keeps its full
force however fast the atom already moves, so a fast cursor puts work into the
molecule at an unbounded rate and the saturated spring stores up to its cap
times the lead.  Here the hand is an actuator with a force-velocity law
instead.  Per held atom a, in the hand frame (Bohr):

* the cursor c: the user's input after the clamp at :data:`REACH_A` from the
  held atom's current frame position;
* the carrier b: an overdamped Langevin particle at the bath temperature T
  with mobility mu = v_a / F, v_a = Ma sqrt(kT / m_a), on its own random
  stream;
* the drive U_d = h(|c - b|; k, F) and the trap U_t = h(|b - y_a(x)|; k, 2F),
  with the Huber form h(r; k, C) = k r^2 / 2 for k r <= C, C r - C^2 / 2k
  beyond (:func:`huber`).

k is ``climb.STEER_SPRING``; F is the Grip share times what a bond holds
(``gfn_optimize.A_BOND_HOLDS``, 110 kcal/mol/A).  Unloaded the carrier
follows the cursor at about v_a; against a load f it moves at v_a (1 - f/F)
and stalls at F.  Its dashpot carries its own noise (variance 2 mu kT), so a
still hand is an equilibrium bath: without that noise the follower is
feedback without fluctuation and cools the molecule.

Frame.  y(x) = (x - xbar_w) R(x) + origin, R the weighted Kabsch rotation of
the frame atoms onto their positions at the grab.  The frame atoms are the
first usable set of: heavy atoms not held, all atoms not held, heavy atoms,
all atoms (usable: at least three weighted atoms whose second singular value
is above 1e-3 of the first); weights are their masses, zero elsewhere.  The
force on the atoms is the exact gradient of U_t through y(x), with zero net
force and zero net torque (:func:`frame_force`).  At every step boundary
the guard reads kappa = g / g_self, g = s2 + d s3 the smallest eigenvalue of
the fit's torque matrix (s the singular values of the fit, d the sign of its
determinant) and g_self = l2 + l3 that of the current frame atoms fitted onto
themselves (their moment about the long axis).  Below 1/2 the frame is
re-anchored onto the current aligned frame atoms: R, the energies, the
picture and the ledger do not change, and the re-anchor is logged by step.
The hand lets go, and says so, when the frame atoms lie on a line, or when
right after a re-anchor the largest hand force on any atom exceeds
:data:`RATIO_LIMIT` times the trap force.

One step, positions fixed at the step boundary: the guard; the user's input
(a new cursor: W += dU_d); the carrier in :data:`N_SUB` sub-steps of dt/8 with
the springs frozen at the step's positions, each sub-step re-reading the
regime at the current b and taking the exact step of that regime (an
Ornstein-Uhlenbeck step where a spring acts harmonically, drift plus diffusion
where both are capped), one 3-vector per held atom per sub-step drawn from
the carrier's stream (Q_grip += d(U_d + U_t), once per step); then one BAOAB
step of :mod:`imd` with b and c fixed (Q: the kinetic change over O with its
rigid projection; W_mol += -dU_t; shadow += d(K + U + U_t) - Q).  Per
trajectory, exactly:

    d(U_d + U_t) = W + Q_grip - W_mol
    d(K + U)     = W_mol + Q + shadow

Grab: c = b = y_a, zero force, no ramp; a Grip of 0 creates no carrier.  Let
go: the drive goes (W -= U_d) and the trap and carrier stay as a passive
dashpot (the coast); the last drive direction u_a = (c - b)/|c - b| is kept
(b - y_a when c = b, nothing when that is zero too).  At each coast boundary
f = max over held atoms of the trap force on the atom along u_a joins a
:data:`COAST_WINDOW_FS` window; the trap goes (W -= U_t) at the first boundary
where that window is full and its mean is below :data:`COAST_SHARE` F, and at
the latest :data:`COAST_MAX_FS` after the let-go.  Stop removes everything at
once (W -= U_d + U_t).  Several held atoms: one carrier each, one frame.

Random streams: the atoms' noise is ``PCG64(seed)`` (:mod:`imd`); the carrier
of atom a draws from its own ``PCG64([seed, a])``, kept for the session, so a
second grab of the same atom continues its stream.

Everything the user asks is applied at a step boundary and logged by step, so
a run is the same to the bit whatever its batching, and :func:`replay_log`
reruns it from its log.  Every step is logged (:meth:`HandSession.record`):
positions, velocities, cursor, carrier, every carrier draw, the frame's
reference version and its re-anchors, U_t, U_d, K, U, W, Q_grip, W_mol, Q,
shadow, the hand force on every atom at both ends of the step, the events and
the let-go direction.  What the viewer shows is read off the newest record
(:func:`shown_values`).

Published relatives: steered MD with a moving restraint (Grubmuller 1996;
Izrailev 1997; Park 2003), extended variables on a stiff spring with their own
thermostat (Maragliano and Vanden-Eijnden 2006), the virtual coupling of haptic
rendering (Colgate 1995); ledger after Sekimoto (1998) and Sivak, Chodera and
Crooks (2013).
"""
from __future__ import annotations

import json
import math
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np

from . import climb as _climb
from . import gfn_optimize as _gfn
from . import imd as _imd

#: Carrier sub-steps per MD step.
N_SUB = 8
#: The springs' stiffness, Hartree/Bohr^2 (``climb.STEER_SPRING``).
SPRING = 0.3
#: What a bond holds, kcal/mol/A (``gfn_optimize.A_BOND_HOLDS``); F = share x this.
BOND_HOLDS = 110.0
#: The Grip share the editor starts at.
SHARE = 0.4
#: The rungs of Ma tried, in order; the editor runs at MA, the rung the
#: benchmark froze.
MA_LADDER = (2.0, 1.0, 0.5)
MA = 1.0
#: How far the cursor may lead the held atom, A (the page's PULL_REACH).
REACH_A = 1.0
#: Below this kappa the frame is re-anchored.
KAPPA_MIN = 0.5
#: Largest hand force on an atom over the trap force, right after a re-anchor.
RATIO_LIMIT = 3.0
#: A frame whose second singular value is below this share of the first is a line.
LINE_WITHIN = 1e-3
#: The coast's window, fs, and the share of F its mean must fall below.
COAST_WINDOW_FS = 50.0
COAST_SHARE = 0.1
#: The longest coast, fs.
COAST_MAX_FS = 500.0
#: The kinetic temperature shown is the mean over this, fs, all atoms.
T_WINDOW_FS = 100.0
#: A record is labelled "hand" while the hand is down, coasting, or up for
#: less than this, fs.
HAND_RECENT_FS = 200.0
#: The sentence under the work numbers.
NOT_A_BARRIER = 'Work along this drag. Not a barrier.'

_FRAME_SETS = ('heavy atoms not held', 'atoms not held', 'heavy atoms',
               'all atoms')


def force_cap(share: float) -> float:
    """F in Hartree/Bohr for a Grip *share* (0 or less: no hand)."""
    return max(0.0, float(share)) * BOND_HOLDS / _imd.KCAL * _imd.BOHR


def huber(r: float, k: float, cap: float) -> Tuple[float, float]:
    """(h, dh/dr) of the Huber spring at distance *r*."""
    if k * r <= cap:
        return 0.5 * k * r * r, k * r
    return cap * r - cap * cap / (2.0 * k), cap


def spread_ok(x: np.ndarray, w: np.ndarray) -> bool:
    """At least three weighted atoms, not on a line."""
    if int((w > 0).sum()) < 3:
        return False
    centre = (w[:, None] * x).sum(0) / w.sum()
    s = np.linalg.svd((x - centre) * np.sqrt(w)[:, None], compute_uv=False)
    return bool(s[1] > LINE_WITHIN * s[0])


def choose_frame(amu: Sequence[float], x: np.ndarray, held: Sequence[int],
                 piece: Optional[Sequence[int]] = None
                 ) -> Tuple[Optional[np.ndarray], Optional[str]]:
    """(weights, which set) of the first usable frame set, or (None, None).

    *piece*: the atoms of the connected piece that holds the held atoms, on
    a structure of several pieces; the frame and its weights are those
    atoms' only, and every other atom weighs zero.  None: every atom."""
    amu = np.asarray(amu, dtype=float)
    free = np.ones(len(amu), dtype=bool)
    free[list(held)] = False
    if piece is not None:
        inside = np.zeros(len(amu), dtype=bool)
        inside[list(piece)] = True
        amu = np.where(inside, amu, 0.0)
        free &= inside
    heavy = amu > 3.5
    for name, keep in zip(_FRAME_SETS, (heavy & free, free, heavy,
                                        np.ones_like(free))):
        w = np.where(keep, amu, 0.0)
        if spread_ok(x, w):
            return w, name
    return None, None


def held_piece(symbols: Sequence[str], angstrom: np.ndarray,
               held: Sequence[int]) -> Optional[List[int]]:
    """The atoms of the connected piece (or pieces) holding *held*; None
    when that is every atom.

    The editor's bond rule (:func:`climb.pieces_in`, through
    :func:`gfn_optimize.bond_graph`: bonded below 1.3 times the sum of the
    two covalent radii).  The hand's frame is fitted to these atoms only:
    fitted across molecules drifting apart it would mean nothing, and its
    trap would pump energy into the molecule not held."""
    count = len(symbols)
    home = list(range(count))

    def root(one: int) -> int:
        while home[one] != one:
            home[one] = home[home[one]]
            one = home[one]
        return one

    for left, right in _gfn.bond_graph(_climb.xyz_document(symbols, angstrom)):
        a, b = root(int(left)), root(int(right))
        if a != b:
            home[a] = b
    tops = {root(int(one)) for one in held}
    piece = [one for one in range(count) if root(one) in tops]
    return None if len(piece) == count else piece


def symbols_of(amu: Sequence[float]) -> List[str]:
    """The element of each mass (amu): the one whose standard mass is
    nearest, which is all the bond rule needs (its covalent radius).

    Only for a session given no symbols: an isotope can read as another
    element (tritium, 3.016, as He), so a caller that knows the elements
    passes them."""
    table = np.asarray(_climb._MASSES[1:], dtype=float)
    return [_climb._SYMBOLS[1 + int(np.argmin(np.abs(table - float(m))))]
            for m in amu]


def fit(x: np.ndarray, w: np.ndarray, ref: np.ndarray
        ) -> Tuple[np.ndarray, np.ndarray, float]:
    """(R, centroid, kappa): the proper rotation taking x about its weighted
    centroid onto the centred *ref*, and the conditioning g / g_self."""
    centroid = (w[:, None] * x).sum(0) / w.sum()
    arm = x - centroid
    U, S, Vt = np.linalg.svd((arm * w[:, None]).T @ ref)
    d = float(np.sign(np.linalg.det(U @ Vt))) or 1.0
    R = (U * np.array([1.0, 1.0, d])) @ Vt
    lam = np.linalg.eigvalsh((arm * w[:, None]).T @ arm)
    g_self = float(lam[0] + lam[1])
    gap = float(S[1] + d * S[2])
    return R, centroid, (gap / g_self if g_self > 0 else 0.0)


def frame_force(yc: np.ndarray, w: np.ndarray, ref: np.ndarray,
                R: np.ndarray, phi: np.ndarray) -> np.ndarray:
    """The lab force on x of an energy whose force on the aligned, centred
    structure *yc* is *phi*: f_i = phi_i - (w_i/W) Phi - w_i alpha x r_i with
    Phi = sum phi, alpha = A^-1 sum y x phi, A = (sum w r.y) 1 - sum w y r^T,
    turned back by R^T.  Net force and torque are zero."""
    if not phi.any():
        return np.zeros_like(phi)
    total = phi.sum(0)
    torque = np.cross(yc, phi).sum(0)
    A = (float((w[:, None] * ref * yc).sum()) * np.eye(3)
         - np.einsum('n,ni,nj->ij', w, yc, ref))
    alpha = np.linalg.solve(A, torque)
    f = phi - (w / w.sum())[:, None] * total - w[:, None] * np.cross(alpha, ref)
    return f @ R.T


def carrier_substep(b: np.ndarray, springs: Sequence[Tuple[np.ndarray, float]],
                    k: float, mu: float, kT: float, h: float,
                    xi: np.ndarray) -> np.ndarray:
    """One exact sub-step of the carrier at *b* for springs frozen at their
    anchors: an Ornstein-Uhlenbeck step about the regime's minimum where a
    spring is harmonic, drift plus diffusion where every spring is capped.
    *springs* are (anchor, cap) pairs, the regime read at *b*."""
    stiff, pull, capped = 0.0, np.zeros(3), np.zeros(3)
    for anchor, cap in springs:
        d = b - anchor
        r = float(np.sqrt(d @ d))
        if k * r <= cap:
            stiff += k
            pull = pull + k * anchor
        else:
            capped = capped + cap * d / r
    if stiff > 0.0:
        centre = (pull - capped) / stiff
        decay = math.exp(-mu * stiff * h)
        spread = math.sqrt(kT / stiff * -math.expm1(-2.0 * mu * stiff * h))
        return centre + (b - centre) * decay + spread * xi
    return b - mu * capped * h + math.sqrt(2.0 * mu * kT * h) * xi


def clamp(target: np.ndarray, at: np.ndarray, reach: float
          ) -> Tuple[np.ndarray, bool]:
    """*target* pulled back to within *reach* of *at* (the page's clamp)."""
    d = target - at
    r = float(np.sqrt(d @ d))
    if r <= reach:
        return np.array(target, dtype=float), False
    return at + d * (reach / r), True


class HandSession(_imd.Session):
    """:class:`imd.Session` with the hand of this module and its ledger.

    Changes are asked with :meth:`ask` (from any thread; *at* names the
    step boundary, default the next one): ``grab`` (held atoms, share, Ma),
    ``move`` (cursor per held atom, frame Bohr, before the clamp),
    ``let_go``, ``stop``, ``kelvin``, ``friction``.  *log*: keep every
    step's record (:attr:`records`); off, only the newest is kept.
    *symbols*: the elements, for the bond rule of a grab that names no
    piece; without them they are read from the masses (:func:`symbols_of`).
    """

    def __init__(self, masses: Sequence[float], bohr: np.ndarray,
                 engine: Callable[[np.ndarray], Tuple[float, np.ndarray]], *,
                 kelvin: float, friction: float = _imd.FRICTION,
                 dt_fs: float = _imd.DT_FS, seed: int = 0, rigid: bool = True,
                 velocities: Optional[np.ndarray] = None, log: bool = True,
                 symbols: Optional[Sequence[str]] = None):
        super().__init__(masses, bohr, engine, kelvin=kelvin,
                         friction=friction, dt_fs=dt_fs, seed=seed,
                         rigid=rigid, velocities=velocities, ramp_fs=0.0,
                         hold_friction=None)
        self.keep_log = bool(log)
        self.symbols = None if symbols is None else [str(s) for s in symbols]
        self.carriers: Dict[int, np.random.Generator] = {}
        self.ask_count = 0
        self.u_t = 0.0
        self.f_h0 = np.zeros_like(self.x)
        self.ledger = {'W': 0.0, 'Q_grip': 0.0, 'W_mol': 0.0, 'Q': 0.0,
                       'shadow': 0.0}
        self.hand_gone_at: Optional[int] = None
        self.recent_T: List[float] = []
        self.window_steps = max(1, int(round(T_WINDOW_FS / self.dt_fs)))
        self.header = {
            'masses': self.amu.tolist(), 'x0': self.x.tolist(),
            'v0': self.v.tolist(), 'seed': self.seed,
            'kelvin': self.kelvin, 'friction': self.friction,
            'dt_fs': self.dt_fs, 'rigid': self.rigid, 'n_sub': N_SUB,
            'velocities_given': velocities is not None,
            'spring': SPRING, 'reach_A': REACH_A, 'dof': self.dof}
        if self.symbols is not None:
            self.header['symbols'] = self.symbols
        self.start_energy = self.kinetic() + self.u
        self.records: List[Dict[str, Any]] = []
        self.last: Optional[Dict[str, Any]] = None
        self.closing: List[Dict[str, Any]] = []
        self._pending: Dict[str, Any] = {}

    def scale_velocities(self, factor: float) -> None:
        """Start the run with its drawn velocities times *factor* (before the
        first step only; the log says so and a replay does the same)."""
        if self.step:
            raise ValueError('only before the first step')
        self.v = self.v * float(factor)
        self.header['v_scale'] = float(factor)
        self.header['v0'] = self.v.tolist()
        self.start_energy = self.kinetic() + self.u

    def release_now(self, reason: str = 'stop') -> None:
        """Take the hand away now, between steps (the MD's own Stop): its
        stored energy goes back as work and the event is logged under
        ``closing``."""
        if self.hand is None:
            return
        self._pending = {}
        self._remove('stop', self._geometry(self.x)[2], reason)
        if self.last is not None:
            self.last = dict(self.last, **self.ledger, U_t=0.0, U_d=0.0,
                             U_t0=0.0, held=[], phase=None,
                             events=self._pending.get('events', []),
                             closing=True)
            self.closing.append(self.last)
        self._pending = {}

    # -- what it shows -------------------------------------------------------

    def shown(self) -> np.ndarray:
        if self.view is None:
            return self.x.copy()
        R, origin, w = self.view
        centroid = (w[:, None] * self.x).sum(0) / w.sum()
        return (self.x - centroid) @ R + origin

    def held(self) -> List[int]:
        return list(self.hand['held']) if self.hand else []

    def phase(self) -> Optional[str]:
        return self.hand['phase'] if self.hand else None

    # -- asking ----------------------------------------------------------------

    def ask(self, kind: str, payload: Any = None,
            at: Optional[int] = None) -> None:
        """Queue a change for the boundary of step *at* (default: the next).
        A later live move replaces a waiting live one."""
        with self.lock:
            if kind == 'move' and at is None:
                self.asked = [one for one in self.asked
                              if not (one[2] == 'move' and one[4])]
            self.ask_count += 1
            self.asked.append((self.step if at is None else int(at),
                               self.ask_count, kind, payload, at is None))

    def _due(self) -> List[Tuple]:
        with self.lock:
            due = sorted((one for one in self.asked if one[0] <= self.step),
                         key=lambda one: (one[0], one[1]))
            self.asked = [one for one in self.asked if one[0] > self.step]
        return due

    # -- the hand's geometry -------------------------------------------------

    def _geometry(self, x: np.ndarray) -> Tuple[np.ndarray, np.ndarray,
                                                np.ndarray, np.ndarray, float]:
        """(R, centroid, y, y centred, kappa) of the hand's frame at *x*."""
        hand = self.hand
        if not self.rigid:
            return np.eye(3), np.zeros(3), x.copy(), x.copy(), 1.0
        R, centroid, kappa = fit(x, hand['w'], hand['ref'])
        yc = (x - centroid) @ R
        return R, centroid, yc + hand['origin'], yc, kappa

    def _springs(self, y: np.ndarray, b: Optional[Dict[int, np.ndarray]] = None
                 ) -> Tuple[float, float, np.ndarray, Dict[int, np.ndarray]]:
        """(U_t, U_d, phi on y, trap force on each held atom) at frame *y*."""
        hand = self.hand
        b = hand['b'] if b is None else b
        k, F = hand['k'], hand['F']
        u_t = u_d = 0.0
        phi = np.zeros_like(y)
        trap: Dict[int, np.ndarray] = {}
        for a in hand['held']:
            d = b[a] - y[a]
            r = float(np.sqrt(d @ d))
            energy, slope = huber(r, k, 2.0 * F)
            u_t += energy
            trap[a] = slope * d / r if r > 0.0 else np.zeros(3)
            phi[a] += trap[a]
            c = hand['c'].get(a)
            if c is not None:
                e = c - b[a]
                u_d += huber(float(np.sqrt(e @ e)), k, F)[0]
        return u_t, u_d, phi, trap

    def _force(self, x: np.ndarray) -> Tuple[float, float, np.ndarray,
                                             Dict[int, np.ndarray]]:
        """(U_t, U_d, lab force on x, trap forces) of the hand at *x*."""
        R, centroid, y, yc, _kappa = self._geometry(x)
        u_t, u_d, phi, trap = self._springs(y)
        if self.rigid:
            f = frame_force(yc, self.hand['w'], self.hand['ref'], R, phi)
            self.view = (R, self.hand['origin'], self.hand['w'])
        else:
            f = phi
        return u_t, u_d, f, trap

    # -- the protocol, at a boundary -------------------------------------------

    def _event(self, kind: str, **more: Any) -> None:
        self._pending.setdefault('events', []).append(
            {'kind': kind, 'step': self.step, **_plain(more)})

    def _remove(self, kind: str, y: np.ndarray, reason: str = '') -> None:
        """Take the hand away at a boundary, its stored energy handed back."""
        u_t, u_d, _phi, _trap = self._springs(y)
        if kind == 'trap_off':
            self.ledger['W'] -= u_t
        else:
            self.ledger['W'] -= u_t + u_d
        self._event(kind, reason=reason, held=self.hand['held'])
        self.hand = None
        self.hand_gone_at = self.step
        self.u_t, self.f_h0 = 0.0, np.zeros_like(self.x)

    def _guard(self) -> None:
        hand = self.hand
        if hand is None or not self.rigid:
            return
        if not spread_ok(self.x, hand['w']):
            R, c, y, yc, k = self._geometry(self.x)
            self._remove('auto_release', y, 'the frame atoms lie on a line')
            return
        R, centroid, y, yc, kappa = self._geometry(self.x)
        if kappa >= KAPPA_MIN:
            return
        before = self._springs(y)[0]
        hand['ref'] = (self.x - centroid) @ R
        hand['version'] += 1
        R2, c2, y2, yc2, kappa2 = self._geometry(self.x)
        u_t, _u_d, phi, trap = self._springs(y2)
        self._pending.setdefault('reanchors', []).append(
            {'step': self.step, 'kappa': kappa, 'kappa_after': kappa2,
             'dU': u_t - before, 'version': hand['version']})
        f = frame_force(yc2, hand['w'], hand['ref'], R2, phi)
        biggest = float(np.sqrt((f * f).sum(1)).max())
        pull = max((float(np.sqrt(t @ t)) for t in trap.values()), default=0.0)
        if biggest > RATIO_LIMIT * pull:
            self._remove('auto_release', y2,
                         'the hand force on an atom exceeds three times the '
                         'trap force after a re-anchor')

    def _grab(self, payload: Any) -> None:
        held, share, ma = payload[:3]
        held = [int(i) for i in held]
        # A fourth entry: the held atoms' piece of a structure of several
        # (taken at the grab, kept until the next one); None is every atom.
        piece = ([int(i) for i in payload[3]] if len(payload) > 3
                 and payload[3] is not None else None)
        if self.hand is not None:
            self._remove('stop', self._geometry(self.x)[2], 'a new grab')
        F = force_cap(share)
        if F <= 0.0 or not held:
            self._event('grab', held=held, share=float(share), carrier=False)
            return
        frame = self.shown()
        if self.rigid:
            if len(payload) <= 3:
                # No piece given: the held atoms' own, so the frame never
                # spans a molecule that is not held.
                piece = held_piece(self.symbols or symbols_of(self.amu),
                                   frame * _imd.BOHR, held)
            w, which = choose_frame(self.amu, frame, held, piece)
            if w is None:
                self._event('refused', held=held,
                            reason='no three frame atoms off a line')
                return
            origin = (w[:, None] * frame).sum(0) / w.sum()
            ref = frame - origin
        else:
            w, which, origin, ref = None, 'lab', np.zeros(3), None
        self.hand = {'held': held, 'w': w, 'set': which, 'origin': origin,
                     'ref': ref, 'version': 0, 'k': SPRING, 'F': F,
                     'share': float(share), 'ma': float(ma), 'phase': 'down',
                     'since': self.step, 'c': {}, 'b': {}, 'u': {},
                     'window': [], 'let_go_at': None}
        y = self._geometry(self.x)[2]
        for a in held:
            self.hand['b'][a] = y[a].copy()
            self.hand['c'][a] = y[a].copy()
            if a not in self.carriers:
                self.carriers[a] = np.random.Generator(
                    np.random.PCG64([self.seed, a]))
        u_t, u_d, f, _trap = self._force(self.x)
        more = {} if piece is None else {'piece': piece}
        self._event('grab', held=held, share=float(share), ma=float(ma),
                    carrier=True, frame=which, U_t=u_t, U_d=u_d,
                    f_hand=f, **more)

    def _move(self, payload: Any) -> None:
        hand = self.hand
        if hand is None or hand['phase'] != 'down':
            return
        targets = np.asarray(payload, dtype=float).reshape(-1, 3)
        y = self._geometry(self.x)[2]
        before = self._springs(y)[1]
        clamped = []
        for a, aim in zip(hand['held'], targets):
            hand['c'][a], cut = clamp(aim, y[a], REACH_A / _imd.BOHR)
            clamped.append(cut)
        self.ledger['W'] += self._springs(y)[1] - before
        self._pending['input'] = {'target': targets.tolist(),
                                  'clamped': clamped}

    def _let_go(self) -> None:
        hand = self.hand
        if hand is None or hand['phase'] != 'down':
            return
        y = self._geometry(self.x)[2]
        u_d = self._springs(y)[1]
        for a in hand['held']:
            d = hand['c'][a] - hand['b'][a]
            r = float(np.sqrt(d @ d))
            if r == 0.0:
                d = hand['b'][a] - y[a]
                r = float(np.sqrt(d @ d))
            hand['u'][a] = d / r if r > 0.0 else np.zeros(3)
        self.ledger['W'] -= u_d
        hand['c'] = {}
        hand['phase'] = 'coast'
        hand['let_go_at'] = self.step
        self._event('let_go', direction=[hand['u'][a] for a in hand['held']])

    def _coast(self) -> None:
        hand = self.hand
        if hand is None or hand['phase'] != 'coast':
            return
        y = self._geometry(self.x)[2]
        trap = self._springs(y)[3]
        f = max(float(trap[a] @ hand['u'][a]) for a in hand['held'])
        hand['window'].append(f)
        full = int(round(COAST_WINDOW_FS / self.dt_fs))
        hand['window'] = hand['window'][-full:]
        settled = (len(hand['window']) >= full
                   and float(np.mean(hand['window'])) < COAST_SHARE * hand['F'])
        late = self.step - hand['let_go_at'] >= int(round(COAST_MAX_FS
                                                          / self.dt_fs))
        if settled or late:
            self._remove('trap_off', y, 'settled' if settled else
                         f'{COAST_MAX_FS:g} fs after let-go')

    def _carrier(self) -> None:
        hand = self.hand
        y = self._geometry(self.x)[2]
        u_t0, u_d0, _phi, _trap = self._springs(y)
        kT = _imd.KB * self.kelvin
        h = self.dt / N_SUB
        k, F = hand['k'], hand['F']
        draws = {}
        for a in hand['held']:
            mu = hand['ma'] * math.sqrt(kT / float(self.m[a, 0])) / F
            springs = [(y[a], 2.0 * F)]
            if hand['c'].get(a) is not None:
                springs.insert(0, (hand['c'][a], F))
            b = hand['b'][a]
            drawn = self.carriers[a].standard_normal((N_SUB, 3))
            for xi in drawn:
                b = carrier_substep(b, springs, k, mu, kT, h, xi)
            hand['b'][a] = b
            draws[a] = drawn
        u_t1, u_d1, _phi, _trap = self._springs(y)
        self.ledger['Q_grip'] += (u_t1 + u_d1) - (u_t0 + u_d0)
        self._pending['draws'] = [draws[a] for a in hand['held']]

    def _boundary(self) -> None:
        """The guard, what was asked, the coast, the carrier and the hand's
        force at the step's start, positions fixed."""
        self._pending = {}
        self._guard()
        for at, _n, kind, payload, _live in self._due():
            if kind == 'grab':
                self._grab(payload)
            elif kind == 'move':
                self._move(payload)
            elif kind == 'let_go':
                self._let_go()
            elif kind in ('stop', 'escape'):
                if self.hand is not None:
                    self._remove('stop', self._geometry(self.x)[2], kind)
            elif kind == 'kelvin':
                self.kelvin = float(payload)
            elif kind == 'friction':
                self.friction = float(payload)
            else:
                continue
            self.protocol.append({'step': self.step, 'asked': at,
                                  'kind': kind, 'payload': _plain(payload)})
        self._coast()
        if self.hand is not None:
            self._carrier()
            self.u_t, _u_d, self.f_h0, _trap = self._force(self.x)
        else:
            self.u_t, self.f_h0 = 0.0, np.zeros_like(self.x)

    # -- the integrator ------------------------------------------------------

    def _one(self) -> None:
        self._boundary()
        start = self.kinetic() + self.u + self.u_t
        u_t0 = self.u_t
        half = 0.5 * self.dt
        self.v = self.v + half * (self.f_u + self.f_h0) / self.m     # B
        self.x = self.x + half * self.v                              # A
        gamma = self._gamma()
        heat = 0.0
        if gamma > 0.0:                                              # O
            before = self.kinetic()
            c1 = float(np.exp(-gamma * self.dt))
            noise = (self.rng.standard_normal(self.x.shape)
                     * np.sqrt(_imd.KB * self.kelvin / self.m))
            self.v = c1 * self.v + float(np.sqrt(1.0 - c1 * c1)) * noise
            if self.rigid:
                self.basis = self._basis()
                self.v = _imd.without_rigid(self.v, self.basis, self.root)
            heat = self.kinetic() - before
            self.heat += heat
        self.x = self.x + half * self.v                              # A
        self.u, gradient = self.engine(self.x)
        self.f_u = -np.asarray(gradient, dtype=float).reshape(-1, 3)
        self.basis = self._basis()
        if self.hand is not None:
            u_t1, u_d, f_h1, _trap = self._force(self.x)
        else:
            u_t1, u_d, f_h1 = 0.0, 0.0, np.zeros_like(self.x)
        self.f_h, self.u_h = f_h1, u_t1
        self.v = self.v + half * (self.f_u + f_h1) / self.m          # B
        self.ledger['W_mol'] -= u_t1 - u_t0
        self.ledger['Q'] += heat
        self.ledger['shadow'] += (self.kinetic() + self.u + u_t1) - start - heat
        self.u_t = u_t1
        self.step += 1
        self._record(u_t0, u_d, f_h1)

    def _record(self, u_t0: float, u_d: float, f_h1: np.ndarray) -> None:
        hand, pending = self.hand, self._pending
        t_now = self.temperature()
        self.recent_T.append(t_now)
        self.recent_T = self.recent_T[-self.window_steps:]
        t_mean = float(np.mean(self.recent_T))
        down = hand is not None
        recent = (self.hand_gone_at is not None and (self.step - 1
                  - self.hand_gone_at) * self.dt_fs < HAND_RECENT_FS)
        one = {
            'step': self.step - 1, 'x': self.x.copy(), 'v': self.v.copy(),
            'kelvin': self.kelvin, 'friction': self.friction,
            'held': self.held(), 'phase': self.phase(),
            'cursor': ([hand['c'][a].copy() for a in hand['held']]
                       if down and hand['phase'] == 'down' else None),
            'input': pending.get('input'),
            'b': [hand['b'][a].copy() for a in hand['held']] if down else None,
            'draws': pending.get('draws'),
            'ref_version': hand['version'] if down else None,
            'reanchors': pending.get('reanchors', []),
            'events': pending.get('events', []),
            'let_go_dir': ([hand['u'][a].copy() for a in hand['held']]
                           if down and hand['phase'] == 'coast' else None),
            'U_t0': u_t0, 'U_t': self.u_t, 'U_d': u_d,
            'K': self.kinetic(), 'U': self.u,
            'f_hand0': self.f_h0.copy() if down else None,
            'f_hand1': f_h1.copy() if down else None,
            'T_inst': t_now, 'T_kin': t_mean,
            'hand': bool(down or recent),
            'hot': bool(t_mean > self.kelvin + 2.0 * self.kelvin
                        * math.sqrt(2.0 / max(1, self.dof))),
            **dict(self.ledger)}
        self.last = one
        if self.keep_log:
            self.records.append(one)

    # -- reading it back -------------------------------------------------------

    def molecule_energy(self) -> float:
        """K + U now minus at the start, Hartree."""
        return self.kinetic() + self.u - self.start_energy

    def log(self) -> Dict[str, Any]:
        """The whole run: its start, its protocol and every step."""
        return {'header': dict(self.header), 'protocol': list(self.protocol),
                'steps': list(self.records), 'closing': list(self.closing),
                'ledger': dict(self.ledger)}

    def log_json(self) -> str:
        """:meth:`log` as JSON; floats are written to round-trip exactly."""
        return json.dumps(_plain(self.log()))

    def positions_at(self, step: int) -> np.ndarray:
        """The dynamics' coordinates after *step* steps, Bohr (from the log)."""
        if int(step) <= 0:
            return np.array(self.header['x0'], dtype=float)
        return np.array(self.records[int(step) - 1]['x'], dtype=float)


def _plain(value: Any) -> Any:
    """Lists, numbers and strings, for JSON and for the protocol."""
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, dict):
        return {str(k): _plain(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_plain(one) for one in value]
    return value


def drive(masses: Sequence[float], bohr: np.ndarray, engine: Callable, *,
          steps: int, seed: int, velocities: Optional[np.ndarray] = None,
          kelvin: float = 300.0, friction: float = 1.0,
          dt_fs: float = _imd.DT_FS, held: Sequence[int] = (),
          grab_step: Optional[int] = None, share: float = SHARE,
          ma: float = MA, cursor: Optional[Mapping[int, Any]] = None,
          let_go_step: Optional[int] = None, stop_step: Optional[int] = None,
          batch: int = 1, rigid: bool = True, log: bool = True) -> HandSession:
    """A scripted run: grab *held* at *grab_step* with *share* and *ma*, send
    each cursor of *cursor* ({step: targets (h, 3) in the frame, Bohr, before
    the clamp}) at its step, let go at *let_go_step*, stop at *stop_step*;
    *steps* steps in batches of *batch*.  Everything is scheduled by step, so
    the batching changes nothing."""
    run = HandSession(masses, bohr, engine, kelvin=kelvin, friction=friction,
                      dt_fs=dt_fs, seed=seed, rigid=rigid,
                      velocities=velocities, log=log)
    if grab_step is not None:
        run.ask('grab', (list(held), float(share), float(ma)), at=grab_step)
    for at in sorted(cursor or {}):
        run.ask('move', np.asarray(cursor[at], dtype=float), at=int(at))
    if let_go_step is not None:
        run.ask('let_go', at=let_go_step)
    if stop_step is not None:
        run.ask('stop', at=stop_step)
    while run.step < int(steps):
        run.run(min(int(batch), int(steps) - run.step))
    return run


def replay_log(log: Mapping[str, Any], engine: Callable, *,
               steps: Optional[int] = None, batch: int = 1) -> HandSession:
    """The run again from its own log (:meth:`HandSession.log` or its JSON
    read back): the same start, seed and protocol, applied at the logged
    steps.  The same to the bit."""
    head = log['header']
    run = HandSession(head['masses'], np.array(head['x0']), engine,
                      kelvin=head['kelvin'], friction=head['friction'],
                      dt_fs=head['dt_fs'], seed=head['seed'],
                      rigid=head['rigid'], symbols=head.get('symbols'),
                      velocities=(np.array(head['v0'])
                                  if head.get('velocities_given', True)
                                  else None))
    if head.get('v_scale') is not None:
        run.scale_velocities(head['v_scale'])
    for one in log['protocol']:
        payload = one['payload']
        if one['kind'] == 'move':
            payload = np.array(payload, dtype=float)
        run.ask(one['kind'], payload, at=int(one['step']))
    total = len(log['steps']) if steps is None else int(steps)
    while run.step < total:
        run.run(min(int(batch), total - run.step))
    return run


# -- what the viewer shows ---------------------------------------------------

def shown_values(record: Mapping[str, Any], start_energy: float = 0.0
                 ) -> Dict[str, float]:
    """The numbers the viewer shows, read off one step's record: T set and
    T_kin over the last 100 fs (K), and the ledger in kcal/mol."""
    kcal = _imd.KCAL
    springs = record['U_t'] + record['U_d']
    return {'T_set': float(record['kelvin']), 'T_kin': float(record['T_kin']),
            'cursor_work': record['W'] * kcal,
            'into_molecule': record['W_mol'] * kcal,
            'in_springs': springs * kcal,
            'lost_in_grip': -record['Q_grip'] * kcal,
            'heat_to_bath': -record['Q'] * kcal,
            'integrator': record['shadow'] * kcal,
            'molecule_change': (record['K'] + record['U'] - start_energy)
            * kcal}


def status_line(values: Mapping[str, float]) -> str:
    """One line: T set, T_kin, the cursor's work and what went into the molecule."""
    return (f'{values["T_set"]:.0f} K | T_kin {values["T_kin"]:.0f} K | hand '
            f'{values["cursor_work"]:.1f} kcal/mol, '
            f'{values["into_molecule"]:.1f} into molecule')


def ledger_lines(values: Mapping[str, float]) -> List[str]:
    """The folded ledger: six lines that add up, then the sentence."""
    v = values
    return [
        f'cursor work {v["cursor_work"]:+.2f} kcal/mol',
        f'into the molecule {v["into_molecule"]:+.2f}',
        f'held in the springs {v["in_springs"]:+.2f}',
        f'lost in the grip {v["lost_in_grip"]:+.2f}',
        f'heat to the bath {v["heat_to_bath"]:+.2f}',
        f'integrator {v["integrator"]:+.3f}',
        ('cursor work = into the molecule + held in the springs + lost in the '
         'grip; into the molecule = its energy change '
         f'{v["molecule_change"]:+.2f} + heat to the bath - integrator'),
        NOT_A_BARRIER]
