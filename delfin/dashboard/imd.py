"""Interactive molecular dynamics: Langevin BAOAB at a given temperature, a hand.

The integrator is BAOAB (Leimkuhler and Matthews 2013): half a kick (B), half a
drift (A), the exact Ornstein-Uhlenbeck step of the bath (O), half a drift, a
new force, half a kick.  For a harmonic mode it samples the positions exactly
at any stable step; the kinetic energy it reports reads low by
(omega dt)^2 / 4 for that mode, which is 2 % for a C-H stretch at 0.5 fs and
the reason the temperature read off the velocities is compared with that
prediction, not with T.  Friction 0 is velocity Verlet, the microcanonical
limit, and draws no random numbers.

The bath is per atom and of one strength for every atom: only a local bath
drains the corner a hand heats (a global rescaling thermostat does not), and a
friction that differed between atoms would not commute with the projection
below.

Projection.  The bath's noise is projected mass-weighted onto the complement
of the rigid motions, and the velocities after every O step, so linear and
angular momentum stay zero (the hand's force needs no projection: it has no
net force or torque, below).  Mass-weighted is what makes
the correction do no work.  A free run then samples exp(-U/kT) / sqrt(det I),
I the inertia tensor about the centre of mass -- not exp(-U/kT); that is the
density a judge has to compare against.

The hand is a capped spring per held atom, a potential:
U_h = k d^2 / 2 up to d = F/k and F d - F^2 / (2k) beyond (the live drag's
law: ``climb.STEER_SPRING`` and the Pull slider's cap), evaluated on the
structure aligned onto the frame shown at the grab: a mass-weighted Kabsch fit
of the non-hydrogen atoms (of all atoms when fewer than three are heavy or
they lie on a line; a frame that included the hydrogens would tilt with every
methyl hop).  U_h is then invariant to rigid motions, its exact gradient
(:func:`aligned_hand`) carries no net force and no torque, and a still hand
samples exp(-(U + U_h)/kT) / sqrt(det I) with the molecule neither drifting
nor turning: it gives way around the held atom.  The cursor and the picture
live in the aligned frame: while a hand is down the structure is shown in the
current fit, and at release that rotation stays as it was; the dynamics'
own coordinates are never rotated.  A moving hand is a protocol.  Every change of the protocol -- a new
target, the cap growing along a ramp, a release -- is made at a step boundary
with the positions fixed, and what it changes U_h by is the work W done on the
system (Jarzynski 1997).  The kinetic energy every O step changes by is the
heat Q exchanged with the bath.  dE - W - Q is the shadow work of the
discretisation (Sivak, Chodera, Crooks 2013): near zero for a healthy run, so
it is the run's own health check.

Steps are counted, never timed: a hand message only queues a change, which the
next step boundary applies and logs by step, so a session replays
bit-identically from its seed and its log whatever the batching or the clock.

The engine has to be deterministic for that: a multi-threaded tblite step is
not bit-reproducible (its parallel sums change the last bits of a gradient from
call to call), so the editor runs the engine on one thread
(``editor_md.THREADS``).

Pure numpy; the engine is injected as a callable ``bohr -> (energy, gradient)``
in Hartree and Hartree/Bohr.  Positions are Bohr, velocities Bohr per atomic
unit of time, masses atomic mass units on the way in.
"""
from __future__ import annotations

import threading
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np

#: Electron masses in an atomic mass unit.
AMU = 1822.888486209
#: Atomic units of time in a femtosecond.
FS = 1.0 / 0.024188843265857
#: Boltzmann's constant in Hartree per kelvin.
KB = 3.166811563e-6
#: Angstrom per Bohr.
BOHR = 0.52917721067
#: kcal/mol per Hartree.
KCAL = 627.509474

#: The step.  An X-H period is 9 to 11 fs; at 0.5 fs a C-H stretch reads 2 %
#: low in kinetic energy (see the module's text).
DT_FS = 0.5
#: Frictions offered, ps^-1.
FRICTIONS = (1.0, 5.0, 20.0)
#: The default friction, ps^-1.
FRICTION = 1.0
#: The hand's spring, Hartree per Bohr squared (``climb.STEER_SPRING``).
SPRING = 0.3
#: How long a new grab takes to reach its full cap, fs (0: at once).
HAND_RAMP_FS = 0.0
#: A uniform friction while a hand is down, ps^-1 (None: the bath's own).
HOLD_FRICTION: Optional[float] = None


def rigid_basis(bohr: np.ndarray, masses: np.ndarray) -> np.ndarray:
    """Orthonormal mass-weighted translations and rotations, shape (k, N, 3).

    *masses* in any unit (only their ratios enter).  Five vectors for a linear
    molecule: whatever the orthogonalisation keeps.
    """
    root = np.sqrt(np.asarray(masses, dtype=float))[:, None]
    x = np.asarray(bohr, dtype=float)
    arm = x - (root ** 2 * x).sum(0) / (root ** 2).sum()
    raw = []
    for axis in range(3):
        one = np.zeros_like(x)
        one[:, axis] = 1.0
        raw.append(one * root)
    for axis in range(3):
        unit = np.zeros(3)
        unit[axis] = 1.0
        raw.append(np.cross(unit, arm) * root)
    kept: List[np.ndarray] = []
    floor = 1e-6 * float(np.sqrt((root ** 2).sum()))
    for one in raw:
        for already in kept:
            one = one - already * float((already * one).sum())
        size = float(np.sqrt((one * one).sum()))
        if size > floor:
            kept.append(one / size)
    return np.array(kept).reshape(len(kept), *x.shape)


def without_rigid(vector: np.ndarray, basis: np.ndarray,
                  root: np.ndarray) -> np.ndarray:
    """*vector* with its rigid motion taken out, mass-weighted.

    For a velocity pass sqrt(m) as *root*: v sqrt(m) is projected onto the
    complement of *basis* and divided again.  For a force pass 1/sqrt(m):
    the same projection of the mass-weighted force F / sqrt(m).
    """
    weighted = vector * root
    for one in basis:
        weighted = weighted - one * float((one * weighted).sum())
    return weighted / root


def frame_weights(masses: Sequence[float], bohr: np.ndarray) -> np.ndarray:
    """The hand frame's weights: the masses of the non-hydrogen atoms, zero
    for hydrogen; all masses when fewer than three atoms are heavy or the
    heavy atoms lie on a line."""
    amu = np.asarray(masses, dtype=float)
    w = np.where(amu > 3.5, amu, 0.0)
    if int((w > 0).sum()) >= 3:
        x = np.asarray(bohr, dtype=float)
        arm = (x - (w[:, None] * x).sum(0) / w.sum()) * np.sqrt(w)[:, None]
        spread = np.linalg.svd(arm, compute_uv=False)
        if spread[1] > 1e-3 * spread[0]:
            return w
    return amu.copy()


def kabsch(x: np.ndarray, w: np.ndarray, ref: np.ndarray
           ) -> Tuple[np.ndarray, np.ndarray]:
    """(R, centroid): the proper rotation that takes x, about its w-weighted
    centroid, onto the w-centred *ref*: (x - centroid) @ R ~ ref."""
    centroid = (w[:, None] * x).sum(0) / w.sum()
    U, _, Vt = np.linalg.svd(((x - centroid) * w[:, None]).T @ ref)
    flip = np.ones(3)
    flip[2] = np.sign(np.linalg.det(U @ Vt)) or 1.0
    return (U * flip) @ Vt, centroid


def aligned_hand(x: np.ndarray, w: np.ndarray, ref: np.ndarray,
                 origin: np.ndarray, held: Sequence[int], target: np.ndarray,
                 k: float, cap: Optional[float]
                 ) -> Tuple[float, np.ndarray, np.ndarray, np.ndarray]:
    """The hand on the aligned structure: (U_h, force on x, R, centroid).

    *ref* is the frame shown at the grab, centred on its w-weighted centroid
    *origin*; *target* is in that frame.  y = (x - centroid) R is fitted onto
    ref; U_h = spring(y + origin).  With phi = -dU_h/dy, Phi = sum phi,
    N = sum y x phi, A = (sum w r.y) 1 - sum w y r^T and alpha = A^-1 N, the
    exact force is f_i = phi_i - (w_i/W) Phi - w_i alpha x r_i, turned back by
    R^T.  Its net force and its torque are zero.
    """
    R, centroid = kabsch(x, w, ref)
    y = (x - centroid) @ R
    energy, phi = spring(y + origin, held, target, k, cap)
    if not phi.any():
        return energy, np.zeros_like(x), R, centroid
    total = phi.sum(0)
    torque = np.cross(y, phi).sum(0)
    A = (float((w[:, None] * ref * y).sum()) * np.eye(3)
         - np.einsum('n,ni,nj->ij', w, y, ref))
    alpha = np.linalg.solve(A, torque)
    f = phi - (w / w.sum())[:, None] * total - w[:, None] * np.cross(alpha, ref)
    return energy, f @ R.T, R, centroid


def spring(x: np.ndarray, held: Sequence[int], target: np.ndarray,
           k: float, cap: Optional[float]) -> Tuple[float, np.ndarray]:
    """Energy and force on *x* of the capped springs; Bohr, Hartree.

    *cap* None is an uncapped Hooke spring; a cap of 0 pulls with nothing."""
    energy = 0.0
    force = np.zeros_like(x)
    if cap is not None and cap <= 0.0:
        return 0.0, force
    for i, aim in zip(held, target):
        d = aim - x[i]
        r = float(np.sqrt(d @ d))
        if r < 1e-14:
            continue
        if cap is None or k * r <= cap:
            energy += 0.5 * k * r * r
            force[i] += k * d
        else:
            energy += cap * r - cap * cap / (2.0 * k)
            force[i] += cap * d / r
    return energy, force


class Session:
    """One run of the dynamics, its hand and its ledger.

    *engine* is called once per step.  The temperature, the friction (ps^-1)
    and the hand may change while it runs, through :meth:`ask`, from another
    thread; each change is applied at the next step boundary and logged with
    the step it was asked at and the step it took effect.  *rigid* projects
    the noise, the hand and the velocities as the module says; off for a model
    that is not rotation-invariant (a set of oscillators), where all 3N
    degrees of freedom count.
    """

    def __init__(self, masses: Sequence[float], bohr: np.ndarray,
                 engine: Callable[[np.ndarray], Tuple[float, np.ndarray]], *,
                 kelvin: float, friction: float = FRICTION,
                 dt_fs: float = DT_FS, seed: int = 0, rigid: bool = True,
                 velocities: Optional[np.ndarray] = None,
                 ramp_fs: float = HAND_RAMP_FS,
                 hold_friction: Optional[float] = HOLD_FRICTION):
        self.engine = engine
        self.amu = np.asarray(masses, dtype=float)
        self.m = (self.amu * AMU)[:, None]
        self.root = np.sqrt(self.m)
        self.x = np.array(bohr, dtype=float).reshape(-1, 3)
        self.dt_fs = float(dt_fs)
        self.dt = self.dt_fs * FS
        self.kelvin = float(kelvin)
        self.friction = float(friction)
        self.rigid = bool(rigid)
        self.seed = int(seed)
        self.ramp_steps = (int(round(float(ramp_fs) / self.dt_fs))
                           if ramp_fs else 0)
        self.hold_friction = hold_friction
        self.rng = np.random.Generator(np.random.PCG64(self.seed))
        self.step = 0
        self.lock = threading.Lock()
        self.asked: List[Tuple[int, str, Any]] = []
        self.protocol: List[Dict[str, Any]] = []
        #: The hand: held atoms, target (Bohr), spring, full cap, grab step,
        #: and the frame it was grabbed in.
        self.hand: Optional[Dict[str, Any]] = None
        #: How the structure is shown: None (as it is), or the rotation and
        #: centroid of the hand's fit -- followed while a hand is down, kept
        #: as it was at release.
        self.view: Optional[Tuple[np.ndarray, np.ndarray]] = None
        self.frame_w = frame_weights(self.amu, bohr)
        self.basis = self._basis()
        self.dof = 3 * len(self.x) - len(self.basis)
        if velocities is None:
            v = (self.rng.standard_normal(self.x.shape)
                 * np.sqrt(KB * self.kelvin / self.m))
            if self.rigid:
                v = without_rigid(v, self.basis, self.root)
        else:
            v = np.array(velocities, dtype=float).reshape(-1, 3)
        self.v = v
        self.u, gradient = engine(self.x)
        self.f_u = -np.asarray(gradient, dtype=float).reshape(-1, 3)
        self.u_h, self.f_h = 0.0, np.zeros_like(self.x)
        self.work = 0.0
        self.heat = 0.0
        self.start_total = self.total()

    # -- what it holds -------------------------------------------------------

    def _basis(self) -> np.ndarray:
        if not self.rigid:
            return np.zeros((0,) + self.x.shape)
        return rigid_basis(self.x, self.amu)

    def kinetic(self, atoms: Optional[Sequence[int]] = None) -> float:
        """Kinetic energy, Hartree (of *atoms* only, when given)."""
        if atoms is None:
            return 0.5 * float((self.m * self.v * self.v).sum())
        pick = list(atoms)
        return 0.5 * float((self.m[pick] * self.v[pick] ** 2).sum())

    def temperature(self) -> float:
        """The kinetic temperature now, K (N_dof = 3N - rigid motions)."""
        return 2.0 * self.kinetic() / (max(1, self.dof) * KB)

    def total(self) -> float:
        """Kinetic + potential + the hand's spring, Hartree."""
        return self.kinetic() + self.u + self.u_h

    def shadow(self) -> float:
        """dE - W - Q since the start, Hartree: the discretisation's share."""
        return self.total() - self.start_total - self.work - self.heat

    def time_fs(self) -> float:
        return self.step * self.dt_fs

    def shown(self) -> np.ndarray:
        """The structure as the picture and the cursor see it, Bohr: the
        coordinates turned by the hand's fit (never the dynamics' own)."""
        if self.view is None:
            return self.x.copy()
        R, origin = self.view
        w = self.frame_w
        centroid = (w[:, None] * self.x).sum(0) / w.sum()
        return (self.x - centroid) @ R + origin

    def angstrom(self) -> np.ndarray:
        return self.shown() * BOHR

    # -- changes, from any thread -------------------------------------------

    def ask(self, kind: str, payload: Any = None) -> None:
        """Queue a change for the next step boundary.

        *kind*: ``grab`` (payload: held, target Bohr (h, 3), cap Hartree/Bohr
        or None, spring or None), ``move`` (target), ``release``, ``kelvin``,
        ``friction``.  A later move replaces a waiting one: only the newest
        target is the hand's.
        """
        with self.lock:
            if kind == 'move':
                self.asked = [one for one in self.asked if one[1] != 'move']
            self.asked.append((self.step, kind, payload))

    def _apply(self, asked_at: int, kind: str, payload: Any) -> None:
        if kind == 'grab':
            held, target, cap, k = payload
            frame = self.shown()
            w = self.frame_w
            origin = (w[:, None] * frame).sum(0) / w.sum()
            self.hand = {'held': [int(i) for i in held],
                         'ref': frame - origin, 'origin': origin,
                         'target': np.array(target, dtype=float).reshape(-1, 3),
                         'cap': None if cap is None else float(cap),
                         'k': float(SPRING if k is None else k),
                         'since': self.step}
        elif kind == 'move' and self.hand is not None:
            self.hand['target'] = np.array(payload, dtype=float).reshape(-1, 3)
        elif kind == 'release':
            self.hand = None
        elif kind == 'kelvin':
            self.kelvin = float(payload)
        elif kind == 'friction':
            self.friction = float(payload)
        else:
            return
        self.protocol.append({'step': self.step, 'asked': asked_at,
                              'kind': kind, 'payload': _plain(payload)})

    def cap_now(self) -> Optional[float]:
        """The hand's cap at this step: the full cap, or its share of the ramp."""
        hand = self.hand
        if hand is None or hand['cap'] is None or self.ramp_steps <= 0:
            return None if hand is None else hand['cap']
        done = (self.step - hand['since']) / float(self.ramp_steps)
        return hand['cap'] * min(1.0, max(0.0, done))

    def _hand_force(self) -> None:
        hand = self.hand
        if hand is None:
            self.u_h, self.f_h = 0.0, np.zeros_like(self.x)
            return
        if not self.rigid:
            self.u_h, self.f_h = spring(self.x, hand['held'], hand['target'],
                                        hand['k'], self.cap_now())
            return
        self.u_h, self.f_h, R, _ = aligned_hand(
            self.x, self.frame_w, hand['ref'], hand['origin'], hand['held'],
            hand['target'], hand['k'], self.cap_now())
        self.view = (R, hand['origin'])

    def _boundary(self) -> None:
        """Apply what was asked and bring the hand up to date, positions fixed:
        whatever that changes the spring's energy by is work done on the
        system."""
        with self.lock:
            waiting, self.asked = self.asked, []
        for asked_at, kind, payload in waiting:
            self._apply(asked_at, kind, payload)
        before = self.u_h
        self._hand_force()
        self.work += self.u_h - before

    def _gamma(self) -> float:
        """The friction now, per atomic unit of time."""
        gamma = self.friction
        if self.hand is not None and self.hold_friction:
            gamma = max(gamma, float(self.hold_friction))
        return gamma * 1e-3 / FS

    # -- the integrator ------------------------------------------------------

    def _one(self) -> None:
        self._boundary()
        half = 0.5 * self.dt
        self.v = self.v + half * (self.f_u + self.f_h) / self.m      # B
        self.x = self.x + half * self.v                              # A
        gamma = self._gamma()
        if gamma > 0.0:                                              # O
            before = self.kinetic()
            c1 = float(np.exp(-gamma * self.dt))
            noise = (self.rng.standard_normal(self.x.shape)
                     * np.sqrt(KB * self.kelvin / self.m))
            self.v = c1 * self.v + float(np.sqrt(1.0 - c1 * c1)) * noise
            if self.rigid:
                self.basis = self._basis()
                self.v = without_rigid(self.v, self.basis, self.root)
            self.heat += self.kinetic() - before
        self.x = self.x + half * self.v                              # A
        self.u, gradient = self.engine(self.x)
        self.f_u = -np.asarray(gradient, dtype=float).reshape(-1, 3)
        self.basis = self._basis()
        # The spring at the new positions: its energy moving with x is the
        # spring working inside the system, not work done on it.
        self._hand_force()
        self.v = self.v + half * (self.f_u + self.f_h) / self.m      # B
        self.step += 1

    def run(self, steps: int,
            should_stop: Optional[Callable[[], bool]] = None) -> int:
        """Up to *steps* steps, asking *should_stop* before each; returns how
        many were taken."""
        taken = 0
        while taken < int(steps):
            if should_stop is not None and should_stop():
                break
            self._one()
            taken += 1
        return taken

    def settings(self) -> Dict[str, Any]:
        """What :func:`replay` needs besides the start, the engine and the log."""
        return {'dt_fs': self.dt_fs, 'seed': self.seed, 'rigid': self.rigid,
                'ramp_fs': self.ramp_steps * self.dt_fs,
                'hold_friction': self.hold_friction}


def _plain(payload: Any) -> Any:
    """A log entry's payload as lists and numbers (JSON-ready)."""
    if isinstance(payload, np.ndarray):
        return payload.tolist()
    if isinstance(payload, (list, tuple)):
        return [_plain(one) for one in payload]
    return payload


def replay(masses: Sequence[float], bohr: np.ndarray, engine, *,
           kelvin: float, friction: float, protocol: Sequence[Dict[str, Any]],
           steps: int, **settings: Any) -> Session:
    """The session again from its start, its settings and its log.

    Each logged change is applied at the step it took effect, so the run is
    the same run to the bit, whatever batching or clock the original had.
    *kelvin* and *friction* are those it started with.
    """
    run = Session(masses, bohr, engine, kelvin=kelvin, friction=friction,
                  **settings)
    pending = sorted(protocol, key=lambda one: one['step'])
    at = 0
    while run.step < int(steps):
        while at < len(pending) and pending[at]['step'] <= run.step:
            one = pending[at]
            payload = one['payload']
            if one['kind'] == 'grab':
                payload = (payload[0], np.array(payload[1]), payload[2],
                           payload[3])
            run.ask(one['kind'], payload)
            at += 1
        run.run(1)
    return run
