"""The editor's molecular dynamics: watch the molecule move at T, and pull it.

One toggle, **MD**, beside Dynamik Opt.  Pressed, the structure in the box runs
Langevin dynamics (:mod:`imd`, BAOAB at 0.5 fs) at the temperature in T/K with
the friction chosen here, the frames streamed to the viewer as a followed path,
and the readout gives T set, the kinetic temperature over the last 100 fs and,
once a hand has been on, the work at the cursor and what went into the
molecule (the six-line ledger folded under it).  A drag while it runs is the
hand of :mod:`imd_hand`: a thermal carrier between the cursor and the atom, as
strong as Grip allows; letting go leaves it to coast off.  Pressed again
(Stop), the hand comes off at once and the last frame sent is written into the
box -- a snapshot, not a minimum; with Auto on, the optimiser then carries on
as after a release.  The whole session, drags included, is one Undo step;
Mark keeps a frame on a timeline, and loading a mark is its own Undo step.
The Check step (:mod:`editor_md_check`) asks, on request only, whether two
frames differ by a reaction.

The engine runs on one thread: a multi-threaded tblite step is not
bit-reproducible, and a session has to replay from its seed and log.

Offered only where it can run: gradients in process (tblite or xtb's module),
nothing else running on the structure, and a timed step under
:data:`STEP_LIMIT_S`.  While it runs the presses that would write the box
(Optimize, Climb, the scan, the map, the band, the hand box, drawing, the
thermal wall) leave the row, and Undo and Reset stop it (``imd`` is one of
:data:`editor_saddle_press.PRESS_RUNS`).

The widgets are made here and the editor hands over what they act on through
:meth:`MDPanel.wire`, as callables -- the editor's build is at its size
ceiling (the :class:`editor_map_panel.MapPanel` pattern).  The loop counts
steps and never times them; the clock only paces frames to the screen.
"""
from __future__ import annotations

import json
import os
import queue
import threading
import time
from typing import Any, Callable, Dict, List, Optional, Sequence

import ipywidgets as widgets
import numpy as np

from . import climb as _climb
from . import editor_md_check as _check
from . import editor_md_ladder as _ladder
from . import editor_saddle_press as _press
from . import gfn_optimize as _gfn
from . import imd as _imd
from . import imd_hand as _hand

#: xtb's accuracy for the session's engine: probe drift at most 0.004 kcal/mol
#: per ps against up to 0.033 at 1.0, for up to 35 % more time per step.
ACCURACY = 0.1
#: A step slower than this is not offered: 15 frames a second of real motion
#: need 4 steps a frame.
STEP_LIMIT_S = 0.050
#: Steps per frame: 2 fs, below a fifth of an X-H period.
STEPS_PER_FRAME = 4
#: Frames per second at most; a faster engine is held back to real motion.
FRAME_S = 1.0 / 15.0
#: Largest force (Hartree/Bohr) at which the start counts as a stationary
#: point, where the velocities are drawn at twice the kinetic energy.
WARM_FORCE = 1e-3
#: Threads: one.  With four, tblite's parallel sums change the last bits of a
#: gradient from call to call, and a session no longer replays from its log
#: (measured: every editor replay that ran on 4 threads differed).
THREADS = (1,)
#: The command-channel verbs that still reach the editor while MD runs.
PASS_VERBS = ('editor', 'gfnplay', 'orders', 'undo', 'redo', 'form')

#: Said when a drag finds no hand to give (Grip at 0).
NO_GRIP = 'Grip is 0: the hand holds nothing. Raise Grip to pull.'
#: Said when the held molecule cannot carry the hand's frame.
HAND_NEEDS_THREE = ('MD hand needs at least three non-collinear atoms in the '
                    'held molecule.')
#: Said when the held molecule falls apart under the hand (checked every
#: frame).
HAND_SPLIT = 'Hand released: the molecule split into fragments; MD goes on.'

LIMITS = (
    'Femtoseconds per second, picoseconds per session: only vibrations and '
    'conformer changes happen. A drag pulls through a thermal hand: it '
    'follows the cursor at about thermal speed and never harder than Grip; '
    'its work is work along that drag, not a barrier. '
    'Classical nuclei. GFN2 barriers can be far off (Diels-Alder: 6.3 kcal/mol '
    'under GFN2, 21.7 under g-xTB); closed shell. The bath is not a solvent. '
    'Stop keeps a snapshot, not a minimum.')


def timing_points(bohr: np.ndarray) -> List[np.ndarray]:
    """Where the engine is timed: the start, then three thermal-sized
    displacements of it (0.02 Bohr per coordinate, fixed seed)."""
    rng = np.random.Generator(np.random.PCG64(0))
    return [bohr] + [bohr + rng.normal(scale=0.02, size=bohr.shape)
                     for _ in range(3)]


class EngineFailed(RuntimeError):
    """The engine answered with a non-finite energy or gradient."""


def guarded(engine: Callable[[np.ndarray], Any]) -> Callable[[np.ndarray], Any]:
    """*engine*, raising :class:`EngineFailed` where its answer is not finite.
    A finite answer is handed on as it came, so a run is unchanged."""
    def checked(bohr):
        if not np.all(np.isfinite(bohr)):
            raise EngineFailed('non-finite positions')
        energy, gradient = engine(bohr)
        if not (np.isfinite(energy) and np.all(np.isfinite(gradient))):
            raise EngineFailed('non-finite energy or gradient')
        return energy, gradient
    return checked


#: How long a Stop waits for an engine call already running, s; a call
#: still running then is abandoned (a step takes milliseconds).
ABANDON_AFTER_S = 1.0
#: A call still running this long after a Stop has hung, even if it then
#: answers before it is abandoned: that Stop keeps the frame and nothing
#: relaxes it afterwards (a step takes milliseconds).
STALL_AFTER_S = 0.25


class EngineAbandoned(RuntimeError):
    """A Stop came while the engine was still working, and it was not waited for."""


class Watched:
    """The engine, called on a worker thread of its own, so that a Stop need
    not wait for a call that hangs (an SCF crawling through its fallbacks).

    Each call is handed to the worker and waited for; the caller asks
    *stopping* while it waits, and once a Stop has been standing for
    :data:`ABANDON_AFTER_S` the call is abandoned: :class:`EngineAbandoned`
    is raised, the worker's answer is dropped whenever it comes, and
    *on_free* is called from the worker when that call has ended.  Calls are
    made one at a time with the same arguments, so the answers are the
    engine's own."""

    def __init__(self, engine: Callable[[np.ndarray], Any],
                 stopping: Callable[[], bool],
                 on_free: Optional[Callable[[], None]] = None):
        self.engine, self.stopping, self.on_free = engine, stopping, on_free
        self.jobs: 'queue.Queue' = queue.Queue()
        self.abandoned = self.stalled = False
        # The worker's answer and the caller's abandoning it are decided
        # under one lock: an answer that lands as the call is abandoned
        # either is used or is followed by on_free, never neither.
        self.lock = threading.Lock()
        self.worker = threading.Thread(target=self._work, daemon=True,
                                       name='MD engine')
        self.worker.start()

    def _work(self) -> None:
        while True:
            job = self.jobs.get()
            if job is None:
                return
            bohr, slot, done = job
            try:
                slot['got'] = self.engine(bohr)
            except BaseException as oops:               # noqa: BLE001
                slot['error'] = oops
            done.set()
            with self.lock:
                gone = self.abandoned
            if gone:
                if self.on_free is not None:
                    self.on_free()
                return

    def __call__(self, bohr: np.ndarray) -> Any:
        if self.abandoned:
            raise EngineAbandoned('the calculation did not finish')
        slot: Dict[str, Any] = {}
        done = threading.Event()
        self.jobs.put((bohr, slot, done))
        asked = None
        while not done.wait(0.05):
            if self.stopping():
                asked = asked or time.monotonic()
                waited = time.monotonic() - asked
                self.stalled = self.stalled or waited >= STALL_AFTER_S
                if waited >= ABANDON_AFTER_S:
                    with self.lock:
                        self.abandoned = not done.is_set()
                    if self.abandoned:
                        raise EngineAbandoned('the calculation did not finish')
        if 'error' in slot:
            raise slot['error']
        return slot['got']

    def hung(self) -> bool:
        """Whether an abandoned call is still running."""
        return self.abandoned and self.worker.is_alive()

    def close(self) -> None:
        """End the worker after the last call (not an abandoned one)."""
        if not self.abandoned:
            self.jobs.put(None)


def failure_reason(oops: BaseException) -> str:
    """What an engine failure was, in a few words."""
    if isinstance(oops, EngineAbandoned):
        return 'the calculation did not finish'
    said = str(oops).lower()
    if 'scf' in said or 'converge' in said:
        return 'SCF did not converge'
    if isinstance(oops, EngineFailed):
        return 'the engine returned a non-finite energy or gradient'
    return 'the calculation failed'


def back_to_the_last_converged_step(run: Any) -> None:
    """Put *run* back where its last completed step left it: the positions,
    velocities, energy and force the engine last answered for, as logged.
    The picture's frame (the hand's fit) is that step's already: a failed
    evaluation never reaches it."""
    if run.records:
        last = run.records[-1]
        run.x, run.v, run.u = last['x'].copy(), last['v'].copy(), last['U']
    else:
        run.x = np.array(run.header['x0'], dtype=float)
        run.v = np.array(run.header['v0'], dtype=float)


def one_piece(symbols: Sequence[str], angstrom: np.ndarray) -> bool:
    """Whether the geometry is one covalently connected molecule.

    The editor's bond rule (:func:`climb.pieces_in`, through
    :func:`gfn_optimize.bond_graph`: bonded below 1.3 times the sum of the
    two covalent radii); one connected piece of that graph."""
    return _climb.pieces_in(_climb.xyz_document(symbols, angstrom)) == 1


def held_piece(symbols: Sequence[str], angstrom: np.ndarray,
               held: Sequence[int]) -> Optional[List[int]]:
    """The atoms of the connected piece (or pieces) holding *held*, by the
    rule of :func:`one_piece`; None when that is every atom.

    The hand's frame is fitted to these atoms only: fitted across molecules
    drifting apart it would mean nothing, and its trap would pump energy into
    the system.  Taken at the grab and kept until the next one, so a bond
    formed to another molecule during the drag does not change it."""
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


def can_run(method: str, xyz: Optional[str]) -> bool:
    """Gradients in process for *method*, and a structure to run."""
    return bool(xyz) and _climb.have_fast_gradients(str(method))


def _method_name(method: str) -> str:
    """The method as the headline names it: gfn2 -> GFN2."""
    return {'gfnff': 'GFN-FF', 'gxtb': 'g-xTB'}.get(str(method), str(method).upper())


def _rows(symbols: Sequence[str], angstrom: np.ndarray) -> List[str]:
    return [f'{s} {a:.6f} {b:.6f} {c:.6f}'
            for s, (a, b, c) in zip(symbols, angstrom)]


class MDPanel:
    """The toggle, its row, the session and what it has kept."""

    def __init__(self, clock: Callable[[], float] = time.monotonic,
                 sleep: Callable[[float], None] = time.sleep,
                 make_engine: Optional[Callable[..., Any]] = None):
        self.clock, self.sleep = clock, sleep
        self.make_engine = make_engine or _climb._make_gradients
        self.button = widgets.ToggleButton(
            value=False, description='MD', icon='play',
            tooltip=('Run the structure as molecular dynamics at T/K, Langevin '
                     'with the friction below. Dragging does nothing while it '
                     'runs. Press again to stop: the last frame goes into the '
                     'box, and Undo takes the whole run back.'),
            layout=widgets.Layout(width='76px', height='30px', display='none'))
        self.kelvin = widgets.BoundedFloatText(
            value=298.15, min=1.0, max=5000.0, step=25.0, description='T/K',
            style={'description_width': '28px'},
            layout=widgets.Layout(width='104px'))
        self.friction = widgets.Dropdown(
            options=[(f'{g:g} /ps', g) for g in _imd.FRICTIONS],
            value=_imd.FRICTION, description='Friction',
            style={'description_width': '54px'},
            tooltip=('How strongly the bath holds every atom at T. Low: '
                     'nearly free motion; high: damped, and heat from a pull '
                     'is drained sooner.'),
            layout=widgets.Layout(width='140px'))
        self.grip = widgets.FloatSlider(
            value=_hand.SHARE, min=0.0, max=3.0, step=0.05,
            description='Grip', continuous_update=False, readout_format='.2f',
            style={'description_width': '34px'},
            tooltip=('How hard a drag may pull while MD runs, as a share of '
                     'a bond: 0.4 is about what room temperature allows. The '
                     'hand follows the cursor at about thermal speed and '
                     'stalls at this force.'),
            layout=widgets.Layout(width='220px'))
        self.mark = widgets.Button(description='Mark', icon='bookmark',
                                   tooltip='Keep this frame on the timeline.',
                                   layout=widgets.Layout(width='80px'))
        self.line = widgets.HTML()
        self.ledger = widgets.HTML(layout=widgets.Layout(display='none'))
        self.timeline = widgets.HBox(layout=widgets.Layout(flex_flow='row wrap'))
        self.check = _check.CheckPanel(self)
        self.limits = widgets.HTML(f'<small>{LIMITS}</small>')
        self.panel = widgets.VBox(
            # T/K is the editor's own box (linked in wire), on screen through
            # editor_temperature whenever this toggle is on the row.
            [widgets.HBox([self.friction, self.grip, self.mark, self.line],
                          layout=widgets.Layout(gap='6px', flex_flow='row wrap',
                                                align_items='center')),
             self.ledger, self.timeline, self.check.box, self.limits],
            layout=widgets.Layout(width='100%', display='none',
                                  flex_flow='column wrap'))
        self.hooks: Dict[str, Any] = {}
        self.session: Optional[_imd.Session] = None
        self.marks: List[Dict[str, Any]] = []
        self.frames: List[Dict[str, Any]] = []
        self.slow: Dict[tuple, float] = {}
        self.hidden: List[tuple] = []
        self.stop_asked: Optional[int] = None
        self.after_stop: Optional[Callable[[], None]] = None
        self.held: List[int] = []
        self.button.observe(self.press, names='value')
        self.mark.on_click(self.keep_frame)
        self.kelvin.observe(lambda c: self._ask('kelvin', float(c['new'])),
                            names='value')
        self.friction.observe(lambda c: self._ask('friction',
                                                  float(c['new'])),
                              names='value')
        self.grip.observe(lambda _c: self.running() and self._page_hand(True),
                          names='value')

    def wire(self, **hooks: Any) -> None:
        """What MD acts on: *state*, *xyz*, *settings* (method, charge, uhf,
        solvent), *say*, *schedule*, *background*, *claim* and *stream* (the
        frame channel), *remember* (one Undo step), *write* (text, run: the
        box, drawn), *keep* (rows, what, said: a mark into the box as its own
        step), *settle* (after Stop), *pull* (the cap, Hartree/Bohr),
        *temperature* (the editor's T box, linked), *grip* (the editor's Grip
        slider, linked), *page_js* and *scope* (run a script on the page, for
        the page's half of the hand), *shown* (called when the
        toggle comes or goes, so T/K follows it), *watch* (widgets whose
        change re-asks whether MD is possible), *hide* (the presses that leave
        the row while it runs)."""
        self.hooks = hooks
        if hooks.get('temperature') is not None:
            widgets.link((self.kelvin, 'value'), (hooks['temperature'], 'value'))
        if hooks.get('grip') is not None:
            widgets.link((self.grip, 'value'), (hooks['grip'], 'value'))
        for one in hooks.get('watch') or ():
            one.observe(lambda _c: self.refresh(), names='value')
        self.refresh()

    # -- whether it is offered ----------------------------------------------

    def running(self) -> bool:
        return bool(self.hooks and self.hooks['state'].get('imd_run'))

    def refresh(self) -> None:
        """On the row when MD can run or is running; its row with it."""
        h = self.hooks
        if not h:
            return
        method = h['settings']()[0]
        xyz = h['xyz']()
        offered = (can_run(method, xyz) and not _press.busy(h['state'])
                   and self.slow.get(self._key(method, xyz), 0.0)
                   < STEP_LIMIT_S)
        shown = self.running() or offered
        self.button.layout.display = '' if shown else 'none'
        self.panel.layout.display = '' if shown else 'none'
        if h.get('shown'):
            h['shown']()
        self.check.refresh()

    def offered(self) -> bool:
        """Whether the toggle is on the row (offered, or running)."""
        return self.button.layout.display != 'none'

    @staticmethod
    def _key(method: str, xyz: Optional[str]) -> tuple:
        return (str(method), len((xyz or '').splitlines()))

    # -- start and stop ------------------------------------------------------

    def press(self, change=None) -> None:
        if self.hooks.get('quiet'):
            return
        if change is not None and not change.get('new'):
            self.stop()
            return
        if not self.start():
            self._set_button(False)

    def _set_button(self, value: bool) -> None:
        self.hooks['quiet'] = True
        try:
            self.button.value = value
            self.button.icon = 'stop' if value else 'play'
            self.button.description = 'Stop' if value else 'MD'
            if value:
                self.button.add_class('submit-gfn-follow')
            else:
                self.button.remove_class('submit-gfn-follow')
        finally:
            self.hooks['quiet'] = False

    def _engine(self, numbers, bohr, method, charge, uhf, solvent):
        """The faster of the timed thread counts, and its time per step.

        Timed at displaced geometries (:func:`timing_points`): at the same
        geometry a warm-restarted SCC converges in one cycle, and the time read
        there was a third of what a moving molecule costs."""
        best = None
        for cores in THREADS:
            engine = self.make_engine(numbers, bohr, method, charge, uhf,
                                      solvent, cores, accuracy=ACCURACY)
            first, *timed = timing_points(bohr)
            engine(first)                        # set up, not timed
            began = self.clock()
            for where in timed:
                engine(where)
            spent = (self.clock() - began) / 3.0
            if best is None or spent < best[1]:
                best = (engine, spent)
                self.cores = cores
            if spent >= STEP_LIMIT_S:
                break
        return best

    def start(self) -> bool:
        h = self.hooks
        state = h['state']
        xyz = h['xyz']()
        method, charge, uhf, solvent = h['settings']()
        if not can_run(method, xyz):
            return False
        if state.get('imdhung_run'):
            h['say']('MD waits: the engine is still finishing the calculation '
                     'MD stopped; try again when it ends.')
            return False
        if _press.busy(state):
            h['say']('Something is already running on this structure; let it '
                     'finish or stop it first.')
            return False
        parsed = _climb._elements(xyz)
        if parsed is None:
            return False
        bohr = parsed['angstrom'] / _imd.BOHR
        try:
            engine, spent = self._engine(parsed['numbers'], bohr, method,
                                         charge, uhf, solvent)
        except Exception as oops:                       # noqa: BLE001
            h['say'](f'MD could not start: {oops}')
            return False
        if spent >= STEP_LIMIT_S:
            self.slow[self._key(method, xyz)] = spent
            h['say'](f'MD not offered: {spent:.2g} s per step (limit '
                     f'{STEP_LIMIT_S:g} s, {_method_name(method)})',
                     f'Timed on {len(timing_points(bohr)) - 1} displaced '
                     f'geometries; {STEPS_PER_FRAME} steps a frame at 15 '
                     'frames a second need each step under the limit.')
            self.refresh()
            return False
        h['remember']('interactive MD')
        seed = int.from_bytes(os.urandom(4), 'little')
        self.failure = None
        numbers, cores = parsed['numbers'], self.cores
        self.ladder = _ladder.Ladder(
            engine, lambda where: self.make_engine(
                numbers, where, method, charge, uhf, solvent, cores,
                accuracy=ACCURACY), failed=EngineFailed)
        self.watched = Watched(self.ladder,
                               lambda: bool(state.get('imd_stop')),
                               on_free=lambda: h['schedule'](self._engine_free))
        try:
            self.session = _hand.HandSession(parsed['masses'], bohr,
                                             guarded(self.watched),
                                             kelvin=float(self.kelvin.value),
                                             friction=float(self.friction.value),
                                             seed=seed)
        except Exception as oops:                       # noqa: BLE001
            self.session = None
            self.watched.close()
            h['say'](f'MD could not start: {failure_reason(oops)}.', str(oops))
            return False
        if float(np.abs(self.session.f_u).max()) < WARM_FORCE:
            # At a stationary point every mode starts at its bottom, so drawn
            # at T the molecule would read T/2 until the bath had filled the
            # potential half -- about 1/friction, a minute of screen time at
            # 1 ps^-1.  Twice the kinetic energy is the canonical total of a
            # harmonic molecule (virial), so it starts at T instead.  The
            # ledger counts from here.
            self.session.scale_velocities(np.sqrt(2.0))
            self.session.start_total = self.session.total()
        self.symbols = parsed['symbols']
        self.numbers = list(parsed['numbers'])
        self.method_settings = (method, charge, uhf, solvent)
        self.held, self.refused, self.piece = [], None, None
        self.held_count = 1
        self.ledger.value, self.ledger.layout.display = '', 'none'
        self.start_bohr = bohr.copy()
        self.frames, self.marks, self.stop_asked = [], [], None
        self.drag_said = False
        self.check.forget()
        self.timeline.children = ()
        self.generation = state.get('gfn_generation')
        state['imd_run'], state['imd_stop'] = True, False
        self.run_id = h['claim']()
        self._set_button(True)
        self._page_hand(True)
        self._hide(True)
        self.refresh()
        h['say'](f'MD at {self.kelvin.value:g} K, one step '
                 f'{spent * 1e3:.1f} ms. Stop keeps the frame on screen.')
        h['background'](self._loop, 'Interactive MD',
                        guards={'imd_run': False})
        return True

    def stop(self) -> None:
        state = self.hooks['state']
        if state.get('imd_run'):
            if self.session is not None and self.stop_asked is None:
                self.stop_asked = self.session.step
            state['imd_stop'] = True

    def _hide(self, hide: bool) -> None:
        if hide:
            self.hidden = [(one, one.layout.display)
                           for one in (self.hooks.get('hide') or (lambda: ()))()]
            for one, _was in self.hidden:
                one.layout.display = 'none'
        else:
            for one, was in self.hidden:
                one.layout.display = was
            self.hidden = []

    # -- the loop ------------------------------------------------------------

    def _loop(self) -> None:
        h, run = self.hooks, self.session
        state = h['state']
        stopping = lambda: bool(state.get('imd_stop'))          # noqa: E731
        path: List[List[float]] = []
        said_at = self.clock()
        try:
            while not stopping():
                began = self.clock()
                try:
                    if run.run(STEPS_PER_FRAME, should_stop=stopping) == 0:
                        break
                except Exception as oops:               # noqa: BLE001
                    # The step whose evaluation failed is not kept: the
                    # session goes back to the last step the engine answered.
                    self.failure = oops
                    back_to_the_last_converged_step(run)
                    # That step can lie inside a frame that was never
                    # streamed: stream it now, so the picture ends on what
                    # the box will hold.
                    path.append([round(float(v), 4)
                                 for v in run.angstrom().ravel()])
                    h['stream'](self.run_id, path, follow=True)
                    break
                if run.hand is not None and not self._piece_whole(run):
                    # The held molecule fell apart: the hand's frame fit no
                    # longer means anything.  Off at the next step's
                    # boundary, logged.
                    run.ask('escape')
                    h['schedule'](self._split_off)
                path.append([round(float(v), 4)
                             for v in run.angstrom().ravel()])
                self.frames.append(self._frame_record(began))
                h['stream'](self.run_id, path, follow=True)
                if self.clock() - said_at > 0.25:
                    said_at = self.clock()
                    h['schedule'](self._say_readout)
                wait = FRAME_S - (self.clock() - began)
                if wait > 0:
                    self.sleep(wait)
        finally:
            h['schedule'](self._finish)

    def _pieces_held(self, where: np.ndarray) -> int:
        """How many pieces the held atoms' molecules are now (every atom
        when the held union is the whole structure); bonds to the other
        molecules do not count."""
        piece = self.piece
        if piece is None:
            return _climb.pieces_in(_climb.xyz_document(self.symbols, where))
        return _climb.pieces_in(_climb.xyz_document(
            [self.symbols[i] for i in piece], where[piece]))

    def _piece_whole(self, run: Any) -> bool:
        """Whether no held molecule has broken since the grab: the held
        union is in no more pieces than it was then.  Held atoms in two
        molecules are two pieces from the start, and a bond that joins them
        lowers the count; only a molecule falling apart raises it."""
        return self._pieces_held(run.angstrom()) <= self.held_count

    def _split_off(self) -> None:
        """The molecule fell apart under the hand: said once, the page's
        drag dropped; a grab during the same gesture is refused quietly."""
        self.refused, self.held = list(self.held), []
        self._page_drop()
        self.hooks['say'](HAND_SPLIT)

    def _engine_free(self) -> None:
        """The abandoned engine call has ended: its answer was dropped, and
        the structure is free for MD and the other calculations again."""
        state = self.hooks['state']
        if state.pop('imdhung_run', None):
            self.refresh()

    def _frame_record(self, began: float) -> Dict[str, Any]:
        run = self.session
        return {'t': self.clock(), 'began': began, 'step': run.step,
                'T': run.temperature()}

    def readout(self) -> Dict[str, float]:
        """Time, fs/s and what the newest log record says
        (:func:`imd_hand.shown_values`): T set, T_kin over the last 100 fs,
        the ledger in kcal/mol."""
        run = self.session
        recent = self.frames[-30:]
        rate = 0.0
        if len(recent) > 1 and recent[-1]['t'] > recent[0]['t']:
            rate = ((recent[-1]['step'] - recent[0]['step']) * run.dt_fs
                    / (recent[-1]['t'] - recent[0]['t']))
        got = {'ps': run.time_fs() / 1000.0, 'fs_per_s': rate}
        if run.last is None:
            got.update(T_set=run.kelvin, T_kin=run.temperature(), T=run.temperature())
            return got
        got.update(_hand.shown_values(run.last, run.start_energy))
        got['T'] = got['T_kin']
        return got

    def _say_readout(self) -> None:
        if self.session is None:
            return
        got = self.readout()
        slow = (' (slow motion)' if 0 < got['fs_per_s']
                < STEPS_PER_FRAME * self.session.dt_fs / FRAME_S * 0.8 else '')
        if 'cursor_work' in got and self._hand_used():
            said = _hand.status_line(got)
            self.ledger.value = ('<details><summary><small>Ledger</small>'
                                 '</summary><small>' + '<br>'.join(
                                     _hand.ledger_lines(got))
                                 + '</small></details>')
            self.ledger.layout.display = ''
        else:
            said = f'{got["T_set"]:.0f} K | T_kin {got["T_kin"]:.0f} K'
        self.line.value = (f'{got["ps"]:.2f} ps, {got["fs_per_s"]:.0f} '
                           f'fs/s{slow} | {said}')

    def _hand_used(self) -> bool:
        run = self.session
        return bool(run is not None and (run.hand is not None or run.closing
                                         or run.ledger['W'] != 0.0
                                         or run.hand_gone_at is not None))

    def _finish(self) -> None:
        h = self.hooks
        state = h['state']
        state['imd_run'], state['imd_stop'] = False, False
        self._page_hand(False)
        self._set_button(False)
        self._hide(False)
        run = self.session
        failed = getattr(self, 'failure', None)
        watched = getattr(self, 'watched', None)
        stalled = bool(watched is not None and watched.stalled)
        if watched is not None and watched.hung():
            # The abandoned call holds the engine until it returns: nothing
            # else may compute on this structure meanwhile (_engine_free).
            state['imdhung_run'] = True
        elif watched is not None:
            watched.close()
        if run is not None:
            run.release_now('stop')
        self.held = []
        undone = state.get('gfn_generation') != self.generation
        if run is not None and not undone:
            self._say_readout()
            text = _climb.xyz_document(
                self.symbols, run.angstrom(),
                f'MD snapshot at {run.time_fs() / 1000:.3f} ps, '
                f'{run.kelvin:g} K')
            h['write'](text, self.run_id)
            got = self.readout()
            if failed is not None:
                h['say'](f'MD stopped: {failure_reason(failed)}; the last '
                         'converged frame is kept.',
                         f'At {got["ps"]:.3f} ps the engine failed: {failed}. '
                         'The box holds the last frame it answered with a '
                         'finite energy and gradient. Undo takes the run back.'
                         + (' The engine is still finishing that call; MD and '
                            'the other calculations come back when it ends, '
                            'and its answer is dropped.'
                            if state.get('imdhung_run') else ''))
                self.after_stop = None
            elif stalled:
                # The call hung past the Stop and answered before it was
                # abandoned: the frame shown is kept as it is, unrelaxed.
                h['say']('MD stopped: the calculation was slow to finish; '
                         'the last frame shown is kept.',
                         f'At {got["ps"]:.3f} ps an engine call was still '
                         f'running {STALL_AFTER_S:g} s after Stop. The box '
                         'holds the last frame drawn, not relaxed. Undo '
                         'takes the run back.')
            else:
                h['say'](f'Stopped after {got["ps"]:.2f} ps at T_kin '
                         f'{got["T"]:.0f} K; the box holds that snapshot, '
                         'not a minimum. Undo takes the run back.')
            if self.after_stop is None and failed is None and not stalled:
                h['settle']()
        elif undone:
            h['say']('MD stopped: the structure it ran on was taken back.')
            self.after_stop = None
        self.refresh()
        then, self.after_stop = self.after_stop, None
        if then is not None:
            then()

    # -- the hand and the rest of the page, while it runs ---------------------

    def _ask(self, kind: str, payload: Any = None) -> None:
        if self.running() and self.session is not None:
            self.session.ask(kind, payload)

    def hand(self, handler: Callable[[Dict[str, Any]], Any]):
        """The structure channel's handler.  While MD runs a drag is the hand
        (:meth:`drag`), and nothing reaches the box; Undo stops the run."""
        def wrapped(change):
            if not self.running() or change.get('name') != 'value':
                return handler(change)
            text = change.get('new') or ''
            lines = text.splitlines()
            note = lines[1].strip() if len(lines) > 1 else ''
            if note.startswith('DELFIN undo'):
                self.stop()
                return handler(change)
            if note.startswith('DELFIN drag-follow'):
                self.drag(text, note)
            elif note.startswith('DELFIN drag-end'):
                self.let_go()
            return None
        return wrapped

    def drag(self, text: str, note: str) -> None:
        """A drag-follow while MD runs: the first grabs the atoms it names
        (held=...) with the hand at Grip, every one sends their cursor --
        where the page has them, in the frame on screen."""
        run = self.session
        held = []
        for word in note.split():
            if word.startswith('held='):
                held = [int(n) for n in word[5:].split(',')
                        if n.strip().isdigit()]
        parsed = _climb._elements(text)
        if run is None or not held or parsed is None:
            return
        if any(i >= len(parsed['angstrom']) for i in held):
            return
        cursor = parsed['angstrom'][held] / _imd.BOHR
        if held == self.refused:
            return                  # released by a split, this gesture
        if held != self.held:
            piece = held_piece(self.symbols, run.angstrom(), held)
            if run.rigid and _hand.choose_frame(run.amu, run.shown(), held,
                                                piece)[0] is None:
                self.refused = held             # once, for this gesture
                self.hooks['say'](HAND_NEEDS_THREE)
                self._page_drop()
                return
            self.held, self.piece = held, piece
            self.held_count = self._pieces_held(run.angstrom())
            share = float(self.grip.value or 0.0)
            run.ask('grab', (held, share, _hand.MA) if self.piece is None
                    else (held, share, _hand.MA, self.piece))
            if share <= 0.0 and not self.drag_said:
                self.drag_said = True
                self.hooks['say'](NO_GRIP)
        run.ask('move', cursor)

    def _page_hand(self, on: bool) -> None:
        """Tell the page whether a drag is MD's hand: while it is, the page
        draws the held atom where the dynamics has it (the frames) and the
        cursor as a ghost on a dashed line to it; off (Stop) removes both."""
        run_js, scope = self.hooks.get('page_js'), self.hooks.get('scope')
        if run_js is None or scope is None:
            return
        api = 'window.__delfinSubmitManip'
        run_js(f'if({api}&&{api}.setMdHand){api}.setMdHand('
               f'{json.dumps(scope)},{"true" if on else "false"},'
               f'{float(self.grip.value or 0.0)});')

    def _page_drop(self) -> None:
        """The page's drag ends without a let-go: ghost and line removed,
        the page still MD's hand for the next drag."""
        self._page_hand(False)
        if self.running():
            self._page_hand(True)

    def escape(self) -> None:
        """Escape while MD runs: the hand is off at once, everything removed."""
        if self.session is not None and self.held:
            self.session.ask('escape')
        self.held, self.refused = [], None

    def let_go(self) -> None:
        """Mouse up while MD runs: the drive goes, the hand coasts off."""
        if self.held and self.session is not None:
            self.session.ask('let_go')
        self.held, self.refused = [], None

    def commands(self, handler: Callable[[Dict[str, Any]], Any]):
        """The command channel's handler: while MD runs only what does not
        write the structure gets through; a grab or let-go does nothing."""
        def wrapped(change):
            if not self.running() or change.get('name') != 'value':
                return handler(change)
            verb = (change.get('new') or '').split(':')[0]
            if verb in PASS_VERBS:
                return handler(change)
            if verb == 'gfnfree':
                self.let_go()
            elif verb == 'mdescape':
                self.escape()
            elif verb not in ('gfngrab', 'grabbed', 'drivewheel'):
                self.hooks['say']('Not while MD runs: press Stop first.')
            return None
        return wrapped

    # -- marks -----------------------------------------------------------------

    def keep_frame(self, _button=None) -> None:
        """Keep the frame on screen on the timeline."""
        run = self.session
        if run is None or not self.running():
            return
        text = _climb.xyz_document(self.symbols, run.angstrom(),
                                   f'MD mark at {run.time_fs() / 1000:.3f} ps')
        self.marks.append({'ps': run.time_fs() / 1000.0, 'xyz': text,
                           'step': run.step})
        n = len(self.marks) - 1
        chip = widgets.Button(description=f'{self.marks[n]["ps"]:.2f} ps',
                              tooltip='Put this frame into the box (Undo '
                                      'takes it back).',
                              layout=widgets.Layout(width='80px'))
        chip.on_click(lambda _b, n=n: self.load_mark(n))
        self.timeline.children = tuple(self.timeline.children) + (chip,)
        self.check.refresh()

    def load_mark(self, n: int) -> None:
        if self.running() or not (0 <= n < len(self.marks)):
            return
        one = self.marks[n]
        self.hooks['keep']([line for line in one['xyz'].splitlines()[2:]
                            if line.strip()],
                           f'the MD mark at {one["ps"]:.2f} ps',
                           f'MD mark at {one["ps"]:.3f} ps')
