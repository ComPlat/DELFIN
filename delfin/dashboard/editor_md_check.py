"""The Check step's controls beside MD: two frames, one press, one verdict.

On request only.  Before and After name two frames of the MD session (its
start, a Mark, its last frame); Check step stops the MD if it runs, then
:func:`imd_check.check_session` quenches both without the hand on a second
engine, compares their bonds and, when they differ, hands the pair to the band
and barrier tools at the run's temperature.  The verdict is one headline
("checked: ...", "not confirmed: ...", "no change: ...") with the bonds, the
ledger and the labels folded under it.  Nothing is written into the box, so
Undo and Redo are those of the MD.

Shown only when it can run: a session with at least one step, a method whose
bonds can change (not GFN-FF), and nothing else running on the structure
except the MD it stops.  Undo stops it (``imdcheck`` is a press run).
"""
from __future__ import annotations

from typing import Any, Callable, Dict, List, Optional

import ipywidgets as widgets

from . import editor_saddle_press as _press
from . import imd_check as _core


class CheckPanel:
    """The Check step's row, run for the MD panel *md*."""

    def __init__(self, md: Any,
                 band: Optional[Callable[..., Dict[str, Any]]] = None,
                 barrier: Optional[Callable[..., Any]] = None):
        self.md = md
        self.band, self.barrier = band, barrier
        self.before = widgets.Dropdown(description='Before',
                                       style={'description_width': '44px'},
                                       layout=widgets.Layout(width='190px'))
        self.after = widgets.Dropdown(description='After',
                                      style={'description_width': '36px'},
                                      layout=widgets.Layout(width='190px'))
        self.button = widgets.Button(
            description='Check step', icon='search',
            tooltip=('Stop MD, quench the two frames without the hand and '
                     'compare their bonds; when they differ, look for the '
                     'saddle that joins them and its free-energy barrier at '
                     'the run\'s temperature.'),
            layout=widgets.Layout(width='110px'))
        self.button.on_click(self.press)
        self.box = widgets.HBox([self.before, self.after, self.button],
                                layout=widgets.Layout(display='none', gap='6px',
                                                      flex_flow='row wrap'))
        self.records: List[Dict[str, Any]] = []
        self.settle_after = False

    # -- whether it is offered ----------------------------------------------

    def frames(self) -> List[tuple]:
        """(label, step) of every frame the session can be checked at."""
        md = self.md
        run = md.session
        if run is None or run.step <= 0:
            return []
        out = [('start 0.000 ps', 0)]
        out += [(f'mark {one["ps"]:.3f} ps', int(one['step']))
                for one in md.marks if 0 < int(one.get('step', 0)) <= run.step]
        out.append((f'last {run.time_fs() / 1000:.3f} ps', run.step))
        return out

    def possible(self) -> bool:
        md = self.md
        h = md.hooks
        if not h or md.session is None or md.session.step <= 0:
            return False
        method = getattr(md, 'method_settings', (h['settings']()[0],))[0]
        if not (_core.offered(method) and _core.offered(h['settings']()[0])):
            return False
        state = h['state']
        if state.get('imdcheck_run'):
            return False
        return md.running() or not _press.busy(state)

    def refresh(self) -> None:
        shown = self.possible()
        self.box.layout.display = '' if shown else 'none'
        if not shown:
            return
        options = self.frames()
        steps = [step for _label, step in options]
        before = self.before.value if self.before.value in steps else 0
        after = (self.after.value if self.after.value in steps
                 and self.after.value != before else steps[-1])
        self.before.options, self.after.options = options, options
        self.before.value, self.after.value = before, after

    def forget(self) -> None:
        self.records = []

    # -- the press -------------------------------------------------------------

    def press(self, _button=None) -> None:
        md = self.md
        if not self.possible():
            return
        before, after = self.before.value, self.after.value
        if before is None or after is None or before == after:
            md.hooks['say']('Check step needs two different frames.',
                            'Pick Before and After from the start, a Mark or '
                            'the last frame.')
            return
        if md.running():
            # Auto's settle after Stop waits for the check (it would be a
            # second job on the structure); finish() gives it back.
            self.settle_after = True
            md.after_stop = lambda: self.start(before, after)
            md.stop()
            return
        self.start(before, after)

    def start(self, before: int, after: int) -> None:
        md = self.md
        h = md.hooks
        state = h['state']
        if state.get('imdcheck_run') or _press.busy(state):
            self.settle_after = False
            return
        state['imdcheck_run'], state['imdcheck_stop'] = True, False
        md.refresh()
        h['say']('Check step: quenching the two frames without the hand...')
        method, charge, uhf, solvent = md.method_settings
        run, symbols, numbers = md.session, md.symbols, md.numbers

        def work():
            record = _core.check_session(
                run, symbols, numbers, before, after, method=method,
                charge=charge, uhf=uhf, solvent=solvent,
                make_engine=md.make_engine, band=self.band,
                barrier=self.barrier,
                should_stop=_press.stop_of(state, 'imdcheck'))
            h['schedule'](lambda: self.finish(record))

        h['background'](work, 'MD check step', guards={'imdcheck_run': False})

    def finish(self, record: Dict[str, Any]) -> None:
        state = self.md.hooks['state']
        state['imdcheck_run'], state['imdcheck_stop'] = False, False
        self.records.append(record)
        self.md.hooks['say'](*_core.headline(record))
        self.md.refresh()
        if self.settle_after:
            self.settle_after = False
            self.md.hooks['settle']()
