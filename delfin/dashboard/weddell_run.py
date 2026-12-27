"""One WEDDELL run of the structure editor: a live count, a Stop button, a cache.

The structure editor's WEDDELL CHECK and SORT FRAMES judge on a thread
(:func:`start_weddell_run`). While they judge, the panel counts the frames as
they come in (``412/2128 frames, 4 workers``), a Stop button ends the run and
keeps the frames judged so far (:func:`stop_weddell_run`), and a new press
stops the run before it. What one editor judged before is not judged again:
one :class:`~delfin.common.weddell_judge.JudgeCache` per editor, in its state.

Kept apart from ``structure_editor.build`` so that the editor does not grow;
the judging itself is :func:`delfin.dashboard.weddell_check.run_check`.
"""

from __future__ import annotations

import threading
import time
from typing import Any, Callable, Dict, Optional, Tuple

from . import weddell_check as _weddell_check

#: Seconds between two progress lines in the panel (the last one always shows).
PROGRESS_EVERY = 0.4


def weddell_stop_button_widget():
    """The Stop button of the WEDDELL row: hidden until a run starts."""
    import ipywidgets as widgets
    return widgets.Button(
        description='Stop', button_style='',
        layout=widgets.Layout(width='80px', display='none'),
        tooltip='Stop judging. The frames judged so far are kept and shown.')


#: SORT FRAMES' energy choice, the funnel's SELECTION_ENERGY / _MODE pair.
SORT_ENERGY_CHOICES = (
    ('WEDDELL only', ('none', 'sp')),
    ('then GFN2 energy', ('gfn2', 'sp')),
    ('then GFN2, held shell', ('gfn2', 'opt')),
    ('then g-xTB energy', ('gxtb', 'sp')),
    ('then g-xTB, held shell', ('gxtb', 'opt')),
    ('then GFN-FF energy', ('gfnff', 'sp')),
    ('then GFN-FF, held shell', ('gfnff', 'opt')),
)


def sort_energy_widget():
    """The energy choice beside SORT FRAMES: WEDDELL only unless asked."""
    import ipywidgets as widgets
    return widgets.Dropdown(
        options=SORT_ENERGY_CHOICES, value=('none', 'sp'),
        layout=widgets.Layout(width='190px', display='none'),
        tooltip='After the realism order, put the first 10 clean frames in energy order '
                '(lowest first) at the q and M of the GFN boxes; the frames are not changed. '
                'GFN2 for frames as built, g-xTB pays off on relaxed ensembles. Shown with SORT '
                'FRAMES and read by it alone (WEDDELL CHECK never uses it).')


def sort_energy_request(scope, choice, charge, multiplicity) -> Optional[Dict[str, Any]]:
    """``run_check(energy=...)`` for the dropdown's choice (``None``: WEDDELL only, or
    *scope* is not ``all`` -- only SORT FRAMES orders)."""
    if scope != 'all':
        return None
    method, mode = tuple(getattr(choice, 'value', choice) or ('none', 'sp'))
    if method == 'none':
        return None
    return {'method': method, 'mode': mode, 'charge': int(charge or 0),
            'multiplicity': max(1, int(multiplicity or 1))}


def start_weddell_run(state: Dict[str, Any], shown: str, request: Dict[str, Any], *,
                      answer: Callable[[Dict[str, Any]], None], output, stop_button,
                      schedule_ui_update: Callable, start_background: Callable,
                      what: str) -> None:
    """Judge *shown* on a thread (``run_check(shown, **request)``); *answer*
    gets the result -- or the error, in words -- on the interface thread.

    *output* (the panel) counts the frames while they are judged, *stop_button*
    shows for the run, and ``state['weddell_cancel']`` is the run's stop
    event (a new run sets the one before it).
    """
    previous = state.get('weddell_cancel')
    if previous is not None:
        previous.set()
    stop = threading.Event()
    state['weddell_cancel'] = stop
    if state.get('weddell_cache') is None:
        state['weddell_cache'] = _weddell_check._wj.JudgeCache()
    task_id = state.get('weddell_task_id')
    stop_button.layout.display = ''

    def _still_ours():
        return state.get('weddell_task_id') == task_id and not stop.is_set()

    def _judge_in_background():
        try:
            plan = _weddell_check.plan(shown, isomers=request.get('isomers') or (),
                                       scope=request.get('scope') or 'shown')
            last = [0.0]

            def _show_progress(done, total):
                if _still_ours():
                    output.value = _weddell_check.progress_html(
                        done, total, workers=plan['workers'], advice=plan['advice'])

            def _heard(done, total):
                now = time.monotonic()
                if done < total and now - last[0] < PROGRESS_EVERY:
                    return
                last[0] = now
                schedule_ui_update(_show_progress, done, total)

            def _weddell_workers_started(n_workers):
                # The children actually started, after repeated and
                # remembered frames are taken out.
                plan['workers'] = max(1, int(n_workers or 0))

            if plan['n_frames'] > 1:
                schedule_ui_update(_show_progress, 0, plan['n_frames'])
            result = _weddell_check.run_check(
                shown, progress=_heard, cancel=stop, cache=state['weddell_cache'],
                on_workers=_weddell_workers_started, **request)
        except Exception as exc:              # noqa: BLE001 - shown, not raised
            result = {'error': f'{type(exc).__name__}: {exc}'}
        schedule_ui_update(_finished, result)

    def _finished(result):
        if state.get('weddell_cancel') is stop:
            state.pop('weddell_cancel', None)
            stop_button.layout.display = 'none'
        answer(result)

    start_background(_judge_in_background, what)


def stop_weddell_run(state: Dict[str, Any], output, stop_button) -> None:
    """Stop the WEDDELL run: every judge child ends, the frames judged so far stay."""
    stop = state.get('weddell_cancel')
    if stop is not None:
        stop.set()
    stop_button.layout.display = 'none'
    output.value = "<i style='color:#888'>Stopping WEDDELL...</i>"


def sort_verdict(result: Dict[str, Any]) -> Tuple[bool, Optional[str]]:
    """Whether SORT FRAMES may reorder by *result*, and what the status line says.

    Not when the run was stopped, when the judge stopped answering, or when
    most frames were not judged: an order of a few judged frames is not the
    order of the ensemble. Then the line says plainly how many were judged
    and that the order is unchanged. When a few frames were not judged, they
    go last and the line says how many were judged.
    """
    frames = (result.get('full') or {}).get('frames') or []
    if not frames:
        return False, None
    errors = [str(f.get('error')) for f in frames if f.get('error')]
    judged, total = len(frames) - len(errors), len(frames)
    _wj = _weddell_check._wj
    if _wj.STOPPED in errors:
        why = 'the run was stopped'
    elif _wj.NOT_TRIED in errors:
        why = 'the judge stopped answering'
    elif judged * 2 < total:
        why = 'most frames could not be judged'
    else:
        energy = _energy_words(result.get('energy'))
        if not errors:
            return True, 'Frames sorted by WEDDELL: the most realistic first.' + energy
        return True, (f'Frames sorted by WEDDELL: the most realistic first; {judged} of '
                      f'{total} frames were judged, the {len(errors)} not judged go last.'
                      + energy)
    return False, (f'Frames not sorted: WEDDELL judged {judged} of {total} frames '
                   f'({why}); the order is unchanged.')


def _energy_words(record: Optional[Dict[str, Any]]) -> str:
    """The status line's half-sentence about SORT FRAMES' energy (empty: none ran)."""
    if not record or not record.get('frames'):
        return ''
    if not record.get('applied', True):
        return ' No frame got an energy: the realism order stands.'
    names = {'gfn2': 'GFN2', 'gxtb': 'g-xTB', 'gfnff': 'GFN-FF'}
    used = sorted({names.get(v, v) for v in (record.get('ranked_by') or {}).values()})
    how = ' after a held-shell relaxation' if record.get('mode') == 'opt' else ''
    said = (f" Then the first {record['n_frames_with_energy']} clean frames by "
            f"{' / '.join(used)} energy{how} (q {record.get('charge')}, "
            f"M {record.get('first_multiplicity')}).")
    if record.get('fallbacks') and record.get('method') == 'gxtb':
        said += f" g-xTB gave no energy for {len(record['fallbacks'])} frame(s): GFN2 ordered them all."
    return said
