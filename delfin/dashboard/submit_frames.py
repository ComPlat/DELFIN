"""What SUBMIT computes: the frame on screen, the frames ticked, or the SMILES.

A BUILD gives a set of frames (isomers, conformers) and the viewer edits
the one on screen.  The row under step 4 says which of them become jobs
(user, 21.12.2026):

* ``shown``  -- the geometry in the box, edits and all (the default);
* ``frames`` -- one job per ticked frame, ``<job name>_<frame number>``,
  each with its own (possibly edited) geometry;
* ``smiles`` -- the SMILES the frames were built from, built again in the
  job by the converter of the chosen build method.

The pure parts (labels, job names, the line saying what will be sent) are
functions; :class:`ComputeChoice` is the widgets.
"""

from __future__ import annotations

import html
from typing import Callable, Iterable, List, Optional, Sequence

import ipywidgets as widgets

SHOWN, FRAMES, SMILES = 'shown', 'frames', 'smiles'

#: What an edited frame's label ends in, in the stepper and in the list.
EDITED = ' (edited)'

_CHOICES = (
    (SHOWN, 'Shown frame',
     'The structure in the viewer, with what was optimised or moved there.'),
    (FRAMES, 'Selected frames',
     'One job per ticked frame, named <job name>_<frame number>.'),
    (SMILES, 'Start SMILES',
     'The SMILES the frames were built from; the job builds it again with the '
     'converter of the build method chosen in step 2.'),
)


def edited(label: str) -> str:
    label = str(label or '')
    return label if label.endswith(EDITED) else label + EDITED


def numbered(index: int, label: str) -> str:
    """A frame as the stepper names it, with its number in front."""
    return f'{index + 1}. {label or f"Isomer {index + 1}"}'


def keep_in_frame(isomers: list, index: int, rows: Sequence[str],
                  mark: Optional[bool] = True) -> None:
    """Frame *index* becomes the atom *rows*; *mark* marks it edited
    (``None`` leaves the label as it is)."""
    _old, _count, label = isomers[index]
    label = str(label or '')
    if mark:
        label = edited(label)
    isomers[index] = ('\n'.join(rows), len(rows), label)


def mark_what_a_run_changed(before: Sequence, after: list,
                            atom_lines: Callable[[str], List[str]]) -> None:
    """Optimise all hands back every frame at once: a frame whose geometry
    differs from the one it was handed is marked edited."""
    if len(before) != len(after):
        return
    for k, (old, new) in enumerate(zip(before, after)):
        same = ([' '.join(r.split()) for r in atom_lines(old[0])]
                == [' '.join(r.split()) for r in atom_lines(new[0])])
        if not same:
            after[k] = (new[0], new[1], edited(new[2]))


def plan_html(names: Sequence[str], taken: Iterable[str] = (), note: str = '') -> str:
    """'Will submit 3 jobs: Ni_1, Ni_3, Ni_5', with a folder already there in red."""
    taken = set(taken)
    if not names:
        return ''
    shown = ', '.join(
        f"<span style='color:#c62828'>{html.escape(n)} (exists already)</span>"
        if n in taken else html.escape(n) for n in names)
    count = f"{len(names)} job{'s' if len(names) != 1 else ''}"
    tail = f' {html.escape(note)}' if note else ''
    return (f"<span style='color:#555;font-size:12px'>Will submit {count}: "
            f'{shown}{tail}</span>')


def grey_note(text: str) -> str:
    return f"<span style='color:#888;font-size:12px'>{html.escape(text)}</span>"


class ComputeChoice:
    """The 'Compute:' row, the frame list under it, and the plan line.

    Three toggles that behave like one radio button but can be switched off
    one by one, each with a tooltip saying why when it is.
    """

    def __init__(self, on_change: Callable[[], None]):
        self._on_change = on_change
        self._quiet = False
        self._chosen = SHOWN
        self._tips = {key: tip for key, _label, tip in _CHOICES}
        self.buttons = {
            key: widgets.ToggleButton(
                value=key == SHOWN, description=label, tooltip=tip,
                layout=widgets.Layout(width='auto'))
            for key, label, tip in _CHOICES}
        for key, button in self.buttons.items():
            button.observe(lambda change, key=key: self._pressed(key, change), names='value')
        self.row = widgets.HBox(
            [widgets.HTML('<b>Compute:</b>')] + list(self.buttons.values()),
            layout=widgets.Layout(gap='6px', align_items='center', flex_flow='row wrap'))
        self.all_button = widgets.Button(description='All', tooltip='Tick every frame.',
                                         layout=widgets.Layout(width='60px'))
        self.none_button = widgets.Button(description='None', tooltip='Untick every frame.',
                                          layout=widgets.Layout(width='60px'))
        self.all_button.on_click(lambda _b: self._tick_all(True))
        self.none_button.on_click(lambda _b: self._tick_all(False))
        self.frame_boxes: List[widgets.Checkbox] = []
        self.frame_list = widgets.Box(
            [], layout=widgets.Layout(flex_flow='row wrap', gap='2px 14px', width='100%'))
        self.frames_panel = widgets.VBox(
            [widgets.HBox([widgets.HTML("<span style='font-size:12px'>Frames:</span>"),
                           self.all_button, self.none_button],
                          layout=widgets.Layout(gap='6px', align_items='center')),
             self.frame_list],
            layout=widgets.Layout(display='none', width='100%'))
        self.plan = widgets.HTML('')
        self.box = widgets.VBox([self.row, self.frames_panel, self.plan],
                                layout=widgets.Layout(width='100%'))

    # -- the choice ------------------------------------------------------
    @property
    def chosen(self) -> str:
        return self._chosen

    def choose_option(self, key: str) -> None:
        self.buttons[key].value = True

    def _pressed(self, key, change):
        if self._quiet:
            return
        self._quiet = True
        try:
            if change['new']:
                self._chosen = key
                for other, button in self.buttons.items():
                    if other != key:
                        button.value = False
            elif key == self._chosen:
                # A radio button: pressing the chosen one again keeps it.
                self.buttons[key].value = True
        finally:
            self._quiet = False
        self.frames_panel.layout.display = '' if self._chosen == FRAMES else 'none'
        self._on_change()

    def allow_option(self, key: str, available: bool, why: str = '') -> None:
        """*key* can be chosen, or is off with *why* as its tooltip."""
        button = self.buttons[key]
        button.disabled = not available
        button.tooltip = self._tips[key] if available else why
        if not available and self._chosen == key:
            self.choose_option(SHOWN)

    # -- the frames ------------------------------------------------------
    def show_frames(self, labels: Sequence[str], shown: int, *, new_list: bool) -> None:
        """The list follows the frames: a new list (a new BUILD) starts with
        the frame on screen ticked; the same list keeps its ticks and takes
        the labels (an edited mark) as they are now."""
        names = [numbered(k, label) for k, label in enumerate(labels)]
        if new_list or len(names) != len(self.frame_boxes):
            boxes = []
            for k, name in enumerate(names):
                box = widgets.Checkbox(value=(k == shown), description=name, indent=False,
                                       layout=widgets.Layout(width='auto'))
                box.observe(lambda _c: self._on_change(), names='value')
                boxes.append(box)
            self.frame_boxes = boxes
            self.frame_list.children = tuple(boxes)
            return
        for box, name in zip(self.frame_boxes, names):
            if box.description != name:
                box.description = name

    def checked(self) -> List[int]:
        """The ticked frames, numbered from 1."""
        return [k + 1 for k, box in enumerate(self.frame_boxes) if box.value]

    def _tick_all(self, on: bool) -> None:
        for box in self.frame_boxes:
            box.value = on
        self._on_change()
