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


def unedited(label: str) -> str:
    label = str(label or '')
    return label[:-len(EDITED)] if label.endswith(EDITED) else label


def edited(label: str) -> str:
    return unedited(label) + EDITED


def labelled(label: str, is_edited: bool) -> str:
    """The label with the edited mark exactly when the frame is edited."""
    return edited(label) if is_edited else unedited(label)


def mark_edited_block(blocks_text: str, idx: int,
                       parse: Callable[[str], list],
                       render: Callable[[list], str]) -> str:
    """Mark the block at *idx* edited, the Builder's frame path.

    The Builder parses its named XYZ blocks and renders them back; this
    writes ``edited()`` into the block's comment so the stepper reads it.
    The parse/render pair stays with the tab -- the mark is what two tabs
    share.
    """
    records = parse(blocks_text)
    if not records or not 0 <= idx < len(records):
        return blocks_text
    records[idx]['comment'] = edited(str(records[idx].get('comment') or ''))
    return render(records)


def numbered(index: int, label: str) -> str:
    """A frame as the stepper names it, with its number in front."""
    return f'{index + 1}. {label or f"Isomer {index + 1}"}'


def geometry_key(rows: Sequence[str]) -> tuple:
    """Atom lines as (element, x, y, z) rounded to 0.001 A: two writes of one
    geometry compare equal whatever their spacing or comment line."""
    key = []
    for row in rows:
        parts = str(row).split()
        try:
            key.append((parts[0], round(float(parts[1]), 3) + 0.0,
                        round(float(parts[2]), 3) + 0.0, round(float(parts[3]), 3) + 0.0))
        except (IndexError, ValueError):
            key.append((' '.join(parts), 0.0, 0.0, 0.0))
    return tuple(key)


def elements_of(key: tuple) -> tuple:
    return tuple(atom[0] for atom in key)


def new_frame_record(key: tuple) -> dict:
    """What a frame was built as: its geometry, and whether it still is the
    molecule of the build SMILES (False once atoms, elements or bonds change)."""
    return {'original': key, 'smiles': True}


def keep_in_frame(isomers: list, index: int, rows: Sequence[str], record: dict,
                  constitution_changed: bool = False) -> None:
    """Frame *index* becomes the atom *rows*. The edited mark is shown only
    while the geometry differs from what was built; the build SMILES stays
    with the frame unless the edit changed what the molecule is."""
    key = geometry_key(rows)
    if key == record['original']:
        record['smiles'] = True
    elif constitution_changed or elements_of(key) != elements_of(record['original']):
        record['smiles'] = False
    _old, _count, label = isomers[index]
    isomers[index] = ('\n'.join(rows), len(rows),
                      labelled(label, key != record['original']))


def relabel(isomers: list, records: Sequence[dict],
            atom_lines: Callable[[str], List[str]]) -> None:
    """Every frame's edited mark, from its geometry against what was built."""
    for k, (entry, record) in enumerate(zip(isomers, records)):
        changed = geometry_key(atom_lines(entry[0])) != record['original']
        label = labelled(entry[2], changed)
        if label != entry[2]:
            isomers[k] = (entry[0], entry[1], label)


def follow_the_frames(old_items: Sequence, old_records: Sequence[dict],
                      old_ticks: Sequence[bool], new_items: Sequence,
                      atom_lines: Callable[[str], List[str]], *, from_run: bool):
    """A new frame list, and what of the old one goes with it.

    Returns ``(records, ticks, note)``. *from_run*: Optimise all handed the
    same frames back in the same order -- everything stays by position. The
    same geometries in another order (SORT FRAMES): records and ticks follow
    their geometry. Anything else is a new set of frames (a BUILD): new
    records, and ``ticks`` None for the caller to tick the frame on screen --
    unless it looks like the old set re-ordered and the ticks cannot be
    matched, when every tick is taken off and *note* says so, rather than
    send a different set than the one ticked.
    """
    n = len(new_items)
    keys_new = [geometry_key(atom_lines(entry[0])) for entry in new_items]
    aligned = len(old_items) == n and len(old_records) == n
    ticks_aligned = list(old_ticks) if len(old_ticks) == n else None
    if from_run and aligned:
        return [dict(record) for record in old_records], ticks_aligned, ''
    keys_old = [geometry_key(atom_lines(entry[0])) for entry in old_items]
    if aligned and n and sorted(map(repr, keys_old)) == sorted(map(repr, keys_new)):
        unused = list(range(n))
        records, ticks = [], []
        for key in keys_new:
            j = next(j for j in unused if keys_old[j] == key)
            unused.remove(j)
            records.append(old_records[j])
            ticks.append(bool(ticks_aligned[j]) if ticks_aligned else False)
        return records, ticks, ''
    records = [new_frame_record(key) for key in keys_new]
    same_names = (len(old_items) == n and n and sorted(unedited(e[2]) for e in old_items)
                  == sorted(unedited(e[2]) for e in new_items))
    if same_names and any(old_ticks):
        return records, [False] * n, ('The frames changed and the ticks could not follow '
                                      'them: tick the frames to compute again.')
    return records, None, ''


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
    def show_frames(self, labels: Sequence[str], shown: int, *, new_list: bool,
                    ticks: Optional[Sequence[bool]] = None) -> None:
        """The list follows the frames: a new list starts with *ticks* (the
        ones carried over), or else with the frame on screen ticked; the same
        list keeps its ticks and takes the labels (an edited mark) as they
        are now."""
        names = [numbered(k, label) for k, label in enumerate(labels)]
        if new_list or len(names) != len(self.frame_boxes):
            if ticks is None or len(ticks) != len(names):
                # An index left over from a longer list still means a frame.
                on = shown % len(names) if names else -1
                ticks = [k == on for k in range(len(names))]
            boxes = []
            for k, name in enumerate(names):
                box = widgets.Checkbox(value=bool(ticks[k]), description=name, indent=False,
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

    def tick_states(self) -> List[bool]:
        return [bool(box.value) for box in self.frame_boxes]

    def untick(self, numbers: Iterable[int]) -> None:
        """Take the ticks off frames *numbers* (from 1): the ones already sent."""
        for number in numbers:
            if 0 < number <= len(self.frame_boxes):
                self.frame_boxes[number - 1].value = False

    def _tick_all(self, on: bool) -> None:
        for box in self.frame_boxes:
            box.value = on
        self._on_change()
