"""The two marked ends of a path: an action Undo takes back, and a place to go.

"Mark the beginning" and "Mark the end" put a structure aside as one end of a
path the saddle press can search between.  Marking is an action like any
other, so it is one step of the history: Undo of a mark removes it and Redo
puts it back (:func:`kept` is what every history entry carries of the marks,
:func:`put_back` what Undo and Redo restore).  And a marked structure can be
looked at again: while a mark exists that is not what is on screen, "Show the
beginning" or "Show the end" loads it into the box as one Undo step.

Kept out of the editor's build, which is at its size ceiling; the editor
hands over what the presses act on as callables.
"""
from __future__ import annotations

from typing import Any, Callable, Dict, Optional, Tuple

import ipywidgets as widgets

from . import gfn_optimize as _gfn

#: The state keys the two marks live under, beginning first.
KEYS = ('path_from', 'path_to')
_NAMES = {'path_from': 'beginning', 'path_to': 'end'}

#: How far an atom may have moved and still be the marked structure, in A --
#: below the four decimals a geometry is written with.
_SAME = 1e-4


def kept(state: Dict[str, Any]) -> Dict[str, Any]:
    """The marks as a history entry holds them (geometries never edited)."""
    return {key: state.get(key) for key in KEYS}


def put_back(state: Dict[str, Any], entry: Dict[str, Any]) -> None:
    """Restore the marks an entry holds; an entry without one has none."""
    for key in KEYS:
        if entry.get(key):
            state[key] = entry[key]
        else:
            state.pop(key, None)


def _same(one: str, other: str) -> bool:
    if not one or not other:
        return False
    if len(_gfn.atom_lines(one)) != len(_gfn.atom_lines(other)):
        return False
    return _gfn.largest_shift(one, other) <= _SAME


def to_show(state: Dict[str, Any], here: str) -> Optional[Tuple[str, str]]:
    """``(name, xyz)`` of the mark a press would load, or None.

    The first mark that is not the structure on screen, beginning first, so
    with both marked the press alternates between the two.
    """
    for key in KEYS:
        if state.get(key) and not _same(state[key], here):
            return _NAMES[key], state[key]
    return None


def show_button() -> widgets.Button:
    """The press that loads a mark; hidden until one exists off screen."""
    return widgets.Button(
        description='Show the beginning', icon='eye',
        tooltip=('Put the marked structure back on screen, so it can be '
                 'looked at or worked on again. One Undo step: Undo returns '
                 'to what was there.'),
        layout=widgets.Layout(width='160px', height='30px', display='none'))


def refresh(button: widgets.Button, state: Dict[str, Any], here: str,
            offered: bool) -> None:
    """On screen exactly when a mark exists that is not what is shown."""
    got = to_show(state, here) if offered else None
    button.layout.display = '' if got else 'none'
    if got:
        button.description = f'Show the {got[0]}'


def show(state: Dict[str, Any], here: str, *, remember: Callable,
         write: Callable, say: Callable, refresh: Callable) -> bool:
    """Load the mark :func:`to_show` names, as one Undo step."""
    got = to_show(state, here)
    if not got:
        return False
    name, xyz = got
    rows = [line for line in str(xyz).splitlines()[2:] if line.strip()]
    if not rows:
        return False
    remember(f'showing the marked {name}')
    write(rows, f'The marked {name}')
    refresh()
    say(f'The marked {name} is on screen. Undo goes back to what was there.')
    return True


def press(state: Dict[str, Any], xyz: str, *, remember: Callable,
          refresh: Callable, say: Callable,
          same_molecule: Callable[[str, str], bool]) -> None:
    """Mark what is on screen as the next end of a path, or clear both.

    Three states and one press, in the order the gesture is made: nothing, a
    beginning, both -- and the third press empties them so a new pair can be
    marked.  Each of the three is one Undo step.  Marking is what puts "from
    the end you marked" in the box beside the saddle press.
    """
    if not xyz:
        return
    if state.get('path_from') and state.get('path_to'):
        remember('clearing the marks')
        state.pop('path_from', None)
        state.pop('path_to', None)
        refresh()
        say('Marks cleared. Mark a beginning to start again; Undo brings '
            'them back.')
        return
    atoms = len(_gfn.atom_lines(xyz))
    if not state.get('path_from'):
        remember('marking the beginning')
        state['path_from'] = xyz
        refresh()
        say(f'Beginning marked ({atoms} atoms). Build or load the other '
            'structure and mark it as the end.')
        return
    if xyz.strip() == str(state['path_from']).strip():
        say('That is the structure the beginning was marked on. Build or load '
            'the other end first.')
        return
    if not same_molecule(state['path_from'], xyz):
        say(f'The beginning is a different molecule from this one '
            f'({len(_gfn.atom_lines(state["path_from"]))} atoms against '
            f'{atoms}). A path between two ends matches them row by row.')
        return
    remember('marking the end')
    state['path_to'] = xyz
    # And the start moves onto the marks, the way it moves onto a scan's two
    # ends when one finishes: a pair completed by hand is the strongest
    # statement there is about what the user wants searched, and it has to
    # win over a pair left standing by something else (a scan, then two
    # marks, used to go on searching between the scan's ends).  Through the
    # wish, so a start this method cannot run from is left alone.
    state['saddle_start_wish'] = 'marked'
    refresh()
    say(f'End marked ({atoms} atoms). The saddle press now searches between '
        'the two.')
