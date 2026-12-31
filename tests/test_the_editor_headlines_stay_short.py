"""Every status headline the editor can be read to write stays one short line.

The status overlay sits on the picture, so its headline is read while the
structure is looked at: one line, the verdict, at most HEADLINE_CEILING
characters -- the rest goes into the closed details section (see
:mod:`delfin.dashboard.editor_text`).  Measured by static inspection: every
call that hands text to the editor's status setter is read off the source,
its literal lines composed into a headline the way the overlay composes them,
and each interpolated value counted as VALUE_WIDTH characters.  A call whose
first line is a variable cannot be read this way and is left to the
compose-level ceiling, which holds for any text.
"""

from __future__ import annotations

import ast
from pathlib import Path

from delfin.dashboard import editor_text as text

_ROOT = Path(__file__).resolve().parents[1] / 'delfin' / 'dashboard'
HEADLINE_CEILING = 90
#: What an interpolated value is counted as: a number with its sign and
#: decimals, an element pair, a short method name.
VALUE_WIDTH = 8
_VALUE = 'x' * VALUE_WIDTH

#: Calls whose measured headline is long only because of how interpolated
#: values are counted, keyed by (file, the first 40 characters of the first
#: line as read).  Short on purpose: a new entry needs the value to be what
#: makes the line long, never the words.
ALLOWED = {
    # A sentence variable glued on without a space: the reading cannot see
    # the full stop that ends the headline ("... to spend within an hour.").
    ('structure_editor.py', 'At xxxxxxxx K this structure has xxxxxxx'),
}

#: (file, the names its status text is handed to).
_PRODUCERS = (
    ('structure_editor.py', {'_set_mol_status'}),
    ('climb.py', {'_say'}),
)


def _static(node):
    """(text, interpolated) for a node built of literals, or (None, True)."""
    if isinstance(node, ast.Constant) and isinstance(node.value, str):
        return node.value, False
    if isinstance(node, ast.JoinedStr):
        out = ''
        for part in node.values:
            out += part.value if isinstance(part, ast.Constant) else _VALUE
        return out, any(not isinstance(p, ast.Constant) for p in node.values)
    if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Add):
        left, _ = _static(node.left)
        right, _ = _static(node.right)
        if left is None and right is None:
            return None, True
        return (left if left is not None else _VALUE) + (
            right if right is not None else _VALUE), True
    if isinstance(node, ast.IfExp):
        body, _ = _static(node.body)
        other, _ = _static(node.orelse)
        if body is None and other is None:
            return None, True
        # The longer branch is the one that has to fit.
        return max((t for t in (body, other) if t is not None), key=len), True
    return None, True


def _status_calls():
    """(file, line, lines-as-written) for every statically readable status."""
    found = []
    for name, setters in _PRODUCERS:
        path = _ROOT / name
        tree = ast.parse(path.read_text(encoding='utf-8'))
        for node in ast.walk(tree):
            if not isinstance(node, ast.Call):
                continue
            func = node.func
            called = func.id if isinstance(func, ast.Name) else None
            if called in setters:
                args = node.args
            elif (called == 'schedule_ui_update' and node.args
                  and isinstance(node.args[0], ast.Name)
                  and node.args[0].id in setters):
                args = node.args[1:]
            else:
                continue
            if not args or isinstance(args[0], ast.Starred):
                continue
            first, _ = _static(args[0])
            if first is None:
                continue
            lines = [first]
            for arg in args[1:]:
                said, _ = _static(arg) if not isinstance(arg, ast.Starred) else (None, True)
                lines.append(said if said is not None else _VALUE)
            found.append((name, node.lineno, lines))
    return found


def _as_written(lines):
    """The headline the producer wrote, before the overlay had to cut it.

    The overlay cuts a long first sentence to its first clause or to the
    words that fit, so measuring what it draws would pass every line; when
    the headline is a prefix of the first line, what is measured is the
    whole first sentence the cut started from.
    """
    head, _details = text.compose(lines)
    if not lines[0].startswith(head.rstrip('…')):
        return head                       # read off a known shape
    first, _rest = text._first_sentence(lines[0])
    return first


def test_the_ceiling_is_the_one_the_overlay_uses():
    assert text.HEADLINE_TARGET == HEADLINE_CEILING


def test_every_readable_status_headline_fits_one_line():
    calls = _status_calls()
    # The census itself must see the editor, or the ceiling checks nothing.
    assert len(calls) > 150, len(calls)
    too_long = []
    for name, lineno, lines in calls:
        head = _as_written(lines)
        if len(head) <= HEADLINE_CEILING:
            continue
        if (name, lines[0][:40]) in ALLOWED:
            continue
        too_long.append(f'{name}:{lineno} ({len(head)}) {head}')
    assert not too_long, '\n'.join(too_long)


def test_the_allow_list_names_only_calls_that_still_exist():
    present = {(name, lines[0][:40]) for name, _lineno, lines in _status_calls()}
    assert set(ALLOWED) <= present, set(ALLOWED) - present


def test_any_text_composes_to_a_headline_under_the_ceiling():
    """Also what no inspection can read: a sentence built at run time."""
    long_one = ('The climb went somewhere ' + 'unexpected and long ' * 12).strip()
    for lines in (
        [long_one],
        [long_one + '. A second sentence.', 'more'],
        ['word' * 40],
        ['x: ' + 'y' * 200],
    ):
        head, details = text.compose(lines)
        assert 0 < len(head) <= HEADLINE_CEILING, head
        joined = ' '.join([head, *details])
        for line in lines:
            assert line in joined, line
