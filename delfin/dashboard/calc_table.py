"""The one table-and-JSON toolkit behind the dashboard's calculation tabs.

Four dashboard tabs grew the same machinery twice: the local calculations
browser and the remote archive each carry a "📊 Table" panel (a list of
column definitions, a JSON path dialect to read a value out of a ``.json``
file, a regex/text mode to read it out of a ``.out`` file, presets to save
and load the whole panel), and the browser and the ORCA builder each carry
a permutation-based RMSD alignment that needs an element-respecting atom
assignment. The two copies were maintained side by side and had already
drifted (the preset normaliser defaulted one column type differently on
each tab), so the *mechanism* lives here once and each tab keeps only the
few widgets and closures that are genuinely its own.

What is here is deliberately free of widgets, of the browser's ``state``
dict and of any ctx: every function takes what it reads as an argument and
returns a plain value, so it can be driven from a test without building a
whole tab. The tab-side wrappers that keep their old names alive are thin
calls to these.

A note on the JSON path dialect, because three dotted-path readers exist in
this repository and they are not interchangeable:

* :func:`json_extract_path_values` (here) is the **table column** reader. It
  answers a *list* of values, because a column either takes the last or
  first match or prints every match, and a JSON path in a table preset is
  expected to yield zero, one or many values. It reads ``a.b[0]``,
  ``a[*].b``, ``a[?(x==1)]`` and falls back to a recursive key search so
  that a preset written against ``DELFIN_Data.json`` keeps working when the
  block moves one level down.
* ``delfin/analysis/results_overview.py::_json_path_get`` predates this and
  answers a single value (``None`` when a hop is missing), with its own
  ``[*]`` and ``?(@.k=="v")`` dialect. It is the results-overview reader and
  has its own tests and callers; folding one into the other would change
  what one of them returns for an ambiguous path, so they stay separate.
  The copy this module removes is the one that was *identical*.
* ``delfin/agent``'s tool-argument paths are unrelated (dict keys, not a
  dialect).

The dialog on whether to unify the first two belongs to whoever can measure
both callers; nothing here depends on that decision.
"""

from __future__ import annotations

import json
import re
from typing import Any

#: A number as the tables print it: an optional sign, a decimal point or
#: comma, and an exponent that some exports spell with ``D`` (Fortran).
TABLE_NUMBER_RE = re.compile(
    r'[-+]?(?:(?:\d+[.,]\d*)|(?:[.,]\d+)|\d+)(?:[eEdD][-+]?\d+)?'
)
#: The same number, anchored, for deciding whether a whole cell is numeric.
TABLE_NUMBER_FULL_RE = re.compile(
    r'^[-+]?(?:(?:\d+[.,]\d*)|(?:[.,]\d+)|(?:\d+))(?:[eEdD][-+]?\d+)?$'
)
#: The types a table column may have, and the occurrence modes it may use.
#:
#: ``TABLE_COLUMN_TYPE_DEFAULT`` is a parameter rather than a constant
#: because the two tabs disagree, measurably: the local browser's default
#: column is ``text`` (a literal substring of the file) and the remote
#: archive's is ``regex``. The census that counted these two functions as a
#: clone abstracts literals, so the drift was invisible to it; unify the
#: mechanism, keep each tab's default.
TABLE_COLUMN_TYPES = ('text', 'regex', 'json')
TABLE_OCCURRENCES = ('last', 'first', 'all')
PLACEHOLDER_FOR_TYPE = {'regex': 'regex pattern', 'json': 'key.path',
                        'text': 'literal text'}
#: What a cell holds when the column matched nothing.
NO_VALUE = '—'


# ---------------------------------------------------------------------------
# Numbers
# ---------------------------------------------------------------------------

def normalize_table_number(token: Any) -> str:
    """A printed number as a Python-comparable string: ``D`` exponent to
    ``E``, and a decimal comma to a decimal point when there is no point."""
    value = str(token).strip().replace('D', 'E').replace('d', 'e')
    if ',' in value and '.' not in value:
        value = value.replace(',', '.')
    return value


def is_table_number(text: Any) -> bool:
    """Whether the whole of *text* is one number (decimal comma allowed)."""
    return bool(TABLE_NUMBER_FULL_RE.fullmatch(str(text).strip()))


def to_decimal_comma(value: Any) -> str:
    """*value* with ``.`` written as ``,`` when it is a whole number.

    The CSV export of a table follows the chemistry convention of the person
    reading it, so a cell that is entirely a number is re-spelled; a cell
    that is prose with a number in it is left alone.
    """
    text = str(value)
    if not is_table_number(text):
        return text
    return text.replace('.', ',')


# ---------------------------------------------------------------------------
# A JSON path, as a table column asks for it
# ---------------------------------------------------------------------------

def normalize_json_path(path: Any) -> str:
    """Normalize common JSONPath-like prefixes to the local dot syntax."""
    normalized = str(path or '').strip()
    if not normalized:
        return ''
    if normalized.startswith('$'):
        normalized = normalized[1:]
    return normalized.lstrip('.')


def split_json_path(path: str) -> list[str]:
    """Split a JSON path on dots, keeping bracket expressions whole.

    A dot inside ``['a.b']`` or inside a ``?(...)`` filter is part of the
    selector, not a separator, so the splitter tracks bracket depth and the
    quote state the brackets may hold.
    """
    parts: list[str] = []
    buf: list[str] = []
    bracket_depth = 0
    quote = None
    escaped = False
    for ch in path:
        if quote is not None:
            buf.append(ch)
            if escaped:
                escaped = False
                continue
            if ch == '\\':
                escaped = True
            elif ch == quote:
                quote = None
            continue
        if ch in ('"', "'") and bracket_depth > 0:
            quote = ch
            buf.append(ch)
            continue
        if ch == '[':
            bracket_depth += 1
            buf.append(ch)
            continue
        if ch == ']':
            if bracket_depth > 0:
                bracket_depth -= 1
            buf.append(ch)
            continue
        if ch == '.' and bracket_depth == 0:
            token = ''.join(buf).strip()
            if token:
                parts.append(token)
            buf = []
            continue
        buf.append(ch)
    tail = ''.join(buf).strip()
    if tail:
        parts.append(tail)
    return parts


def parse_json_part(part: str) -> tuple[str, str | None, Any]:
    """One path part as ``(key, selector_kind, selector_value)``.

    Supported selectors: ``[*]`` (wildcard), ``[index]`` and ``[?(...)]``
    (filter). A part with no selector returns ``None`` as its kind.
    """
    text = part.strip()
    if not text:
        return '', None, None
    if '[' not in text or not text.endswith(']'):
        return text, None, None
    bracket_pos = text.find('[')
    key = text[:bracket_pos].strip()
    selector = text[bracket_pos + 1:-1].strip()
    if selector == '*':
        return key, 'wildcard', None
    if re.fullmatch(r'-?\d+', selector):
        return key, 'index', int(selector)
    if selector.startswith('?(') and selector.endswith(')'):
        return key, 'filter', selector[2:-1].strip()
    return key, None, None


def parse_json_value(raw: Any) -> Any:
    """A filter's right-hand side as a value: quoted string, bool, null,
    number, else the token itself."""
    token = str(raw).strip()
    if len(token) >= 2 and token[0] == token[-1] and token[0] in ('"', "'"):
        return token[1:-1]
    low = token.lower()
    if low == 'true':
        return True
    if low == 'false':
        return False
    if low == 'null':
        return None
    try:
        if any(ch in token for ch in ('.', 'e', 'E')):
            return float(token)
        return int(token)
    except Exception:
        return token


def compare_json_values(lhs: Any, op: str, rhs: Any) -> bool:
    """A filter comparison; equal means equal as numbers when both parse as
    numbers, and as text otherwise."""
    if op in ('==', '!='):
        equal = lhs == rhs
        if not equal:
            try:
                equal = float(lhs) == float(rhs)
            except Exception:
                equal = str(lhs) == str(rhs)
        return equal if op == '==' else (not equal)
    try:
        lval, rval = float(lhs), float(rhs)
    except Exception:
        lval, rval = str(lhs), str(rhs)
    if op == '>':
        return lval > rval
    if op == '>=':
        return lval >= rval
    if op == '<':
        return lval < rval
    if op == '<=':
        return lval <= rval
    return False


def json_item_matches_filter(item: Any, expression: str) -> bool:
    """Whether one record satisfies a ``@.key op value`` filter expression.

    Clauses are joined by ``&&`` or ``and``; a record is a filter match only
    when every clause holds.
    """
    if not isinstance(item, dict):
        return False
    clauses = [c.strip()
               for c in re.split(r'\s*(?:&&|\band\b)\s*', expression)
               if c.strip()]
    if not clauses:
        return False
    for clause in clauses:
        m = re.match(r'^@\.(\w+)\s*(==|!=|>=|<=|>|<)\s*(.+)$', clause)
        if not m:
            return False
        key, op, raw_rhs = m.groups()
        if not compare_json_values(item.get(key), op, parse_json_value(raw_rhs)):
            return False
    return True


def apply_json_selector(values: list, selector_kind: str | None,
                        selector_value: Any) -> list:
    """Apply a parsed selector to the values a hop produced."""
    if selector_kind is None:
        return values
    selected: list = []
    for value in values:
        if selector_kind == 'wildcard':
            if isinstance(value, list):
                selected.extend(value)
            elif isinstance(value, dict):
                selected.extend(value.values())
        elif selector_kind == 'index':
            if isinstance(value, list):
                try:
                    selected.append(value[selector_value])
                except Exception:
                    pass
        elif selector_kind == 'filter':
            if isinstance(value, list):
                for item in value:
                    if json_item_matches_filter(item, selector_value):
                        selected.append(item)
            elif json_item_matches_filter(value, selector_value):
                selected.append(value)
    return selected


def collect_key_values(node: Any, key: str) -> list:
    """Every value of *key* anywhere under *node*, depth first.

    This is the convenience a table column leans on: a preset names
    ``final_energy`` and the file has it three blocks down.
    """
    matches: list = []
    stack = [node]
    while stack:
        current = stack.pop()
        if isinstance(current, dict):
            if key in current:
                matches.append(current[key])
            for value in reversed(list(current.values())):
                stack.append(value)
        elif isinstance(current, list):
            for item in reversed(current):
                stack.append(item)
    return matches


def json_step(node: Any, part: str) -> list:
    """Follow one path hop from *node*, returning the matched values."""
    key, selector_kind, selector_value = parse_json_part(part)
    if isinstance(node, dict):
        if key == '*':
            matches = list(node.values())
        elif key in node:
            matches = [node[key]]
        else:
            matches = collect_key_values(node, key)
        return apply_json_selector(matches, selector_kind, selector_value)
    if isinstance(node, list):
        lower_key = key.lower()
        if key in ('*', '[]'):
            matches = list(node)
        elif lower_key == 'last':
            matches = [node[-1]] if node else []
        elif lower_key == 'first':
            matches = [node[0]] if node else []
        elif key == '':
            matches = [node]
        else:
            try:
                matches = [node[int(key)]]
            except Exception:
                matches = []
                for item in node:
                    if isinstance(item, dict) and key in item:
                        matches.append(item[key])
                if not matches:
                    for item in node:
                        if isinstance(item, (dict, list)):
                            matches.extend(json_step(item, key))
        return apply_json_selector(matches, selector_kind, selector_value)
    return []


def json_extract_path_values(json_data: Any, path: str) -> list:
    """Every value *path* selects in *json_data*; a list, flattened one level."""
    path = normalize_json_path(path)
    parts = split_json_path(path)
    if not parts:
        return []
    nodes = [json_data]
    for part in parts:
        next_nodes: list = []
        for node in nodes:
            next_nodes.extend(json_step(node, part))
        if not next_nodes:
            return []
        nodes = next_nodes
    flat: list = []
    for node in nodes:
        if isinstance(node, list):
            flat.extend(node)
        else:
            flat.append(node)
    return flat


# ---------------------------------------------------------------------------
# One table column against one file
# ---------------------------------------------------------------------------

def _table_number_tokens(text: str) -> list[str]:
    """The raw number tokens in *text*, left as printed.

    Raw rather than parsed, deliberately: :func:`normalize_table_number`
    keeps ``1,5`` and a Fortran ``1.0D+02`` as text the table can print,
    while ``delfin/agent/benchmark.py::numbers_in`` grades an answer against
    a tolerance and so has to resolve both readings to floats. Different
    jobs, different answers.
    """
    return [m.group(0) for m in TABLE_NUMBER_RE.finditer(text)]


def extract_text_values(column: dict, text: str) -> list:
    """A ``regex`` or ``text`` column read off a file's text.

    Returns the values the column takes, or ``(value, line)`` pairs for
    ``occ == 'all'`` so the table can show which line each number came from.
    A match with no number after it keeps the matched text, and a number is
    looked for on the rest of the line first, then in the next 240
    characters -- ORCA wraps a long line and the number lands on the next
    one.
    """
    pattern = column.get('pattern', '').strip()
    occ = column.get('occ', 'last')
    kind = column.get('type', 'regex')
    rx = re.compile(re.escape(pattern) if kind == 'text' else pattern)
    values: list[tuple[str, int]] = []
    for match in rx.finditer(text):
        line_num = text[:match.start()].count('\n') + 1
        if rx.groups > 0:
            group = match.group(1)
            values.append((str(group).strip() if group is not None else NO_VALUE,
                           line_num))
            continue
        line_end = text.find('\n', match.end())
        if line_end == -1:
            line_end = len(text)
        numbers = _table_number_tokens(text[match.end():line_end])
        if numbers:
            values.append((normalize_table_number(numbers[0]), line_num))
            continue
        near = _table_number_tokens(text[match.end():min(len(text), match.end() + 240)])
        if near:
            values.append((normalize_table_number(near[0]), line_num))
            continue
        values.append((match.group(0).strip(), line_num))
    if not values:
        return [NO_VALUE]
    if occ == 'all':
        return values
    if occ == 'first':
        return [values[0][0]]
    return [values[-1][0]]


def extract_column_values(column: dict, text: str, json_data: Any) -> list:
    """What one column definition reads out of one file.

    ``(value, line)`` pairs are returned for ``occ == 'all'``, a value list
    otherwise, and ``[NO_VALUE]`` when nothing matched or ``["err:..."]``
    when the pattern itself is unusable -- the table shows the refusal
    rather than a silently empty cell.
    """
    kind = column.get('type', 'regex')
    pattern = column.get('pattern', '').strip()
    occ = column.get('occ', 'last')
    if not pattern:
        return [NO_VALUE]
    try:
        if kind in ('regex', 'text'):
            return extract_text_values(column, text)
        if kind == 'json':
            if json_data is None:
                return [NO_VALUE]
            values = json_extract_path_values(json_data, pattern)
            if not values:
                return [NO_VALUE]
            rendered = [str(v) for v in values]
            if occ == 'all':
                return rendered
            if occ == 'first':
                return [rendered[0]]
            return [rendered[-1]]
    except Exception as exc:                                    # noqa: BLE001
        return [f'err:{exc}']
    return [NO_VALUE]


def table_rows(label: str, columns: list, column_values: list,
               fmt=str) -> list[list[str]]:
    """The table rows one file contributes, for both Table panels.

    *column_values* is :func:`extract_column_values` per column.  A file
    gives as many rows as its longest column; an ``occ == 'all'`` column
    carries a second cell with the line the value was read from.  *fmt*
    renders a value (the decimal-comma switch of the calling tab).
    """
    rows = []
    for index in range(max((len(vs) for vs in column_values), default=1)):
        row = [label]
        for column, values in zip(columns, column_values):
            is_all = column.get('occ') == 'all'
            line = NO_VALUE
            if not values or values == [NO_VALUE] or index >= len(values):
                value = NO_VALUE
            elif isinstance(values[index], tuple):
                value = fmt(values[index][0])
                if values[index][1] is not None:
                    line = str(values[index][1])
            else:
                value = fmt(values[index])
            row.append(value)
            if is_all:
                row.append(line)
        rows.append(row)
    return rows


# ---------------------------------------------------------------------------
# Column definitions and preset files
# ---------------------------------------------------------------------------

def normalize_column_defs(columns: Any, *, default_type: str) -> list[dict]:
    """The column definitions a preset may hold, as the panel stores them.

    An unknown type or occurrence falls back to the tab's own default, and
    an empty list falls back to the tab's own starting column -- which is
    also per tab (``default_type``), because that is exactly the difference
    that was measured between the two copies.
    """
    normalized = []
    for col in columns or []:
        if not isinstance(col, dict):
            continue
        col_type = str(col.get('type', default_type) or default_type).strip().lower()
        if col_type not in TABLE_COLUMN_TYPES:
            col_type = default_type
        occ = str(col.get('occ', 'last') or 'last').strip().lower()
        if occ not in TABLE_OCCURRENCES:
            occ = 'last'
        normalized.append({
            'name': str(col.get('name', '') or '').strip(),
            'type': col_type,
            'pattern': str(col.get('pattern', '') or '').strip(),
            'occ': occ,
        })
    return normalized or default_column_defs(default_type)


def default_column_defs(default_type: str = 'text') -> list[dict]:
    """The one column a freshly opened table panel starts with."""
    return [{'name': 'Value 1', 'type': default_type, 'pattern': '',
             'occ': 'last'}]


#: The preset file's marker, so a foreign JSON file is refused rather than
#: loaded as an empty panel.
PRESET_KIND = 'delfin_extract_table_preset'


def parse_table_preset_text(raw_text: str, *, default_type: str) -> dict:
    """A saved table preset, validated and defaulted.

    Raises ``ValueError`` with a message meant for the panel's status line:
    the four ways a file can be wrong (not JSON, not an object, another
    product's preset, no target file) are what a person actually hits.
    """
    try:
        payload = json.loads(raw_text)
    except Exception as exc:
        raise ValueError(f'Invalid preset JSON: {exc}') from exc
    if not isinstance(payload, dict):
        raise ValueError('Preset file must contain a JSON object.')
    kind = str(payload.get('kind', '') or '').strip()
    if kind and kind != PRESET_KIND:
        raise ValueError('Not a DELFIN extract-table preset file.')
    payload = dict(payload)
    payload['columns'] = normalize_column_defs(payload.get('columns'),
                                               default_type=default_type)
    payload['scope'] = str(payload.get('scope', 'all') or 'all').strip().lower()
    if payload['scope'] not in ('all', 'selected'):
        payload['scope'] = 'all'
    payload['recursive'] = bool(payload.get('recursive', False))
    payload['decimal_comma'] = bool(payload.get('decimal_comma', False))
    payload['file'] = str(payload.get('file', '') or '').strip()
    if not payload['file']:
        raise ValueError('Preset file is missing the table target file.')
    return payload


def table_preset_payload(file: str, scope: str, recursive: bool,
                         decimal_comma: bool, column_defs: Any, *,
                         default_type: str) -> dict:
    """The payload a preset is saved as."""
    scope = str(scope or 'all').strip().lower()
    if scope not in ('all', 'selected'):
        scope = 'all'
    return {
        'kind': PRESET_KIND,
        'version': 1,
        'file': str(file or '').strip(),
        'scope': scope,
        'recursive': bool(recursive),
        'decimal_comma': bool(decimal_comma),
        'columns': normalize_column_defs(column_defs, default_type=default_type),
    }


# ---------------------------------------------------------------------------
# Element assignment between two geometries (permutation-based RMSD)
# ---------------------------------------------------------------------------

def square_distance_matrix(a, b):
    """The ``(len(a), len(b))`` matrix of squared distances between rows.

    Kept as ``einsum`` over the broadcast difference: the pairwise
    ``(a-b)**2`` sum is what a Hungarian assignment costs out, and building
    the full cube once measured cheaper than any loop over pairs.
    """
    import numpy as np

    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    diff = a[:, None, :] - b[None, :, :]
    return np.einsum('ijk,ijk->ij', diff, diff)


def element_assignment_for_rotation(ref_symbols_lc, target_symbols_lc,
                                    ref_rot_centered, target_centered, *,
                                    on_missing_scipy: str = 'raise'):
    """Map every reference atom onto a target atom of the same element.

    Atoms are grouped by element and, inside a group, paired by the cheapest
    total squared distance, so the assignment respects what the elements
    allow: a rotation guess that puts two oxygens on two carbons simply
    fails instead of being scored. ``None`` means "this rotation was not
    usable", and the caller tries the next one.

    The two callers disagree on exactly one thing -- what a missing SciPy
    means. The calculations browser's alignment cannot answer at all, so it
    raises ``RuntimeError``; the ORCA builder's is one guess among several
    and simply returns ``None``. Both behaviours are kept, named, rather
    than one of them silently changed by the merge.
    """
    try:
        from scipy.optimize import linear_sum_assignment
    except Exception as exc:                                    # noqa: BLE001
        if on_missing_scipy == 'raise':
            raise RuntimeError(
                'SciPy is required for permutation-based RMSD alignment.'
            ) from exc
        return None

    import numpy as np

    mapping = np.full(len(ref_symbols_lc), -1, dtype=int)
    ref_groups: dict = {}
    target_groups: dict = {}
    for idx, symbol in enumerate(ref_symbols_lc):
        ref_groups.setdefault(symbol, []).append(idx)
    for idx, symbol in enumerate(target_symbols_lc):
        target_groups.setdefault(symbol, []).append(idx)
    if set(ref_groups) != set(target_groups):
        return None

    for symbol, ref_idx in ref_groups.items():
        target_idx = target_groups.get(symbol, [])
        if len(ref_idx) != len(target_idx):
            return None
        if len(ref_idx) == 1:
            mapping[ref_idx[0]] = target_idx[0]
            continue
        costs = square_distance_matrix(
            np.asarray(ref_rot_centered, dtype=float)[np.asarray(ref_idx, dtype=int)],
            np.asarray(target_centered, dtype=float)[np.asarray(target_idx, dtype=int)],
        )
        row_ind, col_ind = linear_sum_assignment(costs)
        for row_pos, col_pos in zip(row_ind, col_ind):
            mapping[int(ref_idx[row_pos])] = int(target_idx[col_pos])
    if np.any(mapping < 0):
        return None
    return mapping


def proper_axis_rotations():
    """The 24 proper rotations of the cube, as 3x3 matrices.

    Every permutation of the axes with every sign pattern whose determinant
    is ``+1``: the finite set of guesses an RMSD search starts from, so a
    symmetric molecule is found in one of its own orientations.
    """
    from itertools import permutations, product

    import numpy as np

    mats = []
    for perm in permutations((0, 1, 2)):
        for signs in product((-1.0, 1.0), repeat=3):
            mat = np.zeros((3, 3), dtype=float)
            for new_axis, old_axis in enumerate(perm):
                mat[old_axis, new_axis] = signs[new_axis]
            if np.linalg.det(mat) > 0.0:
                mats.append(mat)
    return mats


# ---------------------------------------------------------------------------
# One uploaded chunk, reassembled into the file it belongs to
# ---------------------------------------------------------------------------

def receive_upload_chunk(seq: int, *, meta_json: str, chunk_data: str,
                         bridge_state: dict, deps: 'UploadChunkDeps') -> None:
    """Store one chunk of an upload and finish its file when it is complete.

    The whole reason this lives in one function: it existed twice, once
    behind the tab's bridge-sequence widget and once behind its button, and
    the two had to agree on what a chunk total means, when a file is
    complete and how a refused chunk is undone. They diverged in exactly two
    places, both named by the caller rather than guessed here: how ``seq``
    is obtained, and whether the acknowledgement label is written.

    Nothing in the body is a widget: *bridge_state* is the tab's plain dict
    and *deps* carries the few operations that touch the file system, the
    status line and the upload budget. A failure is recorded on the batch
    and shown on the status line, and the caller's ``finally`` block must
    still acknowledge the sequence -- so an exception is caught here rather
    than propagated, exactly as before.
    """
    import base64

    batch_id = ''
    try:
        meta = json.loads(meta_json or '{}')
        batch_id = str(meta.get('batch_id') or '').strip() or f'batch_{seq}'
        upload_id = str(meta.get('upload_id') or '').strip() or f'{batch_id}:file'
        batch_total = max(1, int(meta.get('batch_total') or 1))
        chunk_index = int(meta.get('chunk_index') or 0)
        chunk_total = max(1, int(meta.get('chunk_total') or 1))
        raw_target = str(meta.get('target') or '').strip()
        rel_parts = deps.normalize_parts(
            meta.get('relative_path') or meta.get('name'))
        target_dir = (deps.current_dir() if not raw_target
                      else deps.parse_target_dir(raw_target))

        batch = bridge_state['batches'].setdefault(
            batch_id,
            {
                'expected_files': batch_total,
                'completed': set(),
                'saved_files': [],
                'unzipped_archives': [],
                'errors': [],
                'target_dir': target_dir,
            },
        )
        batch['expected_files'] = max(batch['expected_files'], batch_total)
        batch['target_dir'] = target_dir

        deps.check_chunk_plan(chunk_total, 0, rel_parts[-1])
        file_state = bridge_state['files'].setdefault(
            upload_id,
            {
                'batch_id': batch_id,
                'target': raw_target,
                'rel_parts': rel_parts,
                'chunk_total': chunk_total,
                'chunks': [None] * chunk_total,
            },
        )
        if file_state['chunk_total'] != chunk_total:
            raise ValueError('Upload chunk count changed during transfer.')
        if chunk_index < 0 or chunk_index >= chunk_total:
            raise ValueError('Invalid upload chunk index.')
        previous = file_state['chunks'][chunk_index]
        file_state['received'] = (file_state.get('received', 0)
                                  - len(previous or '') + len(chunk_data))
        try:
            deps.check_chunk_plan(chunk_total, file_state['received'],
                                  rel_parts[-1])
        except ValueError:
            bridge_state['files'].pop(upload_id, None)
            raise
        file_state['chunks'][chunk_index] = chunk_data

        if all(part is not None for part in file_state['chunks']):
            payload = base64.b64decode(''.join(file_state['chunks']))
            saved = deps.store_payload(target_dir, file_state['rel_parts'],
                                       payload)
            if saved['kind'] == 'zip':
                batch['unzipped_archives'].append(saved['path'])
            else:
                batch['saved_files'].append(saved['path'])
            batch['completed'].add(upload_id)
            bridge_state['files'].pop(upload_id, None)
            if len(batch['completed']) >= batch['expected_files']:
                deps.finalize_batch(batch_id, target_dir)
    except Exception as exc:                                    # noqa: BLE001
        if batch_id:
            batch = bridge_state['batches'].setdefault(
                batch_id,
                {
                    'expected_files': 1,
                    'completed': set(),
                    'saved_files': [],
                    'unzipped_archives': [],
                    'errors': [],
                    'target_dir': deps.current_dir(),
                },
            )
            batch['errors'].append(str(exc))
        deps.set_status(str(exc))


class UploadChunkDeps:
    """The operations :func:`receive_upload_chunk` needs from its tab.

    A plain holder rather than keyword arguments, so a caller reads as the
    tab it is (which directory is current, where a payload is written, what
    the status line says) and a test can pass three lines of fakes.
    """

    __slots__ = ('current_dir', 'parse_target_dir', 'normalize_parts',
                 'store_payload', 'finalize_batch', 'set_status',
                 'check_chunk_plan')

    def __init__(self, *, current_dir, parse_target_dir, normalize_parts,
                 store_payload, finalize_batch, set_status,
                 check_chunk_plan):
        self.current_dir = current_dir
        self.parse_target_dir = parse_target_dir
        self.normalize_parts = normalize_parts
        self.store_payload = store_payload
        self.finalize_batch = finalize_batch
        self.set_status = set_status
        self.check_chunk_plan = check_chunk_plan


# ---------------------------------------------------------------------------
# The column rows of a table panel
# ---------------------------------------------------------------------------

#: The per-row widgets a table panel builds. Every one is a live ipywidget, so
#: they are built by the tab and handed in rather than imported here: the
#: factory is the tab's widgets, which is also what lets a test drive the row
#: building with three stand-ins instead of a kernel.
class ColumnRowWidgets:
    """One column row: its widgets, the box holding them, and its state key.

    *box* is the container the panel puts on the page; the caller builds it,
    because only the caller knows its own layout. The rest is what the
    handlers read and what the panel keeps in ``state['table_col_widgets']``.
    """

    __slots__ = ('box', 'name', 'type_dd', 'occ_dd', 'pattern', 'preset_dd',
                 'remove')

    def __init__(self, *, box, name, type_dd, occ_dd, pattern, preset_dd,
                 remove):
        self.box = box
        self.name = name
        self.type_dd = type_dd
        self.occ_dd = occ_dd
        self.pattern = pattern
        self.preset_dd = preset_dd
        self.remove = remove

    def as_state(self) -> dict:
        """The mapping a panel keeps per row, keyed as both tabs key it."""
        return {'name': self.name, 'type_dd': self.type_dd,
                'occ_dd': self.occ_dd, 'pattern': self.pattern,
                'preset_dd': self.preset_dd}


#: The first preset label: selecting it means "no preset", not one.
NO_PRESET_LABEL = '— Preset —'


def make_column_row(col: dict, preset_labels: list) -> ColumnRowWidgets:
    """One column row's widgets, in the order both panels lay them out.

    Text for the column name, the type, the occurrence, the pattern, the
    preset dropdown and the ✕ button, in a horizontal box. Built here rather
    than in each tab because the two tabs' copies were identical; only the
    CSS classes and the preset labels differ, and the caller adds those.
    """
    import ipywidgets as widgets

    col_type = col.get('type', 'text')
    return ColumnRowWidgets(
        name=widgets.Text(
            value=col.get('name', ''),
            placeholder='Column name',
            layout=widgets.Layout(width='100px', height='26px'),
        ),
        type_dd=widgets.Dropdown(
            options=[('Text', 'text'), ('Regex', 'regex'),
                     ('JSON path', 'json')],
            value=col_type,
            layout=widgets.Layout(width='92px', height='26px'),
        ),
        occ_dd=widgets.Dropdown(
            options=[('last', 'last'), ('first', 'first'), ('all', 'all')],
            value=col.get('occ', 'last'),
            layout=widgets.Layout(width='66px', height='26px'),
        ),
        pattern=widgets.Text(
            value=col.get('pattern', ''),
            placeholder=PLACEHOLDER_FOR_TYPE.get(col_type, 'literal text'),
            layout=widgets.Layout(flex='1 1 0', min_width='0', width='1px',
                                  height='26px'),
        ),
        preset_dd=widgets.Dropdown(
            options=preset_labels,
            value=preset_labels[0],
            layout=widgets.Layout(width='180px', height='26px'),
        ),
        remove=widgets.Button(
            description='✕',
            layout=widgets.Layout(width='32px', height='26px'),
        ),
        box=widgets.HBox(
            [],
            layout=widgets.Layout(gap='4px', align_items='center',
                                  width='100%'),
        ),
    )


def rebuild_column_rows(column_defs: list, *, presets, collect, rebuild,
                        pattern_class, row_class, file_input_value,
                        set_file_input) -> list:
    """(Re)build one panel row per column definition, and return the rows.

    *presets* is ``(labels, names, types, patterns, occurrences)``;
    *collect* is the panel's own "read the widgets back into the
    definitions" callback, run before a preset or a removal changes them;
    *rebuild* re-enters this function (a row's handler rebuilds every row,
    because each handler closes over its own index, so a row cannot be
    reused); *pattern_class* tags the pattern input and *row_class* the box,
    under the panel's own names -- the two tabs' tests and stylesheets find
    their rows by them; *set_file_input* is where a JSON preset writes the
    default target file when the panel has none.

    The rows the rebuild drops are the caller's to close: the panel replaces
    the box's children itself, so that the widget-lifecycle rule (close what
    you drop) is applied by the code that owns the box.
    """
    labels, names, types, patterns, occurrences = presets
    rows = []
    for index, col in enumerate(column_defs):
        widgets_for_row = make_column_row(col, labels)
        pattern_widget = widgets_for_row.pattern
        pattern_widget.add_class(pattern_class)
        widgets_for_row.box.add_class(row_class)

        def _on_type_change(change, pw=pattern_widget):
            pw.placeholder = PLACEHOLDER_FOR_TYPE.get(change['new'],
                                                      'literal text')

        def _on_preset(change, idx=index):
            label = change['new']
            if label == labels[0]:
                return
            preset_index = labels.index(label)
            collect()
            column_defs[idx].update({
                'name': names[preset_index],
                'type': types[preset_index],
                'pattern': patterns[preset_index],
                'occ': occurrences[preset_index],
            })
            if types[preset_index] == 'json' and not file_input_value():
                set_file_input('DELFIN_Data.json')
            rebuild()

        def _on_remove(_button, idx=index):
            collect()
            if len(column_defs) > 1:
                column_defs.pop(idx)
            rebuild()

        widgets_for_row.type_dd.observe(_on_type_change, names='value')
        widgets_for_row.preset_dd.observe(_on_preset, names='value')
        widgets_for_row.remove.on_click(_on_remove)

        widgets_for_row.box.children = (widgets_for_row.name,
                                        widgets_for_row.type_dd,
                                        widgets_for_row.occ_dd,
                                        widgets_for_row.pattern,
                                        widgets_for_row.preset_dd,
                                        widgets_for_row.remove)
        rows.append(widgets_for_row)
    return rows
