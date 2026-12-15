"""The table and JSON toolkit is one mechanism, and both tabs still agree.

The local calculations browser and the remote archive each carried their own
copy of everything a "Table" panel needs -- a column definition, a JSON path
reader, a regex reader, a preset file, and the widget row that edits a column
-- and the copies had drifted where the duplication census could not see it,
because the census abstracts literals away: the preset normaliser defaulted a
column's type to ``text`` on one tab and ``regex`` on the other.

So the merge had a trap that a "does it import" test would have walked into.
These tests are the trap's opposite: for a merged pair they drive BOTH old
call sites, through the tab that owns each one, and require the same answer.
Two of them pin a real difference instead, so that a later tidy-up cannot
"unify" it into a behaviour change.

The tabs are driven as tabs: ``create_tab(ctx)`` builds the page, a control on
the page is clicked, and the answer is read back out of the rendered table.
The remote archive's table asks a remote host for its files, and that one
boundary -- ``list_remote_folder_files`` -- is stood in for, exactly once per
test, so the test reaches the tab's real reader without a network. Nothing
else about either tab is faked.
"""

from __future__ import annotations

import json
import re

import pytest

try:
    import delfin.dashboard.calc_table as calc_table
except ImportError:             # the base has no such module
    calc_table = None

#: What is missing, and why every test below is red on such a tree.
_MISSING = ('delfin/dashboard/calc_table.py is missing: this file proves that '
            'module, so every test in it is red on a tree without it')


@pytest.fixture(autouse=True)
def _the_toolkit_is_there():
    """Fail each test, not the file, when the module under proof is absent.

    A module-level import let the whole file go uncollectable on the base:
    pytest exits 4 and writes no case at all, which a "red on the base" check
    can only read as "never ran" -- the one answer that proves nothing either
    way. Failing per test gives every test in the file its own red case, named
    for what is missing.
    """
    if calc_table is None:
        pytest.fail(_MISSING)

#: A ``DELFIN_Data.json`` shaped like the real one, with two transitions so a
#: wildcard path and a filter path give different, checkable answers.
_DELFIN_DATA = {
    'tddft_absorption': {
        'transitions': [
            {'from_state': 'S0', 'to_state': 'S1', 'energy_eV': 2.5,
             'wavelength_nm': 495.9, 'oscillator_strength': 0.42},
            {'from_state': 'S0', 'to_state': 'S2', 'energy_eV': 3.1,
             'wavelength_nm': 400.0, 'oscillator_strength': 0.07},
        ],
    },
}


# ---------------------------------------------------------------------------
# Driving a tab as a tab
# ---------------------------------------------------------------------------

def _ctx(tmp_path):
    from delfin.dashboard.context import DashboardContext

    for name in ('calc', 'archive', 'office', 'home'):
        (tmp_path / name).mkdir(exist_ok=True)
    ctx = DashboardContext(calc_dir=tmp_path / 'archive',
                           archive_dir=tmp_path / 'archive',
                           office_dir=tmp_path / 'office')
    ctx.run_js = lambda script: None
    return ctx


def _walk(node, seen=None):
    """Every widget under *node* once, widgets being a graph, not a tree."""
    seen = set() if seen is None else seen
    if id(node) in seen:
        return
    seen.add(id(node))
    yield node
    for child in getattr(node, 'children', ()) or ():
        yield from _walk(child, seen)


def _rows(page, css_class):
    return [w for w in _walk(page)
            if css_class in getattr(w, '_dom_classes', ())]


def _preset_dropdown(page, row_class):
    """The preset dropdown of the first column row."""
    import ipywidgets as widgets

    (row,) = _rows(page, row_class)[:1]
    return next(w for w in _walk(row)
                if isinstance(w, widgets.Dropdown)
                and 'Preset' in ' '.join(map(str, w.options)))


def _cells(html_table):
    """The text of a rendered table, row by row."""
    return [[re.sub(r'<[^>]+>', '', cell).strip()
             for cell in re.findall(r'<t[dh][^>]*>(.*?)</t[dh]>', row,
                                    re.DOTALL)]
            for row in re.findall(r'<tr[^>]*>(.*?)</tr>', html_table,
                                  re.DOTALL)]


def _looks_like_table_status(widget):
    value = getattr(widget, 'value', '')
    return isinstance(value, str) and 'table' in value.lower() and '<span' in value


def _status_text(widget):
    return re.sub(r'<[^>]+>', '', widget.value)


def _browser_table(browser_refs, *, path, occ='all', col_type='json'):
    """Run the local browser's table panel over one column and one file."""
    browser_refs['sheet_state']['table_col_defs'] = [
        {'name': 'V', 'type': col_type, 'pattern': path, 'occ': occ}]
    browser_refs['calc_table_file_input'].value = 'DELFIN_Data.json'
    browser_refs['calc_table_run_btn'].click()
    return _cells(browser_refs['calc_table_output'].value)


def _remote_table(tab, remote_refs, *, preset_label, file_content, monkeypatch):
    """Run the remote archive's table panel over one column and one file.

    The remote scan is the only thing stood in for: it is the network
    boundary, not part of the reader this test is about. The remote target
    itself is already in place, set by the ``pages`` fixture before the tab
    was built.
    """
    from delfin.dashboard import tab_remote_archive as remote

    monkeypatch.setattr(
        remote, '_list_remote_folder_files',
        lambda *a, **k: [{'folder_name': 'job1',
                          'relative_path': 'job1/DELFIN_Data.json',
                          'content': file_content}])
    remote_refs['table_btn'].click()
    _preset_dropdown(tab, 'remote-table-col-row').value = preset_label
    remote_refs['table_file_input'].value = 'DELFIN_Data.json'
    remote_refs['table_run_btn'].click()
    return _cells(remote_refs['table_output_html'].value)


@pytest.fixture
def pages(tmp_path, monkeypatch):
    """Both tabs, built on the same temporary archive, and the folder's file."""
    monkeypatch.setenv('DELFIN_VOILA_ROOT_DIR', str(tmp_path))
    folder = tmp_path / 'archive' / 'job1'
    folder.mkdir(parents=True)
    (folder / 'DELFIN_Data.json').write_text(json.dumps(_DELFIN_DATA),
                                             encoding='utf-8')
    ctx = _ctx(tmp_path)

    from delfin.dashboard import tab_calculations_browser as browser
    from delfin.dashboard import tab_remote_archive as remote

    # The remote tab reads its transfer settings once, while it is being
    # built, so the target has to be in place before create_tab runs. It is
    # a boundary outside the reader: where the archive is, not how it reads.
    monkeypatch.setattr(
        remote, 'load_transfer_settings',
        lambda: {'host': 'remote.invalid', 'user': 'nobody',
                 'remote_path': '/archive', 'port': 22})

    browser_tab, browser_refs = browser.create_tab(ctx)
    remote_tab, remote_refs = remote.create_tab(ctx)
    return folder, browser_tab, browser_refs, remote_tab, remote_refs


def _data_rows(cells):
    """The body of a table, without its header: what the reader produced."""
    return [row[1:] for row in cells[1:]]


def _data_values(cells):
    return [cell for row in cells[1:] for cell in row]


# ---------------------------------------------------------------------------
# The delegation itself: both tabs go THROUGH the shared function
# ---------------------------------------------------------------------------

def test_both_tabs_read_their_table_columns_through_the_shared_function(
        pages, monkeypatch):
    """Replace the shared reader and BOTH tabs must change their answer.

    Every other test here compares two answers, which two independent copies
    would also pass. This one asks the question the merge is actually about:
    when the mechanism is changed in its one home, do the tabs follow? A tab
    that still held its own copy would keep answering 2.5 and 3.1.
    """
    _folder, _bt, browser_refs, remote_tab, remote_refs = pages
    calls = []

    def _stand_in(column, text, json_data):
        calls.append(column.get('pattern'))
        return ['SENTINEL']

    monkeypatch.setattr(calc_table, 'extract_column_values', _stand_in)

    from_browser = _browser_table(
        browser_refs, path='tddft_absorption.transitions[*].energy_eV')
    from_remote = _remote_table(remote_tab, remote_refs,
                                preset_label='DELFIN TDDFT energy_eV',
                                file_content=json.dumps(_DELFIN_DATA),
                                monkeypatch=monkeypatch)

    assert 'SENTINEL' in _data_values(from_browser), (
        f'the local browser did not route its column read through '
        f'calc_table.extract_column_values: {from_browser}')
    assert 'SENTINEL' in _data_values(from_remote), (
        f'the remote archive did not route its column read through '
        f'calc_table.extract_column_values: {from_remote}')
    assert len(calls) >= 2, f'the shared reader was called {len(calls)} times'


def test_the_shared_preset_parser_answers_with_the_reading_tabs_default():
    """One parser, called the way each tab calls it, on the same file.

    Both tabs read the same ``.delfin-table.json``; what may differ is only
    the default a column without a type takes. A second parser is how the two
    drifted apart in the first place, so the parser is exercised through both
    tabs' calling convention directly rather than re-derived in the test.
    """
    text = json.dumps({
        'kind': 'delfin_extract_table_preset',
        'version': 1,
        'file': 'DELFIN_Data.json',
        'scope': 'all',
        'recursive': False,
        'decimal_comma': False,
        'columns': [{'name': 'PRESETCOL', 'type': 'json',
                     'pattern': 'tddft_absorption.transitions[*].energy_eV',
                     'occ': 'all'},
                    {'name': 'TYPELESS'}],
    })

    as_browser = calc_table.parse_table_preset_text(text, default_type='text')
    as_remote = calc_table.parse_table_preset_text(text, default_type='regex')

    assert as_browser['file'] == as_remote['file'] == 'DELFIN_Data.json'
    assert as_browser['columns'][0] == as_remote['columns'][0] == {
        'name': 'PRESETCOL', 'type': 'json',
        'pattern': 'tddft_absorption.transitions[*].energy_eV', 'occ': 'all'}
    # Only the column that names no type takes a different default, and it
    # takes its READER's, not a constant.
    assert as_browser['columns'][1]['type'] == 'text'
    assert as_remote['columns'][1]['type'] == 'regex'


# ---------------------------------------------------------------------------
# The JSON path reader: one path, the same answer, on both tabs
# ---------------------------------------------------------------------------

def test_both_tabs_read_a_wildcard_json_path_into_the_same_cells(pages,
                                                                monkeypatch):
    """``tddft_absorption.transitions[*].energy_eV`` on both tabs.

    The shipped JSON presets use exactly this form, so a merge that lost the
    wildcard or the flattening would break every JSON preset on both tabs at
    once -- which is the risk of merging two copies.
    """
    _folder, _bt, browser_refs, remote_tab, remote_refs = pages
    path = 'tddft_absorption.transitions[*].energy_eV'

    from_browser = _browser_table(browser_refs, path=path)
    from_remote = _remote_table(remote_tab, remote_refs,
                                preset_label='DELFIN TDDFT energy_eV',
                                file_content=json.dumps(_DELFIN_DATA),
                                monkeypatch=monkeypatch)

    assert from_browser, 'the browser table drew no row at all'
    # The preset renamed the remote column, which is how the two runs are
    # known to be reading the same path through different entry points.
    assert from_browser[0][1:] == ['V', 'V (Line)']
    assert from_remote[0][1:] == ['energy_eV', 'energy_eV (Line)']
    assert _data_rows(from_browser) == _data_rows(from_remote), (
        'one JSON path read into different tables:\n'
        f'browser: {from_browser}\nremote:  {from_remote}')
    # The values, not merely "two tables that happen to match": two equally
    # empty tables would compare equal.
    assert '2.5' in _data_values(from_browser), _data_values(from_browser)
    assert '3.1' in _data_values(from_browser), _data_values(from_browser)


def test_both_tabs_read_a_filtered_json_path_the_same_way(pages, monkeypatch):
    """The ``?(...)`` filter form with occurrence ``first``.

    ``_DELFIN_DATA`` holds two transitions, so a reader that ignored the
    filter would answer 2.5 here -- the first energy -- while the filter
    asks for the S1 line's wavelength, 495.9.
    """
    _folder, _bt, browser_refs, remote_tab, remote_refs = pages
    path = ('tddft_absorption.transitions'
            '[?(@.from_state=="S0" && @.to_state=="S1")].wavelength_nm')

    from_browser = _browser_table(browser_refs, path=path, occ='first')
    from_remote = _remote_table(remote_tab, remote_refs,
                                preset_label='DELFIN S0→S1 wavelength',
                                file_content=json.dumps(_DELFIN_DATA),
                                monkeypatch=monkeypatch)

    assert _data_rows(from_browser) == _data_rows(from_remote), (
        f'filtered path differs between tabs:\n{from_browser}\n{from_remote}')
    assert '495.9' in _data_values(from_browser), _data_values(from_browser)


# ---------------------------------------------------------------------------
# The preset file: one parser, read back by the other tab
# ---------------------------------------------------------------------------

def test_a_preset_written_on_one_tab_is_read_back_on_the_other(tmp_path):
    """The same ``.delfin-table.json`` text, parsed with each tab's default.

    Both tabs read and write this format; before the merge each had its own
    parser, so this round trip is what a second implementation breaks.
    """
    payload = calc_table.table_preset_payload(
        'DELFIN_Data.json', 'all', False, False,
        [{'name': 'E', 'type': 'json', 'pattern': 'computed.final',
          'occ': 'last'}],
        default_type='regex')
    text = json.dumps(payload)

    from_browser = calc_table.parse_table_preset_text(text,
                                                      default_type='text')
    from_remote = calc_table.parse_table_preset_text(text,
                                                     default_type='regex')
    assert from_browser['columns'] == from_remote['columns'], (
        'a preset written by one tab read back differently on the other')
    assert from_browser['columns'][0] == {'name': 'E', 'type': 'json',
                                          'pattern': 'computed.final',
                                          'occ': 'last'}
    # A column the preset does not describe takes the READING tab's default,
    # which is the one difference that is real.
    sparse = json.dumps({**payload, 'columns': [{'name': 'no type'}]})
    assert calc_table.parse_table_preset_text(
        sparse, default_type='text')['columns'][0]['type'] == 'text'
    assert calc_table.parse_table_preset_text(
        sparse, default_type='regex')['columns'][0]['type'] == 'regex'


@pytest.mark.parametrize('text, message', [
    ('not json', 'Invalid preset JSON'),
    ('[1, 2]', 'must contain a JSON object'),
    ('{"kind": "something-else"}', 'Not a DELFIN extract-table preset'),
    ('{"kind": "delfin_extract_table_preset"}',
     'missing the table target file'),
])
def test_every_way_a_preset_file_can_be_wrong_says_which(text, message):
    """The four failures a person actually hits each name themselves."""
    with pytest.raises(ValueError) as raised:
        calc_table.parse_table_preset_text(text, default_type='text')
    assert message in str(raised.value)


# ---------------------------------------------------------------------------
# The two differences that are REAL, pinned so a tidy-up cannot erase them
# ---------------------------------------------------------------------------

def test_the_two_tabs_keep_their_own_default_column_type(pages):
    """Browser defaults to ``text``, remote archive to ``regex``.

    Measured on the two copies before the merge, and invisible to the census
    because it abstracted the literals. A later "unification" of this
    parameter would change what a freshly opened panel does on one tab.
    """
    _folder, _bt, browser_refs, remote_tab, remote_refs = pages
    assert browser_refs['sheet_state']['table_col_defs'][0]['type'] == 'text'
    remote_refs['table_btn'].click()
    import ipywidgets as widgets

    (row,) = _rows(remote_tab, 'remote-table-col-row')[:1]
    type_dropdown = next(w for w in _walk(row)
                         if isinstance(w, widgets.Dropdown)
                         and ('Regex', 'regex') in list(w.options))
    assert type_dropdown.value == 'regex'


def test_the_shared_normaliser_takes_the_default_from_its_caller():
    """The mechanism is shared; the default is a parameter, not a constant."""
    assert calc_table.default_column_defs('text') == [
        {'name': 'Value 1', 'type': 'text', 'pattern': '', 'occ': 'last'}]
    assert calc_table.default_column_defs('regex')[0]['type'] == 'regex'
    # An unknown type falls back to the CALLER's default, on both paths.
    assert calc_table.normalize_column_defs(
        [{'name': 'x'}], default_type='text')[0]['type'] == 'text'
    assert calc_table.normalize_column_defs(
        [{'name': 'x'}], default_type='regex')[0]['type'] == 'regex'
    assert calc_table.normalize_column_defs(
        [{'name': 'x', 'type': 'nonsense'}],
        default_type='regex')[0]['type'] == 'regex'


# ---------------------------------------------------------------------------
# Element assignment: one mechanism, and the one real difference
# ---------------------------------------------------------------------------

def _geometry():
    import numpy as np

    # Two carbons and two oxygens, deliberately interleaved, so a mapping
    # that ignored the element would be free to pair them wrongly.
    symbols = ['C', 'O', 'C', 'O']
    coords = np.array([[0.0, 0.0, 0.0], [1.2, 0.0, 0.0],
                       [0.0, 1.5, 0.0], [1.2, 1.5, 0.0]])
    return symbols, coords


def test_both_alignment_callers_assign_atoms_through_one_mechanism():
    """The browser's and the ORCA builder's assignment agree atom for atom."""
    import numpy as np

    symbols, coords = _geometry()
    browser_mapping = calc_table.element_assignment_for_rotation(
        symbols, symbols, coords, coords, on_missing_scipy='raise')
    orca_mapping = calc_table.element_assignment_for_rotation(
        symbols, symbols, coords, coords, on_missing_scipy='return_none')
    assert browser_mapping is not None
    assert np.array_equal(browser_mapping, orca_mapping)
    assert list(browser_mapping) == [0, 1, 2, 3], (
        'identical geometries must map onto themselves')


def test_an_assignment_that_would_cross_elements_is_refused():
    """A carbon cannot be mapped onto an oxygen: the assignment returns None.

    Without this the shared helper could be "passing" by ignoring the element
    entirely, which the identity case above cannot tell apart.
    """
    import numpy as np

    coords = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]])
    assert calc_table.element_assignment_for_rotation(
        ['C', 'C'], ['C', 'O'], coords, coords,
        on_missing_scipy='return_none') is None
    # A different element COUNT of the same element is refused too.
    assert calc_table.element_assignment_for_rotation(
        ['C', 'C'], ['C'], coords, coords[:1],
        on_missing_scipy='return_none') is None


def test_a_missing_scipy_keeps_each_callers_own_behaviour(monkeypatch):
    """The one real difference between the two copies, pinned.

    The browser's alignment cannot answer at all without SciPy and raises;
    the ORCA builder's is one guess among several and returns None. The merge
    made that a named parameter instead of silently picking one of them.
    """
    import builtins

    real_import = builtins.__import__

    def _no_scipy(name, *args, **kwargs):
        if name.startswith('scipy'):
            raise ImportError('no scipy in this probe')
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, '__import__', _no_scipy)
    symbols, coords = _geometry()
    with pytest.raises(RuntimeError):
        calc_table.element_assignment_for_rotation(
            symbols, symbols, coords, coords, on_missing_scipy='raise')
    assert calc_table.element_assignment_for_rotation(
        symbols, symbols, coords, coords,
        on_missing_scipy='return_none') is None


def test_the_proper_rotations_are_the_twenty_four_of_a_cube():
    """A finite, checkable set: 24 proper rotations, all determinant +1."""
    import numpy as np

    rotations = calc_table.proper_axis_rotations()
    assert len(rotations) == 24
    for rotation in rotations:
        assert rotation.shape == (3, 3)
        assert abs(np.linalg.det(rotation) - 1.0) < 1e-12


# ---------------------------------------------------------------------------
# The upload chunk reassembly: one body, two entry points that drifted
# ---------------------------------------------------------------------------

class _Upload:
    """The few operations the chunk reassembly needs, recorded as it uses them."""

    def __init__(self, target='/archive', refuse_at=None):
        self.target = target
        self.refuse_at = refuse_at
        self.stored = []
        self.finalized = []
        self.statuses = []
        self.plans = []

    def current_dir(self):
        return self.target

    def parse_target_dir(self, raw):
        return raw

    def normalize_parts(self, raw):
        return [str(raw or 'file.bin')]

    def check_chunk_plan(self, total, received, name):
        self.plans.append((total, received, name))
        if self.refuse_at is not None and received >= self.refuse_at:
            raise ValueError('refused: payload too large')

    def store_payload(self, target_dir, rel_parts, payload):
        self.stored.append((target_dir, tuple(rel_parts), payload))
        return {'kind': 'file', 'path': f'{target_dir}/{rel_parts[-1]}'}

    def finalize_batch(self, batch_id, target_dir):
        self.finalized.append((batch_id, target_dir))

    def set_status(self, message):
        self.statuses.append(message)


def _deps(probe):
    return calc_table.UploadChunkDeps(
        current_dir=probe.current_dir,
        parse_target_dir=probe.parse_target_dir,
        normalize_parts=probe.normalize_parts,
        store_payload=probe.store_payload,
        finalize_batch=probe.finalize_batch,
        set_status=probe.set_status,
        check_chunk_plan=probe.check_chunk_plan,
    )


def _meta(**overrides):
    payload = {'batch_id': 'b1', 'upload_id': 'b1:f', 'batch_total': 1,
               'chunk_index': 0, 'chunk_total': 1, 'name': 'f.bin'}
    payload.update(overrides)
    return json.dumps(payload)


def test_one_chunk_assembles_its_file_and_finalises_the_batch():
    """The happy path both entry points share: store, complete, finalise."""
    import base64

    probe = _Upload()
    state = {'batches': {}, 'files': {}}
    payload = base64.b64encode(b'hello world').decode()
    calc_table.receive_upload_chunk(
        1, meta_json=_meta(), chunk_data=payload, bridge_state=state,
        deps=_deps(probe))

    assert len(probe.stored) == 1
    assert probe.stored[0][2] == b'hello world'
    assert probe.finalized == [('b1', '/archive')]
    assert not probe.statuses, f'a successful upload reported {probe.statuses}'
    assert state['files'] == {}, 'the assembled file stayed in the bridge state'


def test_a_refused_chunk_is_undone_and_reported_not_raised():
    """A refused chunk drops its partial file and reports; the caller's
    ``finally`` must still be able to acknowledge the sequence, so the
    failure may not propagate."""
    probe = _Upload(refuse_at=1)
    state = {'batches': {}, 'files': {}}
    calc_table.receive_upload_chunk(
        1, meta_json=_meta(), chunk_data='x', bridge_state=state,
        deps=_deps(probe))

    assert state['files'] == {}, 'the refused file was left in the bridge state'
    assert probe.statuses == ['refused: payload too large'], probe.statuses
    assert state['batches']['b1']['errors'] == ['refused: payload too large']
    assert probe.finalized == []


def test_what_differs_between_the_two_entry_points_is_only_the_bookkeeping():
    """The two entry points differ in exactly two things, and nothing else.

    On the page, ``calc_on_upload_bridge_seq`` takes its sequence from a
    widget callback and refuses a sequence it has already seen, while
    ``calc_on_upload_trigger_click`` increments its own counter; and only
    the button writes the acknowledgement *label*. What they must not
    differ in is the reassembly, so the same chunk sent with the same
    metadata stores the same bytes and leaves the same bridge state -- which
    is what makes one shared body correct rather than merely smaller.
    """
    import base64

    payload = base64.b64encode(b'payload-bytes').decode()
    outcomes = []
    for seq in (1, 7):
        probe = _Upload()
        state = {'batches': {}, 'files': {}}
        calc_table.receive_upload_chunk(
            seq, meta_json=_meta(chunk_index=0), chunk_data=payload,
            bridge_state=state, deps=_deps(probe))
        # Everything except the sequence itself must be identical.
        outcomes.append({
            'stored': [(t, r, bytes(b)) for t, r, b in probe.stored],
            'finalized': probe.finalized,
            'statuses': probe.statuses,
            'batches': sorted(state['batches']),
            'files': sorted(state['files']),
        })

    assert outcomes[0] == outcomes[1], (
        'the sequence number changed the reassembly, so the two entry '
        f'points would not share one body:\n{outcomes}')
    assert outcomes[0]['stored'] == [('/archive', ('f.bin',),
                                       b'payload-bytes')]
    assert outcomes[0]['finalized'] == [('b1', '/archive')]


def test_the_bridge_sequence_ignores_a_sequence_it_has_already_seen():
    """The bridge's one real rule: a replayed widget change stores nothing.

    This is the rule that made the two copies differ, so it is pinned here
    as the caller's job rather than the shared body's: the shared body has no
    notion of ``last_seq`` at all, and a chunk handed to it twice would be
    stored twice. The tab refuses the replay before it gets there.
    """
    import inspect

    from delfin.dashboard import tab_calculations_browser as browser

    source = inspect.getsource(browser.create_tab)
    bridge = source.split('def calc_on_upload_bridge_seq', 1)[1]
    bridge = bridge.split('def calc_on_upload_trigger_click', 1)[0]
    assert "upload_bridge_state['last_seq']" in bridge, (
        'the bridge entry point no longer tracks the sequence it has seen')
    assert 'seq <= upload_bridge_state' in bridge, (
        'the bridge entry point no longer refuses a replayed sequence')
    # And the shared body it calls has no such state of its own.
    body = inspect.getsource(calc_table.receive_upload_chunk)
    assert 'last_seq' not in body, (
        'the shared reassembly grew a sequence rule; the two entry points '
        'cannot then differ the way the page needs them to')

# ---------------------------------------------------------------------------
# The column row, at the level the code builds it
# ---------------------------------------------------------------------------

def test_the_shared_row_builds_every_control_the_page_shows():
    """``make_column_row`` returns the six controls a column row is made of.

    The six are the contract the two old closures shared: name, type,
    occurrence, pattern, preset and remove, plus the box the caller lays out.
    A row missing one of them is a column a person cannot edit, which no test
    of the reader would catch.

    This checks the ROW THE CODE BUILDS. What the rendered page carries is
    ``test_the_page_carries_the_shared_column_row_after_the_table_opens``
    below: it renders the tab and reads the widget-state JSON a browser is
    handed, so the row is asserted where a person would see it too.
    """
    import ipywidgets as widgets

    row = calc_table.make_column_row(
        {'name': 'energy_eV', 'type': 'text', 'occurrence': 'all',
         'pattern': ''},
        ['Donor', 'Acceptor'])

    for slot in ('box', 'name', 'type_dd', 'occ_dd', 'pattern', 'preset_dd',
                 'remove'):
        assert isinstance(getattr(row, slot), widgets.Widget), \
            f'the shared row has no {slot} widget for the page to hold'

    # The three that carry a column's meaning, by kind: a name and a pattern
    # are typed, and the type/occurrence/preset are chosen from lists.
    assert isinstance(row.name, widgets.Text)
    assert isinstance(row.pattern, widgets.Text)
    for slot in ('type_dd', 'occ_dd', 'preset_dd'):
        assert isinstance(getattr(row, slot), widgets.Dropdown), \
            f'{slot} is no longer chosen from a list'

    # The preset choices come from the caller's file, in its order -- the one
    # thing that legitimately differs between the two panels.
    assert list(row.preset_dd.options) == ['Donor', 'Acceptor']


def test_the_page_carries_the_shared_column_row_after_the_table_opens(pages):
    """The page a browser is handed carries the row ``calc_table.make_column_row`` built.

    ``embed_minimal_html`` serialises the tab's widget tree into the page HTML a
    browser loads; the widget-state JSON in that page is what the page's own
    JavaScript paints from. Before the Table control is clicked neither panel
    holds a column row; after it, one model in each panel's page carries that
    panel's row class -- the model ``calc_table.rebuild_column_rows`` built
    through ``make_column_row``. Measured: with ``rebuild_column_rows`` stubbed
    to return nothing, that count is 0 in both panels.

    ``scripts/page_check.py`` has no scenario for these two panels (its
    scenarios drive the agent tab), and no browser is installed here, so the
    page is rendered with ``ipywidgets.embed`` rather than driven in Chromium.
    """
    import io

    from ipywidgets.embed import embed_minimal_html

    state_re = re.compile(
        r'<script type="application/vnd\.jupyter\.widget-state\+json">'
        r'(.*?)</script>', re.S)

    def row_models(tab, row_class):
        buf = io.StringIO()
        embed_minimal_html(buf, views=[tab], title='panel')
        models = json.loads(state_re.search(buf.getvalue()).group(1))['state']
        return [key for key, value in models.items()
                if row_class in (value.get('state', {}).get('_dom_classes')
                                 or [])]

    _folder, browser_tab, browser_refs, remote_tab, remote_refs = pages
    browser_before = len(row_models(browser_tab, 'calc-table-col-row'))
    remote_before = len(row_models(remote_tab, 'remote-table-col-row'))

    browser_refs['calc_table_btn'].click()
    remote_refs['table_btn'].click()

    # A delta, not an absolute count: the tabs' widget models live in one
    # process-wide registry, and an earlier table test in the same run leaves
    # its closed row model in the embedded state (measured: one leaked model
    # before the click in the full-file run, none when this test runs alone).
    assert len(row_models(browser_tab, 'calc-table-col-row')) == browser_before + 1, \
        'the page no longer carries the shared column row after the table opens'
    assert len(row_models(remote_tab, 'remote-table-col-row')) == remote_before + 1, \
        'the remote page no longer carries the shared column row after opening'
