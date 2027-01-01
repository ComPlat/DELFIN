"""The structure shown in the editor can be saved as an .xyz file.

Copy puts the coordinates on the clipboard; Download hands the same text to the
browser as a file, which lands in its download folder.  The two must never
disagree: Download is pressable exactly when Copy is, and what it saves is
byte for byte what Copy would copy, ending in a newline as a file should.
"""

import json
import re

import pytest

_WATER = 'O 0.000 0.000 0.117\nH 0.000 0.757 -0.467\nH 0.000 -0.757 -0.467'


def _an_editor(tmp_path):
    widgets = pytest.importorskip('ipywidgets')

    from delfin.dashboard import structure_editor
    from delfin.dashboard.context import DashboardContext

    for name in ('calc', 'archive', 'office'):
        (tmp_path / name).mkdir(exist_ok=True)
    ctx = DashboardContext(calc_dir=tmp_path / 'calc',
                           archive_dir=tmp_path / 'archive',
                           office_dir=tmp_path / 'office')
    sent = []
    ctx.run_js = sent.append
    state = {'editor_host': 'Submit'}
    box = widgets.Textarea(value=_WATER)
    state['current_xyz_for_copy'] = {
        'content': f'3\nEdited in DELFIN viewer\n{_WATER}'}
    part = structure_editor.build(
        ctx, state=state, coords_widget=box, viewer_height=400,
        schedule_ui_update=lambda call, *a, **k: call(*a, **k),
        update_view=lambda *a, **k: None,
        get_smiles_charge=lambda *a, **k: None)
    sent.clear()           # what building the page itself sent is not ours
    return part, state, sent


def _saved_text(script):
    found = re.search(r'const text=(".*?(?<!\\)");', script)
    assert found, script[:200]
    return json.loads(found.group(1))


def test_download_is_pressable_exactly_when_copy_is(tmp_path):
    part, _state, _sent = _an_editor(tmp_path)
    part.xyz_copy_btn.disabled = True
    assert part.xyz_download_btn.disabled
    part.xyz_copy_btn.disabled = False
    assert not part.xyz_download_btn.disabled
    part.xyz_copy_btn.disabled = True
    assert part.xyz_download_btn.disabled


def test_download_saves_what_copy_copies_as_an_xyz_file(tmp_path):
    part, state, sent = _an_editor(tmp_path)
    part.xyz_copy_btn.disabled = False
    part.xyz_download_btn.click()
    assert len(sent) == 1
    script = sent[0]
    content = state['current_xyz_for_copy']['content']
    assert _saved_text(script) == content + '\n'
    assert 'new Blob(' in script and 'a.download=name' in script
    assert "+'.xyz'" in script
    assert 'Saved to downloads' in part.xyz_copy_status.value


def test_nothing_to_save_is_said_and_nothing_is_sent(tmp_path):
    part, state, sent = _an_editor(tmp_path)
    state['current_xyz_for_copy'] = {'content': None}
    part.xyz_copy_btn.disabled = False
    part.xyz_download_btn.click()
    assert sent == []
    assert 'No XYZ to download' in part.xyz_copy_status.value


def test_the_submit_tab_shows_it_beside_copy_only_with_atoms():
    from pathlib import Path
    text = (Path(__file__).resolve().parent.parent / 'delfin' / 'dashboard'
            / 'tab_submit.py').read_text()
    assert '[xyz_copy_btn, _editor.xyz_download_btn, xyz_copy_status]' in text
    row = text.index('xyz_copy_row = widgets.HBox(')
    assert 'tools_with_a_structure(' in text[row:row + 600]
