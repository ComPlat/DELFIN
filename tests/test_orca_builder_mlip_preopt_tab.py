"""The ORCA builder wires MLIP pre-optimisation into the tab.

The checkbox reads the FINAL preview text, refuses what the model cannot
run, and only then fills the read-only Gesamt-Input box -- the preview
itself stays the user's own job and never contains the MLIP part.
"""
import json
import types

import pytest

from delfin.dashboard import tab_orca_builder

WATER = ("3\nwater\nO 0.000 0.000 0.117\n"
         "H 0.000 0.757 -0.467\nH 0.000 -0.757 -0.467\n")
COPPER = ("3\nwater with a copper site\nCu 0.000 0.000 0.117\n"
          "O 0.000 0.757 -0.467\nH 0.000 -0.757 -0.467\n")


def _placeholder(tool_dir, name):
    """An existing executable file, so no real path is ever resolved."""
    tool_dir.mkdir(parents=True, exist_ok=True)
    exe = tool_dir / name
    exe.write_text('#!/bin/sh\nexit 0\n')
    exe.chmod(0o755)
    return str(exe)


@pytest.fixture
def refs(tmp_path, monkeypatch):
    pytest.importorskip('ipywidgets')
    from delfin.dashboard.context import DashboardContext

    progext = _placeholder(tmp_path / 'tools', 'orca-mlips-aimnet2')
    xtb = _placeholder(tmp_path / 'tools', 'xtb')
    monkeypatch.setattr(tab_orca_builder, 'resolve_progext',
                        lambda _backend: progext)
    monkeypatch.setattr(tab_orca_builder, 'find_tool_executable',
                        lambda _name: xtb)
    monkeypatch.setattr(tab_orca_builder, 'detect_orca_mlips', dict)
    monkeypatch.setattr(tab_orca_builder, 'get_git_commit_info',
                        lambda: 'test-commit')

    submitted = {}

    def fake_submit_orca(**kwargs):
        submitted.update(kwargs)
        return types.SimpleNamespace(returncode=0, stdout='job 1', stderr='')

    ctx = DashboardContext(calc_dir=tmp_path / 'calc',
                           archive_dir=tmp_path / 'archive',
                           office_dir=tmp_path / 'office',
                           backend=types.SimpleNamespace(
                               submit_orca=fake_submit_orca))
    ctx.run_js = lambda _script: None

    _tab, refs_tab = tab_orca_builder.create_tab(ctx)
    refs = dict(refs_tab)
    refs['mlip_submitted'] = submitted
    refs['mlip_tab'] = _tab
    refs['orca_coords'].value = WATER
    refs['mlip_calc_dir'] = ctx.calc_dir
    return refs


# -- behaviours: each red on a base without the checkbox, where
# refs['orca_mlip_preopt'] raises KeyError.


def test_default_opt_water_enables_the_box(refs):
    assert refs['orca_mlip_preopt'].value is False
    assert refs['orca_mlip_preopt'].disabled is False


def test_sp_disables_and_unticks_with_the_geometry_reason(refs):
    refs['orca_mlip_preopt'].value = True
    refs['orca_job_type'].value = 'SP'
    assert refs['orca_mlip_preopt'].disabled is True
    assert refs['orca_mlip_preopt'].value is False
    assert 'geometry' in refs['orca_mlip_note'].value


def test_tick_shows_both_inputs_and_leaves_the_preview_alone(refs):
    refs['orca_job_name'].value = 'mlip-water'
    refs['orca_mlip_preopt'].value = True
    combined = refs['orca_mlip_combined']
    assert combined.layout.display != 'none'
    # Both files, in order: the MLIP run first, then the user's own job.
    assert '# ----' in combined.value
    assert '! Opt ExtOpt' in combined.value
    assert 'ExtOpt' not in refs['orca_preview'].value
    assert combined.disabled is True


def test_a_copper_site_disables_with_the_issue_number(refs):
    refs['orca_coords'].value = COPPER
    refs['orca_mlip_preopt'].value = True
    assert refs['orca_mlip_preopt'].disabled is True
    assert '1143' in refs['orca_mlip_note'].value


def test_save_writes_two_inputs_and_provenance(refs, tmp_path):
    refs['orca_job_name'].value = 'mlip-water'
    refs['orca_mlip_preopt'].value = True
    refs['orca_save_btn'].click()
    job_dir = refs['mlip_calc_dir'] / 'mlip-water'
    # The user's own job: no ProgExt, no ExtOpt -- ORCA carried %method
    # ProgExt into job 2 through $new_job, so the two runs are separate.
    dft_text = (job_dir / 'mlip-water.inp').read_text()
    assert 'ProgExt' not in dft_text
    assert 'ExtOpt' not in dft_text
    # The MLIP run, first in the job: the geometry the DFT reads.
    mlip_text = (job_dir / 'mlip-water_mlip.inp').read_text()
    assert '! Opt ExtOpt' in mlip_text
    provenance = json.loads(
        (job_dir / 'mlip_preopt_provenance.json').read_text())
    assert provenance['model'] == 'aimnet2'
    assert provenance['solvent_model'] in ('ALPB (xTB)', 'none')


def test_submit_passes_the_mlip_input_as_the_pre_input(refs):
    refs['orca_job_name'].value = 'mlip-water'
    refs['orca_mlip_preopt'].value = True
    refs['orca_save_btn'].click()
    refs['orca_submit_btn'].click()
    assert refs['mlip_submitted']['pre_inp_file'] == 'mlip-water_mlip.inp'
    assert refs['mlip_submitted']['inp_file'] == 'mlip-water.inp'


def test_progext_not_found_disables_with_the_install_hint(refs,
                                                          tmp_path,
                                                          monkeypatch):
    # resolve_progext falls back to the bare command name when nothing is
    # installed; the tab refuses a name no absolute file backs.
    monkeypatch.setattr(tab_orca_builder, 'resolve_progext',
                        lambda _backend: 'orca-mlips-aimnet2')
    refs['editor_state']['mlip_paths'] = None
    refs['orca_mlip_preopt'].value = True
    assert refs['orca_mlip_preopt'].disabled is True
    assert 'orca-mlips not found' in refs['orca_mlip_note'].value
    assert 'python -m delfin.installer --install orca-mlips' in \
        refs['orca_mlip_note'].value


def test_reset_unticks_and_hides_the_input_box(refs):
    refs['orca_mlip_preopt'].value = True
    refs['reset_orca_builder']()
    assert refs['orca_mlip_preopt'].value is False
    assert refs['orca_mlip_combined'].layout.display == 'none'


def test_a_later_submit_without_the_tick_has_no_pre_input(refs):
    """The pre-run of an earlier save must not ride along with the next job."""
    refs['orca_job_name'].value = 'mlip-water'
    refs['orca_mlip_preopt'].value = True
    refs['orca_save_btn'].click()
    refs['orca_mlip_preopt'].value = False
    refs['orca_job_name'].value = 'plain-water'
    refs['orca_submit_btn'].click()
    assert refs['mlip_submitted']['inp_file'] == 'plain-water.inp'
    assert refs['mlip_submitted'].get('pre_inp_file') is None


def test_the_box_follows_an_edit_of_the_input_while_ticked(refs):
    """What the box shows is what SAVE writes, also after an edit."""
    refs['orca_job_name'].value = 'mlip-water'
    refs['orca_mlip_preopt'].value = True
    refs['orca_preview'].value = refs['orca_preview'].value.replace(
        '* xyz 0 1', '* xyz 0 3')
    assert '* xyzfile 0 3 mlip-water_mlip.xyz' in refs['orca_mlip_combined'].value


def test_naming_the_job_after_ticking_fills_the_box(refs):
    refs['orca_mlip_preopt'].value = True
    assert refs['orca_mlip_combined'].layout.display == 'none'
    refs['orca_job_name'].value = 'mlip-water'
    assert refs['orca_mlip_preopt'].value is True
    assert 'mlip-water_mlip.inp' in refs['orca_mlip_combined'].value


def test_the_box_header_is_hidden_with_the_box(refs):
    assert refs['orca_mlip_header'].layout.display == 'none'
    refs['orca_job_name'].value = 'mlip-water'
    refs['orca_mlip_preopt'].value = True
    assert refs['orca_mlip_header'].layout.display != 'none'
    refs['orca_mlip_preopt'].value = False
    assert refs['orca_mlip_header'].layout.display == 'none'


def _all_widgets(widget):
    yield widget
    for child in getattr(widget, 'children', ()) or ():
        yield from _all_widgets(child)


def test_the_checkbox_label_is_not_cut_off(refs):
    """The label sits beside the box, not in the 120px description column.

    In that column 'MLIP pre-optimisation' showed as 'MLIP pre-optim...'.
    """
    box = refs['orca_mlip_preopt']
    assert box.indent is False
    assert box.layout.width == refs['orca_job_type'].layout.width
    assert 'orca-mlip-preopt' in box._dom_classes


def test_the_builder_css_enlarges_the_checkbox(refs):
    css = ' '.join(
        w.value for w in _all_widgets(refs['mlip_tab'])
        if w.__class__.__name__ == 'HTML' and '<style' in (w.value or '')
    )
    assert '.orca-mlip-preopt input[type="checkbox"]' in css
    assert 'scale(' in css
