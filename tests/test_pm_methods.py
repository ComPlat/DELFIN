"""PM beside GFN, and why -- measured rather than assumed.

Twelve small organic molecules, the characteristic bond of each against
literature values: GFN2 came out 11.3 mA off on average and PM6 5.0, because
GFN2 draws multiple and polar bonds short -- C=C 1.316 against 1.339, C=O
1.192 against 1.208, C-O 1.406 against 1.428 -- while its plain C-C bonds are
right to a thousandth.

Then four dimers against reference binding energies, which reverses it twice
over: plain PM6 is the worst of everything tried and the water dimer came
apart to 12.3 A, PM7 managed 4.86 A and -0.34 kcal/mol against -5.0, and
PM6-D3H4 bound it at 2.98 A and -4.59 with a mean error of 0.58 kcal/mol
against GFN2's 0.74.

So PM6-D3H4 is the one worth having, PM6 and PM7 are offered for comparison,
and each carries what it cannot do.
"""

from __future__ import annotations

import inspect
import shutil

import pytest

from delfin.dashboard import mopac_optimize as mopac
from editor_source import SUBMIT_SOURCE

def _needs_mopac(test):
    """Run *test* only where MOPAC is, and with that build."""
    # The skip is decided at collection, outside the autouse fixture that
    # keeps the host's ~/.delfin/qm_tools out of a test, where MOPAC may be
    # installed; inside, the run would look in the test's empty root and
    # fail instead of skipping. The test wants the build the skip saw, so
    # it says so with the marker the fixture provides for that.
    return pytest.mark.real_qm_tools_root(pytest.mark.skipif(
        mopac.find_mopac() is None, reason='MOPAC not installed')(test))

WATER = '3\nwater\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n'


def test_each_method_says_what_it_cannot_do():
    """A method offered without its limits is a trap. Plain PM6 has no
    dispersion at all, which is not visible from the name."""
    assert set(mopac.MOPAC_METHODS) == {'pm6d3h4', 'pm6', 'pm7'}
    for name, spec in mopac.MOPAC_METHODS.items():
        assert spec['needs'], name
        assert spec['label'] and spec['reports']
    assert 'came apart' in mopac.MOPAC_METHODS['pm6']['needs']
    assert 'dispersion' in mopac.MOPAC_METHODS['pm6d3h4']['needs']


def test_the_energy_carries_its_unit():
    """MOPAC reports a heat of formation in kcal/mol, xtb a total energy in
    hartree. Read as hartree and converted, 15.35 came out as 9629.68
    kcal/mol -- a number about nothing."""
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    assert "state['gfn_energy_unit'] = outcome.get('energy_unit')" in source
    assert "if unit:" in source
    assert "said += f' E = {energy:.4f} {unit}.'" in source


@_needs_mopac
def test_it_optimises_and_reports_a_heat_of_formation():
    outcome = mopac.optimize_with_mopac(WATER, 'pm6d3h4')

    assert outcome['ok'], outcome['status']
    assert outcome['engine'] == 'mopac'
    assert outcome['energy'] == pytest.approx(-50.06, abs=1.0)
    assert 'kcal/mol' in outcome['energy_unit']
    assert outcome['hamiltonian'] == 'PM6-D3H4'
    assert len(outcome['xyz'].splitlines()) == 5


@_needs_mopac
def test_the_path_is_handed_over_while_it_is_walked():
    """The viewer shows an optimisation moving. MOPAC writes a geometry per
    cycle into its AUX file, which is what makes that possible -- the same
    shape as xtb's trajectory log."""
    seen = []
    outcome = mopac.optimize_with_mopac(
        WATER, 'pm6d3h4', on_frames=lambda frames: seen.append(len(frames)))

    assert outcome['frames'], 'no trajectory at all'
    assert seen, 'nothing was handed over until it had finished'
    assert seen == sorted(seen), 'the path went backwards'
    # Flat coordinate lists, the shape the player takes: three atoms, nine
    # numbers -- not a block of text.
    assert len(outcome['frames'][0]) == 9


@_needs_mopac
def test_a_step_limited_run_gives_back_what_it_reached():
    """MOPAC writes no archive when it stops at its cycle limit -- and the
    viewer's dynamic mode is nothing but step-limited runs, so calling that a
    failure would have made every one of them one."""
    outcome = mopac.optimize_with_mopac(WATER, 'pm6d3h4', max_steps=3)

    assert outcome['ok'], outcome['status']
    assert outcome.get('converged') is False
    assert 'stopped after' in outcome['status']
    assert outcome['xyz'] and outcome['xyz'] != WATER


@_needs_mopac
def test_charge_and_spin_reach_it():
    """MOPAC names the spin state where xtb counts unpaired electrons."""
    triplet = mopac.optimize_with_mopac(WATER, 'pm6d3h4', uhf=2, max_steps=10)
    singlet = mopac.optimize_with_mopac(WATER, 'pm6d3h4', max_steps=10)

    assert triplet['ok'] and singlet['ok']
    assert triplet['energy'] != singlet['energy'], 'the spin state was ignored'


def test_the_viewer_offers_them_and_runs_the_right_engine():
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    assert "('PM6-D3H4', 'pm6d3h4')" in source
    assert 'from . import mopac_optimize as _mopac' in source
    # One question for "is this computed on the server", two engines behind it.
    assert 'def _server_method(' in source
    assert 'def _server_label(' in source
    # And MOPAC is given what it takes, in its own terms, and nothing that
    # would only look honoured.  The solvent it takes, because its COSMO does:
    # setting Water and choosing PM7 used to produce a gas-phase answer
    # without saying so.  The held values it takes too -- its Cartesian input
    # carries an optimisation flag per coordinate, and measured on a propane
    # with PM7 a carbon whose flags are zero moves 0.0000 A where a free one
    # moves 0.302, so the flag is a real constraint and not a hint.  The
    # topology files it does not: those are GFN-FF's perceived bonding and
    # MOPAC has no such thing to be handed.
    run = source.split('if pm:')[1].split('elif gfn and autospin:')[0]
    assert 'optimize_placing' in run
    assert 'solvent=wet' in run, 'the chosen solvent has to reach MOPAC'
    assert 'constraints=held' in run, 'a value held on screen has to reach it'
    # The kept-topology folder goes in as a callable that only SURFF asks
    # (surff.optimize_placing); MOPAC is never handed one.
    assert 'topology=_gfn_topology_dir,' in run
    assert 'topology' not in inspect.getsource(mopac.optimize_with_mopac)

def test_a_missing_mopac_can_be_installed_like_the_rest():
    from delfin import qm_health
    from delfin.dashboard.gfn_optimize import install_script

    assert 'mopac' in qm_health.INSTALLABLE
    assert 'mopac' in qm_health.PROBES
    # Proven by computing, like every other tool: water's heat of formation.
    probe = qm_health.PROBES['mopac']
    assert probe['answers'][0]['energy'] == pytest.approx(-50.06, abs=0.5)
    assert probe['reads'] == 'in.out', 'MOPAC answers in a file, not on stdout'

    text = install_script().read_text(encoding='utf-8')
    assert 'install_mopac()' in text
    assert 'mopac)          install_mopac ;;' in text


def test_a_missing_mopac_is_fetched_rather_than_talked_about(monkeypatch):
    """It said "Settings can install it" and then did not install it -- the
    worst of both, and Settings had no button for it either.

    Proven for real on this machine: with MOPAC nowhere on the PATH, a
    PM6-D3H4 optimisation fetched it and finished in ten seconds.
    """
    import inspect

    body = inspect.getsource(mopac.optimize_with_mopac)
    assert "from delfin.qm_health import provide" in body
    assert "provide('mopac')" in body
    # And the message says why when it could not, rather than pointing at a
    # page the user has already looked at.
    assert 'Automatic installation' not in body   # that sentence comes from provide
    assert "reason or" in body


def test_settings_lists_it_with_the_other_tools():
    from delfin.dashboard import tab_settings

    source = open(tab_settings.__file__, encoding='utf-8').read()
    assert "install_mopac_btn = widgets.Button(description='mopac'" in source
    assert "_make_single_qm_tool_handler('mopac')" in source
    assert 'install_mopac_btn,\n                    install_micromamba_btn,' in source
    # And it appears in the status list, or it would be installable and
    # invisible. The status list is drawn by the tab's tool-health section.
    from delfin.dashboard import tool_health

    status = open(tool_health.__file__, encoding='utf-8').read()
    assert "'dftb+', 'mopac'}" in status

    from delfin import runtime_setup

    diagnostics = open(runtime_setup.__file__, encoding='utf-8').read()
    assert '"dftb+", "mopac"]' in diagnostics


@_needs_mopac
def test_a_frame_is_the_same_thing_whichever_engine_made_it():
    """The viewer tore the molecule to pieces, and the coordinates in the box
    were perfectly correct.

    A frame is a flat coordinate list everywhere here -- [x1, y1, z1, x2, ...]
    -- because that is what the page's player hands straight to setPositions.
    These came back as XYZ text, so the player was given strings where numbers
    belonged and drew the molecule in fragments. Only the PM methods were
    affected, which is what pointed at the one that was different.
    """
    import shutil as _shutil

    from delfin.dashboard import gfn_optimize as gfn

    water = '3\nwater\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n'
    mine = mopac.optimize_with_mopac(water, 'pm6d3h4', max_steps=5)

    assert mine['frames'], 'no trajectory'
    frame = mine['frames'][0]
    assert not isinstance(frame, str), 'a frame is not text'
    assert len(frame) == 9, 'three atoms are nine numbers'
    assert all(isinstance(v, float) for v in frame)

    if _shutil.which('xtb'):
        theirs = gfn.optimize_with_gfn(water, 'gfnff', max_steps=5)
        if theirs.get('frames'):
            assert type(theirs['frames'][0]) is type(frame), (
                'the two engines disagree about what a frame is'
            )
            assert len(theirs['frames'][0]) == len(frame)


@_needs_mopac
def test_the_geometry_it_reached_is_written_out_properly():
    """The cycle-limited run answers with its last frame, and a frame is
    numbers -- so it has to be written back into a coordinate block rather
    than handed over as one."""
    water = '3\nwater\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n'
    outcome = mopac.optimize_with_mopac(water, 'pm6d3h4', max_steps=3)

    assert outcome['ok'] and outcome.get('converged') is False
    lines = [line for line in outcome['xyz'].splitlines() if line.strip()]
    assert lines[0].strip() == '3'
    assert [line.split()[0] for line in lines[2:]] == ['O', 'H', 'H']
    for line in lines[2:]:
        assert len(line.split()) == 4
        [float(v) for v in line.split()[1:]]


def test_the_continuous_relaxation_reaches_both_engines():
    """Dynamik Opt means one short run per push while an atom is being
    dragged, and it asked xtb for it whatever the method box said.

    Measured on benzophenone, one follow step each: GFN-FF 75 ms, PM7 83,
    PM6-D3H4 103, GFN2 206. The PM methods sit between the two xtb ones, which
    is what makes them usable for dragging at all.
    """
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    follow = source.split('def _gfn_follow_step')[1].split('\n    def ')[0]
    assert 'if _surff.placing(method):' in follow
    assert 'optimize_placing(' in follow
    assert '_gfn.relax_steps(' in follow
    # And MOPAC is given what it takes, as everywhere else: the solvent, so a
    # drag in water stays in water, and the held values, so a value held while
    # the hand is moving is held by the run that follows it.  Not the topology
    # files, which are GFN-FF's perceived bonding and mean nothing here: the
    # folder is handed as a callable that only SURFF asks for its own topology.
    mine = follow.split('if _surff.placing(method):')[1].split('else:')[0]
    assert 'solvent=wet' in mine
    assert 'constraints=constraints' in mine
    assert 'topology=_gfn_topology_dir,' in mine

    # The switch, the live check and the settle all ask "is this on the
    # server", not "is this xtb".
    assert 'def _server_binary(' in source
    live = source.split('def _gfn_live_is_on')[1].split('\n    def ')[0]
    assert '_server_method()' in live and '_server_binary(' in live
    settle = source.split('def on_submit_settle_toggle')[1].split('\n    def ')[0]
    assert '_server_method()' in settle


def test_the_label_never_names_the_wrong_engine():
    """It read the label out of the GFN table, which has no PM entry -- a
    KeyError in the middle of a drag."""
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    follow = source.split('def _gfn_follow_step')[1].split('\n    def ')[0]
    assert '_server_label(method)' in follow
    assert '_gfn.GFN_METHODS[method]' not in follow
