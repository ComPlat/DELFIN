"""GFN next to UFF: what Optimise minimises with, and what it needs to know.

UFF and MMFF94 live in the browser, which is what lets a drag follow the mouse.
GFN runs xtb on the server -- too slow for a drag, right for a press -- so
choosing it changes what Optimise does, not what dragging does.  And xtb needs
a charge and a spin: the charge can be read off a SMILES, the spin never can.
"""

from __future__ import annotations

import os
import pathlib
import shutil

import pytest

from delfin.dashboard import gfn_optimize as gfn
from delfin.dashboard.context import DashboardContext
from editor_source import (
    EDITOR_SOURCE, FULLSCREEN_CSS, FULLSCREEN_JS, SUBMIT_SOURCE,
)

_WATER = "3\nwater\nO 0.0 0.0 0.0\nH 0.96 0.0 0.0\nH -0.24 0.93 0.0\n"
#: Supplied, not skipped. These tests exercise DELFIN's own handling
#: -- the command line it builds, the output it parses, the guard it
#: applies -- and never xtb's arithmetic, so a stand-in on PATH is
#: enough and the test then runs on every machine. The fixture uses
#: the real xtb when there is one. See conftest.xtb_on_path.
_needs_xtb = pytest.mark.usefixtures("xtb_on_path")
#: A test of xtb's RESULTS: a real xtb or a named skip (conftest.real_xtb).
_needs_real_xtb = pytest.mark.usefixtures("real_xtb")


# ---------------------------------------------------------------------------
# the runner
# ---------------------------------------------------------------------------


def test_the_methods_offered_are_the_ones_xtb_knows():
    assert set(gfn.GFN_METHODS) == {"gfnff", "gfn2", "gfn1", "gxtb"}
    assert gfn.is_gfn_method("gfnff") and gfn.is_gfn_method("GFN2")
    assert not gfn.is_gfn_method("uff") and not gfn.is_gfn_method("")


def test_a_method_it_does_not_know_is_refused_not_guessed():
    result = gfn.optimize_with_gfn(_WATER, "b3lyp")
    assert result["ok"] is False
    assert "not a GFN method" in result["status"]
    assert result["xyz"] == _WATER


def test_a_structure_too_large_says_so_instead_of_starting():
    big = "5000\nbig\n" + "\n".join(f"C {i} 0 0" for i in range(5000))
    result = gfn.optimize_with_gfn(big, "gfn2")
    assert result["ok"] is False
    assert "past the GFN2-xTB limit" in result["status"]
    assert "submit it as a job" in result["status"]


def test_nothing_to_optimise_is_not_an_error_worth_running():
    assert gfn.optimize_with_gfn("1\nx\nH 0 0 0\n", "gfnff")["ok"] is False
# Real chemistry, and un-skipped by PR #70: it runs xtb and reads the
# result, so it belongs in slow-tests.yml rather than the fast gate.
# #70 moved it into the gate on the claim that it never consumed xtb
# OUTPUT. The measurement could not support that claim: DELFIN's resolver
# searches its own tool directory and XTBHOME BEFORE the PATH, so the
# stand-in on PATH never stood in for anything -- the test ran against a
# real xtb on the measuring machine and passed because that build
# converged. On CI (xtb 6.7.1 under delfin/qm_tools/.mamba_env) the SCF
# does not always converge, and main went red on it.
@pytest.mark.slow


@_needs_xtb


@_needs_real_xtb
def test_it_relaxes_and_says_what_it_cost():
    result = gfn.optimize_with_gfn(_WATER, "gfnff", charge=0, uhf=0)

    assert result["ok"] is True
    assert result["xyz"] != _WATER, "the geometry came back unchanged"
    assert result["xyz"].splitlines()[0].strip() == "3"
    assert result["energy"] is not None
    assert result["seconds"] > 0
    assert "converged" in result["status"]
# Real chemistry, and un-skipped by PR #70: it runs xtb and reads the
# result, so it belongs in slow-tests.yml rather than the fast gate.
# #70 moved it into the gate on the claim that it never consumed xtb
# OUTPUT. The measurement could not support that claim: DELFIN's resolver
# searches its own tool directory and XTBHOME BEFORE the PATH, so the
# stand-in on PATH never stood in for anything -- the test ran against a
# real xtb on the measuring machine and passed because that build
# converged. On CI (xtb 6.7.1 under delfin/qm_tools/.mamba_env) the SCF
# does not always converge, and main went red on it.
@pytest.mark.slow


@_needs_xtb


@_needs_real_xtb
def test_the_charge_and_the_spin_reach_xtb():
    """A different charge has to give a different energy, or they were dropped."""
    neutral = gfn.optimize_with_gfn(_WATER, "gfn2", charge=0, uhf=0)
    cation = gfn.optimize_with_gfn(_WATER, "gfn2", charge=1, uhf=1)

    assert neutral["ok"] and cation["ok"]
    assert neutral["energy"] != cation["energy"]


# ---------------------------------------------------------------------------
# in the tab
# ---------------------------------------------------------------------------
@pytest.fixture
def editor(tmp_path):
    pytest.importorskip("ipywidgets")
    from delfin.dashboard import tab_submit

    for name in ("calc", "archive", "office"):
        (tmp_path / name).mkdir()
    sent: list[str] = []
    ctx = DashboardContext(
        calc_dir=tmp_path / "calc",
        archive_dir=tmp_path / "archive",
        office_dir=tmp_path / "office",
    )
    ctx.run_js = sent.append
    _widget, refs = tab_submit.create_tab(ctx)
    refs["coords_widget"].value = _WATER
    return refs


@pytest.fixture
def player_js(tmp_path):
    """The trajectory player as the page receives it.

    Reading it out of the Python source instead means reading string literals
    that are split across lines wherever they happened to be too long.
    """
    pytest.importorskip("ipywidgets")
    from delfin.dashboard import tab_submit

    for name in ("calc", "archive", "office"):
        (tmp_path / name).mkdir()
    ctx = DashboardContext(
        calc_dir=tmp_path / "calc",
        archive_dir=tmp_path / "archive",
        office_dir=tmp_path / "office",
    )
    ctx.run_js = lambda _script: None
    tab_submit.create_tab(ctx)
    startup = "\n".join(ctx.init_js_parts)
    return startup[startup.index("window.__delfinGfnPlay"):]


def test_the_methods_stand_next_to_uff(editor):
    values = [v for _label, v in editor["submit_ff_dd"].options]
    # The four xtb ones in the order of what they cost. GFN1 was missing from
    # this box alone: it is in GFN_METHODS, in CLIMB_METHODS, in
    # SADDLE_METHODS and in a hand-measured 13-solvent GBSA refusal table, and
    # three of the editor's own refusals send the user here to choose it.
    assert values[:6] == ["uff", "mmff94", "gfnff", "gfn1", "gfn2", "gxtb"]
    # And the MOPAC ones behind them: measured against literature bond
    # lengths, PM6 is closer than GFN2 on small organics (5.0 against
    # 11.3 mA), and PM6-D3H4 keeps that while binding the water dimer that
    # plain PM6 lets come apart.
    assert values[6:9] == ["pm6d3h4", "pm6", "pm7"]
    # SURFF last, and only on a machine where an ORCA 7 is found.
    from delfin.dashboard import surff

    assert values[9:] == (["surff"] if surff.find_orca7() else [])


def test_charge_and_spin_appear_only_for_a_gfn_method(editor):
    assert editor["submit_gfn_charge"].layout.display == "none"

    editor["submit_ff_dd"].value = "gfnff"
    assert editor["submit_gfn_charge"].layout.display == ""
    assert editor["submit_gfn_mult"].layout.display == ""

    editor["submit_ff_dd"].value = "uff"
    assert editor["submit_gfn_charge"].layout.display == "none"


def test_the_charge_is_read_off_the_smiles_when_there_is_one(editor):
    editor["editor_state"]["converted_xyz_cache"] = {
        "smiles": "[Fe+2]([NH3])([NH3])([NH3])([NH3])([NH3])[NH3]",
        "xyz": _WATER,
    }

    editor["submit_ff_dd"].value = "gfnff"

    assert editor["submit_gfn_charge"].value == 2


def test_without_a_smiles_the_charge_is_the_users_to_set(editor):
    editor["editor_state"]["converted_xyz_cache"] = {"smiles": None, "xyz": _WATER}
    editor["submit_gfn_charge"].value = -1

    editor["submit_ff_dd"].value = "gfn2"

    assert editor["submit_gfn_charge"].value == -1, "a pasted XYZ says nothing"


def test_dragging_keeps_a_force_field_that_lives_in_the_browser(editor):
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    live = source.split("def _live_ff_method")[1].split("\n    def ")[0]
    assert "'uff' if _gfn.is_gfn_method(chosen) else chosen" in live
    # and the live export uses that, not the dropdown
    assert "method=_live_ff_method()," in source
# Real chemistry, and un-skipped by PR #70: it runs xtb and reads the
# result, so it belongs in slow-tests.yml rather than the fast gate.
# #70 moved it into the gate on the claim that it never consumed xtb
# OUTPUT. The measurement could not support that claim: DELFIN's resolver
# searches its own tool directory and XTBHOME BEFORE the PATH, so the
# stand-in on PATH never stood in for anything -- the test ran against a
# real xtb on the measuring machine and passed because that build
# converged. On CI (xtb 6.7.1 under delfin/qm_tools/.mamba_env) the SCF
# does not always converge, and main went red on it.
@pytest.mark.slow


# ---------------------------------------------------------------------------
# it really is xtb, and it says which Hamiltonian it ran
# ---------------------------------------------------------------------------


@_needs_xtb
@_needs_real_xtb
def test_the_result_names_the_program_that_produced_it():
    """Passing --gfn 2 and being given GFN2 are two different claims."""
    result = gfn.optimize_with_gfn(_WATER, "gfn2")

    assert result["engine"] == "xtb"
    assert result["version"], "xtb did not report a version"
    assert result["hamiltonian"] == "GFN2-xTB"
    assert "xtb" in result["status"]
# Real chemistry, and un-skipped by PR #70: it runs xtb and reads the
# result, so it belongs in slow-tests.yml rather than the fast gate.
# #70 moved it into the gate on the claim that it never consumed xtb
# OUTPUT. The measurement could not support that claim: DELFIN's resolver
# searches its own tool directory and XTBHOME BEFORE the PATH, so the
# stand-in on PATH never stood in for anything -- the test ran against a
# real xtb on the measuring machine and passed because that build
# converged. On CI (xtb 6.7.1 under delfin/qm_tools/.mamba_env) the SCF
# does not always converge, and main went red on it.
@pytest.mark.slow


@_needs_xtb


@_needs_real_xtb
def test_each_method_reports_its_own_hamiltonian():
    assert gfn.optimize_with_gfn(_WATER, "gfnff")["hamiltonian"] == "GFN-FF"
    assert gfn.optimize_with_gfn(_WATER, "gfn1")["hamiltonian"] == "GFN1-xTB"


# ---------------------------------------------------------------------------
# autospin
# ---------------------------------------------------------------------------


def test_the_parity_decides_which_multiplicities_are_possible():
    # water: 10 electrons, even -> singlet, triplet, quintet
    assert gfn.electron_parity(_WATER, 0) == 0
    # take one electron away and it can only be a doublet, quartet ...
    assert gfn.electron_parity(_WATER, 1) == 1


@_needs_xtb


@_needs_real_xtb
def test_autospin_keeps_the_multiplicity_that_came_out_lowest():
    result = gfn.optimize_autospin(_WATER, "gfn2", charge=0)

    assert result["ok"] is True
    assert result["multiplicity"] == 1, "water is a singlet"
    assert len(result["tried"]) == 3
    energies = [e for _m, e, ok in result["tried"] if ok and e is not None]
    assert result["energy"] == min(energies)
    assert "Lowest of 3 multiplicities" in result["status"]


@_needs_xtb


def test_autospin_scans_the_parity_the_charge_implies():
    result = gfn.optimize_autospin(_WATER, "gfnff", charge=1)

    assert [m for m, _e, _ok in result["tried"]] == [2, 4, 6], (
        "an odd electron count cannot be a singlet"
    )


def test_the_checkbox_appears_with_the_method_and_takes_over_the_box(editor):
    assert editor["submit_gfn_autospin"].layout.display == "none"

    editor["submit_ff_dd"].value = "gfn2"
    assert editor["submit_gfn_autospin"].layout.display == ""

    editor["submit_gfn_autospin"].value = True
    assert editor["submit_gfn_mult"].disabled is True, (
        "a scanned multiplicity is not one the user is setting"
    )


# ---------------------------------------------------------------------------
# finding xtb
# ---------------------------------------------------------------------------


def test_xtb_is_looked_for_the_way_the_rest_of_delfin_looks_for_it():
    """A kernel does not inherit the login shell's PATH.

    Asking only shutil.which reported an xtb installed in DELFIN's own tool
    directory -- or in the very environment the dashboard runs from -- as
    missing, which is what happened.
    """
    from delfin.dashboard import gfn_optimize as module

    source = open(module.__file__, encoding="utf-8").read()
    # The places are gathered in one list now, because the first of them is no
    # longer taken on trust: one that cannot optimise is stepped over.
    places = source.split("def _xtb_candidates")[1].split("\ndef ")[0]
    assert "find_tool_executable" in places, (
        "DELFIN's own resolver knows about qm_tools and XTBHOME; ask it first"
    )
    assert "shutil.which" in places
    assert "sys.prefix" in places
    finder = source.split("def find_xtb")[1].split("\ndef ")[0]
    assert "_xtb_candidates()" in finder and "judge_xtb" in finder


def test_a_missing_xtb_says_where_it_looked():
    places = gfn._where_it_looked()
    assert "qm_tools" in places, "the framework's own directory has to be named"
    assert "XTBHOME" in places and "PATH" in places


@_needs_xtb


def test_the_resolved_binary_is_the_one_that_runs():
    found = gfn.find_xtb()
    assert found and found.endswith("xtb")
    from pathlib import Path

    assert Path(found).is_file()


def test_the_force_field_notes_say_which_field_they_are_about(editor):
    """They come from the live field, which is UFF whatever the box says.

    Read next to a box saying GFN2-xTB they look like GFN's notes, which is
    how "GFN behaves exactly like UFF" gets concluded from a panel that never
    claimed to describe GFN.
    """
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    body = source.split("def _set_ff_notes")[1].split("\n    def ")[0]
    assert "_server_method()" in body
    assert "the live field, which is UFF" in body


# ---------------------------------------------------------------------------
# the relaxation loop
# ---------------------------------------------------------------------------


@_needs_xtb
@_needs_real_xtb
def test_a_few_cycles_come_back_quickly_enough_to_loop():
    """A loop of short runs looks like a relaxation; one long run is a jump."""
    stretched = "3\nstretched\nO 0 0 0\nH 1.30 0 0\nH -0.35 1.25 0\n"

    step = gfn.relax_steps(stretched, cycles=3)

    assert step["ok"] is True
    assert step["xyz"] != stretched
    assert "converged" in step


def test_the_flat_coordinates_are_what_the_viewer_writes():
    flat = gfn.coordinates_of("2\nx\nH 1.0 2.0 3.0\nH 4.0 5.0 6.0\n")
    assert flat == [1.0, 2.0, 3.0, 4.0, 5.0, 6.0]


def test_the_follow_ends_with_the_drag_and_with_the_method(editor):
    """A loop of processes on a shared machine that only a user can stop is a
    loop that will not be stopped.

    This one has no clock because it needs none: it runs while a hand is on an
    atom and stops when the hand comes off, when the switch goes up, or when a
    method that has no xtb behind it is chosen.
    """
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    follow = source.split("def _gfn_follow_step")[1].split("\n    def ")[0]
    assert "while state.get('gfn_follow')" in follow, (
        "it has to stop when the drag does"
    )

    for name in ("on_submit_relax_toggle", "on_submit_ff_changed",
                 "on_submit_cmd"):
        body = source.split(f"def {name}")[1].split("\n    def ")[0]
        assert "_end_gfn_follow()" in body, name


def test_a_held_value_is_taken_up_without_pressing_optimise(editor):
    """Setting a value, watching nothing happen and having to press Optimise
    for it is the switch claiming to be live and not being it."""
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    for name in ("on_submit_hold", "on_submit_hold_mode", "_apply_internal_now"):
        body = source.split(f"def {name}")[1].split("\n    def ")[0]
        assert "_arm_gfn_takeup(" in body, name

    takeup = source.split("def _arm_gfn_takeup")[1].split("\n    def ")[0]
    assert "_gfn_live_is_on()" in takeup, "only while the switch is down"
    assert "_arm_gfn_settle(forced=True)" in takeup, (
        "asked for by a hand, so it is not a tidy-up that may be skipped"
    )


def test_the_runner_says_whether_it_converged(editor):
    """String-matching a status line to decide whether to go round again is a
    decision resting on a sentence someone may reword."""
    import inspect

    source = inspect.getsource(gfn.optimize_with_gfn)
    assert "'converged': True," in source and "'converged': False," in source


def test_the_viewer_can_be_given_coordinates_from_the_kernel():
    from delfin.dashboard.molecule_viewer import submit_manip_bootstrap_js

    editor_js = submit_manip_bootstrap_js()
    assert "setPositions: setPositions" in editor_js
    body = editor_js[editor_js.index("function setPositions("):][:1800]
    assert "ffWritePositions" in body
    assert "redrawHighlights" in body


def test_the_frames_go_through_a_widget_not_through_run_js(editor):
    """run_js writes into one Output and clears it first.

    Twenty scripts a second overwrite each other before the page has rendered
    them: the relaxation ran, the last structure appeared, and nothing in
    between did.  A widget value is ordered, survives a background thread, and
    cannot be clobbered by the next one.
    """
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    # The field, reached directly or through one of the two functions that
    # write it.  A halt is a write on the same channel as the frames it stops,
    # and it used to be built by hand next to them -- which is how it came to
    # be the one payload carrying no pace, and how the climb came to have no
    # halt at all.
    for name in ("_gfn_follow_step", "on_submit_optimize(change=None, "
                 "every_frame=False)"):
        body = source.split(f"def {name}")[1].split("\n    def ")[0]
        assert ("submit_gfn_frame" in body
                or "_stream_frames(" in body
                or "_halt_the_frames(" in body), (
            f"{name} does not use the field")
        assert "setPositions" not in body, "a per-frame run_js is what failed"
    for writer in ("_stream_frames(run_id, frames, *", "_halt_the_frames("):
        body = source.split(f"def {writer}")[1].split("\n    def ")[0]
        assert "submit_gfn_frame" in body, f"{writer} does not use the field"

    watcher = source.split("def _install_gfn_frame_watcher")[1].split("\n    def ")[0]
    # ipywidgets writes the DOM value without firing an event, so it is read
    # rather than listened for -- and read from an animation frame, which is
    # also what paces the playback
    assert "requestAnimationFrame" in watcher
    assert "setPositions" in watcher
    assert "gfn_watcher_installed" in watcher, "it must be installed once"


def test_the_trail_is_sent_not_the_newest_frame_alone(editor):
    """The page reads on a timer and the kernel writes faster than it looks.

    A frame sent on its own is a frame that can be missed -- which is why only
    the last structures were arriving.  Every write carries a run of frames, so
    a page that looked once still has the ones it did not see.

    A run of them, not a long tail of what the page already holds: the reader
    runs at 60 Hz and the writer at 20, so eight cover a 400 ms gap with room
    to spare. Four hundred of them was 5.1 MB of JSON per push at 400 atoms,
    serialised in 196 ms on the kernel's own thread; eight is 0.12 MB and
    5.3 ms.
    """
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    follow = source.split("def _gfn_follow_step")[1].split("\n    def ")[0]
    assert "frames.append(" in follow
    assert "frames[-40:]" in follow, "one frame per write can be missed"

    # The same concern, kept, and the fixed eight gone with it.  Eight was a
    # guess at how many frames fit between two reads, and xtb beats it easily
    # -- a benzene runs 23 cycles in a fraction of a second -- so everything
    # past the last eight was never sent and the viewer showed a sample of the
    # path.  The window starts where the previous window started instead:
    # every frame goes out twice, which is the same insurance, and it is still
    # bounded at two reads' worth rather than growing with the path.
    #
    # Read in _stream_frames rather than inside the optimisation, because it
    # is not the optimisation's any more: the climb hands its path to the same
    # writer, so the two cannot disagree about how a path is shown.
    writer = source.split("def _stream_frames(")[1].split("\n    def ")[0]
    assert "walked[-8:]" not in writer
    assert "walked[start:]" in writer
    assert "state['gfn_push_start']" in writer
    assert "walked[-400:]" not in writer, 'a tail of what the page holds'
    handler = source.split(
        "def on_submit_optimize(change=None, every_frame=False)"
    )[1].split("\n    def ")[0]
    assert "_stream_frames(run_id, frames, final=final)" in handler


def test_the_playback_interpolates_between_computed_frames(editor):
    """Twenty computed steps a second, shown as motion rather than as jumps.

    The positions in between are drawn, not calculated, and every frame the
    structure actually passed through is one end of an interpolation.
    """
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    watcher = source.split("def _install_gfn_frame_watcher")[1].split("\n    def ")[0]
    assert "a[i]+(b[i]-a[i])*t" in watcher, "no interpolation between frames"
    assert "play.queue" in watcher, "frames have to queue, or they are dropped"
    assert "drawn, not calculated" in watcher, "say which positions are which"


def test_the_bootstrap_is_on_the_page_before_anything_pushes(editor):
    """Without it there is no __delfinSubmitManip, and every push is a no-op --
    which is exactly what "Relaxing..." and nothing moving looked like."""
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    toggle = source.split("def on_submit_relax_toggle")[1].split("\n    def ")[0]
    gfn_branch = toggle.split("if _server_method():")[1]
    assert "_ensure_manip_bootstrap()" in gfn_branch
    assert "_install_gfn_frame_watcher()" in gfn_branch

    handler = source.split(
        "def on_submit_optimize(change=None, every_frame=False)"
    )[1].split("\n    def ")[0]
    assert handler.index("_ensure_manip_bootstrap()") < handler.index(
        "def _push_frames")


def test_the_optimised_structure_lands_even_if_the_pushes_do_not(editor):
    """A result that is only visible when a JS call happened to land is not one.

    The playback is the nice part; the coordinate box is the part that has to
    be true, and Copy and Submit both read it.
    """
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    handler = source.split(
        "def on_submit_optimize(change=None, every_frame=False)"
    )[1].split("\n    def ")[0]
    apply_step = handler.split("def _apply()")[1]
    assert "_write_coords(" in apply_step
    assert "if played[0]:" in apply_step, (
        "the re-render is skipped only when the picture is already right"
    )


def test_the_atom_count_in_the_header_is_not_trusted():
    """xtb reads the header's count and ignores the rest, without a word.

    A block whose header says 89 while it carries 90 loses an atom, and every
    other part of the run succeeds -- so the loss is invisible.  The lines are
    counted instead, and the header is written to match them.
    """
    lying = "2\nheader says two\nO 0 0 0\nH 1 0 0\nH 0 1 0\n"
    assert gfn._atom_count(lying) == 3
    assert len(gfn.atom_lines(lying)) == 3

    headerless = "O 0 0 0\nH 1 0 0\nH 0 1 0\n"
    assert gfn._atom_count(headerless) == 3

    assert gfn.coordinates_of(lying) == [0, 0, 0, 1, 0, 0, 0, 1, 0]
# Real chemistry, and un-skipped by PR #70: it runs xtb and reads the
# result, so it belongs in slow-tests.yml rather than the fast gate.
# #70 moved it into the gate on the claim that it never consumed xtb
# OUTPUT. The measurement could not support that claim: DELFIN's resolver
# searches its own tool directory and XTBHOME BEFORE the PATH, so the
# stand-in on PATH never stood in for anything -- the test ran against a
# real xtb on the measuring machine and passed because that build
# converged. On CI (xtb 6.7.1 under delfin/qm_tools/.mamba_env) the SCF
# does not always converge, and main went red on it.
@pytest.mark.slow


@_needs_xtb


@_needs_real_xtb
def test_every_atom_reaches_xtb_even_with_a_wrong_header():
    lying = "2\ntwo, it says\nO 0.0 0.0 0.0\nH 0.96 0.0 0.0\nH -0.24 0.93 0.0\n"

    result = gfn.optimize_with_gfn(lying, "gfnff")

    assert result["ok"] is True
    assert len(gfn.atom_lines(result["xyz"])) == 3, "an atom was dropped"


def test_what_is_wrong_with_the_structure_is_said_without_xtb(monkeypatch):
    """CI has no xtb, and neither does every machine a user sits at.

    Too large is too large on any machine; hearing about a missing program
    first leaves a caller unable to act on either problem.
    """
    monkeypatch.setattr(gfn, "find_xtb", lambda: None)
    big = "5000\nbig\n" + "\n".join(f"C {i} 0 0" for i in range(5000))

    assert "past the GFN2-xTB limit" in gfn.optimize_with_gfn(big, "gfn2")["status"]
    assert gfn.optimize_with_gfn("1\nx\nH 0 0 0\n", "gfnff")["status"] == (
        "There is nothing to optimise."
    )
    # a structure with nothing wrong with it does report the missing program
    fine = "3\nx\nO 0 0 0\nH 1 0 0\nH 0 1 0\n"
    assert "needs xtb" in gfn.optimize_with_gfn(fine, "gfnff")["status"]


def test_fullscreen_gets_the_status_line_because_it_gets_the_picture():
    """It travels inside the stack, so there is nothing to lend and nothing
    to copy.

    Fullscreen relocates its members by hand and ipywidgets knows nothing
    about such a move, so a status line borrowed for the big view did not come
    back to the small one. The answer used to be a second widget carrying the
    same text -- one that stays, one that goes. The line lies on the picture
    now and the picture is what travels: it leaves and returns with the thing
    it is about, in both tabs, and neither view is ever without it.
    """
    from delfin.dashboard import tab_orca_builder, tab_submit

    setter = SUBMIT_SOURCE.split(
        "def _render_mol_status")[1].split("\n    def ")[0]
    assert "mol_status.value = rendered_html" in setter
    assert "mol_status_fs.value = rendered_html" in setter, (
        "a tab that still places the twin has to get the same text"
    )

    for module in (tab_submit, tab_orca_builder):
        source = open(module.__file__, encoding='utf-8').read()
        stack = source.split('delfin-structure-viewer-stack')[0]
        stack = stack.rsplit('widgets.Box(', 1)[1]
        assert 'mol_status' in stack, (
            f'{module.__name__}: the line has to be in the stack, or the big '
            f'view has none')
        assert 'mol_output' in stack, f'{module.__name__}: and so does the view'
        assert "add_class('delfin-structure-fs-member')" in source

    # And the picture itself is not a member on its own: lifted straight out
    # of the stack, it would leave the line behind on the page.
    builder = open(tab_orca_builder.__file__, encoding='utf-8').read()
    marks = builder.split('orca_mol_output.add_class')
    assert not any(m.startswith("('delfin-structure-fs-member')")
                   for m in marks[1:]), 'the stack is the member, not the view'


def test_relax_means_the_molecule_follows_the_drag_under_gfn(editor):
    """There is no GFN engine in the browser to run once per frame.

    So under GFN this switch means the other half of the same idea: while an
    atom is being dragged the rest of the molecule follows it, one short xtb
    run per push and nothing at all when nothing is being dragged.  It used to
    be switched off and hidden, which was right while there was nothing for it
    to do.
    """
    assert editor["submit_relax_btn"].disabled is False

    editor["submit_ff_dd"].value = "gfnff"
    assert editor["submit_relax_btn"].disabled is False
    assert "follow" in editor["submit_relax_btn"].tooltip
    assert "GFN-FF on the server" in editor["submit_relax_btn"].tooltip

    editor["submit_ff_dd"].value = "uff"
    assert editor["submit_relax_btn"].disabled is False
    assert "continuously" in editor["submit_relax_btn"].tooltip


def test_optimise_sends_the_path_for_the_viewer_to_play(editor):
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    handler = source.split("def on_submit_optimize(change=None, every_frame=False)")[1].split("\n    def ")[0]
    assert "outcome.get('frames')" in handler
    # Through the one writer both optimisers use, rather than into the field
    # by hand: see test_every_frame_writer_asks_whether_its_run_is_still_the_one.
    assert "_stream_frames(run_id, frames, final=final)" in handler
    assert "_install_gfn_frame_watcher" in handler
    # The set goes back the way it came -- to the tab that keeps blocks as
    # blocks, or to the isomer stepper -- and only the DRAWING is held back
    # while the playback runs, because drawing rebuilds the viewer and that is
    # what tore the playback down.  Held back with it, the hand-over was lost:
    # in a tab that keeps one structure the box is the only place there is, so
    # Copy XYZ and SUBMIT JOB kept the pre-press geometry under a line saying
    # "Optimised 2 of 2 frame(s)".  See
    # tests/test_optimise_all_hands_back_what_it_optimised.py, where that is
    # measured.
    assert "_offer_isomers(results, drawn=0 if played[0] else None)" in handler
    assert "show=not played[0]" not in handler, (
        "the showing is what writes the box; held back, nothing gets it")
# Real chemistry, and un-skipped by PR #70: it runs xtb and reads the
# result, so it belongs in slow-tests.yml rather than the fast gate.
# #70 moved it into the gate on the claim that it never consumed xtb
# OUTPUT. The measurement could not support that claim: DELFIN's resolver
# searches its own tool directory and XTBHOME BEFORE the PATH, so the
# stand-in on PATH never stood in for anything -- the test ran against a
# real xtb on the measuring machine and passed because that build
# converged. On CI (xtb 6.7.1 under delfin/qm_tools/.mamba_env) the SCF
# does not always converge, and main went red on it.
@pytest.mark.slow


@_needs_xtb


def test_an_xtb_error_is_a_failure_not_a_partial_result():
    """xtb writes xtbopt.log as it goes, so the files exist even when it dies.

    Two atoms on top of each other make it stop with "something is totally
    wrong" -- and the geometry it had reached was being handed back as though
    it were a result.  Coordinates no one should use must not arrive looking
    like coordinates someone can.
    """
    broken = "3\noverlapping\nO 0 0 0\nH 0.0001 0 0\nH 0 0.0001 0\n"

    result = gfn.optimize_with_gfn(broken, "gfnff")

    if result["ok"]:            # some builds cope with this one
        pytest.skip("this xtb build survived the overlap")
    assert result["xyz"] == broken, "the structure must be left as it was"
    assert result["frames"] == []
    # And it says what xtb said, not that a run ended. "Error termination.
    # Backtrace:" is an announcement; the reason is a different line.
    said = result["status"].lower()
    assert "error termination" not in said, result["status"]
    assert "backtrace" not in said, result["status"]
    assert len(result["status"]) > 40, "there is more to say than this"
    assert result.get("output"), "the output is kept, or nobody can look"


def test_each_run_is_told_apart_so_a_short_one_still_plays(editor):
    """The player counted the frames it had seen, and the count carried over.

    A run with fewer frames than the one before it therefore played nothing --
    which is why the playback looked like it worked only sometimes.
    """
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    watcher = source.split("def _install_gfn_frame_watcher")[1].split("\n    def ")[0]
    assert "run!==play.run" in watcher, "a new run has to reset the count"
    assert "play.seen=0" in watcher

    handler = source.split("def on_submit_optimize(change=None, every_frame=False)")[1].split("\n    def ")[0]
    # The run is claimed once, when the run begins, and every payload the run
    # makes is named for it -- the frames and the halt alike, because both are
    # writes on the same channel and the page tells runs apart by that number.
    assert "run_id = _claim_the_frame_run()" in handler
    assert "_stream_frames(run_id, frames, final=final)" in handler
    assert "_halt_the_frames(run_id)" in handler
    stamped = source.split("def _frame_payload(run, **fields):")[1]
    stamped = stamped.split("\n    def ")[0]
    assert "run=run" in stamped, "every payload has to name its run"


def test_leaving_fullscreen_puts_every_member_back():
    """In every tab, not only the one that was burned by it.

    Fullscreen moves the widgets into an overlay and the overlay is removed on
    exit -- so a member whose recorded parent was replaced in the meantime has
    nowhere to go back to and is carried out of the page with it.

    The Submit tab grew a rescue for this; the other three had a fullscreen of
    their own and did not. Driven in chromium with the box under the members
    replaced while the overlay was open, before and after the two were made
    one::

        tab                       before   after
        Submit                    back     back
        ORCA Builder              lost     back
        Calculations browser      lost     back
        Remote archive            lost     back

    "lost" is every member of the molecule panel at once -- toolbar, status
    line and viewer -- gone from the tab with nothing to say they existed.
    """
    from delfin.dashboard.molecule_viewer import submit_manip_bootstrap_js

    exit_body = FULLSCREEN_JS.split('function exitFullscreen')[1].split(
        '\n    function ')[0]
    assert 'insertBefore' in exit_body and 'appendChild' in exit_body
    assert 'isConnected' in exit_body, 'an orphaned member is a lost control'
    assert 'home.appendChild(member)' in exit_body

    # One rescue for every tab: there is one exitFullscreen in the dashboard.
    assert FULLSCREEN_JS.count('function exitFullscreen') == 1
    assert 'exitFullscreen' not in submit_manip_bootstrap_js(), (
        'the editor carried a second fullscreen of its own, and a fix to one '
        'was never a fix to the other')


def test_the_finished_geometry_does_not_tear_down_the_playback(editor):
    """Writing the coordinates the ordinary way rebuilds the viewer.

    Done while the trajectory was playing, that destroyed it milliseconds
    after it started -- which is why only the end of the optimisation was ever
    seen.  The playback's last frame is that geometry already.
    """
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    handler = source.split("def on_submit_optimize(change=None, every_frame=False)")[1].split("\n    def ")[0]
    assert "played = [False]" in handler
    assert "played[0] = True" in handler
    apply_body = handler.split("def _apply")[1]
    assert "if played[0]:" in apply_body
    # The flag rides with the write now, in the one function that puts a
    # geometry in the box -- raised only when the value really changes, or it
    # stays up and swallows the next redraw instead.
    assert "drawn=played[0]" in apply_body
    # the flag has to be set before the write that would re-render
    # Three writes live in _apply now -- one cuts a run a hand interrupted,
    # one keeps the frame a Stop was pressed on, and the third ends a finished
    # run -- and this is about the third.  Anchored on the comment that opens
    # the finished-run part rather than on either of the other two, which have
    # both moved once already and dragged this anchor with them.
    finished = apply_body.split("# A run is one xtb --opt")[-1]
    assert (finished.index("if played[0]:")
            < finished.index("_write_coords("))


def test_the_playback_finds_its_field_in_fullscreen_but_only_its_own(player_js):
    """In every root carrying the scope, and nowhere else.

    Fullscreen moves the toolbar into an overlay carrying the same scope class,
    so one root is not enough -- that is what the loop over roots is for, and
    the playback showed nothing in the big view before it was there.

    Behind the loop stood the whole document, which was written down as safe
    while there was one editor per dashboard.  There are two.  A page-wide
    lookup answers with the first field in document order, which belongs to
    whichever editor was written out first -- so an editor that could not find
    its own would play the other one's trajectory into its viewer.

    Two players driven in chromium on one page, each field naming its own run,
    read back as the run each player believes it is playing::

                              before        after
        both fields present   A-run B-run   A-run B-run
        A's toolbar in an     A-run B-run   A-run B-run
          overlay
        B's field removed     A-run A-run   A-run None

    The third row is the point, and the second is what must not break to get
    it: B is told there is none rather than handed A's.
    """
    reader = player_js.split("function read(")[1].split("function ")[0]

    assert "var field=inScope(" in reader, (
        "the reader walks every root carrying the scope, which is the helper")
    assert "document.querySelector(" not in reader, (
        "no page-wide fallback: with two editors that is the other one's field")

    found = player_js.split("function inScope(selector){")[1].split("function ")[0]
    assert 'document.querySelectorAll("."+scope)' in found
    assert "roots[i].querySelector(selector)" in found
    assert "document.querySelector(selector)" not in found


def test_optimise_is_a_switch_that_can_be_turned_off(editor):
    """On starts it, off stops it, and it goes back up by itself.

    A push button that cannot be un-pushed leaves the only way out of a long
    optimisation being to wait for it.
    """
    import ipywidgets as w

    button = editor["submit_optimize_btn"]
    assert isinstance(button, w.ToggleButton)
    assert isinstance(editor["submit_optimize_all_btn"], w.ToggleButton)

    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    handler = source.split("def on_submit_optimize(change=None, every_frame=False)")[1].split("\n    def ")[0]
    assert "state['optimize_run'] = None" in handler, "off has to end the run"
    assert "should_stop=_stopped" in handler, "the run has to watch for it"
    apply_body = handler.split("def _apply")[1]
    assert "_switch.land_then_lift(" in apply_body and "lift[0] = not carry_on" in apply_body, (
        "the switches have to release themselves when the work is over"
    )
    from delfin.dashboard import editor_switch

    class _Sw:
        value, disabled = True, True
    one, lift = _Sw(), [True]
    editor_switch.land_then_lift(lambda: None, lift, (one,))
    assert (one.value, one.disabled) == (False, False), "a finished run lifts its switch"
# Real chemistry, and un-skipped by PR #70: it runs xtb and reads the
# result, so it belongs in slow-tests.yml rather than the fast gate.
# #70 moved it into the gate on the claim that it never consumed xtb
# OUTPUT. The measurement could not support that claim: DELFIN's resolver
# searches its own tool directory and XTBHOME BEFORE the PATH, so the
# stand-in on PATH never stood in for anything -- the test ran against a
# real xtb on the measuring machine and passed because that build
# converged. On CI (xtb 6.7.1 under delfin/qm_tools/.mamba_env) the SCF
# does not always converge, and main went red on it.
@pytest.mark.slow


@_needs_xtb


@_needs_real_xtb
def test_a_run_that_is_switched_off_ends_rather_than_being_waited_out():
    import threading
    import time

    stretched = "3\nstretched\nO 0 0 0\nH 1.40 0 0\nH -0.40 1.35 0\n"
    stop = [False]
    threading.Timer(0.05, lambda: stop.__setitem__(0, True)).start()

    started = time.perf_counter()
    result = gfn.optimize_with_gfn(
        stretched, "gfnff", should_stop=lambda: stop[0], timeout=60)
    elapsed = time.perf_counter() - started

    if result["ok"]:
        pytest.skip("it finished before the stop arrived")
    assert "was stopped" in result["status"]
    assert result["xyz"] == stretched, "a stopped run must change nothing"
    assert elapsed < 30


def test_the_page_says_what_the_playback_is_doing(editor):
    """Otherwise the only way to tell an invisible trajectory from a missing
    one is to read the browser's console -- which is asking the user to be an
    instrument."""
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    watcher = source.split("def _install_gfn_frame_watcher")[1].split("\n    def ")[0]
    for report in ('"received "', '"drawing"', '"setPositions did not draw"',
                   '"no setPositions on the page"'):
        assert report in watcher, f"the page never reports {report}"
    assert 'send("gfnplay", text)' in watcher
    assert 'verb+":"+play.serial' in watcher, "the line has to name its verb"

    handler = source.split("def on_submit_cmd")[1].split("\n    def ")[0]
    assert "verb == 'gfnplay'" in handler
    assert "state['gfn_play_note'] = str(payload)" in handler
    assert "_render_mol_status()" in handler, (
        "the page's report draws the row again; it never writes one, so it "
        "cannot take the row away from whoever has something to say")


@pytest.fixture
def bare_editor(tmp_path):
    """One structure editor, over a coordinate box of its own.

    Built here rather than reached through a tab: what the status line does is
    the part's, and the tab hands out only the widgets it places.
    """
    pytest.importorskip("ipywidgets")
    import ipywidgets as widgets

    from delfin.dashboard import structure_editor

    for name in ("calc", "archive", "office"):
        (tmp_path / name).mkdir()
    ctx = DashboardContext(
        calc_dir=tmp_path / "calc",
        archive_dir=tmp_path / "archive",
        office_dir=tmp_path / "office",
    )
    ctx.run_js = lambda _script: None
    state = {}
    part = structure_editor.build(
        ctx,
        state=state,
        coords_widget=widgets.Textarea(value=_WATER),
        viewer_height=560,
        schedule_ui_update=lambda func, *a, **k: func(*a, **k),
        update_view=lambda *a, **k: None,
        get_smiles_charge=lambda *a, **k: None,
    )
    return part, state


def test_the_two_ends_of_a_drag_write_one_message_not_two(bare_editor):
    """A drag is reported from both ends, and they used to fight over the line.

    The kernel counts the follow steps it has run; the page counts the frames
    it has drawn. Each wrote the status line for itself and wiped the other:
    one row with a spinner, then two rows without, then one again, several
    times a second for as long as the drag lasted. The status line stands
    above the viewer in the column, so the structure the user was aiming at
    stepped up and down with it.

    Measured in chromium at 1440x900 against the tab's own stylesheet, one
    drag, the two ends reporting in turn::

                          before                     after
        follow step 14    18 px  1 row,  spinner     18 px  1 row, spinner
        page drew 14      35 px  2 rows, no spinner  18 px  1 row, spinner
        follow step 15    18 px  1 row,  spinner     18 px  1 row, spinner
        page drew 15      35 px  2 rows, no spinner  18 px  1 row, spinner

        movement per report:  17 px            ->    0 px

    The page's count is gone from the line entirely: it was there to tell an
    invisible trajectory from a missing one, and "received 41 frames" is the
    case where nothing is wrong. What the playback could not do still gets
    said, on the end of the line that is already there.
    """
    part, state = bare_editor
    part.submit_ff_dd.value = "gxtb"
    # The switch is detached from its own observer: that one refuses to stay
    # on where xtb is not installed, which is a different question.
    part.submit_relax_btn.unobserve_all()
    part.submit_relax_btn.value = True
    assert part._begin_gfn_follow(), "the follow did not start"
    assert not state["gfn_play_note"], (
        "whatever the page said about the last drag is not about this one")

    said = "g-xTB follows the drag \u00b7 15 steps, 973 ms"
    state["gfn_last_status"] = said
    # The follow is running, which is what puts the ring on the line: it is a
    # fact about the worker, not about which of the two ends wrote last.
    token = part._busy_begin("the relaxation under the hand")
    part._set_mol_status(said, spinner=True)
    from_kernel = part.mol_status.value

    part.submit_cmd_sync.value = "gfnplay:7:received 15 frames"
    from_page = part.mol_status.value

    part._busy_end(token)
    for name, html_value in (("kernel", from_kernel), ("page", from_page)):
        assert html_value.count("<br>") == 0, f"{name}: more than one row"
        assert "delfin-busy" in html_value, f"{name}: no spinner"
        assert "follows the drag" in html_value, name
    # The page's count is not a row. It said the playback was working, several
    # times a second, under a viewer that moved every time it appeared.
    assert "received 15 frames" not in from_page
    assert from_page == from_kernel, (
        "the page's report must not change what the line looks like at all")

    # A fault does get said -- that is the case the row was added for -- and it
    # goes on the end of the line rather than under it.
    part.submit_cmd_sync.value = "gfnplay:8:setPositions did not draw"
    faulted = part.mol_status.value
    assert "setPositions did not draw" in faulted
    assert faulted.count("<br>") == 0, "still one row"


def test_the_status_line_lies_on_the_picture_and_costs_it_no_room(bare_editor):
    """Not a row above the viewer, where its height was the picture's place.

    Messages are not the same length -- one row while the structure follows the
    hand, two when the optimisation reports an energy and what it held, more
    when it refuses and explains itself. In a row above the picture, every one
    of those moved the structure the user was aiming at. Giving that row a
    fixed height stopped the movement by spending two rows of height, empty
    most of the time.

    On the picture it costs nothing: it is positioned against the stack, grows
    upwards into the view when there is more to say, and disappears when there
    is nothing. Measured in chromium, a 660 px panel and a 300 px picture::

        message           viewer top   viewer height   line height
        nothing yet       92           304             0
        follow step       92           304             26
        run finished      92           304             44
        a long refusal    92           304             61

    The first two columns are the point: the picture does not move and does not
    change size, whatever is being said over it. The third is what used to be
    taken out of the layout.
    """
    part, _state = bare_editor
    for status in (part.mol_status, part.mol_status_fs):
        assert 'delfin-structure-status-over' in status._dom_classes
        assert not status.layout.height, (
            'a height here is layout the picture pays for')

    rules = FULLSCREEN_CSS.split('.delfin-structure-viewer-stack {')[1]
    assert 'position: relative' in rules.split('}')[0], (
        'the stack is what the line is positioned against')
    over = FULLSCREEN_CSS.split(
        '.delfin-structure-viewer-stack > .delfin-structure-status-over {')[1]
    over = over.split('}')[0]
    assert 'position: absolute' in over
    assert 'bottom:' in over, 'anchored to the bottom, so it grows upwards'
    assert 'pointer-events: none' in over, (
        'the structure underneath is being dragged')


def test_letting_go_of_an_atom_does_one_thing_or_the_other_and_says_which(
        bare_editor):
    """Auto: down to a minimum on release, or stop where the hand left it.

    It used to be neither, reliably. A drag that interrupted a running Optimise
    brought that run back and the structure went down to a minimum; the same
    drag with no run behind it got Settle's short tidy and nothing else. One
    gesture, two outcomes, decided by a switch on the other side of the
    toolbar -- which from the user's seat is it finishing the structure only
    sometimes.

    Off is the other mode, asked for by name: it stops, you move what else you
    want to move, and Optimize takes it down when the structure is what you
    meant.
    """
    part, state = bare_editor
    assert part.submit_auto_btn.value is True, 'the mode that finishes is first'
    assert part.submit_auto_btn in part.submit_manip_toolbar.children

    # A run was going when the atom was picked up. On, it comes back.
    part.submit_optimize_btn.unobserve_all()
    part.submit_optimize_btn.value = True
    state['optimize_interrupted'] = 'token'
    part._arm_gfn_restart()
    assert state.get('gfn_restart_armed') is True
    assert part.submit_optimize_btn.value is True, 'it is still running'


def test_with_auto_off_nothing_carries_on_and_the_switch_says_so(bare_editor):
    """Off, the run does not come back -- and the switch goes up with it.

    Left lit over a structure nobody is minimising, the switch says a
    calculation is running that is not.
    """
    part, state = bare_editor
    part.submit_auto_btn.value = False
    part.submit_optimize_btn.unobserve_all()
    part.submit_optimize_btn.value = True
    state['optimize_interrupted'] = 'token'

    part._arm_gfn_restart()

    assert state.get('gfn_restart_armed') is None, 'nothing was armed'
    assert state.get('optimize_interrupted') is None, 'and nothing is pending'
    assert part.submit_optimize_btn.value is False, 'the switch must not lie'
    assert 'press Optimize' in part.mol_status.value, (
        'the way back has to be said, or the structure just stops')


def test_a_drag_with_no_run_behind_it_still_reaches_a_minimum(bare_editor):
    """The half that was missing: nothing to resume is not nothing to do.

    _optimise_now is what the wait lands on, for either optimiser. With Climb
    to TS up it presses the switch rather than calling the handler, because
    the switch has to be seen to be down for as long as the run lasts -- it is
    what the user presses to stop it again.
    """
    part, state = bare_editor
    part.submit_optimize_btn.unobserve_all()
    assert part.submit_optimize_btn.value is False

    part._optimise_now()
    assert part.submit_optimize_btn.value is True, 'Auto is on; one should start'


def test_with_auto_off_a_drag_starts_nothing_at_all(bare_editor):
    part, _state = bare_editor
    part.submit_auto_btn.value = False
    part.submit_optimize_btn.unobserve_all()

    part._optimise_now()

    assert part.submit_optimize_btn.value is False, 'Auto is off; none should'


def test_the_restart_is_gated_where_every_path_goes_through_it():
    """Three things ask for the restart, not one.

    A release asks for it; so does the arrival of the coordinates a drag
    produced, which happens first; so does adding or removing an atom. Gating
    only the release would have left the switch working for a drag that moved
    nothing and not for one that did.
    """
    source = EDITOR_SOURCE
    assert source.count('_arm_gfn_restart()') >= 3
    guard = source.split('def _arm_gfn_restart')[1].split('\n    def ')[0]
    assert 'submit_auto_btn.value' in guard
    assert '_stand_down_after_interrupt()' in guard


def test_one_press_keeps_running_until_there_is_nothing_left_to_do(bare_editor):
    """A press was one xtb run, and one run is often not a minimum.

    xtb's optimiser has a cycle limit of its own. At the limit it hands back
    the geometry it reached and reports that it did not converge -- and that
    was taken as the end: the switch went up over a structure better than it
    had been and not at a minimum, and the user pressed again. Pressing again
    worked because it is a NEW process from that geometry, with a fresh cycle
    budget and a fresh optimiser history. Nothing was stuck; the run had run
    out of room.

    Measured on a pulled-about propane under GFN-FF at three cycles a run,
    each row one press::

        press  converged  C-C      energy / Eh   largest shift
        start  -          1.735
        1      False      1.509    -1.514088     0.253 A
        2      False      1.523    -1.515532     0.066 A
        3      True       1.523    -1.515536     0.002 A

    The pressing is done for the user now, and it ends the three ways a settle
    has always ended: converged, no longer moving, or out of rounds. The last
    two matter -- held values that cannot all be met at once never converge,
    and a run that will not end is a process per round for as long as the
    switch is down.
    """
    part, _state = bare_editor
    part.submit_optimize_btn.unobserve_all()
    part.submit_optimize_btn.value = True
    asks = dict(converged=False, moved=0.25, rounds=1, failed=False,
                every_frame=False, still=0)

    assert part._optimise_carries_on(**asks) is True, (
        'a run that stopped for want of cycles is exactly the case to carry on')
    assert part._optimise_carries_on(**{**asks, 'converged': True}) is False
    assert part._optimise_carries_on(**{**asks, 'failed': True}) is False, (
        'a run that produced no geometry ends the press')
    # One quiet round is not proof.  A run that reached its cycle limit in a
    # flat stretch moves almost nothing, and its successor -- a new process
    # with a fresh cycle budget and a fresh optimiser history -- can still
    # take a real step.  Stopping on the first made "no longer moving" mean
    # "did not move much just then", and the user pressed again and watched it
    # move: the very thing these rounds were written to stop.
    assert part._optimise_carries_on(**{**asks, 'moved': 0.0, 'still': 1}) is True, (
        'one quiet round earns the fresh optimiser one more go')
    assert part._optimise_carries_on(**{**asks, 'moved': 0.0, 'still': 2}) is False, (
        'two in a row is a structure that has stopped improving')
    assert part._optimise_carries_on(**{**asks, 'rounds': 99}) is False, (
        'held values that cannot all be met never converge; it has to end')

    part.submit_optimize_btn.value = False
    assert part._optimise_carries_on(**asks) is False, (
        'the switch is up: the user asked it to stop')

    # And an engine that cannot say whether it converged counts as finished,
    # or it would be run again for ever.
    assert "outcome.get('converged', True)" in EDITOR_SOURCE


def test_a_run_that_stopped_short_is_not_counted_among_the_failures(
        bare_editor):
    """It is a geometry, and it is the reason the rounds exist.

    Written into the same list as a run that produced nothing -- which is
    where it went, because both end up on the status line -- it made the
    decision above answer False for the only situation it was written for.
    The rounds were there, the tests were green, and the user went on pressing
    Optimize because nothing ever carried on.
    """
    body = EDITOR_SOURCE.split(
        'def on_submit_optimize(change=None, every_frame=False)')[1]
    body = body.split('\n    def on_submit')[0]

    assert 'results, failures, unfinished = [], [], []' in body
    # Just that branch: the one beside it is a run that produced nothing, and
    # that one belongs among the failures.
    note = body.split("if 'before converging' in note:")[1]
    note = note.split('\n                else:')[0]
    assert 'unfinished.append(' in note
    assert 'failures.append(' not in note, (
        'counted as a failure, it stops the rounds it is supposed to start')
    # Both are still said, so a press that gives up still explains itself.
    assert '(failures + unfinished)[:2]' in body


def test_carrying_a_press_on_does_not_take_a_second_undo_point(bare_editor):
    """Undo after it should reach the geometry the user pressed on.

    Each round is another call into the same handler, so without this the
    undo history filled with one entry per round and Undo walked back through
    the optimisation a step at a time instead of leaving it.
    """
    part, state = bare_editor
    part.coords_widget.value = _WATER
    state['history'] = []

    part.submit_optimize_btn.unobserve_all()
    state['optimize_carrying_on'] = True
    part.submit_optimize_btn.value = True
    part.on_submit_optimize(None)
    carried = len(state.get('history') or [])

    state['optimize_carrying_on'] = False
    part.on_submit_optimize(None)
    pressed = len(state.get('history') or [])

    assert carried == 0, 'a round in the middle of a press is not a new start'
    assert pressed > carried, 'and a press of its own still is'


def test_the_fullscreen_copy_is_not_seen_next_to_the_original(editor):
    """Both lines carry the same text, so both visible prints it twice."""
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    assert "mol_status_fs.layout.display = 'none'" in source
    rule = FULLSCREEN_CSS.split(
        '.delfin-structure-fs-overlay .delfin-structure-fs-status {')[1]
    assert 'display: block !important;' in rule.split('}')[0]


def test_fullscreen_is_not_told_to_enter_coordinates(editor):
    """The copy reports work: a spinner, a trajectory, a result.

    In fullscreen there is a structure on screen, so a prompt to load one is a
    permanent line saying nothing.
    """
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    setter = source.split("def _render_mol_status")[1].split("\n    def ")[0]
    assert "'enter XYZ' in str(line)" in setter
    assert "mol_status_fs.value = ''" in setter
    # The ring is not part of what the prompt drops: a spinner in one copy and
    # none in the other is the same bug seen from one side.
    assert "elif spinner_html:" in setter


def test_the_player_arrives_with_the_startup_scripts(tmp_path):
    """run_js clears its output before displaying, so a script sent at click
    time can be replaced before the page has run it.  That is how the player
    came to be missing while everything it depends on was working -- and why
    the page never reported anything at all.  add_init_js is the channel the
    explorer's own JS arrives on."""
    pytest.importorskip("ipywidgets")
    from delfin.dashboard import tab_submit
    from delfin.dashboard.context import DashboardContext

    for name in ("calc", "archive", "office"):
        (tmp_path / name).mkdir()
    through_run_js: list[str] = []
    ctx = DashboardContext(
        calc_dir=tmp_path / "calc",
        archive_dir=tmp_path / "archive",
        office_dir=tmp_path / "office",
    )
    ctx.run_js = through_run_js.append
    tab_submit.create_tab(ctx)

    startup = "\n".join(ctx.init_js_parts)
    assert "__delfinGfnPlay" in startup, "the player is not on the page"
    assert not any("__delfinGfnPlay" in s for s in through_run_js), (
        "it must not go through the channel that clears itself"
    )
    assert '"gfnplay"' in startup, "it has to be able to report back"


def test_the_dashboard_runs_without_a_clock_because_it_has_a_switch(editor):
    """A clock that stops a converging optimisation at an arbitrary second is
    worse than one that never stops it.  Optimise is a switch, so the person
    watching decides when a run has gone on long enough."""
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    handler = source.split("def on_submit_optimize(change=None, every_frame=False)")[1].split("\n    def ")[0]
    assert "timeout=None" in handler
    assert "should_stop=_stopped" in handler, "without it nothing could stop it"
# Real chemistry, and un-skipped by PR #70: it runs xtb and reads the
# result, so it belongs in slow-tests.yml rather than the fast gate.
# #70 moved it into the gate on the claim that it never consumed xtb
# OUTPUT. The measurement could not support that claim: DELFIN's resolver
# searches its own tool directory and XTBHOME BEFORE the PATH, so the
# stand-in on PATH never stood in for anything -- the test ran against a
# real xtb on the measuring machine and passed because that build
# converged. On CI (xtb 6.7.1 under delfin/qm_tools/.mamba_env) the SCF
# does not always converge, and main went red on it.
@pytest.mark.slow


@_needs_xtb


def test_without_a_timeout_the_hand_is_what_stops_it():
    import threading

    stretched = "3\nstretched\nO 0 0 0\nH 1.40 0 0\nH -0.40 1.35 0\n"
    stop = [False]
    threading.Timer(0.05, lambda: stop.__setitem__(0, True)).start()

    result = gfn.optimize_with_gfn(
        stretched, "gfnff", should_stop=lambda: stop[0], timeout=None)

    assert "stopped" in result["status"] or result["ok"]


def test_the_path_is_handed_over_while_it_is_still_being_walked(editor):
    """The trajectory only played once the run was switched off, and frame 1
    stood there while it worked -- because xtbopt.log was read at the end.
    xtb writes it as it goes, so it can be read as it goes."""
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    handler = source.split("def on_submit_optimize(change=None, every_frame=False)")[1].split("\n    def ")[0]
    assert "def _push_frames" in handler
    assert "on_frames=_push_frames" in handler

    runner = open(
        __import__("delfin.dashboard.gfn_optimize", fromlist=["x"]).__file__,
        encoding="utf-8").read()
    loop = runner.split("while running.poll() is None:")[1][:4200]
    assert "read_trajectory(folder)" in loop, "the log is not read while running"
    assert "on_frames(walking)" in loop
    # and the switch is checked before any of that, every pass
    assert loop.index("should_stop()") < loop.index("read_trajectory(folder)")
# Real chemistry, and un-skipped by PR #70: it runs xtb and reads the
# result, so it belongs in slow-tests.yml rather than the fast gate.
# #70 moved it into the gate on the claim that it never consumed xtb
# OUTPUT. The measurement could not support that claim: DELFIN's resolver
# searches its own tool directory and XTBHOME BEFORE the PATH, so the
# stand-in on PATH never stood in for anything -- the test ran against a
# real xtb on the measuring machine and passed because that build
# converged. On CI (xtb 6.7.1 under delfin/qm_tools/.mamba_env) the SCF
# does not always converge, and main went red on it.
@pytest.mark.slow


@_needs_xtb


def test_frames_arrive_during_a_long_run_not_after_it():
    import threading
    import time

    zn = pathlib.Path(__file__).parent / "fixtures" / "does-not-exist"
    del zn
    stretched = "6\nbent\nC 0 0 0\nC 1.9 0 0\nH -0.6 0.9 0\nH -0.6 -0.9 0\n" \
                "H 2.5 0.9 0\nH 2.5 -0.9 0\n"
    seen: list[int] = []
    stop = [False]
    threading.Timer(3.0, lambda: stop.__setitem__(0, True)).start()

    result = gfn.optimize_with_gfn(
        stretched, "gfnff", timeout=None, should_stop=lambda: stop[0],
        on_frames=lambda frames: seen.append(len(frames)))

    # a molecule this small may well finish inside one poll; what must hold is
    # that nothing is reported twice and the final result agrees
    assert seen == sorted(seen)
    if seen:
        assert seen[-1] <= len(result["frames"])
# Real chemistry, and un-skipped by PR #70: it runs xtb and reads the
# result, so it belongs in slow-tests.yml rather than the fast gate.
# #70 moved it into the gate on the claim that it never consumed xtb
# OUTPUT. The measurement could not support that claim: DELFIN's resolver
# searches its own tool directory and XTBHOME BEFORE the PATH, so the
# stand-in on PATH never stood in for anything -- the test ran against a
# real xtb on the measuring machine and passed because that build
# converged. On CI (xtb 6.7.1 under delfin/qm_tools/.mamba_env) the SCF
# does not always converge, and main went red on it.
@pytest.mark.slow


@_needs_xtb


def test_the_switch_still_works_on_a_run_that_is_reporting_frames():
    """Reading the log is the expensive part and it grows, so parsing it on
    every pass crowded the stop check out: the trajectory appeared and the
    switch stopped working.  Stopping comes first and every time round."""
    import threading
    import time

    zn_like = "3\nstretched\nO 0 0 0\nH 1.45 0 0\nH -0.45 1.35 0\n"
    stop = [False]
    threading.Timer(0.3, lambda: stop.__setitem__(0, True)).start()

    started = time.perf_counter()
    result = gfn.optimize_with_gfn(
        zn_like, "gfnff", timeout=None, should_stop=lambda: stop[0],
        on_frames=lambda frames: None)
    elapsed = time.perf_counter() - started

    assert elapsed < 5, "the stop check has to run whatever else is going on"
    assert result["ok"] or "stopped" in result["status"]


def test_the_playback_speeds_up_when_it_falls_behind(editor):
    """xtb computes faster than a fixed frame rate can show.

    75 frames arrive in 0.4 s and would take 4 s at 55 ms each, so the picture
    trails the calculation and keeps trailing it further.  A backlog is played
    faster; the whole path is still shown.
    """
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    watcher = source.split("def _install_gfn_frame_watcher")[1].split("\n    def ")[0]
    assert "function stepMs()" in watcher
    assert "play.queue.length" in watcher
    assert "var ms=stepMs();" in watcher
    assert "var t=(now-play.started)/ms;" in watcher


def test_stopping_keeps_the_frame_that_was_on_screen(editor):
    """Stop means what the user was looking at.

    xtb runs ahead of the picture -- it produces frames faster than any frame
    rate shows them -- so keeping its newest geometry hands back something
    nobody saw and did not choose.  The page says which frame it was showing
    and which walk that frame is of; that one is kept and the rest are
    discarded.
    """
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    watcher = source.split("def _install_gfn_frame_watcher")[1].split("\n    def ")[0]
    assert "play.shown=(play.shown||0)+1" in watcher, "nothing counts what was shown"
    assert '"stopped at frame "' in watcher

    cmd = source.split("def on_submit_cmd")[1].split("\n    def ")[0]
    assert "_keep_the_shown_frame(" in cmd

    handler = source.split("def on_submit_optimize(change=None, every_frame=False)")[1].split("\n    def ")[0]
    assert "_the_shown_frame_of(" in handler
    assert "stopped at the frame on" in handler


def test_the_backlog_is_the_path_and_is_kept(editor):
    """A queue allowed to grow puts the picture behind the run -- and being
    behind is what the pace control asks for.

    Twenty was the bound, and it was the second of two rules quietly sampling
    the trajectory.  Driven in a browser against a sixty-frame path arriving
    in bursts of twenty, it drew thirty-five and never showed the other
    twenty-five: the oldest of every burst, dropped to keep the bound.  See
    tests/test_the_player_draws_the_whole_path.py, which measures it rather
    than reading it.

    Where the picture has got to is where the user is: taking hold of an atom
    keeps the frame on screen and drops what was computed past it, so the
    frames in front of it are what is being chosen between.  A ceiling stays,
    far above any real path, because a queue with no ceiling is a leak.
    """
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    watcher = source.split("def _install_gfn_frame_watcher")[1].split("\n    def ")[0]
    assert "play.queue.slice(-20)" not in watcher
    assert "play.queue.slice(-100000)" in watcher


def test_the_page_stops_the_picture_without_asking_the_kernel(editor):
    """Waiting to be told the switch went off costs a round trip, and the
    playback ran on for the length of it.  ipywidgets marks a pressed toggle
    with mod-active; reading that is instant."""
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    # Every toggle a walk can be running behind, so the page's question is
    # about the run in front of it rather than about Optimize alone.
    for switch in ("submit_optimize_btn", "submit_optimize_all_btn",
                   "submit_climb_btn"):
        assert f"{switch}.add_class('submit-optimize-switch')" in source

    watcher = source.split("def _install_gfn_frame_watcher")[1].split("\n    def ")[0]
    assert "function switchIsOn()" in watcher
    assert 'classList.contains("mod-active")' in watcher
    # and it is checked before anything is drawn, every frame
    body = watcher.split("function frame(now)")[1]
    # The order is between the *drop-the-queue* test and the read that
    # follows it, and a drag now reads before either -- the widget is one
    # slot, so a write nobody reads is a write the next one erases.
    tail = body.rsplit("read(now);", 1)[0]
    assert "switchIsOn()" in tail, "the drop-the-queue test comes before the read"


# ---------------------------------------------------------------------------
# the controls, split and cleaned up
# ---------------------------------------------------------------------------


def test_controls_that_cannot_work_under_gfn_are_taken_away(editor, monkeypatch):
    """Greying them out invites the question of why they are dead.

    Strength is how many steps the browser's field takes per animation frame,
    and that field does not run under GFN.  Relax and Settle both keep a
    meaning -- relax the structure and follow a dragged atom, and tidy up when
    it is let go -- and both are carried out by the method that is chosen,
    never by anything else.

    With an xtb on the machine, that is: whether Relax is there at all is a
    different question, and the machine running the tests answers it either
    way, so it is said here rather than inherited.
    """
    from delfin.dashboard import tab_submit

    monkeypatch.setattr(tab_submit._gfn, "find_binary", lambda _m=None: "/x/xtb")
    editor["submit_ff_dd"].value = "uff"

    editor["submit_ff_dd"].value = "gfnff"
    assert editor["submit_strength_slider"].layout.display == "none"
    assert editor["submit_relax_btn"].layout.display in (None, "")
    # Settle went with the strength slider.  On the server it had become the
    # ordinary optimisation run on release, which is what Auto does, and two
    # switches for one behaviour is one too many -- the spare one was the one
    # still relaxing structures with everything visible switched off.
    assert editor["submit_settle_btn"].layout.display == "none"

    editor["submit_ff_dd"].value = "uff"
    assert editor["submit_strength_slider"].layout.display == ""
    assert editor["submit_settle_btn"].layout.display in (None, "")


def test_optimise_and_optimise_all_are_two_switches(editor):
    import ipywidgets as w

    one = editor["submit_optimize_btn"]
    every = editor["submit_optimize_all_btn"]
    assert isinstance(one, w.ToggleButton) and isinstance(every, w.ToggleButton)
    assert one.description == "Optimize" and every.description == "all"


def test_only_one_of_them_runs_at_a_time(editor):
    """A login node is shared; two sets of xtb processes is how it is noticed."""
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    handler = source.split("def on_submit_optimize(change=None, every_frame=False)")[1].split("\n    def ")[0]
    assert "other.value = False" in handler
    # and the frames of a set are walked in one loop, not started side by side
    assert "for position, item in enumerate(targets):" in handler
    assert handler.count("_start_background(") == 1


def test_only_all_takes_the_whole_set(editor):
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    handler = source.split("def on_submit_optimize(change=None, every_frame=False)")[1].split("\n    def ")[0]
    assert "if every_frame else []" in handler


@_needs_xtb


@_needs_real_xtb
def test_the_energy_is_reported_like_the_force_field_reports_one(editor):
    import time

    editor["coords_widget"].value = "3\nw\nO 0 0 0\nH 1.05 0 0\nH -0.28 1.02 0\n"
    editor["submit_ff_dd"].value = "gfnff"

    editor["submit_optimize_btn"].value = True
    deadline = time.time() + 30
    while time.time() < deadline and editor["submit_optimize_btn"].value:
        time.sleep(0.05)

    energy = editor["editor_state"].get("gfn_energy")
    assert energy is not None and energy < 0, "no energy came back"

    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    handler = source.split("def on_submit_optimize(change=None, every_frame=False)")[1].split("\n    def ")[0]
    assert "E = {energy:.6f} Eh" in handler
    assert "kcal/mol" in handler, "the tab speaks kcal/mol elsewhere"


# ---------------------------------------------------------------------------
# undo answers for what the user did, not for what the optimiser did
# ---------------------------------------------------------------------------


def test_a_whole_optimisation_is_one_step_of_undo(editor):
    """The playback writes coordinates dozens of times a second.

    If each of those were a step, Undo would walk back through an optimisation
    frame by frame and the operation before it would be unreachable.  Undo
    answers for dashboard events: a run is one.
    """
    from delfin.dashboard import tab_submit
    from delfin.dashboard.molecule_viewer import submit_manip_bootstrap_js

    source = SUBMIT_SOURCE
    undo = source.split("def on_submit_manip_undo")[1].split("\n    def ")[0]
    assert "state.pop('pre_optimize_frames'" in undo, (
        "the geometries from before the run are what one undo restores"
    )

    # and the frames the page is given never enter the browser's own stack
    editor_js = submit_manip_bootstrap_js()
    body = editor_js[editor_js.index("function setPositions("):][:900]
    assert "snapshotForUndo" not in body, (
        "a played frame is not something the user did"
    )


# ---------------------------------------------------------------------------
# a pipe nobody reads
# ---------------------------------------------------------------------------


def test_xtb_talks_to_a_file_and_not_into_a_pipe():
    """A pipe holds 64 KiB and then blocks whoever is writing to it.

    The watching loop reads nothing until the process has ended, so xtb waited
    for the loop and the loop waited for xtb: an optimisation that takes half a
    second never finished at all.  It is the switch's own path -- the plain
    call drains its pipes -- so it was every stoppable run, which is every run
    the dashboard starts.
    """
    source = open(gfn.__file__, encoding="utf-8").read()
    runner = source.split("def optimize_with_gfn")[1].split("\ndef ")[0]
    assert "stdout=sink" in runner and "stderr=subprocess.STDOUT" in runner
    assert "subprocess.PIPE" not in runner, "a pipe is what deadlocked"
    assert "record.read_text" in runner, "the output is read back off disk"
# Real chemistry, and un-skipped by PR #70: it runs xtb and reads the
# result, so it belongs in slow-tests.yml rather than the fast gate.
# #70 moved it into the gate on the claim that it never consumed xtb
# OUTPUT. The measurement could not support that claim: DELFIN's resolver
# searches its own tool directory and XTBHOME BEFORE the PATH, so the
# stand-in on PATH never stood in for anything -- the test ran against a
# real xtb on the measuring machine and passed because that build
# converged. On CI (xtb 6.7.1 under delfin/qm_tools/.mamba_env) the SCF
# does not always converge, and main went red on it.
@pytest.mark.slow


@_needs_xtb


@_needs_real_xtb
def test_a_run_that_says_more_than_a_pipe_holds_still_ends(tmp_path):
    """The regression itself, at the size that showed it.

    A GFN2 optimisation of a decane says 77 276 bytes, which is past what a
    pipe will hold.  Through the stoppable path -- the one the switch uses --
    it used to hang for as long as anyone was willing to wait.
    """
    import time as _time

    from rdkit import Chem
    from rdkit.Chem import AllChem

    mol = Chem.AddHs(Chem.MolFromSmiles("CCCCCCCCCC"))
    AllChem.EmbedMolecule(mol, randomSeed=7)
    conf = mol.GetConformer()
    rows = []
    for atom in mol.GetAtoms():
        p = conf.GetAtomPosition(atom.GetIdx())
        rows.append(f"{atom.GetSymbol()} {p.x:.6f} {p.y:.6f} {p.z:.6f}")
    decane = f"{len(rows)}\ndecane\n" + "\n".join(rows) + "\n"

    started = _time.perf_counter()
    # should_stop given, so it takes the path that watches rather than waits
    result = gfn.optimize_with_gfn(
        decane, "gfn2", charge=0, uhf=0, timeout=120,
        should_stop=lambda: False, on_frames=lambda _frames: None,
    )
    spent = _time.perf_counter() - started

    assert result["ok"] is True, result["status"]
    assert spent < 60, f"it took {spent:.0f} s; it used not to end at all"
    assert len(result["frames"]) > 20, "the whole path has to come back"


# ---------------------------------------------------------------------------
# a hand on the structure while xtb is minimising it
# ---------------------------------------------------------------------------


def test_the_playback_lets_go_of_the_picture_while_an_atom_is_dragged(editor):
    """Otherwise the drag cannot happen at all.

    The player writes every atom's position once per animation frame, so an
    atom being pulled is put back where xtb had it sixty times a second.  The
    page decides this itself: asking the kernel costs a round trip, and the
    picture fights the hand for the length of it.
    """
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    watcher = source.split("def _install_gfn_frame_watcher")[1].split("\n    def ")[0]
    assert "function grabbed()" in watcher
    assert "_submitManipStateByScope" in watcher, "it reads the drag off the page"
    assert 'drag.kind==="translate"' in watcher
    assert 'send(held?"gfngrab":"gfnfree",' in watcher
    assert 'held?(String(play.shown||0)+","+(play.run||0)):""' in watcher, (
        "and it says which frame the picture stood on, and of which walk")
    assert "if(play.held&&!followIsOn()){" in watcher, (
        "with nothing following, the drag has the picture to itself"
    )
    assert "play.queue=[]; play.last=null;" in watcher, (
        "the queued frames belong to a structure that has just been changed"
    )


def test_the_grab_ends_the_run_and_the_release_starts_the_next_one(editor):
    """The kernel is told at the grab, not at the release.

    A GFN2 run is seconds long; every one of them would otherwise be spent
    minimising a structure the user is in the middle of changing.
    """
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    handler = source.split("def on_submit_cmd")[1].split("\n    def ")[0]
    assert "verb == 'gfngrab'" in handler and "_interrupt_gfn()" in handler
    # A release goes through _after_release, which is where the one question
    # about what a release means is asked.
    assert "verb == 'gfnfree'" in handler and "_after_release()" in handler
    release = EDITOR_SOURCE.split("def _after_release")[1].split("\n    def ")[0]
    assert "_arm_gfn_restart()" in release

    # Set, Hold and a bond edit arrive as coordinates, and count the same
    sync = source.split("def on_submit_manip_sync")[1].split("\n    def ")[0]
    assert "if drag_ended:" in sync
    assert "_interrupt_gfn()" in sync and "_arm_gfn_restart()" in sync

    optimise = source.split(
        "def on_submit_optimize(change=None, every_frame=False)"
    )[1].split("\n    def ")[0]
    assert "state.get('optimize_interrupted') is token" in optimise, (
        "an interrupted run must not write the geometry it reached"
    )
    # Through the one door every frame write goes through now: three other
    # writers kept a run number and never asked again.  The door is
    # _stream_frames, which both optimisers hand their path to.
    writer = source.split("def _stream_frames(")[1].split("\n    def ")[0]
    assert "_frame_run_is_current(run_id)" in writer, (
        "nor draw the path it had walked over the structure now on screen"
    )
    assert "_stream_frames(run_id, frames, final=final)" in optimise
# Real chemistry, and un-skipped by PR #70: it runs xtb and reads the
# result, so it belongs in slow-tests.yml rather than the fast gate.
# #70 moved it into the gate on the claim that it never consumed xtb
# OUTPUT. The measurement could not support that claim: DELFIN's resolver
# searches its own tool directory and XTBHOME BEFORE the PATH, so the
# stand-in on PATH never stood in for anything -- the test ran against a
# real xtb on the measuring machine and passed because that build
# converged. On CI (xtb 6.7.1 under delfin/qm_tools/.mamba_env) the SCF
# does not always converge, and main went red on it.
@pytest.mark.slow


@_needs_xtb


@_needs_real_xtb
def test_a_moved_atom_is_what_the_next_run_starts_from(editor, monkeypatch):
    """The whole of point five, driven the way the browser drives it.

    xtb really runs; what is recorded is the geometry each run was handed.  The
    first is the structure as loaded, the second is the one with an atom moved
    -- a run that started again from the old coordinates would be optimising
    something the user had already changed.
    """
    import time as _time

    from delfin.dashboard import tab_submit

    refs = editor
    state = refs["editor_state"]
    xyz = (
        "11\npropane\n"
        "C 1.16 0.48 -0.22\nC 0.13 -0.61 0.01\nC -1.26 -0.02 0.21\n"
        "H 2.15 0.03 -0.37\nH 0.92 1.07 -1.11\nH 1.22 1.16 0.63\n"
        "H 0.41 -1.20 0.89\nH 0.11 -1.29 -0.85\nH -1.99 -0.82 0.38\n"
        "H -1.28 0.64 1.08\nH -1.58 0.55 -0.66\n"
    )
    refs["coords_widget"].value = xyz
    state["current_xyz_for_copy"] = {"content": xyz}
    refs["submit_ff_dd"].value = "gfnff"

    handed: list[str] = []
    real = tab_submit._gfn.optimize_with_gfn
    import threading as _threading
    picked_up = _threading.Event()

    def recording(text, method, **kwargs):
        # The single cycle that reads GFN-FF's bonding is not an optimisation
        # of anything; counting it here would make the first real run look
        # like the second.
        if kwargs.get("max_steps") != 1:
            handed.append(text)
            # The first run is still going when the atom is picked up: that
            # is the situation under test. Left to the clock, a fast xtb
            # finished propane before the pick-up (the 6.7.1 release build,
            # 5/5 on the slow-tests runner image), the switch was already
            # off, and nothing was left to restart.
            if len(handed) == 1:
                picked_up.wait(10)
        return real(text, method, **kwargs)

    monkeypatch.setattr(tab_submit._gfn, "optimize_with_gfn", recording)

    refs["submit_optimize_btn"].value = True
    deadline = _time.time() + 30
    while _time.time() < deadline and not handed:
        _time.sleep(0.02)

    # an atom is picked up, and the page says so before the run can finish
    refs["submit_cmd_sync"].value = "gfngrab:1:"
    picked_up.set()
    assert state.get("optimize_run") is None, "the run was not ended"
    assert state.get("optimize_interrupted") is not None

    body = [line for line in xyz.splitlines()[2:] if line.strip()]
    parts = body[0].split()
    parts[1] = f"{float(parts[1]) + 0.7:.6f}"
    body[0] = " ".join(parts)
    moved = f"{len(body)}\nDELFIN drag-end\n" + "\n".join(body) + "\n"
    refs["submit_manip_sync"].value = moved
    refs["submit_cmd_sync"].value = "gfnfree:2:"

    deadline = _time.time() + 30
    while _time.time() < deadline and len(handed) < 2:
        _time.sleep(0.02)
    assert len(handed) >= 2, "the run never started again"

    first = float(gfn.atom_lines(handed[0])[0].split()[1])
    second = float(gfn.atom_lines(handed[1])[0].split()[1])
    assert abs(second - (first + 0.7)) < 1e-4, (
        "the second run was handed the structure from before the drag"
    )

    deadline = _time.time() + 60
    while _time.time() < deadline and refs["submit_optimize_btn"].value:
        _time.sleep(0.05)
    assert refs["submit_optimize_btn"].value is False, "the switch stayed down"
    assert state.get("optimize_run") is None


# ---------------------------------------------------------------------------
# what Hold and Set mean to xtb
# ---------------------------------------------------------------------------


def test_a_held_value_becomes_a_constraint_block_counted_from_one():
    """xtb numbers atoms from one; the editor numbers them from zero."""
    built = gfn.constraint_input([
        {"kind": "distance", "atoms": [0, 1], "value": 1.3, "mode": "pull"},
        {"kind": "angle", "atoms": [1, 0, 2], "value": 109.5, "mode": "pull"},
        {"kind": "dihedral", "atoms": [0, 1, 2, 3], "value": 180.0,
         "mode": "pull"},
    ], atoms=4)

    lines = built["text"].splitlines()
    assert lines[0] == "$constrain"
    assert lines[-1] == "$end"
    assert "  distance: 1, 2, 1.300000" in lines
    assert "  angle: 2, 1, 3, 109.500000" in lines
    assert "  dihedral: 1, 2, 3, 4, 180.000000" in lines
    assert built["held"] == 3


def test_a_pull_and_a_fix_are_two_different_force_constants():
    """Measured on a propane asked for C-C 1.700 A: 0.5 gives 1.6704, which is
    a compromise, and 20 gives 1.6992, which is the value."""
    pull = gfn.constraint_input(
        [{"kind": "distance", "atoms": [0, 1], "value": 1.7, "mode": "pull"}])
    fix = gfn.constraint_input(
        [{"kind": "distance", "atoms": [0, 1], "value": 1.7, "mode": "fix"}])

    assert pull["force"] == gfn.PULL_FORCE_CONSTANT < gfn.FIX_FORCE_CONSTANT
    assert fix["force"] == gfn.FIX_FORCE_CONSTANT
    assert f"force constant={gfn.PULL_FORCE_CONSTANT}" in pull["text"]
    assert f"force constant={gfn.FIX_FORCE_CONSTANT}" in fix["text"]


def test_one_force_constant_holds_the_whole_set_and_it_is_said():
    """A second `force constant=` line is read and ignored -- measured: a block
    asking 0.25 for a distance and 10 for an angle held both at 0.25, digit for
    digit.  So a set with anything exact in it is exact throughout, and a pull
    that has stopped negotiating has to say why."""
    both = gfn.constraint_input([
        {"kind": "distance", "atoms": [0, 1], "value": 1.7, "mode": "pull"},
        {"kind": "angle", "atoms": [0, 1, 2], "value": 100.0, "mode": "fix"},
    ], atoms=3)

    assert both["text"].count("force constant=") == 1
    assert both["force"] == gfn.FIX_FORCE_CONSTANT
    assert both["mixed"] is True
    assert "one force constant for the whole set" in gfn.held_note(both)

    alone = gfn.constraint_input(
        [{"kind": "distance", "atoms": [0, 1], "value": 1.7, "mode": "pull"}])
    assert alone["mixed"] is False


def test_a_held_value_naming_an_atom_that_is_not_there_is_dropped_and_said():
    """xtb would stop with a parse error about a line the user never typed."""
    built = gfn.constraint_input([
        {"kind": "distance", "atoms": [0, 40], "value": 1.7, "mode": "pull"},
        {"kind": "distance", "atoms": [0, 1], "value": 1.7, "mode": "pull"},
        {"kind": "angle", "atoms": [0, 1], "value": 100.0, "mode": "pull"},
    ], atoms=9)

    assert built["held"] == 1, "only the one that names atoms it has"
    assert len(built["dropped"]) == 2
    assert "dropped" in gfn.held_note(built)


def test_nothing_held_writes_no_input_file_at_all():
    assert gfn.constraint_input([])["text"] == ""
    assert gfn.constraint_input([])["force"] is None
    assert gfn.held_note(gfn.constraint_input([])) == ""


def test_holding_an_atom_where_it_is_is_not_asked_of_xtb():
    """Measured on xtb 6.7.1, and the reason the editor does not try.

    `$constrain atoms:` naming one atom changes nothing -- the geometry comes
    back identical to the free one -- and `$fix atoms:` is worse than nothing:
    three fixed carbons of a propane came back with their C-C at 1.4555 A
    instead of 1.5255 under GFN-FF, and at 0.4623 A under GFN2.
    """
    source = open(gfn.__file__, encoding="utf-8").read()
    assert "$fix" not in gfn.constraint_input(
        [{"kind": "distance", "atoms": [0, 1], "value": 1.7, "mode": "fix"}]
    )["text"]
    assert "0.4623" in source, "the measurement that decided it has to be here"
# Real chemistry, and un-skipped by PR #70: it runs xtb and reads the
# result, so it belongs in slow-tests.yml rather than the fast gate.
# #70 moved it into the gate on the claim that it never consumed xtb
# OUTPUT. The measurement could not support that claim: DELFIN's resolver
# searches its own tool directory and XTBHOME BEFORE the PATH, so the
# stand-in on PATH never stood in for anything -- the test ran against a
# real xtb on the measuring machine and passed because that build
# converged. On CI (xtb 6.7.1 under delfin/qm_tools/.mamba_env) the SCF
# does not always converge, and main went red on it.
@pytest.mark.slow


@_needs_xtb


@_needs_real_xtb
def test_a_pull_negotiates_and_a_fix_is_met():
    """The whole of point six, against the program itself."""
    propane = (
        "11\npropane\n"
        "C 1.16 0.48 -0.22\nC 0.13 -0.61 0.01\nC -1.26 -0.02 0.21\n"
        "H 2.15 0.03 -0.37\nH 0.92 1.07 -1.11\nH 1.22 1.16 0.63\n"
        "H 0.41 -1.20 0.89\nH 0.11 -1.29 -0.85\nH -1.99 -0.82 0.38\n"
        "H -1.28 0.64 1.08\nH -1.58 0.55 -0.66\n"
    )

    def carbon_carbon(xyz):
        rows = [line.split() for line in gfn.atom_lines(xyz)]
        first = [float(v) for v in rows[0][1:4]]
        second = [float(v) for v in rows[1][1:4]]
        return sum((a - b) ** 2 for a, b in zip(first, second)) ** 0.5

    free = gfn.optimize_with_gfn(propane, "gfnff")
    assert free["ok"], free["status"]
    assert abs(carbon_carbon(free["xyz"]) - 1.49) < 0.05, "free C-C is ~1.49 A"

    asked = [{"kind": "distance", "atoms": [0, 1], "value": 1.70}]
    pull = gfn.optimize_with_gfn(
        propane, "gfnff", constraints=[dict(asked[0], mode="pull")])
    fix = gfn.optimize_with_gfn(
        propane, "gfnff", constraints=[dict(asked[0], mode="fix")])

    assert pull["ok"] and fix["ok"]
    pulled, fixed = carbon_carbon(pull["xyz"]), carbon_carbon(fix["xyz"])
    assert 1.60 < pulled < 1.69, f"a pull settles short of the value: {pulled}"
    assert abs(fixed - 1.70) < 0.005, f"a fix meets it: {fixed}"
    assert "force constant" in fix["status"]


@_needs_xtb


@_needs_real_xtb
def test_what_the_editor_holds_is_what_the_optimisation_holds(editor):
    """Held on screen and given up the moment GFN is chosen is the bug this
    closes: the angle is asked for and the angle is what comes back."""
    import time as _time

    refs = editor
    state = refs["editor_state"]
    propane = (
        "11\npropane\n"
        "C 1.16 0.48 -0.22\nC 0.13 -0.61 0.01\nC -1.26 -0.02 0.21\n"
        "H 2.15 0.03 -0.37\nH 0.92 1.07 -1.11\nH 1.22 1.16 0.63\n"
        "H 0.41 -1.20 0.89\nH 0.11 -1.29 -0.85\nH -1.99 -0.82 0.38\n"
        "H -1.28 0.64 1.08\nH -1.58 0.55 -0.66\n"
    )
    refs["coords_widget"].value = propane
    state["current_xyz_for_copy"] = {"content": propane}
    refs["submit_ff_dd"].value = "gfnff"
    state["constraints"] = [
        {"kind": "angle", "atoms": [0, 1, 2], "value": 100.0, "mode": "fix"},
    ]

    refs["submit_optimize_btn"].value = True
    deadline = _time.time() + 60
    while _time.time() < deadline and refs["submit_optimize_btn"].value:
        _time.sleep(0.05)

    rows = [line.split() for line in gfn.atom_lines(refs["coords_widget"].value)]
    points = [[float(v) for v in row[1:4]] for row in rows]
    first = [points[0][n] - points[1][n] for n in range(3)]
    third = [points[2][n] - points[1][n] for n in range(3)]
    import math

    dot = sum(a * b for a, b in zip(first, third))
    norms = math.dist(points[0], points[1]) * math.dist(points[2], points[1])
    angle = math.degrees(math.acos(max(-1.0, min(1.0, dot / norms))))

    assert abs(angle - 100.0) < 1.0, f"asked for 100 deg, got {angle:.2f}"
    assert "held value" in refs["mol_status"].value, (
        "the status has to say what was held while it ran"
    )


# ---------------------------------------------------------------------------
# the molecule follows the atom being dragged
# ---------------------------------------------------------------------------


def test_the_page_hands_the_geometry_over_while_the_mouse_is_down(player_js):
    """A drag that only reports at the release cannot be followed."""
    from delfin.dashboard.molecule_viewer import submit_manip_bootstrap_js

    assert "function followIsOn()" in player_js
    assert "submit-gfn-follow" in player_js, "the switch is read off the page"
    assert 'pushXyz(scope,"drag-follow")' in player_js
    assert "var since=now-(play.pushed||0);" in player_js, (
        "the pace is the machine's, and it has to be measured to be followed"
    )
    # and the manip API has to offer that push at all
    assert "pushXyz: pushXyzToPython" in submit_manip_bootstrap_js()


def test_the_dragged_atom_belongs_to_the_cursor_not_to_the_answer(player_js):
    """The coordinates come back describing where the atom was when they were
    sent, and the cursor has moved on since.  Written back, the atom would be
    pulled to where it was a fifth of a second ago, sixty times a second."""
    from delfin.dashboard.molecule_viewer import submit_manip_bootstrap_js

    assert "function heldSerials()" in player_js
    assert "setPositions(scope,out,heldSerials())" in player_js

    editor_js = submit_manip_bootstrap_js()
    body = editor_js[editor_js.index("function setPositions("):][:1200]
    assert "keepSerials" in body
    assert "ffIndicesOf(viewer, keepSerials)" in body
    assert "ffReadPositions(viewer)" in body, (
        "the kept atoms have to come from where they are now"
    )


def test_a_truncated_trail_says_where_in_the_run_it_starts(editor):
    """The tail is sent rather than the whole path -- every write is a message.

    Counting from the front of the message would replay what has been shown and
    then stop showing anything new: the player counts frames of the run, not
    frames of the message.
    """
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    watcher = source.split("def _install_gfn_frame_watcher")[1].split("\n    def ")[0]
    assert "var from=(data&&data.from)||0;" in watcher
    assert "play.seen=from+frames.length;" in watcher

    writer = source.split("def _stream_frames(")[1].split("\n    def ")[0]
    assert "'from': first" in writer
    follow = source.split("def _gfn_follow_step")[1].split("\n    def ")[0]
    assert "'from': len(frames) - len(trail)" in follow


def test_the_follow_runs_one_process_at_a_time_and_takes_the_newest(editor):
    """A hand moves faster than xtb answers.  A queue of answers about where
    the atom used to be is worse than no answer at all."""
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    follow = source.split("def _gfn_follow_step")[1].split("\n    def ")[0]
    assert "state.get('gfn_follow_busy')" in follow
    assert "state.pop('gfn_follow_xyz', None)" in follow, "the newest wins"
    assert "relax_steps(" in follow and "_GFN_FOLLOW_CYCLES" in follow
    assert "constraints=keeping + contacts" in follow, (
        "a value held on screen is held while the molecule follows too"
    )


@_needs_xtb


@_needs_real_xtb
def test_the_rest_of_the_molecule_follows_the_atom_that_is_dragged(editor):
    """Point seven, played through the tab the way the browser plays it.

    The carbon is walked out 0.36 A in six pushes, each one carrying the
    relaxed rest from the answer before it -- which is what the page does when
    it writes every atom but the one under the cursor.
    """
    import json as _json
    import math
    import time as _time

    refs = editor
    state = refs["editor_state"]
    propane = (
        "11\npropane\n"
        "C 1.16 0.48 -0.22\nC 0.13 -0.61 0.01\nC -1.26 -0.02 0.21\n"
        "H 2.15 0.03 -0.37\nH 0.92 1.07 -1.11\nH 1.22 1.16 0.63\n"
        "H 0.41 -1.20 0.89\nH 0.11 -1.29 -0.85\nH -1.99 -0.82 0.38\n"
        "H -1.28 0.64 1.08\nH -1.58 0.55 -0.66\n"
    )

    def points(xyz):
        return [[float(v) for v in line.split()[1:4]]
                for line in gfn.atom_lines(xyz)]

    refs["coords_widget"].value = propane
    state["current_xyz_for_copy"] = {"content": propane}
    refs["submit_ff_dd"].value = "gfnff"
    refs["submit_relax_btn"].value = True
    assert refs["submit_relax_btn"].value is True, "xtb was not found"

    refs["submit_cmd_sync"].value = "gfngrab:1:"
    assert state.get("gfn_follow") is True

    current, seen = propane, 0
    for _step in range(6):
        rows = [line.split() for line in gfn.atom_lines(current)]
        rows[0][1] = f"{float(rows[0][1]) - 0.06:.6f}"     # the cursor moves
        current = (f"{len(rows)}\nDELFIN drag-follow\n"
                   + "\n".join(" ".join(r) for r in rows) + "\n")
        refs["submit_manip_sync"].value = current
        deadline = _time.time() + 20
        while _time.time() < deadline:
            data = _json.loads(refs["submit_gfn_frame"].value or "{}")
            if len(data.get("frames") or []) > seen:
                seen = len(data["frames"])
                break
            _time.sleep(0.01)
        else:
            raise AssertionError("no answer came back for a push")
        # the page keeps the dragged atom and writes the rest
        flat = _json.loads(refs["submit_gfn_frame"].value)["frames"][-1]
        rows = [line.split() for line in gfn.atom_lines(current)]
        for i in range(1, len(rows)):
            rows[i][1:4] = [f"{flat[3 * i + n]:.6f}" for n in range(3)]
        current = (f"{len(rows)}\nDELFIN drag-follow\n"
                   + "\n".join(" ".join(r) for r in rows) + "\n")

    refs["submit_cmd_sync"].value = "gfnfree:2:"
    assert state.get("gfn_follow") is False

    began, ended = points(propane), points(current)
    assert abs(ended[0][0] - (began[0][0] - 0.36)) < 1e-4, (
        "the dragged atom did not stay where the cursor put it"
    )
    assert math.dist(began[1], ended[1]) > 0.05, "the neighbour did not follow"
    assert math.dist(began[2], ended[2]) > 0.05, "nor did the far carbon"
    stretched = math.dist(ended[0], ended[1])
    assert stretched < math.dist(began[0], began[1]) + 0.36, (
        "the rest of the molecule did not close any of the gap"
    )


# ---------------------------------------------------------------------------
# xtb that is not there yet
# ---------------------------------------------------------------------------


def test_the_installer_is_delfins_own_and_is_asked_for_xtb_alone():
    """Naming the tool keeps it to that one: with no arguments the script
    fetches crest, dftb+ and the stda bundle behind it as well."""
    script = gfn.install_script()
    assert script is not None and script.name == "install_qm_tools.sh"

    command = gfn.install_command()
    # It names the directory the resolver reads on the way, or it would
    # install beside its own file -- inside the package -- while the Settings
    # tab filled the user's copy, and only one of the two was searched.
    assert command[-1] == "xtb"
    assert "bash" in command and command[-2].endswith("install_qm_tools.sh")
    if command[0] == "env":
        assert any(part.startswith("DELFIN_QM_TOOLS_ROOT=") for part in command)
    assert str(script) in command


def test_the_offer_appears_only_when_it_is_needed(editor, monkeypatch):
    from delfin.dashboard import tab_submit

    monkeypatch.setattr(tab_submit._gfn, "find_binary", lambda _m=None: None)
    monkeypatch.setattr(tab_submit._gfn, "find_xtb", lambda: None)
    monkeypatch.setattr(tab_submit._gfn, "xtb_available", lambda: False)

    assert editor["submit_xtb_install_btn"].layout.display == "none"

    editor["submit_ff_dd"].value = "gfnff"
    assert editor["submit_xtb_install_btn"].layout.display == ""
    assert "was not found" in editor["mol_status"].value

    editor["submit_ff_dd"].value = "uff"
    assert editor["submit_xtb_install_btn"].layout.display == "none", (
        "nothing to install for a field that runs in the browser"
    )


def test_the_offer_stays_away_when_xtb_is_already_there(editor, monkeypatch):
    from delfin.dashboard import tab_submit

    monkeypatch.setattr(tab_submit._gfn, "find_binary", lambda _m=None: "/x/xtb")

    editor["submit_ff_dd"].value = "gfn2"

    assert editor["submit_xtb_install_btn"].layout.display == "none"


def test_the_first_press_says_what_the_second_one_would_do(editor, monkeypatch):
    """A few hundred megabytes through conda is not a thing to start on one
    click, and on a cluster the right answer is often the module instead."""
    from delfin.dashboard import tab_submit

    monkeypatch.setattr(tab_submit._gfn, "find_binary", lambda _m=None: None)
    monkeypatch.setattr(tab_submit._gfn, "find_xtb", lambda: None)
    monkeypatch.setattr(tab_submit._gfn, "xtb_available", lambda: False)
    ran: list = []
    monkeypatch.setattr(tab_submit._gfn, "install_xtb",
                        lambda **kwargs: ran.append(kwargs) or {"ok": True})

    editor["submit_ff_dd"].value = "gfnff"
    editor["submit_xtb_install_btn"].click()

    assert ran == [], "the first press must not install anything"
    assert editor["submit_xtb_install_btn"].layout.display == "none"
    assert editor["submit_xtb_confirm_btn"].layout.display == ""
    assert editor["submit_xtb_cancel_btn"].layout.display == ""
    said = editor["mol_status"].value
    assert "install_qm_tools.sh xtb" in said, "the command has to be on screen"
    assert "megabytes" in said and "module load xtb" in said

    editor["submit_xtb_cancel_btn"].click()
    assert ran == []
    assert editor["submit_xtb_install_btn"].layout.display == ""
    assert editor["submit_xtb_confirm_btn"].layout.display == "none"


def test_the_second_press_runs_it_and_says_where_xtb_ended_up(editor, monkeypatch):
    import time as _time

    from delfin.dashboard import tab_submit

    monkeypatch.setattr(tab_submit._gfn, "find_binary", lambda _m=None: None)
    monkeypatch.setattr(tab_submit._gfn, "find_xtb", lambda: None)
    monkeypatch.setattr(tab_submit._gfn, "xtb_available", lambda: False)

    def fake_install(on_line=None, **_kwargs):
        if on_line:
            on_line("[qm_tools] link xtb")
        return {"ok": True, "binary": "/somewhere/bin/xtb", "lines": [],
                "status": "xtb installed at /somewhere/bin/xtb in 0.4 min."}

    monkeypatch.setattr(tab_submit._gfn, "install_xtb", fake_install)

    editor["submit_ff_dd"].value = "gfnff"
    editor["submit_xtb_install_btn"].click()
    editor["submit_xtb_confirm_btn"].click()

    deadline = _time.time() + 10
    while (_time.time() < deadline
           and "/somewhere/bin/xtb" not in editor["mol_status"].value):
        _time.sleep(0.02)

    assert editor["editor_state"].get("xtb_installing") is False
    assert "/somewhere/bin/xtb" in editor["mol_status"].value
    assert editor["mol_status"].value.count("Installing xtb...") == 0, (
        "the spinner has to go when the install is over"
    )


def test_an_install_that_produced_no_xtb_is_a_failure_not_a_shrug(monkeypatch):
    """Reporting success without a binary sends the user back to a button that
    already said it worked."""
    class _Fake:
        returncode = 0
        stdout = iter(["[qm_tools] ERROR: micromamba/conda not found\n"])

        def wait(self, timeout=None):
            return 0

    monkeypatch.setattr(gfn.subprocess, "Popen", lambda *a, **k: _Fake())
    monkeypatch.setattr(gfn, "find_xtb", lambda: None)

    outcome = gfn.install_xtb()

    assert outcome["ok"] is False
    assert "micromamba/conda not found" in outcome["status"]


# Slow, and only now a cost to the gate: supplying xtb moved this
# test from "skipped" to "executed", and 19s of the ~79s this
# change adds is this one test. CI's tests job went from ~20 min
# past its 35-minute limit and was killed. The heavy half of the
# suite already has a home with 90 minutes (slow-tests.yml); this
# goes there and the cheap ~70 stay in the gate.
@pytest.mark.slow
@_needs_xtb


def test_the_installer_runs_and_ends_with_an_xtb_the_dashboard_can_find(monkeypatch, tmp_path):
    """Run for real.  With an xtb already on the machine the script links that
    one instead of downloading -- which is the path a user whose cluster
    provides xtb takes, and the one that has to work without the network.

    Into a tool directory of its own. Run against the real one it re-linked the
    xtb of whoever ran the suite, in their ~/.delfin, every time.
    """
    monkeypatch.setenv("DELFIN_QM_TOOLS_ROOT", str(tmp_path / "qm_tools"))
    monkeypatch.setenv("DELFIN_QM_ROOT", str(tmp_path / "qm_tools"))
    outcome = gfn.install_xtb(timeout=900)

    assert outcome["ok"] is True, outcome["status"]
    assert outcome["binary"] and pathlib.Path(outcome["binary"]).is_file()
    assert gfn.find_xtb() == outcome["binary"]


# ---------------------------------------------------------------------------
# the method that is chosen is the method that acts
# ---------------------------------------------------------------------------


def test_nothing_of_the_browsers_field_may_run_under_gfn(editor):
    """A dozen handlers install UFF parameters -- Hold, a polyhedron, a
    hybridisation, a bond edit.  Any one of them put a UFF relaxation under a
    molecule whose method box said GFN: it settled on release, and the geometry
    that reached the coordinate box was UFF's."""
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    enable = source.split("def _enable_live_forcefield")[1].split("\n    def ")[0]
    head = enable.split("\"\"\"", 2)[2]
    assert "if _server_method():" in head
    assert head.index("_stop_browser_field()") < head.index("xyz =")

    toggle = source.split("def on_submit_relax_toggle")[1].split("\n    def ")[0]
    gfn_branch = toggle.split("if _server_method():")[1]
    assert "_stop_browser_field()" in gfn_branch, (
        "a field left running from a UFF session goes on relaxing"
    )

    changed = source.split("def on_submit_ff_changed")[1].split("\n    def ")[0]
    assert "_stop_browser_field()" in changed


def test_the_follow_uses_the_method_that_is_on_screen(editor):
    """GFN-FF whatever the box said is a picture of a calculation nobody asked
    for -- and, from the outside, indistinguishable from the right one."""
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    began = source.split("def _begin_gfn_follow")[1].split("\n    def ")[0]
    assert "state['gfn_follow_method'] = str(submit_ff_dd.value)" in began

    follow = source.split("def _gfn_follow_step")[1].split("\n    def ")[0]
    assert "method=method" in follow, "the chosen method has to reach xtb"
    assert "'gfnff'" not in follow, "no method may be baked in here"
    assert "{label} follows the drag" in follow, (
        "and the status has to name the one that ran"
    )


def test_relax_steps_runs_the_method_it_is_given():
    """It was GFN-FF only, which is what let the wrong one run quietly."""
    import inspect

    signature = inspect.signature(gfn.relax_steps)
    assert "method" in signature.parameters
    assert signature.parameters["method"].default == "gfnff"

    source = inspect.getsource(gfn.relax_steps)
    assert "optimize_with_gfn(\n        xyz_text, method," in source


def test_dynamik_opt_goes_away_when_there_is_no_xtb_behind_it(editor, monkeypatch):
    """A switch that cannot do anything is worse than one that is not there:
    it is pressed, nothing happens, and nothing says why."""
    from delfin.dashboard import tab_submit

    monkeypatch.setattr(tab_submit._gfn, "find_binary", lambda _m=None: None)

    editor["submit_ff_dd"].value = "gfnff"
    assert editor["submit_relax_btn"].layout.display == "none"
    assert editor["submit_relax_btn"].value is False

    monkeypatch.setattr(tab_submit._gfn, "find_binary", lambda _m=None: "/x/xtb")
    editor["submit_ff_dd"].value = "gfn2"
    assert editor["submit_relax_btn"].layout.display == ""


def test_switching_methods_back_and_forth_re_arms_the_right_engine(editor):
    """Switching is something a user does constantly. It must not cost a press
    each time, nor leave the previous engine running under the new choice."""
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    changed = source.split("def on_submit_ff_changed")[1].split("\n    def ")[0]
    assert "submit_relax_btn.value = False" not in changed.split(
        "usable = not gfn")[0], "the switch keeps its position"
    assert "elif submit_relax_btn.value:" in changed
    assert "startAutoOptimize" in changed, "going back to UFF has to re-arm it"


def test_settle_under_gfn_is_the_chosen_method_tidying_up(editor):
    """Settle means: what reaches the coordinate box has relaxed around where
    the atom was put, not wherever the cursor stopped."""
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    settle = source.split("def _gfn_settle_now")[1].split("\n    def ")[0]
    assert "method = str(submit_ff_dd.value)" in settle
    assert "max_steps=None" in settle, (
        "it is the ordinary optimisation, run on the frame that is on screen"
    )
    assert "on_frames=_push" in settle
    assert "_write_coords(" in settle, "the result has to land"

    # Not a release any more -- under a server method Settle is gone, and
    # going to a minimum when an atom is let go is Auto's, with one switch on
    # screen saying so.  What still reaches this machinery is a value the user
    # has just set or held: the structure has to arrange itself around it, and
    # that is asked for by the hand rather than by a switch.
    takeup = EDITOR_SOURCE.split("def _arm_gfn_takeup")[1].split("\n    def ")[0]
    assert "_arm_gfn_settle(forced=True)" in takeup

    # And the browser is told, before anything returns, that it is not the one
    # settling.  Leaving early instead -- on the grounds that a server method
    # has no browser field to settle with -- left the page settling on release
    # with a field installed under whatever method had been chosen before, so
    # a structure went on relaxing with every switch on screen switched off.
    toggle = source.split("def on_submit_settle_toggle")[1].split("\n    def ")[0]
    assert (toggle.index("setSettleOnRelease")
            < toggle.index("if _server_method():")), (
        "the browser hears about it before the server branch bows out"
    )
    assert "settling = active and not _server_method()" in toggle


@_needs_xtb


@_needs_real_xtb
def test_letting_go_goes_to_a_minimum_with_the_method_that_is_chosen(editor):
    """Driven the way the page drives it: a release with Auto and Dynamik Opt
    on, which is the one thing on a server method that acts on a release."""
    import time as _time

    refs = editor
    state = refs["editor_state"]
    strained = (
        "9\npropane, one carbon pulled out\n"
        "C -1.66 0.00 0.00\nC 0.00 0.86 0.00\nC 1.26 0.00 0.00\n"
        "H -2.15 0.63 0.00\nH -1.30 -0.64 0.88\nH 0.00 1.50 0.89\n"
        "H 0.00 1.50 -0.89\nH 2.15 0.63 0.00\nH 1.30 -0.64 0.88\n"
    )
    refs["coords_widget"].value = strained
    state["current_xyz_for_copy"] = {"content": strained}
    refs["submit_ff_dd"].value = "gfnff"
    # Auto and Dynamik Opt, not Settle: under a server method Settle is gone,
    # because what it ran there was the whole minimisation rather than a
    # tidy-up, and that is what these two already say they do.
    refs["submit_relax_btn"].value = True
    refs["submit_auto_btn"].value = True

    refs["submit_cmd_sync"].value = "gfnfree:1:"

    deadline = _time.time() + 60
    while (_time.time() < deadline
           and "Optimised in DELFIN viewer" not in refs["coords_widget"].value):
        _time.sleep(0.05)

    assert "Optimised in DELFIN viewer" in refs["coords_widget"].value, (
        refs["mol_status"].value
    )
    rows = [line.split() for line in gfn.atom_lines(refs["coords_widget"].value)]
    first = [float(v) for v in rows[0][1:4]]
    second = [float(v) for v in rows[1][1:4]]
    length = sum((a - b) ** 2 for a, b in zip(first, second)) ** 0.5
    assert length < 1.75, f"the stretched C-C was not tidied up: {length:.3f}"


# ---------------------------------------------------------------------------
# the atom under the cursor stays under the cursor
# ---------------------------------------------------------------------------


def test_the_held_atoms_are_put_back_where_they_were_sent():
    """xtb pulls a dragged atom most of the way home in five cycles -- 244 mA
    of a 250 mA drag -- and the answer outlives the drag.  Applied after the
    release, when nothing is being held any more, it took the atom with it."""
    sent = ("3\nsent\nC 5.000000 0.0 0.0\nH 1.0 0.0 0.0\nH 0.0 1.0 0.0\n")
    answered = ("3\nanswered\nC 1.100000 0.2 0.1\nH 1.4 0.1 0.0\n"
                "H 0.1 1.3 0.0\n")

    kept = gfn.hold_atoms_at(answered, sent, [0])

    rows = [line.split() for line in gfn.atom_lines(kept)]
    assert rows[0][1:4] == ["5.000000", "0.0", "0.0"], "the held atom moved"
    assert rows[1][1:4] == ["1.4", "0.1", "0.0"], "the rest must keep the answer"

    both = gfn.hold_atoms_at(answered, sent, [0, 2])
    rows = [line.split() for line in gfn.atom_lines(both)]
    assert rows[0][1] == "5.000000" and rows[2][1:4] == ["0.0", "1.0", "0.0"], (
        "a selection of several atoms is dragged as one, and held as one"
    )

    assert gfn.hold_atoms_at(answered, sent, []) == answered
    # a structure that changed size under it is left alone rather than mangled
    assert gfn.hold_atoms_at(answered, "2\nx\nH 0 0 0\nH 1 0 0\n", [0]) == answered


def test_the_page_names_the_atoms_the_hand_is_on(player_js):
    """Python cannot know which atoms are being dragged; the page can."""
    from delfin.dashboard.molecule_viewer import submit_manip_bootstrap_js

    push = submit_manip_bootstrap_js().split("function pushXyzToPython(")[1][:1400]
    assert "held=" in push and "ffIndicesOf(viewer, targets)" in push

    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    sync = source.split("def on_submit_manip_sync")[1].split("\n    def ")[0]
    assert "word.startswith('held=')" in sync
    assert "_gfn_follow_step(new_xyz, holding)" in sync

    follow = source.split("def _gfn_follow_step")[1].split("\n    def ")[0]
    assert "_gfn.hold_atoms_at(" in follow


def test_the_follow_is_paced_by_the_machine_not_by_a_clock(player_js):
    """A fixed fifth of a second threw nine tenths of GFN-FF away: it answers
    a small molecule in under twenty milliseconds.  Measured in a real engine,
    one second of dragging went from 5 answers to 16."""
    assert "answered=play.seen>(play.pushedAt||0)" in player_js
    assert "if(since>500||(answered&&since>floor)){" in player_js, (
        "as soon as the last answer landed, with a floor and a ceiling"
    )
    assert "var floor=Math.max(16,Math.min(120,(play.gap||60)/2));" in player_js, (
        "and the floor is the machine's own answer time, not a constant"
    )
    # and drawn over exactly as long as one answer takes to arrive -- but only
    # while that is the slower of the two paces, so a burst somebody has asked
    # to watch slowly is still walked at the speed they asked for
    assert "if(play.follow&&play.gap&&n<=12){" in player_js
    assert "return asked?Math.max(asked,play.gap):play.gap;" in player_js, (
        "the slower of the arrival rate and the slider, not a queue count"
    )
    assert "var many=Math.max(1,frames.length-start);" in player_js, (
        "and the interval belongs to one answer, not to the message that "
        "carried three of them"
    )
    assert "play.gap=play.gap?(play.gap*0.6+measured*0.4):measured;" in player_js, (
        "averaged, or the drawing speed jumps about as much as the arrivals do"
    )


@_needs_xtb


@_needs_real_xtb
def test_a_dragged_atom_comes_back_exactly_where_it_was_put(editor):
    """The whole of the spring-back, driven the way the page drives it.

    This is the *rigid* hand -- Pull at zero -- which is what the editor did
    everywhere before the hand became a force, and what it still does when the
    user asks for exact placement.  What the pull does instead is the test
    below.
    """
    import json as _json
    import time as _time

    refs = editor
    state = refs["editor_state"]
    propane = (
        "11\npropane\n"
        "C 1.16 0.48 -0.22\nC 0.13 -0.61 0.01\nC -1.26 -0.02 0.21\n"
        "H 2.15 0.03 -0.37\nH 0.92 1.07 -1.11\nH 1.22 1.16 0.63\n"
        "H 0.41 -1.20 0.89\nH 0.11 -1.29 -0.85\nH -1.99 -0.82 0.38\n"
        "H -1.28 0.64 1.08\nH -1.58 0.55 -0.66\n"
    )
    refs["coords_widget"].value = propane
    state["current_xyz_for_copy"] = {"content": propane}
    refs["submit_ff_dd"].value = "gfnff"
    refs["submit_pull_slider"].value = 0.0        # the rigid hand
    refs["submit_relax_btn"].value = True
    refs["submit_cmd_sync"].value = "gfngrab:1:"

    rows = [line.split() for line in gfn.atom_lines(propane)]
    rows[0][1] = f"{float(rows[0][1]) - 0.30:.6f}"
    pushed = ("9\nDELFIN drag-follow held=0\n"
              + "\n".join(" ".join(r) for r in rows) + "\n")
    refs["submit_manip_sync"].value = pushed

    deadline = _time.time() + 30
    while _time.time() < deadline and not (
            _json.loads(refs["submit_gfn_frame"].value or "{}").get("frames")):
        _time.sleep(0.01)
    frames = _json.loads(refs["submit_gfn_frame"].value)["frames"]
    assert frames, refs["mol_status"].value

    answered = frames[-1]
    assert abs(answered[0] - float(rows[0][1])) < 1e-6, (
        f"the held atom came back at {answered[0]:.4f}, not "
        f"{float(rows[0][1]):.4f} -- that is the spring back"
    )
    moved = max(
        abs(answered[3 * i + n] - float(rows[i][1 + n]))
        for i in range(1, 9) for n in range(3)
    )
    assert moved > 0.005, "and everything else has to have followed"


@_needs_xtb
@_needs_real_xtb
def test_a_pulled_atom_gets_as_far_as_the_force_allows(editor):
    """The same drag twice, with two strengths of hand.

    A carbon of a propane is asked half an angstrom straight out along its
    own C-C, and what answers is not the bond.

    A drag is driven through the torsion that swings the grabbed atom, not
    through the bond it hangs on -- a bond is the one coordinate that must not
    give.  A torsion is soft, so both hands turn it as far as the reach allows
    and land in the same place: measured under GFN-FF, one follow step from
    1.1600 with the wish at 1.6600, a tenth of a bond reaches 1.2056 and three
    whole ones 1.2065.

    Which is the point rather than a shortcoming.  Where the coordinate is
    soft enough to be turned, every reasonable setting turns it; what the
    strength decides is what happens where it is *not* -- whether a bond
    gives, which test_a_force_below_the_bond_settles_and_one_above_it_breaks
    measures.

    Nothing refuses the drag.  Nothing has to: the force is applied, the
    chemistry answers it, and how far the atom gets *is* the answer.  Which
    the rigid hand could never give, because there the atom went wherever the
    cursor went and the calculation was told to agree.
    """
    import json as _json
    import time as _time

    refs = editor
    state = refs["editor_state"]
    propane = (
        "11\npropane\n"
        "C 1.16 0.48 -0.22\nC 0.13 -0.61 0.01\nC -1.26 -0.02 0.21\n"
        "H 2.15 0.03 -0.37\nH 0.92 1.07 -1.11\nH 1.22 1.16 0.63\n"
        "H 0.41 -1.20 0.89\nH 0.11 -1.29 -0.85\nH -1.99 -0.82 0.38\n"
        "H -1.28 0.64 1.08\nH -1.58 0.55 -0.66\n"
    )
    refs["coords_widget"].value = propane
    state["current_xyz_for_copy"] = {"content": propane}
    refs["submit_ff_dd"].value = "gfnff"
    refs["submit_relax_btn"].value = True

    rows = [line.split() for line in gfn.atom_lines(propane)]
    was = float(rows[0][1])
    rows[0][1] = f"{was + 0.50:.6f}"
    wished = float(rows[0][1])
    pushed = ("11\nDELFIN drag-follow held=0\n"
              + "\n".join(" ".join(r) for r in rows) + "\n")

    def follow(share):
        for key in ("thermal_was", "thermal_holding", "thermal_turn",
                    "gfn_follow_frames"):
            state.pop(key, None)
        refs["submit_gfn_frame"].value = ""
        refs["submit_pull_slider"].value = share
        refs["submit_cmd_sync"].value = f"gfngrab:{int(share * 100) + 1}:"
        refs["submit_manip_sync"].value = ""
        refs["submit_manip_sync"].value = pushed
        deadline = _time.time() + 60
        while _time.time() < deadline and not (
                _json.loads(refs["submit_gfn_frame"].value or "{}")
                .get("frames")):
            _time.sleep(0.01)
        frames = _json.loads(refs["submit_gfn_frame"].value or "{}").get("frames")
        assert frames, refs["mol_status"].value
        return frames[-1][0]

    gentle = follow(0.1)
    hard = follow(3.0)
    # Both moved it, and neither arrives: the rigid hand -- the test above --
    # puts it at the wish to the digit, and this is a rotation, not a
    # placement.
    assert gentle - was > 0.02, (was, gentle)
    assert wished - gentle > 0.35, (gentle, wished)
    assert wished - hard > 0.35, (hard, wished)
    # And they land in the same place, because a torsion is soft and both
    # hands are steeper than it.
    assert abs(hard - gentle) < 0.05, (gentle, hard)


# Slow, and only now a cost to the gate: supplying xtb moved this
# test from "skipped" to "executed", and 60s of the ~79s this
# change adds is this one test. CI's tests job went from ~20 min
# past its 35-minute limit and was killed. The heavy half of the
# suite already has a home with 90 minutes (slow-tests.yml); this
# goes there and the cheap ~70 stay in the gate.
@pytest.mark.slow
@_needs_xtb


@_needs_real_xtb
def test_holding_a_value_moves_the_structure_to_it_there_and_then(editor):
    """Point of the whole thing, driven the way the buttons drive it: Hold is
    pressed, Optimise is not, and the angle is what it was asked to be."""
    import math
    import time as _time

    refs = editor
    state = refs["editor_state"]
    propane = (
        "11\npropane\n"
        "C 1.16 0.48 -0.22\nC 0.13 -0.61 0.01\nC -1.26 -0.02 0.21\n"
        "H 2.15 0.03 -0.37\nH 0.92 1.07 -1.11\nH 1.22 1.16 0.63\n"
        "H 0.41 -1.20 0.89\nH 0.11 -1.29 -0.85\nH -1.99 -0.82 0.38\n"
        "H -1.28 0.64 1.08\nH -1.58 0.55 -0.66\n"
    )

    def carbon_angle(xyz):
        points = [[float(v) for v in line.split()[1:4]]
                  for line in gfn.atom_lines(xyz)]
        first = [points[0][n] - points[1][n] for n in range(3)]
        third = [points[2][n] - points[1][n] for n in range(3)]
        dot = sum(a * b for a, b in zip(first, third))
        norms = (math.dist(points[0], points[1])
                 * math.dist(points[2], points[1]))
        return math.degrees(math.acos(max(-1.0, min(1.0, dot / norms))))

    refs["coords_widget"].value = propane
    state["current_xyz_for_copy"] = {"content": propane}
    refs["submit_ff_dd"].value = "gfnff"
    refs["submit_relax_btn"].value = True
    deadline = _time.time() + 60
    while _time.time() < deadline and "converged after" not in refs["mol_status"].value:
        _time.sleep(0.05)

    state["picked"] = [0, 1, 2]
    refs["submit_internal_value"].value = 95.0
    refs["submit_hold_mode"].value = "fix"
    refs["submit_hold_btn"].click()

    deadline = _time.time() + 60
    while _time.time() < deadline and "converged after" not in refs["mol_status"].value:
        _time.sleep(0.05)

    held = carbon_angle(refs["coords_widget"].value)
    assert abs(held - 95.0) < 1.5, (
        f"asked for 95 deg and got {held:.2f} without pressing Optimise"
    )
    refs["submit_relax_btn"].value = False


# ---------------------------------------------------------------------------
# a relaxation that will not end, and a spin that cannot exist
# ---------------------------------------------------------------------------


def test_a_multiplicity_the_electrons_cannot_make_is_refused():
    """xtb does not refuse it.  Water asked for a doublet came back with the
    singlet's energy to the last digit -- -5.070543980552 either way -- and a
    confidently mislabelled answer is the one failure this module exists to
    prevent."""
    refused = gfn.optimize_with_gfn(_WATER, "gfn2", charge=0, uhf=1)

    assert refused["ok"] is False
    assert "even number of electrons" in refused["status"]
    assert "cannot make M = 2" in refused["status"]
    assert refused["xyz"] == _WATER

    # and the ones it can make are not refused
    for uhf in (0, 2):
        assert "cannot make" not in gfn.optimize_with_gfn(
            _WATER, "gfn2", charge=0, uhf=uhf)["status"]
    # an odd electron count is the other way round
    assert gfn.optimize_with_gfn(_WATER, "gfn2", charge=1, uhf=0)["ok"] is False


def test_how_far_the_structure_moved_is_asked_of_the_coordinates():
    """Whether a relaxation is still getting anywhere is a different question
    from whether xtb calls it converged."""
    before = "2\nx\nH 0.0 0.0 0.0\nH 1.0 0.0 0.0\n"
    after = "2\nx\nH 0.0 0.0 0.0\nH 1.1 0.0 0.0\n"

    assert abs(gfn.largest_shift(before, after) - 0.1) < 1e-9
    assert gfn.largest_shift(before, before) == 0.0
    assert gfn.largest_shift(before, "3\nx\nH 0 0 0\nH 1 0 0\nH 2 0 0\n") == 0.0


def test_the_relaxation_ends_three_ways_and_says_which(editor):
    """Converged, standing still, or out of rounds.  A structure that has
    stopped improving and one that is finished look identical, and only one of
    them is worth pressing Optimise on."""
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    settle = source.split("def _gfn_settle_now")[1].split("\n    def ")[0]
    assert "rounds < _GFN_SETTLE_ROUNDS" in settle
    assert "moved > _GFN_SETTLE_STILL" in settle
    assert "stopped without converging" in settle
    assert "Held values that cannot all be met at once" in settle


def test_the_whole_relaxation_is_one_run_not_one_per_round(editor):
    """A new run number resets the player: it drops what it had not drawn and
    applies the next frame outright instead of moving to it.  With a round
    every few tenths of a second that is a twitch per round."""
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    settle = source.split("def _gfn_settle_now")[1].split("\n    def ")[0]
    assert "if rounds == 1:" in settle, "only the first round takes a number"
    assert "state['gfn_settle_offset'] = 0" in settle
    assert "offset + len(walked) - len(trail)" in settle, (
        "and the frames of later rounds carry on from where the last stopped"
    )


def test_the_live_relaxation_asks_the_same_spin_optimise_did(editor):
    """Optimise scanning multiplicities while the live relaxation ran the box's
    fixed one is two answers about two different molecules -- and pressing
    Optimise afterwards then moves the structure again, for no visible reason.
    """
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    picked = source.split("def _gfn_uhf_now")[1].split("\n    def ")[0]
    assert "submit_gfn_autospin.value" in picked
    assert "state.get('gfn_scanned_uhf')" in picked

    handler = source.split(
        "def on_submit_optimize(change=None, every_frame=False)"
    )[1].split("\n    def ")[0]
    assert "state['gfn_scanned_uhf'] = int(outcome['uhf'])" in handler

    for name in ("_gfn_follow_step", "_gfn_settle_now"):
        body = source.split(f"def {name}")[1].split("\n    def ")[0]
        assert "uhf = _gfn_uhf_now()" in body, name


def test_the_status_counts_the_atoms_the_hand_is_on(editor):
    """Grabbing an atom that is part of a selection drags the whole selection,
    so one left over from earlier makes every drag move everything -- which
    reads as the molecule fighting itself and is otherwise invisible."""
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    follow = source.split("def _gfn_follow_step")[1].split("\n    def ")[0]
    assert ", {len(holding)} atoms" in follow


def test_a_run_that_ends_lands_the_picture_on_its_last_frame(player_js):
    """Otherwise the viewer keeps whatever it had drawn while the kernel keeps
    the geometry it computed, and the two drift apart.

    Driven in a real JS engine: a relaxation walking an atom from 0 to 29 was
    at 11.9 when the next drag started a new run, and the viewer stayed there.
    The next drag then hands over a structure that is behind, and the
    relaxation nobody saw is walked again -- which is every earlier drag being
    made a second time.
    """
    assert "show(play.last,play.queue[play.queue.length-1],1);" in player_js
    landing = player_js.split("if(run!==play.run){")[1].split("play.run=run;")[0]
    # Unless the run was abandoned -- then its queue is exactly what must
    # not be drawn, because the kernel threw those frames away when the
    # user changed the structure under them, and landing on the newest of
    # them put the viewer on a geometry nobody has any more.
    assert "if(play.queue.length&&!data.abandoned){" in landing, (
        "the frames of the ending run have to be landed before they are dropped"
    )


def test_a_burst_is_not_played_at_the_pace_of_a_followed_hand(player_js):
    """A follow arrives one answer at a time and is drawn over the gap between
    them; a relaxation arrives in bursts, and those keep the backlog rules.

    What keeps them apart is which of the two paces is the slower one: a
    burst offers frames faster than the slider asks for them, so the slider
    wins and the backlog rules behind it are reached in the usual way.  The
    queue count that is still there is a bound rather than the distinction --
    it stands well above the two or three answers a real message carries, so
    that a settle is not handed back and forth between the two rules once a
    message, which is what a bound of three did.
    """
    step = player_js.split("function stepMs(){")[1].split("\n  }")[0]
    assert "if(n>60) return 8;" in step
    assert "if(n>25) return 20;" in step
    assert "if(n>10) return 35;" in step
    assert "play.follow&&play.gap&&n<=12" in step
    assert "Math.max(asked,play.gap)" in step


#: How often the watching loop reads the log -- taken from the code, not
#: copied. The copy said 0.2 s (five times a second) after the loop had
#: been made to read every 0.05 s, so a 0.1 s run that rightly handed its
#: path over twice was reported as a defect -- once the test first ran
#: against a real xtb (slow-tests, 2026-10-09).
_READ_INTERVAL_S = gfn.FRAME_READ_INTERVAL
# Real chemistry, and un-skipped by PR #70: it runs xtb and reads the
# result, so it belongs in slow-tests.yml rather than the fast gate.
# #70 moved it into the gate on the claim that it never consumed xtb
# OUTPUT. The measurement could not support that claim: DELFIN's resolver
# searches its own tool directory and XTBHOME BEFORE the PATH, so the
# stand-in on PATH never stood in for anything -- the test ran against a
# real xtb on the measuring machine and passed because that build
# converged. On CI (xtb 6.7.1 under delfin/qm_tools/.mamba_env) the SCF
# does not always converge, and main went red on it.
@pytest.mark.slow


@_needs_xtb


@_needs_real_xtb
def test_a_run_shorter_than_the_reading_interval_still_hands_its_path_over():
    """The watching loop reads the log five times a second at most.

    A settle of a small molecule is twenty milliseconds, so it handed over
    nothing at all: the picture never saw the relaxation it is a picture of,
    kept the geometry the drag had left, and gave that one to the next drag --
    which walked the whole path again, in front of the user, as though every
    earlier drag were being redone.
    """
    import time as _time

    strained = (
        "9\npropane, strained\n"
        "C -1.26 0.00 0.30\nC 0.00 1.16 0.00\nC 1.26 0.00 0.00\n"
        "H -2.15 0.63 0.00\nH -1.30 -0.64 0.88\nH 0.00 1.50 0.89\n"
        "H 0.00 1.50 -0.89\nH 2.15 0.63 0.00\nH 1.30 -0.64 0.88\n"
    )
    handed: list = []
    began = _time.perf_counter()
    result = gfn.optimize_with_gfn(
        strained, "gfnff", max_steps=40, timeout=60,
        should_stop=lambda: False, on_frames=handed.append,
    )
    spent = _time.perf_counter() - began

    assert result["ok"] is True, result["status"]

    # The behaviour is checked whatever the clock did. `spent` describes
    # the MACHINE, not the code: this assertion used to read
    # `spent < 0.2` and it turned a slow runner into a defect report --
    # CI measured 0.323 s on 2026-10-06, the first run this test ever had
    # there, and failed on the wall clock while the property it exists to
    # protect held perfectly.
    #
    # What must hold on every machine: the path is handed over, and what
    # is handed over is the WHOLE path. That is the bug this test was
    # written for -- a settle faster than the reading interval handed over
    # nothing, so the picture kept the geometry the drag had left.
    assert handed, "the run handed over nothing at all"
    assert len(handed[-1]) == len(result["frames"]), (
        f"what was handed over is not the whole path "
        f"({len(handed[-1])} of {len(result['frames'])} frames; "
        f"the run took {spent:.3f} s and the reading interval is "
        f"{_READ_INTERVAL_S} s)"
    )

    # And on a machine fast enough to produce the original scenario, the
    # stronger statement: the whole path arrived in ONE hand-over, because
    # the loop never got a chance to read the log while it ran. Reported
    # as a note rather than a failure when the machine was too slow for
    # the scenario -- it is the scenario that is absent then, not the
    # property that is broken.
    if spent < _READ_INTERVAL_S:
        assert len(handed) == 1, (
            f"a run shorter than the {_READ_INTERVAL_S}s interval should "
            f"hand over once, not {len(handed)} times")


def test_the_path_is_handed_over_once_at_the_end_whatever_the_clock_did():
    source = open(gfn.__file__, encoding="utf-8").read()
    runner = source.split("def optimize_with_gfn")[1].split("\ndef ")[0]
    assert "if on_frames is not None and len(frames) > sent:" in runner
    assert runner.index("sent = 0") < runner.index("while running.poll()")


def test_letting_go_does_not_walk_the_atom_back_through_the_drag(player_js):
    """The queued follow answers describe the drag: each carries the dragged
    atom where the hand had it when the frame was computed, and while the hand
    was down they were drawn around it.  Drawn after the release, with nothing
    held any more, they walk that atom back through the whole drag.

    Driven in a real JS engine: three answers queued at x = 1, 2, 3, the hand
    lets go, and the only thing drawn is 3 -- where the hand left it.
    """
    release = player_js.split("play.queue=[]; play.last=null;\n      }")[1]
    release = release.split("send(held")[0]
    assert "show(play.last,play.queue[play.queue.length-1],1);" in release, (
        "it has to land on the newest before dropping the rest"
    )
    assert "play.queue=[]; play.last=null;" in release


def test_a_live_run_shows_the_frame_that_is_current_not_the_way_there(player_js):
    """The frames before the newest describe where the structure was on the way
    here -- the drag that has just happened, or a relaxation of it.  Playing
    those is showing the user their own past.

    Driven in a real JS engine: a live run carrying a path of twelve frames
    draws frame twelve and nothing else.  An Optimise run still carries its
    path, because showing what the optimiser walked through is what that button
    is for.
    """
    assert "if(play.follow&&play.seen===0&&frames.length>1){" in player_js
    assert "frames=[frames[frames.length-1]];" in player_js
    assert "from=from+frames.length-1;" in player_js, (
        "the count has to stay honest, or the next payload replays"
    )


def test_a_past_drag_has_no_hold_on_the_present(editor):
    """Switching the toggle off and on again finished the job that letting go
    should have -- which is what a leftover from an earlier drag looks like.

    Every timer and every worker belongs to the structure it was started for.
    A drag, a Hold, a Set: each makes a new one, and whatever does not belong
    to the current generation does nothing at all.
    """
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    fresh = source.split("def _gfn_new_generation")[1].split("\n    def ")[0]
    assert "state['gfn_generation'] = int(state.get('gfn_generation', 0)) + 1" in fresh
    for flag in ("gfn_settle_forced", "gfn_settle_rounds", "gfn_settle_again"):
        assert f"state['{flag}']" in fresh, flag

    for name in ("_begin_gfn_follow", "_arm_gfn_takeup"):
        body = source.split(f"def {name}")[1].split("\n    def ")[0]
        assert "_gfn_new_generation()" in body, name

    armed = source.split("def _arm_gfn_settle")[1].split("\n    def ")[0]
    assert "if int(state.get('gfn_generation', 0)) != generation:" in armed, (
        "a timer for a structure that is history must not fire"
    )
    settle = source.split("def _gfn_settle_now")[1].split("\n    def ")[0]
    assert "int(state.get('gfn_generation', 0)) != generation" in settle, (
        "nor may a finished run write its geometry over a newer one"
    )


@_needs_xtb
@_needs_real_xtb
def test_gfnff_loses_the_bond_it_was_never_told_to_keep(tmp_path):
    """The cliff, measured, and the reason the perception has to be kept.

    GFN-FF works its topology out of whatever geometry it is handed.  Pulling
    a carbon of a propane out relaxes back cleanly to 1.49 A while the bond is
    still seen -- and the moment it is not, the same relaxation pushes the two
    apart instead.  On a drag, where every step is a fresh perception, that is
    a molecule that can fall apart between one answer and the next.
    """
    propane = (
        "11\npropane\n"
        "C 1.16 0.48 -0.22\nC 0.13 -0.61 0.01\nC -1.26 -0.02 0.21\n"
        "H 2.15 0.03 -0.37\nH 0.92 1.07 -1.11\nH 1.22 1.16 0.63\n"
        "H 0.41 -1.20 0.89\nH 0.11 -1.29 -0.85\nH -1.99 -0.82 0.38\n"
        "H -1.28 0.64 1.08\nH -1.58 0.55 -0.66\n"
    )

    def pulled(by):
        rows = [line.split() for line in gfn.atom_lines(propane)]
        rows[0][1] = f"{float(rows[0][1]) + by:.6f}"
        return (f"{len(rows)}\npulled\n"
                + "\n".join(" ".join(r) for r in rows) + "\n")

    def carbon_carbon(xyz):
        rows = [line.split() for line in gfn.atom_lines(xyz)]
        first = [float(v) for v in rows[0][1:4]]
        second = [float(v) for v in rows[1][1:4]]
        return sum((a - b) ** 2 for a, b in zip(first, second)) ** 0.5

    far = pulled(0.9)
    assert carbon_carbon(far) > 2.2

    # perceived afresh: the bond is not there any more, and it is pushed apart
    fresh = gfn.relax_steps(far, cycles=5)
    assert carbon_carbon(fresh["xyz"]) > carbon_carbon(far), (
        "this is the failure the kept topology exists for"
    )

    # perceived once from the intact molecule, then kept: it pulls back
    keep = tmp_path / "topo"
    gfn.relax_steps(propane, cycles=5, topology=keep)
    assert (keep / "gfnff_topo").is_file(), "nothing was kept"
    held = gfn.relax_steps(far, cycles=5, topology=keep)
    assert carbon_carbon(held["xyz"]) < 1.8, (
        f"kept topology should pull back: {carbon_carbon(held['xyz']):.3f} A"
    )


def test_the_bonding_is_kept_for_the_molecule_it_was_perceived_from(editor):
    """It belongs to one molecule: an atom added or taken away makes it another
    one, and the count is what says so."""
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    keeper = source.split("def _gfn_topology_dir")[1].split("\n    def ")[0]
    assert "kept.get('who') == who" in keeper
    dropper = source.split("def _drop_gfn_topology")[1].split("\n    def ")[0]
    # The folder goes. Which call removes it is not the promise -- it used
    # to be shutil.rmtree directly and is now scratch.release, which also
    # takes the folder off this process's own cleanup list so a later exit
    # does not reach for a path that is gone.
    assert "scratch.release" in dropper or "shutil.rmtree" in dropper

    edit = source.split("def _apply_structure")[1].split("\n    def ")[0]
    assert "_drop_gfn_topology()" in edit, "a structural edit is another molecule"

    follow = source.split("def _gfn_follow_step")[1].split("\n    def ")[0]
    assert "topology=_gfn_topology_dir(" in follow
    settle = source.split("def _gfn_settle_now")[1].split("\n    def ")[0]
    assert "_gfn_topology_dir(xyz)" in settle
    assert "topology=perceived" in settle
    # And asking for one makes a directory, so the engine that has no topology
    # does not ask: MOPAC works the bonding out for itself every run.
    assert "if _gfn.is_gfn_method(method) else None" in settle


def test_letting_go_of_a_drag_keeps_what_the_user_set(editor):
    """A release redrew the picture and the host started the molecule over.

    When a wall is standing it owns the coordinate box, and at the release it
    puts back the geometry it kept.  Usually the box already holds that -- the
    follow wrote it -- so there is nothing to write, and the picture is then
    the only thing still showing the cursor's structure.  Redrawing it through
    the host raw is redrawing it as a molecule the host has never seen: it
    takes its own new-structure path and starts over.

    Measured through the real tab on one ordinary release, with a wall on:
    charge -1 -> 0, multiplicity 3 -> 1, one held value -> none, a hand-made
    bond -> none, three history entries -> one, and Manipulate and Dynamik Opt
    both switching themselves off, so the next click did not even take hold of
    an atom.  The user sees a drag they let go of normally.

    The same flag every other write in the editor uses says "this is the
    molecule you already have"; this redraw had no write to hang it on.
    """
    import pathlib
    import sys as _sys

    _sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
    helper = pytest.importorskip("test_the_budget_prices_a_relaxed_path")
    if gfn.find_xtb() is None:
        pytest.skip("no xtb to relax with")

    start = gfn.optimize_with_gfn(helper._ETHANE, "gfn2", max_steps=400,
                                  timeout=300)
    assert start.get("ok"), start.get("status")
    begin = start["xyz"]

    refs = editor
    state = refs["editor_state"]
    refs["coords_widget"].value = begin
    refs["submit_ff_dd"].value = "gfn2"
    refs["submit_relax_btn"].value = True
    refs["submit_hand_dd"].value = "pull"
    refs["submit_gfn_charge"].value = -1
    refs["submit_gfn_mult"].value = 3
    refs["submit_topology_btn"].value = True
    state["constraints"] = [{"kind": "distance", "atoms": [0, 1],
                             "value": 1.6, "mode": "hold"}]
    state["hand_bonds"] = {(2, 5): True}
    state["history"] = ["one", "two", "three"]

    def _standing():
        return (refs["submit_gfn_charge"].value,
                refs["submit_gfn_mult"].value,
                len(state.get("constraints") or []),
                len(state.get("hand_bonds") or {}),
                len(state.get("history") or []),
                bool(refs["submit_manip_btn"].value),
                bool(refs["submit_relax_btn"].value))

    before = _standing()
    methyl = {1, 5, 6, 7}
    refs["submit_manip_sync"].value = helper._drag_message(
        helper._shifted(begin, methyl, 0.3),
        "DELFIN drag-follow held=1,5,6,7")
    helper._quiet(state, seconds=300)
    refs["submit_manip_sync"].value = helper._drag_message(
        helper._shifted(begin, methyl, 0.3), "DELFIN drag-end")
    helper._quiet(state, seconds=300)

    assert _standing() == before, (
        f"the release started the molecule over: {before} -> {_standing()}")


def test_undo_of_a_reset_brings_back_what_reset_said_it_would(editor):
    """Reset clears the switches with the structure, and promises them back.

    Clearing them is intended: a cation in one block and a neutral in the next
    are two different calculations.  But Reset prints "Undo brings back what
    was here", and Undo brought back only the coordinates and the marks.

    Measured on an oxalate: as the user set it up, "E = -20.844028 Eh ...
    charge -2".  After Reset the charge box reads 0; after Undo the six atoms
    are back and the charge still reads 0; and the very next press answers
    "E = -20.617076 Eh ... charge 0" -- the same structure, two answers 142.4
    kcal/mol apart, with nothing said.  On an acetate the same sequence does
    not even run: seven atoms at charge 0 have an odd number of electrons.

    The history entry carries the switches now, and only where the action that
    made it cleared them.  An ordinary Undo takes back an action, not a
    decision the user made after it -- a method chosen since must go on
    standing -- so this is not a rule about every entry.
    """
    refs = editor
    oxalate = (
        "6\noxalate\n"
        "C  -0.780000   0.000000   0.000000\n"
        "C   0.780000   0.000000   0.000000\n"
        "O  -1.400000   1.080000   0.000000\n"
        "O  -1.400000  -1.080000   0.000000\n"
        "O   1.400000   1.080000   0.000000\n"
        "O   1.400000  -1.080000   0.000000\n"
    )
    refs["coords_widget"].value = oxalate
    refs["submit_ff_dd"].value = "gfn2"
    refs["submit_gfn_charge"].value = -2
    assert refs["submit_gfn_charge"].value == -2

    refs["submit_reset_btn"].click()
    assert refs["submit_gfn_charge"].value == 0, "Reset is meant to clear it"

    refs["submit_manip_undo_btn"].click()
    atoms = len(refs["coords_widget"].value.splitlines()) - 2
    assert atoms == 6, atoms
    assert refs["submit_gfn_charge"].value == -2, (
        "Undo gave the structure back and left the charge at zero, so the "
        "next run is silently a different calculation")


@_needs_real_xtb
def test_the_bonding_is_perceived_at_the_charge_the_molecule_carries():
    """An ion is a different molecule, and the seed never ran on one.

    The topology is perceived once, by a single-cycle run made for that
    purpose, and that run was given neither the charge nor the spin on screen.
    On an ion it therefore did not run at all: an acetate anion seeded at
    charge 0 comes back "7 atoms at charge 0 have an odd number of electrons,
    which cannot make a closed shell", the folder is left EMPTY, and every
    later run falls back to perceiving its own bonding from whatever geometry
    it is handed -- which is the cliff the whole mechanism exists to avoid
    (a propane C-C at 1.96 A is not seen as a bond, and the relaxation then
    pushes it to 2.80).

    The key ignored them as well, so a charge changed on screen went on using
    the topology perceived under the old one.
    """
    import pathlib
    import tempfile

    import pytest as _pytest

    _pytest.importorskip("ipywidgets")
    import ipywidgets as widgets

    from delfin.dashboard import structure_editor
    from delfin.dashboard.context import DashboardContext

    acetate = (
        "7\nacetate\n"
        "C  -0.674211   0.032822  -0.017922\n"
        "C   0.909634  -0.034240   0.017171\n"
        "O   1.384734  -1.020429   0.598777\n"
        "O   1.502057   0.903558  -0.535561\n"
        "H  -1.005331   0.926938  -0.544090\n"
        "H  -1.056399   0.044692   1.002521\n"
        "H  -1.060484  -0.853341  -0.520897\n"
    )
    room = pathlib.Path(tempfile.mkdtemp())
    for name in ("calc", "archive", "office"):
        (room / name).mkdir()
    ctx = DashboardContext(calc_dir=room / "calc", archive_dir=room / "archive",
                           office_dir=room / "office")
    ctx.run_js = lambda _script: None
    part = structure_editor.build(
        ctx, state={}, coords_widget=widgets.Textarea(value=acetate),
        viewer_height=560,
        schedule_ui_update=lambda func, *a, **k: func(*a, **k),
        update_view=lambda *a, **k: None,
        get_smiles_charge=lambda *a, **k: None)
    part.submit_ff_dd.value = "gfnff"
    part.submit_gfn_charge.value = -1

    folder = part._gfn_topology_dir(acetate)
    assert (pathlib.Path(folder) / "gfnff_topo").is_file(), (
        "the seed did not run, so nothing is kept and every later run "
        "perceives its own bonding")

    # And the charge is part of which molecule this is.
    part.submit_gfn_charge.value = 0
    assert str(part._gfn_topology_dir(acetate)) != str(folder), (
        "the topology perceived as an anion was kept for the neutral")


def test_only_gfnff_has_a_topology_to_keep():
    """GFN2 works the bonding out from the wavefunction every time."""
    source = open(gfn.__file__, encoding="utf-8").read()
    runner = source.split("def optimize_with_gfn")[1].split("\ndef ")[0]
    assert "keeping = topology is not None and key == 'gfnff'" in runner


def test_optimise_keeps_the_bonding_the_editor_has_been_working_with(editor):
    """Pressing Optimise on a structure that has been pulled about used to
    re-perceive the topology and shove the molecule apart -- the same cliff the
    drag had, in the one place a user reaches for when the drag went wrong."""
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    handler = source.split(
        "def on_submit_optimize(change=None, every_frame=False)"
    )[1].split("\n    def ")[0]
    assert "topology=perceived" in handler
    assert "None if every_frame" in handler, (
        "a set of isomers is a set of different molecules, and one perception "
        "cannot describe them all"
    )


def test_optimise_supersedes_the_live_relaxation(editor):
    """Two xtb runs writing the same coordinate box is how the first press came
    to look like it had only worked out an energy: the live one landed after it
    and put its own, older geometry back, so a second press was needed."""
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    settle = source.split("def _gfn_settle_now")[1].split("\n    def ")[0]
    assert "or state.get('optimize_run') is not None" in settle, (
        "the live relaxation has to stop when Optimise starts"
    )
    assert settle.count("state.get('optimize_run') is not None") >= 3, (
        "it must also not start one, nor write its geometry over Optimise's"
    )


def test_dragging_moves_along_the_surface_and_optimise_goes_down_it(editor):
    """The division the editor settled on, and the reason for it.

    Dragging an atom moves the structure along the potential surface and
    leaves it where the hand left it -- an atom pulled off the place it was
    just put is the opposite of placing it.  Optimise is what goes downhill.
    Settle asks for that on every release, and is a choice rather than the
    default under GFN.
    """
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    release = EDITOR_SOURCE.split("def _after_release")[1].split("\n    def ")[0]
    assert "_arm_gfn_takeup()" not in release, (
        "letting go must not walk the structure downhill unasked"
    )
    assert "_arm_gfn_settle()" in release, "Settle is how that is asked for"
    # And with Auto on it is asked for: going to a minimum on release is a
    # mode with a switch on it, not something that happens unannounced.
    assert "submit_auto_btn.value" in release

    toggle = source.split("def on_submit_relax_toggle")[1].split("\n    def ")[0]
    gfn_branch = toggle.split("if _server_method():")[1]
    assert "_arm_gfn_takeup()" not in gfn_branch, (
        "switching it on arms the follow; it does not optimise"
    )

    controls = source.split("def _refresh_method_controls")[1].split("\n    def ")[0]
    assert "submit_settle_btn.value = False" in controls


def test_choosing_gfn_leaves_the_structure_where_the_hand_puts_it(editor):
    editor["submit_settle_btn"].value = True
    editor["submit_ff_dd"].value = "gfnff"
    assert editor["submit_settle_btn"].value is False, (
        "tidying on every release is a thing to ask for, not the default"
    )
    assert editor["submit_settle_btn"].layout.display == "none", (
        "and it goes with it: on the server Auto is the switch for what "
        "happens on release, and Settle sitting beside it did the same thing "
        "under a name that did not say so"
    )


def test_a_held_value_is_never_dropped_because_something_else_was_running(editor):
    """A value held while a relaxation was in flight did nothing at all until
    the toggle was switched off and on again."""
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    settle = source.split("def _gfn_settle_now")[1].split("\n    def ")[0]
    assert "state['gfn_settle_pending'] = True" in settle
    assert "state.pop('gfn_settle_pending', False)" in settle

    armed = source.split("def _arm_gfn_settle")[1].split("\n    def ")[0]
    assert "if not forced and state.get('optimize_interrupted')" in armed, (
        "a value the user just held is not a tidy-up to be skipped"
    )
    takeup = source.split("def _arm_gfn_takeup")[1].split("\n    def ")[0]
    assert "_arm_gfn_settle(forced=True)" in takeup


def test_the_bonding_is_read_before_a_hand_is_laid_on_the_molecule(editor):
    """Left to the first calculation that needs it, the perception is made
    from a geometry that has already been pulled about -- and past the point
    where a bond is still recognised, the topology kept for the whole session
    is one with the bond missing.  Measured: a propane whose C-C had been
    pulled to 2.1 A perceived that way came back at 3.57 A."""
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    began = source.split("def _begin_gfn_follow")[1].split("\n    def ")[0]
    assert "state['gfn_topology_source']" in began

    keeper = source.split("def _gfn_topology_dir")[1].split("\n    def ")[0]
    assert "gfn_topology_source" in keeper
    assert "relax_steps(seed, cycles=1" in keeper, (
        "the perception is made from it there and then"
    )
# Real chemistry, and un-skipped by PR #70: it runs xtb and reads the
# result, so it belongs in slow-tests.yml rather than the fast gate.
# #70 moved it into the gate on the claim that it never consumed xtb
# OUTPUT. The measurement could not support that claim: DELFIN's resolver
# searches its own tool directory and XTBHOME BEFORE the PATH, so the
# stand-in on PATH never stood in for anything -- the test ran against a
# real xtb on the measuring machine and passed because that build
# converged. On CI (xtb 6.7.1 under delfin/qm_tools/.mamba_env) the SCF
# does not always converge, and main went red on it.
@pytest.mark.slow


@_needs_xtb


@_needs_real_xtb
def test_the_whole_cycle_end_to_end(editor):
    """Drag, let go, drag again, let go, press Optimise once.

    This is the mode Auto is off for: the structure stays where each drag left
    it, the bond survives being pulled well past where GFN-FF would otherwise
    stop seeing it, and one press takes it to the minimum. Placing an atom and
    having it pulled off the place you placed it is what that mode exists to
    avoid; with Auto on it is the other way round, and that is the point of
    there being a switch.
    """
    import time as _time

    refs = editor
    state = refs["editor_state"]
    propane = (
        "11\npropane\n"
        "C 1.16 0.48 -0.22\nC 0.13 -0.61 0.01\nC -1.26 -0.02 0.21\n"
        "H 2.15 0.03 -0.37\nH 0.92 1.07 -1.11\nH 1.22 1.16 0.63\n"
        "H 0.41 -1.20 0.89\nH 0.11 -1.29 -0.85\nH -1.99 -0.82 0.38\n"
        "H -1.28 0.64 1.08\nH -1.58 0.55 -0.66\n"
    )

    def carbon_carbon(xyz):
        rows = [line.split() for line in gfn.atom_lines(xyz)]
        a = [float(v) for v in rows[0][1:4]]
        b = [float(v) for v in rows[1][1:4]]
        return sum((x - y) ** 2 for x, y in zip(a, b)) ** 0.5

    refs["coords_widget"].value = propane
    state["current_xyz_for_copy"] = {"content": propane}
    refs["submit_ff_dd"].value = "gfnff"
    refs["submit_auto_btn"].value = False        # the mode under test
    refs["submit_relax_btn"].value = True
    assert refs["submit_relax_btn"].value is True, "xtb was not found"

    for step, (atom, pull) in enumerate(((0, 0.7), (2, 0.6))):
        refs["submit_cmd_sync"].value = f"gfngrab:{step}:"
        rows = [line.split()
                for line in gfn.atom_lines(state["current_xyz_for_copy"]["content"])]
        rows[atom][1] = f"{float(rows[atom][1]) + pull:.6f}"
        body = "\n".join(" ".join(r) for r in rows)
        refs["submit_manip_sync"].value = f"{len(rows)}\nDELFIN drag-follow held={atom}\n{body}\n"
        _time.sleep(0.5)
        refs["submit_manip_sync"].value = f"{len(rows)}\nDELFIN drag-end\n{body}\n"
        refs["submit_cmd_sync"].value = f"gfnfree:{step}:"
        _time.sleep(1.0)

    pulled_about = state["current_xyz_for_copy"]["content"]
    assert carbon_carbon(pulled_about) > 1.9, (
        "the drag should have left it stretched, not tidied it up"
    )

    refs["submit_optimize_btn"].value = True              # exactly one press
    deadline = _time.time() + 120
    while _time.time() < deadline and refs["submit_optimize_btn"].value:
        _time.sleep(0.05)

    minimised = state["current_xyz_for_copy"]["content"]
    assert carbon_carbon(minimised) < 1.6, (
        f"one press has to reach the minimum: {carbon_carbon(minimised):.3f} A"
    )
    again = gfn.optimize_with_gfn(minimised, "gfnff")
    assert gfn.largest_shift(minimised, again["xyz"]) < 0.02, (
        "and there must be nothing left for a second press"
    )


@_needs_real_xtb
def test_with_auto_on_letting_go_reaches_the_minimum_without_being_asked(editor):
    """The other mode, driven the same way and end to end.

    The same drag, and no press: letting go is the ask. It used to depend on
    whether an optimisation happened to be running when the atom was picked up
    -- one had something to come back to and the other did not, so the same
    gesture finished the structure or left it strained.
    """
    import time as _time

    refs = editor
    state = refs["editor_state"]
    propane = (
        "11\npropane\n"
        "C 1.16 0.48 -0.22\nC 0.13 -0.61 0.01\nC -1.26 -0.02 0.21\n"
        "H 2.15 0.03 -0.37\nH 0.92 1.07 -1.11\nH 1.22 1.16 0.63\n"
        "H 0.41 -1.20 0.89\nH 0.11 -1.29 -0.85\nH -1.99 -0.82 0.38\n"
        "H -1.28 0.64 1.08\nH -1.58 0.55 -0.66\n"
    )

    def carbon_carbon(xyz):
        rows = [line.split() for line in gfn.atom_lines(xyz)]
        a = [float(v) for v in rows[0][1:4]]
        b = [float(v) for v in rows[1][1:4]]
        return sum((x - y) ** 2 for x, y in zip(a, b)) ** 0.5

    refs["coords_widget"].value = propane
    state["current_xyz_for_copy"] = {"content": propane}
    refs["submit_ff_dd"].value = "gfnff"
    refs["submit_relax_btn"].value = True
    assert refs["submit_relax_btn"].value is True, "xtb was not found"
    refs["submit_auto_btn"].value = True       # nothing was running: the mode
    assert state.get("optimize_interrupted") is None

    refs["submit_cmd_sync"].value = "gfngrab:0:"
    rows = [line.split()
            for line in gfn.atom_lines(state["current_xyz_for_copy"]["content"])]
    rows[0][1] = f"{float(rows[0][1]) + 0.7:.6f}"
    body = "\n".join(" ".join(r) for r in rows)
    refs["submit_manip_sync"].value = (
        f"{len(rows)}\nDELFIN drag-follow held=0\n{body}\n")
    _time.sleep(0.5)
    refs["submit_manip_sync"].value = f"{len(rows)}\nDELFIN drag-end\n{body}\n"
    refs["submit_cmd_sync"].value = "gfnfree:0:"

    # Letting go is the whole instruction. Nothing is pressed below this line.
    # The wait is generous because two xtb runs stand between the release and
    # the answer, and this suite is run on machines that are busy with other
    # things -- a short deadline here fails for want of a core, which reads as
    # the release having started nothing.
    deadline = _time.time() + 600
    while _time.time() < deadline and not refs["submit_optimize_btn"].value:
        _time.sleep(0.05)
    assert refs["submit_optimize_btn"].value, "letting go started nothing"
    while _time.time() < deadline and refs["submit_optimize_btn"].value:
        _time.sleep(0.05)

    reached = carbon_carbon(state["current_xyz_for_copy"]["content"])
    assert reached < 1.6, f"it did not reach a minimum on its own: {reached:.3f} A"
    refs["submit_relax_btn"].value = False


# ---------------------------------------------------------------------------
# a structure optimised in water is not one optimised in vacuum
# ---------------------------------------------------------------------------


def test_the_solvents_are_the_ones_this_xtb_is_parametrised_for():
    """Asked of the binary, not taken from a manual: every name here came back
    parametrised from xtb 6.7.1, for GFN2 and GFN-FF alike.

    Which model wraps them is a separate choice -- ALPB, GBSA or ddCOSMO --
    and it is no longer hard-coded here; see test_solvation_models.py.
    """
    assert gfn.SOLVENTS[""] == "none (gas phase)"
    for name in ("water", "dmso", "thf", "toluene", "ethanol", "ch2cl2"):
        assert name in gfn.SOLVENTS
    # aliases xtb also takes, deliberately not offered twice
    assert "h2o" not in gfn.SOLVENTS and "n-hexane" not in gfn.SOLVENTS

    source = open(gfn.__file__, encoding="utf-8").read()
    runner = source.split("def optimize_with_gfn")[1].split("\ndef ")[0]
    # The flags come from the shared table, so that MOPAC can be told about
    # the same liquids; hard-coding --alpb here is what made the model
    # unchooseable in the first place.
    assert "_solvents.xtb_flags(model, wet)" in runner
    assert "'--alpb'" not in runner


def test_a_solvent_it_does_not_know_is_refused_with_the_list():
    refused = gfn.optimize_with_gfn(_WATER, "gfn2", solvent="schnaps")

    assert refused["ok"] is False
    assert "is not a solvent that is known here" in refused["status"]
    assert "acetone" in refused["status"], "the ones it does know have to be named"


def test_which_solvent_a_result_is_about_is_part_of_the_result():
    """A geometry optimised in the gas phase and one optimised in water are two
    answers to two different questions, and one that does not say which invites
    them to be compared."""
    assert gfn.solvent_note("water") == " In water (ALPB)."
    assert gfn.solvent_note("ch2cl2") == " In dichloromethane (ALPB)."
    assert gfn.solvent_note("") == ""
    assert gfn.solvent_note(None) == ""


def test_the_solvent_reaches_every_way_of_running_it(editor):
    """Optimise, the follow and the relaxation after it are the same
    calculation asked for in three ways; a solvent that reached only one of
    them would make them disagree."""
    from delfin.dashboard import tab_submit

    source = SUBMIT_SOURCE
    for name in ("on_submit_optimize(change=None, every_frame=False)",
                 "_gfn_follow_step", "_gfn_settle_now"):
        body = source.split(f"def {name}")[1].split("\n    def ")[0]
        assert "submit_gfn_solvent.value" in body, name
        assert "solvent=wet" in body, name


def test_the_solvent_box_appears_with_the_method(editor):
    assert editor["submit_gfn_solvent"].layout.display == "none"

    editor["submit_ff_dd"].value = "gfn2"
    assert editor["submit_gfn_solvent"].layout.display == ""
    assert editor["submit_gfn_solvent"].value == "", "gas phase unless asked"

    editor["submit_gfn_solvent"].value = "water"
    assert "water" in editor["mol_status"].value
    assert "worth optimising again" in editor["mol_status"].value, (
        "the structure on screen was not optimised in it"
    )

    editor["submit_ff_dd"].value = "uff"
    assert editor["submit_gfn_solvent"].layout.display == "none"


@_needs_xtb


@_needs_real_xtb
def test_a_solvent_changes_the_answer_and_the_answer_says_so(editor):
    import time as _time

    refs = editor
    state = refs["editor_state"]
    refs["coords_widget"].value = _WATER
    state["current_xyz_for_copy"] = {"content": _WATER}
    refs["submit_ff_dd"].value = "gfn2"

    energies = {}
    for solvent in ("", "water"):
        refs["submit_gfn_solvent"].value = solvent
        refs["submit_optimize_btn"].value = True
        deadline = _time.time() + 120
        while _time.time() < deadline and refs["submit_optimize_btn"].value:
            _time.sleep(0.05)
        energies[solvent] = state["gfn_energy"]

    assert energies[""] is not None and energies["water"] is not None
    assert energies["water"] < energies[""], (
        "water in water has to be stabilised by the solvent"
    )
    kcal = (energies[""] - energies["water"]) * 627.5094740631
    assert 3 < kcal < 30, f"solvation energy of {kcal:.1f} kcal/mol is not credible"
    assert "In water (ALPB)" in refs["mol_status"].value
# Real chemistry, and un-skipped by PR #70: it runs xtb and reads the
# result, so it belongs in slow-tests.yml rather than the fast gate.
# #70 moved it into the gate on the claim that it never consumed xtb
# OUTPUT. The measurement could not support that claim: DELFIN's resolver
# searches its own tool directory and XTBHOME BEFORE the PATH, so the
# stand-in on PATH never stood in for anything -- the test ran against a
# real xtb on the measuring machine and passed because that build
# converged. On CI (xtb 6.7.1 under delfin/qm_tools/.mamba_env) the SCF
# does not always converge, and main went red on it.
@pytest.mark.slow


@_needs_xtb


@_needs_real_xtb
def test_gfnff_takes_a_solvent_too():
    """It is the method the drag and the release use, so if it could not be
    solvated the live half of the editor would be answering a different
    question from the pressed half."""
    dry = gfn.optimize_with_gfn(_WATER, "gfnff")
    wet = gfn.optimize_with_gfn(_WATER, "gfnff", solvent="water")

    assert dry["ok"] and wet["ok"]
    assert wet["energy"] != dry["energy"]
    assert wet["solvent"] == "water" and dry["solvent"] == ""


def test_the_lines_can_be_asked_to_follow_the_distances(editor):
    """3Dmol works its bond list out once, when the model is built.  Moving
    atoms does not touch it, so a bond pulled apart goes on being drawn as a
    bond -- the picture keeps the connectivity the structure had rather than
    the one it has.

    Off by default: it costs a rebuild per frame, and in a crowded
    coordination sphere the perception is at its limit and the lines flicker.
    """
    from delfin.dashboard.molecule_viewer import submit_manip_bootstrap_js

    editor_js = submit_manip_bootstrap_js()
    assert "setDynamicBonds: setDynamicBonds" in editor_js

    # every drag frame and every set of coordinates comes through here, which
    # is what makes the lines follow during a manipulation and not only after.
    # The asking and the drawing are two functions now -- a drag asks about
    # twice per mouse event and a mouse reports faster than a screen refreshes,
    # so the drawing happens once a frame however often it is asked for.
    redraw = editor_js[editor_js.index("function drawHighlightsNow("):][:900]
    assert "if (state.dynamicBonds) {" in redraw
    assert "perceiveBonds(viewer);" in redraw
    # and what the hand decided goes back on top, in the same breath -- see
    # test_a_bond_drawn_by_hand_survives_the_lines_following_the_distances.
    assert "keepTheHandsBonds(scopeKey, viewer);" in redraw

    setter = editor_js[editor_js.index("function setDynamicBonds("):][:900]
    assert "redrawHighlights(scopeKey)" in setter, (
        "switching it on has to show the truth at once, not at the next frame"
    )

    # On to begin with: the lines a structure was drawn with stop being true
    # the moment it is dragged, so following the distances is the state to
    # start in rather than one to find.
    assert editor["submit_dyn_bonds_btn"].value is True
    editor["submit_dyn_bonds_btn"].value = False
    editor["submit_dyn_bonds_btn"].value = True
    assert "follow the distances" in editor["mol_status"].value
    assert "Bond and Unbond" in editor["mol_status"].value, (
        "the picture and what the calculation holds together are two questions"
    )


def test_the_bond_perception_is_the_covalent_radii_and_says_where_it_stops():
    """3Dmol has no re-perception to ask for -- rebuildBonds does not exist in
    this build -- so the lines are worked out here, from the radii.

    Driven in a real JS engine: a C-C is drawn out to 1.92 A and gone at 1.95;
    a double bond that survives keeps its order, because the distance says
    whether there is a bond and not what kind; two atoms on top of each other
    are a mistake rather than a bond; and Pt-P at 2.30 A is drawn, which a rule
    tuned on carbon would have missed.
    """
    from delfin.dashboard.molecule_viewer import submit_manip_bootstrap_js

    editor_js = submit_manip_bootstrap_js()
    assert "var COVALENT_RADII" in editor_js
    assert "var BOND_TOLERANCE = 0.40;" in editor_js
    body = editor_js[editor_js.index("function perceiveBonds("):][:2200]
    assert "was[i + '-' + j] || 1" in body, "a double bond has to stay double"
    assert "d2 < 0.16" in body, "overlapping atoms are not a bond"
    for element in ("Pt", "Fe", "Re", "Pd", "Ru"):
        assert f"{element}:" in editor_js, f"no covalent radius for {element}"


def test_the_reach_is_added_not_multiplied_so_metals_keep_one_sphere():
    """A factor grows the reach with the radii, so a metal gets a
    proportionally huge one and starts drawing lines to the second
    coordination sphere.

    Measured on a manganese, radii 1.50 and 0.76: a factor of 1.30 reaches
    2.94 A and picks up a carbon at 2.90, which is second sphere.  Adding 0.40
    reaches 2.66 and does not, while every first-sphere contact still is --
    Mn-N 2.25, Mn-O 2.15, Mn-Cl 2.40, Pt-P 2.30.

    Checked across 35 metals from scandium to uranium against N, O, P, S, Cl
    and C donors: no first-sphere bond falls outside the reach, and the
    tightest margin to the atom behind the donor is 0.56 A (Sc-O).  It holds
    for any element, because the second sphere is one covalent bond further
    off -- an N-H is 1.02 A, the shortest thing that can be behind a donor --
    and the tolerance is 0.40.
    """
    from delfin.dashboard.molecule_viewer import submit_manip_bootstrap_js

    editor_js = submit_manip_bootstrap_js()
    body = editor_js[editor_js.index("function perceiveBonds("):][:2400]
    assert "var reach = radii[i] + radii[j] + BOND_TOLERANCE;" in body, (
        "multiplying is what reached into the second sphere"
    )
    assert "* BOND_TOLERANCE" not in body

    radii = editor_js[editor_js.index("var COVALENT_RADII"):]
    radii = radii[:radii.index("};")]
    import re

    table = {m.group(1): float(m.group(2))
             for m in re.finditer(r"([A-Z][a-z]?): ([0-9.]+)", radii)}
    tolerance = 0.40
    donors = {"N": 1.02, "O": 0.96, "P": 1.84, "S": 1.34, "C": 1.09}
    metals = ["Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
              "Zr", "Mo", "Ru", "Rh", "Pd", "Ag", "W", "Re", "Os", "Ir",
              "Pt", "Au", "Hg", "La", "Ce", "Nd", "Eu", "Gd", "Yb", "U"]
    for metal in metals:
        assert metal in table, f"no covalent radius for {metal}"
        for donor, behind in donors.items():
            reach = table[metal] + table[donor] + tolerance
            bond = table[metal] + table[donor]
            assert reach >= bond, f"{metal}-{donor} bond would not be drawn"
            assert reach < bond + behind, (
                f"{metal}-{donor} reaches past the atom behind the donor"
            )


# ---------------------------------------------------------------------------
# g-xTB, which is not the xtb beside it
# ---------------------------------------------------------------------------
def test_gxtb_is_looked_for_under_its_own_name():
    """It ships as a statically linked xtb 6.7.1 of its own -- the method is
    not in a released tblite, and tblite 0.4.0 offers gfn1, gfn2 and ipea1.

    An ordinary xtb **accepts** --gxtb and silently runs GFN2: measured here,
    the energy came back at -5.070383095219 either way, and the Hamiltonian
    line said GFN2-xTB.  So the binary is never assumed to be the one beside
    it.
    """
    assert gfn.GFN_METHODS["gxtb"]["flags"] == ["--gxtb"]
    assert gfn.GFN_METHODS["gxtb"]["binary"] == "gxtb"
    assert gfn.GFN_METHODS["gxtb"]["reports"] is None, (
        "g-xTB prints no Hamiltonian line of its own; that is the check"
    )

    source = open(gfn.__file__, encoding="utf-8").read()
    finder = source.split("def find_gxtb")[1].split("\ndef ")[0]
    assert "DELFIN_GXTB_BINARY" in finder
    assert "xtb-gxtb" in finder


def test_an_xtb_that_ignored_the_flag_is_caught(monkeypatch):
    """The one way this can go wrong silently, so the one thing checked."""
    monkeypatch.setattr(gfn, "find_gxtb", gfn.find_xtb)   # the wrong binary

    if gfn.find_xtb() is None:
        pytest.skip("no xtb to be wrong with")
    refused = gfn.optimize_with_gfn(_WATER, "gxtb")

    assert refused["ok"] is False
    assert "ignored the flag" in refused["status"]
    assert "GFN2-xTB" in refused["status"], "it has to name what ran instead"


def test_gxtb_is_offered_no_solvent_because_it_takes_none():
    """--alpb, --gbsa and --cpcmx all stop this build dead, and --cosmo runs
    but only writes a file: it moved water in water *up* by 1.6 kcal/mol,
    which is the wrong direction for a solvation energy."""
    assert gfn.GFN_METHODS["gxtb"].get("solvation") is False

    refused = gfn.optimize_with_gfn(_WATER, "gxtb", solvent="water")
    assert refused["ok"] is False
    assert "no implicit solvation" in refused["status"]
    assert "GFN2-xTB or GFN-FF" in refused["status"], (
        "and it has to say which method does have one"
    )


def test_the_installer_can_be_asked_for_gxtb():
    assert gfn.install_command("gxtb")[-1] == "gxtb"
    assert gfn.install_command()[-1] == "xtb", "xtb stays the default"

    script = open(gfn.install_script(), encoding="utf-8").read()
    assert "install_gxtb()" in script
    # The dispatch moved into install_one, where each tool is attempted on its
    # own so that one failing does not take the rest of the list with it.
    assert "gxtb|g-xtb)     install_gxtb ;;" in script
    assert "sha256sum" in script, (
        "a binary fetched from the network and run on a user's structures is "
        "worth the one line it costs to check it is the one that was published"
    )
    assert "link_into_bin \"${target}/bin/xtb\" xtb-gxtb" in script


def test_the_offer_names_the_program_the_method_needs(editor, monkeypatch):
    """g-xTB is not the xtb beside it, so offering the wrong one would install
    something that changes nothing."""
    from delfin.dashboard import tab_submit

    monkeypatch.setattr(tab_submit._gfn, "find_binary", lambda _m=None: None)

    editor["submit_ff_dd"].value = "gfnff"
    assert editor["submit_xtb_install_btn"].description == "Install xtb"

    editor["submit_ff_dd"].value = "gxtb"
    assert editor["submit_xtb_install_btn"].description == "Install g-xTB"
    assert editor["editor_state"]["xtb_install_tool"] == "gxtb"


def test_the_solvent_box_is_gone_under_a_method_that_has_no_solvation(editor):
    editor["submit_ff_dd"].value = "gfn2"
    editor["submit_gfn_solvent"].value = "water"
    assert editor["submit_gfn_solvent"].layout.display == ""

    editor["submit_ff_dd"].value = "gxtb"
    assert editor["submit_gfn_solvent"].layout.display == "none"
    assert editor["submit_gfn_solvent"].value == "", (
        "a control that can only produce a refusal is worse than no control"
    )


def _needs_gxtb(test):
    """Run *test* only where the g-xTB build is, and with that build."""
    # The skip is decided at collection, outside the autouse fixture that
    # keeps the host's ~/.delfin/qm_tools out of a test, where the g-xTB
    # build is installed; inside, the run would look in the test's empty
    # root and fail instead of skipping. The test wants the host's build,
    # so it says so with the marker the fixture provides for that.
    return pytest.mark.real_qm_tools_root(pytest.mark.skipif(
        __import__("delfin.dashboard.gfn_optimize",
                   fromlist=["x"]).find_gxtb() is None,
        reason="the g-xTB build is not installed")(test))


@_needs_gxtb
def test_gxtb_optimises_and_gets_the_geometry_right():
    """It approximates wB97M-V/def2-TZVPPD, and on a propane it does.

    Experiment: C-C 1.526 A, C-C-C 112.4 deg, C-H 1.09 A.  Measured here --
    GFN-FF 1.5213 / 112.51, GFN2 1.5238 / 111.67, g-xTB 1.5162 / 112.49 -- so
    it is at least as good as the others and takes 0.21 s where GFN2 takes
    0.03; a full optimisation is 0.29 s at 32 atoms and 2.19 s at 92.
    """
    import math

    propane = (
        "11\npropane\n"
        "C 1.16 0.48 -0.22\nC 0.13 -0.61 0.01\nC -1.26 -0.02 0.21\n"
        "H 2.15 0.03 -0.37\nH 0.92 1.07 -1.11\nH 1.22 1.16 0.63\n"
        "H 0.41 -1.20 0.89\nH 0.11 -1.29 -0.85\nH -1.99 -0.82 0.38\n"
        "H -1.28 0.64 1.08\nH -1.58 0.55 -0.66\n"
    )
    result = gfn.optimize_with_gfn(propane, "gxtb")

    assert result["ok"] is True, result["status"]
    assert result["converged"] is True
    assert result["frames"], "the path has to come back, as for any other method"
    points = [[float(v) for v in line.split()[1:4]]
              for line in gfn.atom_lines(result["xyz"])]
    assert abs(math.dist(points[0], points[1]) - 1.526) < 0.05, "C-C"
    first = [points[0][n] - points[1][n] for n in range(3)]
    third = [points[2][n] - points[1][n] for n in range(3)]
    dot = sum(a * b for a, b in zip(first, third))
    norms = math.dist(points[0], points[1]) * math.dist(points[2], points[1])
    angle = math.degrees(math.acos(max(-1.0, min(1.0, dot / norms))))
    assert abs(angle - 112.4) < 3.0, f"C-C-C came out at {angle:.2f} deg"

    # and its energy is a different quantity from a GFN one, not a variant
    assert result["energy"] < -50, "g-xTB totals include the core electrons"


@_needs_gxtb
def test_gxtb_holds_what_the_editor_holds():
    """Charge, spin and held values reach it the same way they reach GFN2 --
    it is the same command line, which is the whole point of it being an xtb.
    """
    held = [{"kind": "distance", "atoms": [0, 1], "value": 1.05, "mode": "fix"}]
    result = gfn.optimize_with_gfn(_WATER, "gxtb", constraints=held)

    assert result["ok"] is True, result["status"]
    rows = [line.split() for line in gfn.atom_lines(result["xyz"])]
    first = [float(v) for v in rows[0][1:4]]
    second = [float(v) for v in rows[1][1:4]]
    length = sum((a - b) ** 2 for a, b in zip(first, second)) ** 0.5
    assert abs(length - 1.05) < 0.01, f"the held O-H came out at {length:.3f} A"


# The one test in this file that needs a REAL xtb, and it says why: it
# checks that a stray `param_gfn2-xtb.txt` in the home directory does not
# beat the parameters compiled into the binary. A stand-in has no
# parameters to be beaten, so there is nothing here for it to show. Named
# skip rather than the file's supplied-marker -- the rule is supply,
# record, then skip with a reason, and this is the third case.
@pytest.mark.skipif(not shutil.which("xtb"),
                    reason="reads the real binary's own parameter files")
def test_xtb_uses_its_own_parameters_and_not_whatever_is_lying_around(tmp_path,
                                                                     monkeypatch):
    """A stray parameter file in the home directory killed every GFN2 run.

    xtb reads ``param_gfn2-xtb.txt`` from XTBPATH or from the home directory
    *instead of* the parameters compiled into it. A truncated one there gives

        no basis found for atom 1 Z= 8
        ERROR STOP / Error termination. Backtrace:

    on every GFN2 run, while GFN-FF -- which does not read them -- goes on
    working. That pair is the fingerprint, and it is the report that came in
    from a user: an optimisation that failed with a backtrace and nothing to
    act on. Pointing XTBPATH at the share directory beside the binary restores
    the right answer with the bad file still in place.
    """
    from delfin.dashboard import gfn_optimize as gfn

    real = gfn.parameter_home(gfn.find_xtb())
    if not real:
        pytest.skip('this xtb keeps its parameters compiled in')

    home = tmp_path / 'home'
    home.mkdir()
    source = pathlib.Path(real) / 'param_gfn2-xtb.txt'
    (home / 'param_gfn2-xtb.txt').write_bytes(source.read_bytes()[:400])
    monkeypatch.setenv('HOME', str(home))
    monkeypatch.delenv('XTBPATH', raising=False)

    water = '3\nwater\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n'

    # As it was: xtb reads the broken file and stops.
    monkeypatch.setattr(gfn, 'parameter_home', lambda _binary: None)
    broken = gfn.optimize_with_gfn(water, method='gfn2', max_steps=1)
    assert not broken['ok'], 'the poisoned parameter file did not bite'
    # And the message names the cause rather than the announcement: the
    # complaint is printed to stdout and lands *after* the terminators in the
    # merged output, which is why reading upwards from them found the
    # citation list.
    assert 'no basis found' in str(broken['status']).lower(), broken['status']

    # And GFN-FF is untouched, which is what makes the pair a fingerprint.
    monkeypatch.undo()
    monkeypatch.setenv('HOME', str(home))
    monkeypatch.delenv('XTBPATH', raising=False)
    monkeypatch.setattr(gfn, 'parameter_home', lambda _binary: None)
    assert gfn.optimize_with_gfn(water, method='gfnff', max_steps=1)['ok']

    # As it is now: the parameters that belong to the binary are used.
    monkeypatch.undo()
    monkeypatch.setenv('HOME', str(home))
    monkeypatch.delenv('XTBPATH', raising=False)
    fixed = gfn.optimize_with_gfn(water, method='gfn2', max_steps=1)
    assert fixed['ok'], fixed['status']
    assert fixed['energy'] == pytest.approx(-5.07, abs=0.05)


@_needs_xtb
def test_the_parameter_directory_is_the_one_beside_the_binary():
    from delfin.dashboard import gfn_optimize as gfn

    found = gfn.parameter_home(gfn.find_xtb())
    if found:
        assert (pathlib.Path(found) / 'param_gfn2-xtb.txt').is_file()
    # Nothing sensible to point at is not an error: g-xTB has them built in.
    assert gfn.parameter_home('/nowhere/at/all/xtb') is None
    assert gfn.parameter_home(None) is None


def test_an_interactive_run_may_use_more_than_one_core():
    """One core was the rule, on the grounds that a login node is shared.

    It is -- but a press of Optimise is one person waiting, not a job. Measured
    through the dashboard on a 74-atom cholesterol, five optimisation steps:
    719 ms on one core, 569 on four, and flat beyond that. GFN-FF gains
    nothing, 69 ms either way, because at that size it is mostly the program
    starting up -- 12 ms of it.
    """
    assert gfn.INTERACTIVE_CORES == 4
    assert gfn.interactive_cores() >= 1
    assert gfn.interactive_cores() <= (os.cpu_count() or 1)


def test_the_core_count_can_be_set_and_never_exceeds_the_machine(monkeypatch):
    monkeypatch.setenv('DELFIN_GFN_CORES', '2')
    assert gfn.interactive_cores() == 2
    monkeypatch.setenv('DELFIN_GFN_CORES', '100000')
    assert gfn.interactive_cores() == (os.cpu_count() or 1)
    monkeypatch.setenv('DELFIN_GFN_CORES', 'nonsense')
    assert gfn.interactive_cores() == min(gfn.INTERACTIVE_CORES, os.cpu_count() or 1)


def test_the_trajectory_is_shown_as_fast_as_it_is_computed():
    """The limit was the watching, not the calculating.

    The log was read five times a second, so a GFN-FF optimisation put five
    frames on screen per second while it was computing a step every fourteen
    milliseconds. Asking whether the file grew costs 0.002 ms and reading it
    1.73 ms for a 211 KiB log of 37 frames -- so the question is asked every
    pass and only the reading is limited.

    Measured end to end: at 74 atoms one delivery became three and the run
    itself finished in 0.14 s instead of 0.30; at 405 atoms, 27 deliveries
    became 64 of the 66 frames that exist, which is every frame as it is
    computed.
    """
    assert gfn.WATCH_INTERVAL <= 0.01
    assert gfn.FRAME_READ_INTERVAL <= 0.05

    import inspect

    body = inspect.getsource(gfn.optimize_with_gfn)
    # The size is checked outside the rate limit, the reading inside it.
    watch = body.split('xtb writes the log as it optimises')[1]
    assert watch.index('log.stat().st_size') < watch.index('FRAME_READ_INTERVAL')
    assert 'time.sleep(WATCH_INTERVAL)' in body
    assert '0.2' not in watch.split('read_trajectory')[0]


def test_an_empty_comment_line_does_not_cost_an_atom():
    """XYZ's second line is a comment, and it is allowed to be empty.

    The coordinate lines were picked out by dropping every blank line and then
    skipping two -- so with an empty comment the first atom was skipped as
    though it were the comment. A water went to xtb as two hydrogens and came
    back as two hydrogens, at -0.982686 Eh instead of -5.070544, and every
    other sign said the run had succeeded.

    A named block in the ORCA Builder writes exactly that: name, count, empty
    comment, atoms. So the editor there optimised a molecule short of its first
    atom, silently, and the same would happen to anyone pasting such a block
    into the Submit tab.
    """
    from delfin.dashboard.gfn_optimize import atom_lines

    shapes = {
        'blank comment': '3\n\nO 0 0 0\nH 0.9 0 0\nH -0.3 0.85 0\n',
        'named comment': '3\nwater\nO 0 0 0\nH 0.9 0 0\nH -0.3 0.85 0\n',
        'no header at all': 'O 0 0 0\nH 0.9 0 0\nH -0.3 0.85 0\n',
        'blank line first': '\n3\nwater\nO 0 0 0\nH 0.9 0 0\nH -0.3 0.85 0\n',
        'blanks in the middle': '3\nwater\nO 0 0 0\n\nH 0.9 0 0\nH -0.3 0.85 0\n',
        'trailing blanks': '3\nwater\nO 0 0 0\nH 0.9 0 0\nH -0.3 0.85 0\n\n\n',
        # The count is not trusted either: xtb reads that many and ignores the
        # rest, so a header that disagrees with the block must not decide.
        'a count that lies': '89\nwater\nO 0 0 0\nH 0.9 0 0\nH -0.3 0.85 0\n',
    }
    for shape, xyz in shapes.items():
        assert len(atom_lines(xyz)) == 3, shape
        assert atom_lines(xyz)[0].split()[0] == 'O', shape


# ---------------------------------------------------------------------------
# one layout, and a header that is true about the coordinates under it
# ---------------------------------------------------------------------------


def test_every_coordinate_the_editor_writes_is_in_one_layout():
    """Which layout a box was in used to say where it had been written from.

    Fourteen decimals meant xtb, eight the frame a stopped run was showing,
    and six the browser -- whose model is serialised in JavaScript.  Two
    geometries that differed only in that were two different histories, and
    counting decimals is not how a user should have to find that out.
    """
    from delfin.dashboard import structure_editor as se

    line = se.xyz_line("C", 4.64514437834514, 1.05045715164728,
                       -0.41772688977231)
    assert line == (
        "C            4.64514437834514        1.05045715164728"
        "       -0.41772688977231"
    )
    assert len(line) == 77
    # Two letters and a wider number keep the same columns.
    assert len(se.xyz_line("Mn", -12.5, 0.0, 123.25)) == 77
    # The count comes from the lines, not from a header that may disagree.
    doc = se.xyz_document(["O 0 0 0", "H 0.96 0 0"], "a note")
    assert doc.splitlines()[0] == "2"
    assert doc.splitlines()[1] == "a note"
    assert doc.splitlines()[2].startswith("O    ")


def test_a_line_it_cannot_read_is_left_alone_rather_than_dropped():
    """The box is the user's: a column someone is relying on is not this
    function's to throw away."""
    from delfin.dashboard import structure_editor as se

    kept = se.xyz_body(["O 0 0 0", "this is not an atom", "", "H 1 x 0"])
    assert kept[0].startswith("O    ")
    assert kept[1] == "this is not an atom"
    assert kept[2] == "H 1 x 0"
    assert len(kept) == 3, "blank lines go, unreadable ones stay"


def test_the_browser_serialises_in_the_same_layout(player_js):
    """Six decimals from the page and fourteen from xtb is the same box
    changing shape according to which side last wrote it."""
    from delfin.dashboard import tab_submit

    js = tab_submit.submit_manip_bootstrap_js()
    assert "toFixed(14)" in js
    assert "toFixed(6)" not in js.split("function serializeXyz")[1][:800]
    assert "function xyzColumn" in js


def test_a_geometry_from_the_browser_does_not_wear_the_optimised_label():
    """These coordinates are what the hand has just done to the structure.

    Carrying the old comment over put "Optimised in DELFIN viewer" above a
    geometry that had been dragged out of shape since -- so the word said
    where the box was last written from rather than what was in it, and a
    benzene with a hydrogen 2.66 A off its carbon read as the result of an
    optimisation.
    """
    from delfin.dashboard import structure_editor as se

    assert se._is_editor_comment("Optimised in DELFIN viewer")
    assert se._is_editor_comment("Settled with GFN2-xTB")
    assert se._is_editor_comment("stopped at the frame on screen")
    assert se._is_editor_comment("DELFIN drag-end held=3,4")
    # A name off a file or a note the user typed is theirs, and stays.
    assert not se._is_editor_comment("cholesterol, from the CSD")
    assert not se._is_editor_comment("Converted from SMILES (isomer: E)")

    sync = EDITOR_SOURCE.split("def on_submit_manip_sync")[1].split("\n    def ")[0]
    assert "_is_editor_comment(kept)" in sync
    assert "'Edited in DELFIN viewer'" in sync


def test_a_run_that_produced_no_geometry_does_not_relabel_the_box():
    """It hands the input straight back, and writing that under "Optimised"
    labelled the geometry the user made as the answer to a question that was
    never answered."""
    apply_body = SUBMIT_SOURCE.split(
        "def on_submit_optimize(change=None, every_frame=False)"
    )[1].split("\n    def ")[0].split("def _apply()")[1]
    guard = apply_body.split("elif failures:")[1].split("else:")[0]
    assert "coords_widget.value" not in guard
    assert "pass" in guard
    # And it does not say it optimised something either.
    assert "f'{label} could not optimise it.' if not done else" in apply_body


# ---------------------------------------------------------------------------
# what the chosen method can do, and what becomes of the held values
# ---------------------------------------------------------------------------


def test_the_toolbar_shows_what_the_method_has_and_nothing_else(editor, monkeypatch):
    from delfin.dashboard import tab_submit

    monkeypatch.setattr(tab_submit._gfn, "find_binary", lambda _m=None: "/x/xtb")
    dd = editor["submit_ff_dd"]

    dd.value = "uff"
    assert editor["submit_gfn_charge"].layout.display == "none"
    assert editor["submit_gfn_mult"].layout.display == "none"
    assert editor["submit_gfn_autospin"].layout.display == "none"
    assert editor["submit_strength_slider"].layout.display == ""
    assert editor["submit_settle_btn"].layout.display in (None, "")
    # Auto is the other way round: going down to a minimum on release is
    # refused outright for a browser method, so the switch has nothing to do.
    # Its value is left as it stands -- nothing reads it here, and switching
    # it off would cost the user their setting for stepping through UFF.
    assert editor["submit_auto_btn"].layout.display == "none"

    dd.value = "gfn2"
    assert editor["submit_gfn_charge"].layout.display == ""
    assert editor["submit_gfn_mult"].layout.display == ""
    assert editor["submit_gfn_autospin"].layout.display == ""
    assert editor["submit_strength_slider"].layout.display == "none"
    assert editor["submit_settle_btn"].layout.display == "none"
    assert editor["submit_auto_btn"].layout.display == ""

    dd.value = "pm7"
    assert editor["submit_gfn_charge"].layout.display == ""
    # Scanning the multiplicity is xtb's; MOPAC is given the one on screen.
    assert editor["submit_gfn_autospin"].layout.display == "none"
    assert editor["submit_settle_btn"].layout.display == "none"
    assert editor["submit_strength_slider"].layout.display == "none"
    assert editor["submit_auto_btn"].layout.display == ""


def test_a_multiplicity_of_zero_or_below_is_refused_by_the_box(editor):
    """M = 2S+1, so the smallest there is is 1.

    The box took 0 and -3 as readily as 2, and neither reached xtb as itself:
    the conversion to unpaired electrons floors at zero, so both were quietly
    run as a singlet -- the confident wrong answer arrived at from a number
    the user could see was not what they typed.
    """
    box = editor["submit_gfn_mult"]
    assert box.min == 1
    box.value = 0
    assert box.value == 1
    box.value = -3
    assert box.value == 1
    box.value = 3
    assert box.value == 3


def test_held_values_survive_a_change_of_method_and_are_spoken_for(editor, monkeypatch):
    """The list describes the molecule, not the program.

    What each engine will do with it differs completely, and an engine that is
    handed none of them has to say so: a held bond that stays in the list and
    stops being held is the list describing a thing that is not happening.
    """
    from delfin.dashboard import tab_submit

    monkeypatch.setattr(tab_submit._gfn, "find_binary", lambda _m=None: "/x/xtb")
    state = editor["editor_state"]
    held = [{"kind": "distance", "atoms": [0, 1], "value": 1.6, "mode": "fix"}]
    state["constraints"] = list(held)

    # What each of them will do with the one held value, said at the moment
    # the method changes rather than left for the run to reveal.
    expected = {
        "gfn2": "will hold all 1",
        "gfnff": "will hold all 1",
        "pm7": "holds them its own way",
        "uff": "pulls towards a held value rather than fixing it",
    }
    for method, phrase in expected.items():
        editor["submit_ff_dd"].value = method
        assert state["constraints"] == held, (
            f"{method} must not eat the held values"
        )
        assert phrase in editor["mol_status"].value, method


def test_mopac_holds_a_value_by_fixing_the_atoms_that_name_it(editor):
    """MOPAC's Cartesian input carries an optimisation flag per coordinate,
    and that is the only constraint it has.  Measured on a propane with PM7:
    free, C1 and C3 relax from 3.000 A to 2.523 and each moves 0.302 A; with
    their flags at zero each moves 0.0000 A and the distance stays 3.000."""
    state = editor["editor_state"]
    state["constraints"] = [
        {"kind": "distance", "atoms": [0, 1], "value": 1.6, "mode": "fix"}
    ]
    editor["submit_ff_dd"].value = "pm7"
    said = editor["mol_status"].value
    assert "holds them its own way" in said
    # And says what that is not: it fixes the atoms, not the value between
    # them, so those atoms also stop turning and moving.
    assert "fixes atoms, not the value between them" in said


def test_a_pull_is_refused_by_mopac_rather_than_frozen(editor):
    """One flag, on or off, so there is nothing to negotiate with.  Freezing a
    pull would hold as exact a value the user asked to have argued with."""
    from delfin.dashboard import mopac_optimize as mopac

    pull = [{"kind": "distance", "atoms": [0, 1], "value": 1.6, "mode": "pull"}]
    fix = [{"kind": "distance", "atoms": [0, 1], "value": 1.6, "mode": "fix"}]

    assert mopac.freeze_flags(pull)["frozen"] == set()
    assert mopac.freeze_flags(pull)["pulls"] == 1
    assert mopac.freeze_flags(pull)["held"] == 0
    assert "not honoured" in mopac.freeze_note(mopac.freeze_flags(pull))

    assert mopac.freeze_flags(fix)["frozen"] == {0, 1}
    assert mopac.freeze_flags(fix)["held"] == 1

    # An atom this structure does not have is dropped, not passed on.
    assert mopac.freeze_flags(fix, atoms=1)["dropped"]
    assert mopac.freeze_flags(fix, atoms=1)["frozen"] == set()

    state = editor["editor_state"]
    state["constraints"] = pull
    editor["submit_ff_dd"].value = "pm7"
    assert "not honoured" in editor["mol_status"].value


def test_with_every_switch_off_letting_go_of_an_atom_runs_nothing(editor, monkeypatch):
    """GFN2 chosen, Dynamik Opt off, Optimise off -- and it optimised anyway.

    The gate on the release path read Settle's widget, and Settle defaulted to
    on.  Under a server method that switch is not on the toolbar at all, so it
    could be left on from an earlier method or restored with a structure and
    never be seen again -- and what it then ran was not a tidy-up but the whole
    minimisation, this path having stopped capping its cycles when it was made
    to match Optimise.  A structure went down to a minimum with nothing on
    screen claiming to be running.

    Driven the way the page drives it: a release arrives as a command, and
    nothing may be armed by it.
    """
    from delfin.dashboard import tab_submit

    monkeypatch.setattr(tab_submit._gfn, "find_binary", lambda _m=None: "/x/xtb")
    state = editor["editor_state"]
    editor["submit_ff_dd"].value = "gfn2"
    editor["submit_relax_btn"].value = False
    editor["submit_auto_btn"].value = False
    # The toolbar has taken Settle away and switched it off with it.
    assert editor["submit_settle_btn"].value is False
    assert editor["submit_settle_btn"].layout.display == "none"

    # Forced back on behind the toolbar's back -- the state the bug was
    # reached from, and the gate must not care what it says under GFN.
    editor["submit_settle_btn"].value = True
    state["gfn_settle_forced"] = False
    state.pop("gfn_settle_armed", None)
    state.pop("gfn_minimise_armed", None)

    # The page sends "verb:serial:payload"; the serial only makes the same
    # command twice read as two changes.
    editor["submit_cmd_sync"].value = "gfnfree:1:"

    assert not state.get("gfn_settle_armed"), (
        "a release with everything off must not arm a relaxation"
    )
    assert not state.get("gfn_minimise_armed"), (
        "and must not arm a minimisation either -- that is Auto's"
    )
    assert state.get("optimize_run") is None

    # And the gate says it in one line: on a server method only a hand -- a
    # value set, a value held -- arms this at all.  It used to read Settle's
    # widget, which under GFN is not on the toolbar to be turned off.
    arm = EDITOR_SOURCE.split("def _arm_gfn_settle")[1].split("\n    def ")[0]
    assert "if not state.get('gfn_settle_forced'):" in arm
    assert "submit_settle_btn.value" not in arm


def test_with_auto_and_dynamik_opt_on_a_release_does_go_to_a_minimum(editor, monkeypatch):
    """The other half: switched on, it is asked for, and it happens."""
    from delfin.dashboard import tab_submit

    monkeypatch.setattr(tab_submit._gfn, "find_binary", lambda _m=None: "/x/xtb")
    state = editor["editor_state"]
    editor["submit_ff_dd"].value = "gfn2"
    editor["submit_relax_btn"].value = True
    editor["submit_auto_btn"].value = True
    state.pop("gfn_minimise_armed", None)

    editor["submit_cmd_sync"].value = "gfnfree:2:"

    assert state.get("gfn_minimise_armed") is True, (
        "with both switches on, letting go is what starts the minimisation"
    )


def test_a_restored_structure_cannot_hand_back_a_switch_the_method_lacks(editor, monkeypatch):
    """A memory made under one method is applied under another.

    The restore writes the switches one by one, and the method box may already
    hold the value it is being given -- so its handler never fires, and a
    switch that method does not have would sit there on.
    """
    from delfin.dashboard import tab_submit

    monkeypatch.setattr(tab_submit._gfn, "find_binary", lambda _m=None: "/x/xtb")
    editor["submit_ff_dd"].value = "gfn2"
    editor["submit_settle_btn"].value = True      # as a restore would leave it

    apply_body = EDITOR_SOURCE.split("def _apply_controls")[1].split("\n    def ")[0]
    assert "_refresh_method_controls()" in apply_body


def test_retuning_a_held_value_reaches_the_engine_without_pressing_hold():
    """Three ways to alter a held value, and one of them went nowhere.

    Hold arms the take-up, and so does changing pull to fix; typing a new
    number into the box did not.  Under the browser's field that never showed,
    because its restraints ride along with the parameters that are handed over
    again -- but under GFN nothing runs between drags, so the change is what
    has to start it.  The list said one thing, the structure went on standing
    at another, and pressing Hold again was what made it happen.
    """
    for name in ("on_submit_hold", "on_submit_hold_mode",
                 "on_submit_constraint_retune"):
        body = EDITOR_SOURCE.split(f"def {name}")[1].split("\n    def ")[0]
        assert "_arm_gfn_takeup(" in body, name
        assert "_enable_live_forcefield()" in body, name


def test_xtb_holds_a_value_with_one_force_constant_for_the_whole_set():
    """pull and fix are two force constants, not two mechanisms.

    xtb takes one ``force constant=`` for the whole ``$constrain`` block -- a
    second is read and ignored -- so a set with anything exact in it is held
    exact throughout, and the caller is told so rather than left to wonder why
    a pull stopped negotiating.
    """
    pull = [{"kind": "distance", "atoms": [0, 1], "value": 1.6, "mode": "pull"}]
    fix = [{"kind": "distance", "atoms": [0, 1], "value": 1.6, "mode": "fix"}]

    assert gfn.constraint_input(pull)["force"] == gfn.PULL_FORCE_CONSTANT
    assert gfn.constraint_input(fix)["force"] == gfn.FIX_FORCE_CONSTANT
    assert not gfn.constraint_input(pull)["mixed"]
    assert not gfn.constraint_input(fix)["mixed"]

    both = gfn.constraint_input(pull + [
        {"kind": "angle", "atoms": [0, 1, 2], "value": 109.5, "mode": "fix"}])
    assert both["held"] == 2
    assert both["force"] == gfn.FIX_FORCE_CONSTANT, (
        "one constant for the block, and anything exact in it decides"
    )
    assert both["mixed"] is True
    assert "held as firmly as the exact values" in gfn.held_note(both)

    # Only internal coordinates.  xtb's own $fix atoms: is not asked for --
    # three fixed carbons of a propane came back at 0.4623 A under GFN2.
    assert set(gfn.CONSTRAINT_ATOMS) == {"distance", "angle", "dihedral"}
    assert "$fix" not in gfn.constraint_input(fix)["text"]
    assert gfn.constraint_input(
        [{"kind": "atom", "atoms": [0], "value": 0.0, "mode": "fix"}]
    )["held"] == 0


def test_the_optimisation_owns_the_coordinate_box_while_it_runs(editor, monkeypatch):
    """The browser's own field reports where it has got to twice a second and
    once more when it is switched off.

    Those arrived with no reason on them, took neither the edit path nor any
    other, and wrote the coordinate box regardless -- so the picture's idea of
    the geometry landed on top of the calculation's, and which of the two the
    user was left with came down to which wrote last.  That is the shape the
    "Optimised in DELFIN viewer" header was found over a structure no run had
    produced.
    """
    from delfin.dashboard import tab_submit

    monkeypatch.setattr(tab_submit._gfn, "find_binary", lambda _m=None: "/x/xtb")
    state = editor["editor_state"]
    editor["submit_ff_dd"].value = "gfn2"
    before = editor["coords_widget"].value

    token = object()
    state["optimize_run"] = token
    editor["submit_manip_sync"].value = (
        "3\nEdited in DELFIN viewer\n"
        "O 9.000000 0.000000 0.000000\n"
        "H 0.960000 0.000000 0.000000\n"
        "H -0.240000 0.930000 0.000000\n"
    )
    assert editor["coords_widget"].value == before, (
        "a report from the field must not land on a running optimisation"
    )
    assert state["optimize_run"] is token, "and must not stop it either"

    # A hand still takes it back: an edit interrupts the run and lands.
    editor["submit_manip_sync"].value = (
        "3\nDELFIN drag-end\n"
        "O 8.000000 0.000000 0.000000\n"
        "H 0.960000 0.000000 0.000000\n"
        "H -0.240000 0.930000 0.000000\n"
    )
    assert "8.00000000000000" in editor["coords_widget"].value
    assert state["optimize_run"] is None, "the run is about a structure that is gone"


def test_undoing_a_drag_in_the_browser_counts_as_an_edit():
    """It went back with no reason on it, so it was neither an edit nor
    anything else: the optimisation ran on over a geometry that had just been
    taken back."""
    from delfin.dashboard import tab_submit

    js = tab_submit.submit_manip_bootstrap_js()
    assert "pushXyzToPython(scopeKey, 'undo')" in js
    # And the field's own reports say which they are, so they can be told apart.
    assert "pushXyzToPython(scopeKey, 'field')" in js
    assert "pushXyzToPython(scopeKey);" not in js, "every push carries a reason"

    sync = EDITOR_SOURCE.split("def on_submit_manip_sync")[1].split("\n    def ")[0]
    assert "note.startswith('DELFIN undo')" in sync
    assert "_interrupt_gfn()" in sync


def test_the_follow_does_not_move_a_structure_an_optimisation_owns(editor, monkeypatch):
    """Two xtb processes arranging the same molecule around each other.

    Picking an atom up interrupts a running optimisation before the follow
    begins, so the ordinary way round never reaches this.  Pressing Optimise
    while an atom is already held does: the follow went on asking for a run per
    push while the press was running.  It is the same collision the coordinate
    box was given an owner for, one step earlier in the same path, and the
    press is the later of the two things the user asked for.

    Driven on gfn_follow_busy, which _gfn_follow_step sets before it starts
    its thread -- the run itself happens off this one, so waiting for it to
    appear is a race and its absence would prove nothing.

    And the thread is held at its calculation while the flag is read.  Left to
    run, it reaches the end of the step and clears the flag again, and whether
    it has done so by the time the next line executes is up to the scheduler:
    the test passed alone and failed in company, which is the worst way for a
    test to be wrong.
    """
    import threading as _threading

    from delfin.dashboard import tab_submit

    monkeypatch.setattr(tab_submit._gfn, "find_binary", lambda _m=None: "/x/xtb")
    holding = _threading.Event()

    def _held(*_a, **_k):
        holding.wait(10)
        return {"ok": False, "status": "held for the test"}

    monkeypatch.setattr(tab_submit._gfn, "relax_steps", _held)
    state = editor["editor_state"]
    editor["submit_ff_dd"].value = "gfn2"
    editor["submit_relax_btn"].value = True

    def push():
        state["gfn_follow"] = True
        state["gfn_follow_method"] = "gfn2"
        state.pop("gfn_follow_busy", None)
        editor["submit_manip_sync"].value = (
            f"3\nDELFIN drag-follow held=0 n={state.get('optimize_run') is None}\n"
            "O 0.100000 0.000000 0.000000\n"
            "H 0.960000 0.000000 0.000000\n"
            "H -0.240000 0.930000 0.000000\n"
        )
        return bool(state.get("gfn_follow_busy"))

    state["optimize_run"] = object()          # a press is running
    assert push() is False, 'the follow must not run against a press'

    # The other way round, so the check above is worth something: with nothing
    # optimising, the same push does start a follow.
    state["optimize_run"] = None
    assert push() is True, 'and it still follows when nothing owns the structure'
    holding.set()

    follow = EDITOR_SOURCE.split("def _gfn_follow_step")[1].split("\n    def ")[0]
    assert "if state.get('optimize_run') is not None:" in follow


def test_one_quiet_round_is_not_a_finished_structure(bare_editor):
    """"No longer moving" used to mean "did not move much just then".

    A run is one xtb --opt and its optimiser has a cycle limit of its own; one
    that reaches that limit in a flat stretch hands back a geometry that moved
    almost nothing.  Its successor is a new process with a fresh cycle budget
    and a fresh optimiser history, which is the whole reason these rounds
    exist -- so stopping on the first quiet one ended the press exactly where
    another round would still have got somewhere, and the user pressed again
    and watched it move.
    """
    part, _state = bare_editor
    part.submit_optimize_btn.unobserve_all()
    part.submit_optimize_btn.value = True
    quiet = dict(converged=False, moved=0.0, rounds=1, failed=False,
                 every_frame=False)

    assert part._optimise_carries_on(**{**quiet, 'still': 1}) is True
    assert part._optimise_carries_on(**{**quiet, 'still': 2}) is False
    assert part._OPTIMISE_STILL_ROUNDS == 2

    # It never outranks the endings that are certain.
    assert part._optimise_carries_on(
        **{**quiet, 'still': 1, 'converged': True}) is False
    assert part._optimise_carries_on(
        **{**quiet, 'still': 1, 'failed': True}) is False
    assert part._optimise_carries_on(
        **{**quiet, 'still': 1, 'rounds': 99}) is False

    # And a round that moved is not quiet at all, whatever came before it.
    assert part._optimise_carries_on(
        **{**quiet, 'moved': 0.25, 'still': 0}) is True


def test_the_quiet_count_starts_over_with_each_press(bare_editor):
    """A press that ended on two quiet rounds must not hand its count to the
    next one, or the next press stops after a single round."""
    apply_body = SUBMIT_SOURCE.split(
        "def on_submit_optimize(change=None, every_frame=False)"
    )[1].split("\n    def ")[0]
    # Reset beside the round counter, on a press that is not carrying on.
    assert "state['optimize_still'] = 0" in apply_body
    assert "state['optimize_still'] = still if carry_on else 0" in apply_body
    # Counted from the movement of this round, not from what xtb called it.
    assert "if moved_now <= _OPTIMISE_STILL else 0" in apply_body


def test_the_viewer_is_sent_every_frame_of_the_path(editor, monkeypatch):
    """The whole path, not a sample of it.

    The frame field is one slot, not a queue: a write that lands before the
    page has read the one before it replaces it.  The eight-frame tail was the
    insurance against that -- it re-sent recent frames so a missed read still
    caught them -- but eight is a *fixed* number and xtb makes frames far
    faster than the page is asked to look.  A benzene runs 23 cycles in a
    fraction of a second and a 149-atom chain 260, so everything between two
    reads beyond the last eight was never sent at all.

    The window starts where the previous window started now, so every frame
    goes out in two consecutive writes -- the same insurance, and nothing
    skipped however fast they arrive.
    """
    import json
    import time as _time

    from delfin.dashboard import tab_submit

    monkeypatch.setattr(tab_submit._gfn, "find_binary", lambda _m=None: "/x/xtb")
    editor["submit_ff_dd"].value = "gfn2"

    total, atoms = 60, 3
    path = [[float(i) + 0.001 * k for k in range(atoms * 3)]
            for i in range(total)]

    def fake(xyz, method, **kw):
        on = kw.get("on_frames")
        # Bursts of twenty: far more than the eight the tail used to carry,
        # and exactly the shape a real run has between two reads.
        for cut in (20, 40, 60):
            if on:
                on(path[:cut])
        return {"ok": True, "xyz": xyz, "energy": -1.0, "converged": True,
                "frames": path, "status": "converged in 1.0 s"}

    monkeypatch.setattr(tab_submit._gfn, "optimize_with_gfn", fake)

    seen: list[str] = []
    editor["submit_gfn_frame"].observe(
        lambda c: seen.append(c["new"]), names="value")

    editor["submit_optimize_btn"].value = True
    deadline = _time.time() + 30
    while _time.time() < deadline and editor["submit_optimize_btn"].value:
        _time.sleep(0.02)

    carried: dict[int, int] = {}
    for text in seen:
        try:
            payload = json.loads(text)
        except ValueError:
            continue
        if not payload.get("frames"):
            continue
        first = int(payload.get("from") or 0)
        for k in range(len(payload["frames"])):
            carried[first + k] = carried.get(first + k, 0) + 1

    missing = sorted(set(range(total)) - set(carried))
    assert not missing, f"frames never sent to the viewer: {missing}"
    # And each one carried twice, which is the insurance the tail used to give.
    thin = sorted(i for i, n in carried.items() if n < 2)
    assert not thin, f"frames sent only once, a missed read loses them: {thin}"


def test_a_frame_is_not_sent_twice_over_when_nothing_is_new(editor, monkeypatch):
    """A write that carries nothing new is a message for no reason, and the
    field is read sixty times a second."""
    import json
    import time as _time

    from delfin.dashboard import tab_submit

    monkeypatch.setattr(tab_submit._gfn, "find_binary", lambda _m=None: "/x/xtb")
    editor["submit_ff_dd"].value = "gfn2"
    path = [[float(i)] * 9 for i in range(12)]

    def fake(xyz, method, **kw):
        on = kw.get("on_frames")
        if on:
            on(path)          # the same trajectory, three times over
            on(path)
            on(path)
        return {"ok": True, "xyz": xyz, "energy": -1.0, "converged": True,
                "frames": path, "status": "converged in 1.0 s"}

    monkeypatch.setattr(tab_submit._gfn, "optimize_with_gfn", fake)
    seen: list[str] = []
    editor["submit_gfn_frame"].observe(
        lambda c: seen.append(c["new"]), names="value")

    editor["submit_optimize_btn"].value = True
    deadline = _time.time() + 30
    while _time.time() < deadline and editor["submit_optimize_btn"].value:
        _time.sleep(0.02)

    with_frames = [t for t in seen
                   if json.loads(t).get("frames")] if seen else []
    assert len(with_frames) <= 2, (
        f"nothing new arrived, yet {len(with_frames)} writes carried frames")


def test_the_playback_pace_is_the_users_and_not_the_backlogs(player_js):
    """The pacing sped the playback up whenever the queue grew.

    That was right while a trailing picture counted as a fault.  It is the
    behaviour a slow setting exists to ask for -- the whole path is in the page
    now, so where the picture has got to is where the user is, and grabbing an
    atom there keeps that frame and drops what was computed past it.  A rule
    that quietly sped it back up would take that away, so the setting wins.
    """
    step = player_js.split("function stepMs()")[1].split("function ")[0]
    # Zero is a value, not a missing one: it means "keep up", so the test is
    # for the pace having been set at all rather than for it being truthy.
    assert ("if(play.pace!==undefined&&play.pace!==null) return play.pace;"
            in step)
    # And a hand on the structure is live whatever the slider says, because a
    # drag is not a replay.
    assert "if(play.held) return 0;" in step
    # And it is asked first, before any of the backlog rules.
    assert step.index("play.pace") < step.index("n>60")


def test_the_speed_slider_reaches_the_page_in_the_unit_it_counts_in(tmp_path):
    """Frames a second on the slider, milliseconds a frame on the page."""
    pytest.importorskip("ipywidgets")
    from delfin.dashboard.context import DashboardContext
    from delfin.dashboard import tab_submit

    for name in ("calc", "archive", "office"):
        (tmp_path / name).mkdir()
    sent: list[str] = []
    ctx = DashboardContext(calc_dir=tmp_path / "calc",
                           archive_dir=tmp_path / "archive",
                           office_dir=tmp_path / "office")
    ctx.run_js = sent.append
    _widget, refs = tab_submit.create_tab(ctx)
    refs["coords_widget"].value = _WATER

    slider = refs["submit_play_speed"]
    sent.clear()
    slider.value = 25                       # 25 frames a second
    said = "".join(sent)
    assert ".pace=40;" in said, said[-400:]  # 1000/25

    sent.clear()
    slider.value = 4                        # slow: a quarter of a second each
    assert ".pace=250;" in "".join(sent)

    sent.clear()
    slider.value = 1                        # the floor: a second a frame
    assert ".pace=1000;" in "".join(sent)


def test_the_pace_is_offered_only_where_a_path_is_walked(editor, monkeypatch):
    """The browser's own field draws its frames as it computes them; there is
    no queue to pace.  A server engine walks a path worth watching."""
    from delfin.dashboard import tab_submit

    monkeypatch.setattr(tab_submit._gfn, "find_binary", lambda _m=None: "/x/xtb")
    dd = editor["submit_ff_dd"]

    dd.value = "uff"
    assert editor["submit_play_speed"].layout.display == "none"
    assert editor["submit_strength_slider"].layout.display == ""

    dd.value = "gfn2"
    assert editor["submit_play_speed"].layout.display == ""
    assert editor["submit_strength_slider"].layout.display == "none"

    dd.value = "pm7"
    assert editor["submit_play_speed"].layout.display == ""


def test_the_pace_control_is_where_the_picture_is(editor):
    """How fast the picture is drawn is a fact about the picture, so it lies
    on the picture with the other controls of its kind rather than on the row
    that changes the structure."""
    panel = editor["submit_view_body"]
    assert editor["submit_play_speed"] in set(panel.children)


def test_the_grab_says_which_frame_the_picture_stood_on():
    """The message went out with no frame on it.

    So the kernel knew a hand had arrived and not where the picture stood, and
    the geometry the user had taken hold of lived only in the browser until
    some later drag pushed it back.  Taking hold and letting go without moving
    left the box and the picture apart -- the box holding what was there
    before the run, the picture holding the frame that was grabbed.
    """
    watcher = EDITOR_SOURCE.split("def _install_gfn_frame_watcher")[1].split(
        "\n    def ")[0]
    assert 'held?(String(play.shown||0)+","+(play.run||0)):""' in watcher, (
        "the grab has to name the frame it happened on, and the walk it is a "
        "frame of -- a count alone indexes any path there is")

    cmd = EDITOR_SOURCE.split("def on_submit_cmd")[1].split("\n    def ")[0]
    grab = cmd.split("if verb == 'gfngrab':")[1].split("if verb ==")[0]
    assert "_keep_the_shown_frame(frame, walk)" in grab
    # and it is read before the run is cut, or the cut has nothing to go on
    assert grab.index("_keep_the_shown_frame") < grab.index("_interrupt_gfn()")


def test_an_interrupted_run_leaves_the_frame_that_was_on_screen():
    """Not where xtb had got to, which nobody saw.

    The whole point of cutting at the grab is that the frames past the picture
    were computed for a structure the hand is changing.  Writing none of them
    left the coordinates behind the picture instead of level with it.
    """
    apply_body = SUBMIT_SOURCE.split(
        "def on_submit_optimize(change=None, every_frame=False)"
    )[1].split("\n    def ")[0].split("def _apply()")[1]
    cut = apply_body.split("if state.get('optimize_interrupted') is token:")[1]
    cut = cut.split("return")[0]
    # Through the one cutter.  The arithmetic was written out three times --
    # here, at a Stop, and in the climb -- and a frame index is one place where
    # three copies of an off-by-one means three chances to hand back a geometry
    # nobody was looking at.
    assert "_frame_as_xyz(single or '', trail[0]," in cut
    # And out of this run's own path and no other: a count is only a frame of
    # the walk it was reported for, which is the other way this went wrong.
    assert "_the_shown_frame_of(run_id)" in cut
    assert "'stopped where you took hold'" in cut
    cutter = SUBMIT_SOURCE.split("def _frame_as_xyz(")[1].split("\n    def ")[0]
    assert "walked[shown - 1]" in cutter, (
        "the frame the picture stands on is the one before the count")
    # The path is kept somewhere a cut-short run can still reach it: reading
    # the loop's own name there is a crash in the one place written for a run
    # that ended early.
    whole = SUBMIT_SOURCE.split(
        "def on_submit_optimize(change=None, every_frame=False)"
    )[1].split("\n    def ")[0]
    assert "trail = [None]" in whole
    assert "trail[0] = outcome['frames']" in whole


def test_a_write_that_changes_nothing_lowers_the_render_flag(bare_editor):
    """The picture stopped following the box, and cutting the coordinates out
    and pasting them back was the cure.

    manip_inflight tells the host that the playback has drawn this geometry
    already, so it must not redraw.  The host clears it in update_view, and
    traitlets only calls that when the value actually changes.  Raised before a
    write that changes nothing -- a structure already at its minimum, written
    back by a second press of Optimise, which is the ordinary case -- it stayed
    raised, and the *next* genuine change was the one swallowed.  Cut and paste
    is two real changes, which is why that cleared it.
    """
    part, state = bare_editor

    same = part.coords_widget.value
    state["manip_inflight"] = False
    assert part._write_coords(same, drawn=True) is False, (
        "nothing changed, so nothing was written")
    assert state["manip_inflight"] is False, (
        "a write that changes nothing must not leave the flag raised")

    other = (same or "") + "\nH 9.0 9.0 9.0"
    assert part._write_coords(other, drawn=True) is True
    assert state["manip_inflight"] is True, "the playback has drawn this one"


def test_every_geometry_the_editor_writes_goes_through_the_one_door():
    """Three places wrote the box and raised the flag by hand, and each was
    one no-op write away from stopping the picture for the rest of the
    session."""
    for call in ("_write_coords(xyz_document(lines, f'Settled with {label}')",
                 "xyz_document(lines, 'Optimised in DELFIN viewer')",
                 "_write_coords(text, drawn=True)"):
        assert call in EDITOR_SOURCE, call
    # No geometry is written beside a hand-raised flag any more.
    assert "state['manip_inflight'] = True\n                    coords_widget" \
        not in EDITOR_SOURCE
    assert EDITOR_SOURCE.count("_write_coords(") >= 4


def test_the_path_is_played_at_a_pace_that_can_be_watched(editor):
    """Twelve a second: a path being walked, not a jump.

    It sat at the top of the range for a while, on the theory that a viewer
    taking longer to arrive was the complaint.  It was not -- that was a flag
    left raised over a write that changed nothing, fixed where it was.  At
    sixty a second a twenty-three-frame optimisation is over in 0.4 s, which
    is the single jerk the playback exists to replace; at twelve it is 1.9 s,
    and a 260-frame one is 21.7 s.  Both ends of that are a setting away.
    """
    slider = editor["submit_play_speed"]
    assert slider.value == 12
    assert slider.description == "Speed"
    # One a second at the bottom -- already a second of looking at each
    # geometry -- and sixty at the top, which is not a speed so much as
    # "live": the frames only exist as fast as xtb makes them, so on a large
    # structure the picture drains the queue and waits, and that is the
    # calculation watched as it happens.  Whole steps: a tenth of a frame a
    # second is a distinction nobody makes.
    assert (slider.min, slider.max) == (1, 60)
    assert slider.step == 1
    assert slider.value < slider.max, "the default cannot be the fastest there is"


def test_the_frame_a_hand_arrived_on_belongs_to_one_run(editor, monkeypatch):
    """A number left over from an earlier grab is a plausible index into the
    next run's path.

    The page reports it only when a hand arrives or the switch goes up, so it
    survives whole runs otherwise -- and an edit interrupting a later run would
    cut that run at a frame nobody ever saw, taken from a trajectory that no
    longer exists.  The index is only ever about the run it came from.
    """
    import time as _time

    from delfin.dashboard import tab_submit

    monkeypatch.setattr(tab_submit._gfn, "find_binary", lambda _m=None: "/x/xtb")
    state = editor["editor_state"]
    editor["submit_ff_dd"].value = "gfn2"

    state["gfn_shown_frame"] = 13          # from a grab during an earlier run
    monkeypatch.setattr(
        tab_submit._gfn, "optimize_with_gfn",
        lambda xyz, method, **kw: {"ok": True, "xyz": xyz, "energy": -1.0,
                                   "converged": True, "frames": [],
                                   "status": "converged in 1.0 s"})
    editor["submit_optimize_btn"].value = True
    deadline = _time.time() + 20
    while _time.time() < deadline and editor["submit_optimize_btn"].value:
        _time.sleep(0.02)

    assert state.get("gfn_shown_frame") is None, (
        "a new run starts with no frame remembered from the last one")

    start = SUBMIT_SOURCE.split(
        "def on_submit_optimize(change=None, every_frame=False)"
    )[1].split("\n    def ")[0]
    assert "_forget_the_shown_frame()" in start
    # And the number no longer travels alone, so even a stale one cannot be
    # read into this run: it names the walk it was counted along.
    reader = EDITOR_SOURCE.split("def _the_shown_frame_of")[1].split(
        "\n    def ")[0]
    assert "state.get('gfn_shown_run') != int(run or 0)" in reader


# ---------------------------------------------------------------------------
# what this structure can do at this temperature
# ---------------------------------------------------------------------------


def test_the_ceiling_is_eyring_turned_around():
    """"Possible at this temperature" has two halves, and the second is
    usually left out.

    A rate is k = (kB T / h) exp(-dG/RT), so a barrier crossed within tau may
    be at most R T ln(kB T tau / h).  At 298 K one second buys 17.5 kcal/mol
    and a year 27.7 -- the same temperature, four times the chemistry.  A
    ceiling quoted without a timescale is not a number.
    """
    from delfin.dashboard.structure_editor import thermal_ceiling as ceiling

    table = {
        (298.15, 1.0): 17.5, (298.15, 3600.0): 22.3,
        (298.15, 3.15576e7): 27.7,
        (198.15, 3600.0): 14.7, (373.15, 3600.0): 28.1,
        (773.15, 3600.0): 59.3,
    }
    for (T, tau), expected in table.items():
        got = ceiling(T, tau)
        assert abs(got - expected) < 0.1, f"{T} K / {tau} s: {got:.1f}"

    # Hotter and longer both buy more, and neither is optional.
    assert ceiling(373.15, 3600.0) > ceiling(298.15, 3600.0)
    assert ceiling(298.15, 86400.0) > ceiling(298.15, 1.0)
    # Never negative, however short the time.  A picosecond is the floor --
    # below a tenth of that a molecule has not finished one vibration, so
    # there is no crossing to speak of -- and everything under it lands there.
    assert ceiling(298.15, 1e-20) == ceiling(298.15, 1e-12)
    assert 0.0 <= ceiling(298.15, 1e-20) < 2.0


def test_the_budget_forbids_tearing_a_ring_and_allows_a_real_distortion():
    """Measured with GFN2 on a benzene, the ring bond stretched with
    everything else relaxed -- which is the quantity the follow reports.

        1.45 A   +0.5 kcal/mol      1.75 A  +33.3
        1.55 A   +8.4               1.90 A  +54.5
        1.65 A  +20.0

    At 298 K within an hour the structure has 22.3, so the wall falls at about
    1.66 A.  The ring cannot be pulled open, and that falls out of the energy
    rather than out of a rule about aromatics -- while 1.55 A, a real
    distortion, stays available.
    """
    from delfin.dashboard.structure_editor import thermal_ceiling as ceiling

    room = ceiling(298.15, 3600.0)
    measured = {1.45: 0.5, 1.55: 8.4, 1.65: 20.0, 1.75: 33.3, 1.90: 54.5}
    allowed = {r for r, cost in measured.items() if cost <= room}
    assert allowed == {1.45, 1.55, 1.65}, allowed

    # And at 773 K the same bond reaches 1.9 A, which is the temperature at
    # which benzene really does come apart.
    assert measured[1.90] <= ceiling(773.15, 3600.0)


def test_a_single_point_leaves_the_geometry_alone():
    """The anchor is the energy of the structure as it stands.

    It shares every other decision with the optimisation -- which binary,
    which parameters, how many cores, the solvent, the charge, the spin --
    which is why it is a flag on that function rather than a second one that
    would drift from it.
    """
    source = open(_gfn_source(), encoding="utf-8").read()
    body = source.split("def optimize_with_gfn(")[1].split("\ndef ")[0]
    assert "optimise: bool = True" in body
    # And a free energy is a Hessian, which is asked for and never
    # assumed -- a drag answering ten times a second cannot have one.
    assert "else ['--opt'] if optimise" in source
    # No --opt writes no xtbopt.xyz and no path: reading them would hand back
    # None and read as a failure.
    assert "if optimise else xyz_text" in body
    assert "read_trajectory(folder) if optimise else []" in body
    # And a single point has no geometry to converge, so it is not counted
    # among the runs that stopped short.
    assert "(not optimise) or 'GEOMETRY OPTIMIZATION CONVERGED' in output" in body


def _gfn_source():
    from delfin.dashboard import gfn_optimize
    return gfn_optimize.__file__


def _an_editor_over_water(room):
    """A second Submit tab, so two of them can be driven side by side."""
    from delfin.dashboard import tab_submit

    room.mkdir(parents=True, exist_ok=True)
    for name in ("calc", "archive", "office"):
        (room / name).mkdir(exist_ok=True)
    ctx = DashboardContext(calc_dir=room / "calc", archive_dir=room / "archive",
                           office_dir=room / "office")
    ctx.run_js = lambda _script: None
    _widget, refs = tab_submit.create_tab(ctx)
    refs["coords_widget"].value = _WATER
    return refs


def test_the_budget_adds_a_refusal_and_changes_nothing_else_about_a_drag(
        tmp_path, monkeypatch):
    """"Warum ist Thermal Opt nicht identisch zu Dynamik Opt?"

    Because it is meant to be: Thermal is Dynamik Opt that additionally
    refuses what the temperature cannot pay for.  Anything else that differs
    -- a second frame writer, a release of its own, a run number of its own, a
    status row that replaces Dynamik Opt's rather than adding to it -- is a
    second implementation, and a second implementation is what every defect
    the climb had turned out to be.

    So the same gesture is driven twice on two real editors, with the budget
    on and off, over an energy that is flat -- nothing is refused, so every
    difference that shows up is wiring rather than refusal.  What is compared
    is the stream of writes on the frame channel: the run each carried, the
    follow mark, the pace stamped on it, and how many frames were in it.

    Measured: identical, write for write.  The only state the budget adds is
    its own -- the anchor, the method it was measured under, the last geometry
    it agreed to -- and it takes nothing away.
    """
    import json
    import time as _time

    from delfin.dashboard import tab_submit

    monkeypatch.setattr(tab_submit._gfn, "find_binary", lambda _m=None: "/x/xtb")

    def flat(xyz, method, **kw):
        return {"ok": True, "xyz": xyz, "energy": -5.0, "converged": True,
                "frames": [], "status": "converged", "held": None,
                "seconds": 0.01, "uhf": 0, "multiplicity": 1}

    monkeypatch.setattr(tab_submit._gfn, "optimize_with_gfn", flat)

    def drive(refs, budget):
        seen: list[str] = []
        refs["submit_gfn_frame"].observe(
            lambda c: seen.append(c["new"]), names="value")
        refs["submit_ff_dd"].value = "gfn2"
        refs["submit_hand_dd"].value = "pull"
        refs["submit_relax_btn"].value = True
        if budget:
            refs["submit_thermal_btn"].value = True
            assert _wait_for(
                lambda: refs["editor_state"].get("thermal_e0") is not None, 10)
        refs["submit_cmd_sync"].value = "gfngrab:1:0"
        for turn in range(1, 6):
            moved = (f"3\nDELFIN drag-follow held=0\n"
                     f"O {-0.1 * turn:.6f} 0.000000 0.000000\n"
                     "H 0.960000 0.000000 0.000000\n"
                     "H -0.240000 0.930000 0.000000\n")
            refs["submit_manip_sync"].value = moved
            _time.sleep(0.06)
        refs["submit_cmd_sync"].value = "gfnfree:2:"
        _time.sleep(0.3)
        return [(one.get("run"), one.get("follow"), one.get("pace"),
                 len(one.get("frames") or []))
                for one in (json.loads(text) for text in seen if text)]

    plain = drive(_an_editor_over_water(tmp_path / "plain"), budget=False)
    priced = drive(_an_editor_over_water(tmp_path / "priced"), budget=True)

    # How many answers fit inside a drag moves with the machine, so what is
    # held here is the shape of the stream and not its length: one run, every
    # write marked as a follow and stamped with the slider's pace, and a trail
    # that grows by exactly one answer per write.
    def shape(stream):
        return (sorted({run for run, _f, _p, _n in stream}),
                sorted({(mark, pace) for _r, mark, pace, _n in stream}),
                [count for _r, _f, _p, count in stream])

    plain_runs, plain_marks, plain_lengths = shape(plain)
    priced_runs, priced_marks, priced_lengths = shape(priced)

    assert len(plain_lengths) >= 3 and len(priced_lengths) >= 3, (
        f"the drag barely ran: {plain_lengths} against {priced_lengths}")
    assert len(plain_runs) == len(priced_runs) == 1, (plain_runs, priced_runs)
    assert plain_marks == priced_marks, (
        f"the budget changed how the drag is written: {plain_marks} against "
        f"{priced_marks}")
    assert plain_lengths == list(range(1, len(plain_lengths) + 1)), plain_lengths
    assert priced_lengths == list(range(1, len(priced_lengths) + 1)), \
        priced_lengths


def test_the_thermal_controls_belong_to_xtb_alone(editor, monkeypatch):
    """MOPAC's follow reports a heat of formation, which is not the quantity
    an xtb anchor is in and cannot be differenced against it."""
    from delfin.dashboard import tab_submit

    monkeypatch.setattr(tab_submit._gfn, "find_binary", lambda _m=None: "/x/xtb")
    dd = editor["submit_ff_dd"]

    dd.value = "gfn2"
    assert editor["submit_thermal_btn"].layout.display == ""
    dd.value = "pm7"
    assert editor["submit_thermal_btn"].layout.display == "none"
    dd.value = "uff"
    assert editor["submit_thermal_btn"].layout.display == "none"


def test_the_anchor_belongs_to_one_structure(bare_editor):
    """An energy measured on one molecule says nothing about another.

    Carried over quietly, the budget would report the difference between two
    unrelated energies as though it were a distortion of the second.  The
    anchor names its molecule the way the perception and the GFN-FF topology
    do -- by the element column -- so it stops answering by itself rather than
    by a callback firing.  structure_changed is called from one place, and a
    structure can arrive without it.
    """
    part, state = bare_editor
    part.submit_ff_dd.value = "gfn2"
    part.submit_temperature.value = 298.15

    here = part.coords_widget.value
    state["thermal_e0"] = -15.877561
    state["thermal_asked"] = part._the_question_an_anchor_answers()
    state["thermal_for"] = part._structure_fingerprint(here)
    # And the method it was measured with: read against another engine, an
    # untouched structure priced at +6384 kcal/mol against a 22.3 ceiling.
    state["thermal_method"] = "gfn2"

    anchor, ceiling = part._thermal_budget()
    assert anchor == -15.877561
    assert abs(ceiling - 22.3) < 0.1
    assert part._thermal_note(-15.870000), "it reports while it is about this one"

    # Another molecule, and the same stored anchor answers for nothing.
    part.coords_widget.value = (
        "2\ncarbon monoxide\nC 0.000 0.000 0.000\nO 1.128 0.000 0.000\n")
    anchor, ceiling = part._thermal_budget()
    assert anchor is None, "the budget cannot outlive the molecule"
    assert abs(ceiling - 22.3) < 0.1, "the ceiling is about T, not about this"
    assert part._thermal_note(-15.870000) == ""

    # T is not per-structure: it is how the user is working, like the method
    # and the solvent.
    controls = EDITOR_SOURCE.split("def _structure_controls")[1].split(
        "\n    def ")[0]
    assert "submit_temperature" not in controls
    assert "submit_thermal_btn" not in controls
    # And the window is a constant now, not a control.  It sits in
    # delfin/dashboard/thermal.py, where the reaction graph can reach the same
    # arithmetic without importing this file -- the editor re-exports it, so
    # every caller here reads the name it always read.
    import pathlib
    from delfin.dashboard import thermal as _thermal
    thermal_source = pathlib.Path(
        _thermal.__file__).read_text(encoding="utf-8")
    assert "_THERMAL_SECONDS = 3600.0" in thermal_source
    assert "_THERMAL_SECONDS," in EDITOR_SOURCE, "and it is imported by name"
    assert "submit_timescale" not in EDITOR_SOURCE


def test_the_budget_line_goes_on_the_row_that_is_already_there():
    """The status row stands above the viewer, and a second row moves the
    picture while the user is aiming an atom -- measured once already."""
    follow = EDITOR_SOURCE.split("def _gfn_follow_step")[1].split(
        "\n    def ")[0]
    # Priced from a single point on what the page sent, not from what the
    # relaxation came back with: xtb pulls the dragged atom home and reports
    # the repaired structure, so that energy is about a geometry nobody built.
    assert "state['thermal_now'] = priced.get('energy')" in follow
    assert "said = f'{said} \\u00b7 {spent}'" in follow
    # One line handed to the status, never two.
    assert "schedule_ui_update(_set_mol_status, said, spinner=True)" in follow


def test_the_last_affordable_structure_is_what_comes_back(bare_editor):
    """Act, then undo, rather than hold the hand back.

    A leash that waits for the price makes the drag a slideshow, and it is not
    even safe once it is long enough to feel right: lengthened on flat ground
    it stood at 1.000 A going into a C-H bond 1.09 A long, which is a bond
    torn in one frame before anything had been asked.  So the hand runs free,
    the price arrives behind it, and what was not allowed is simply not kept.
    """
    part, state = bare_editor
    part.submit_ff_dd.value = "gfn2"
    part.submit_temperature.value = 298.15
    state["thermal_e0"] = -15.0
    state["thermal_asked"] = part._the_question_an_anchor_answers()
    # The anchor names its method as well as its structure: an energy of one
    # method against energies of another is not a difference.
    state["thermal_method"] = "gfn2"
    xyz = "2\ntwo atoms\nC 0.000 0.000 0.000\nC 1.379 0.000 0.000\n"
    # The budget checks its anchor against the structure on screen, so that is
    # the one it has to be looking at.
    part.coords_widget.value = xyz
    state["thermal_for"] = part._structure_fingerprint(xyz)

    def energy(kcal):
        return -15.0 + kcal / 627.5094740631

    # Inside the budget: kept, and nothing is handed back.
    assert part._thermal_wall(xyz, energy(8.0), [1]) is None
    assert state["thermal_good"] == xyz

    # Still inside, further out: that becomes the one to come back to.
    further = "2\ntwo atoms\nC 0.000 0.000 0.000\nC 1.600 0.000 0.000\n"
    assert part._thermal_wall(further, energy(20.0), [1]) is None
    assert state["thermal_good"] == further

    # Past it: the last affordable one is handed back -- not where the hand
    # has since dragged to.
    past = "2\ntwo atoms\nC 0.000 0.000 0.000\nC 1.900 0.000 0.000\n"
    assert part._thermal_wall(past, energy(55.0), [1]) == further

    # Back under, over the top of a barrier, and it is kept again.
    assert part._thermal_wall(further, energy(12.0), [1]) is None

    # And a hold that does not determine the drag is refused the same way,
    # however cheap it looks: the price is about a different structure.
    assert part._thermal_wall(past, energy(1.0), [1], refuse=True) == further


def test_no_anchor_means_nothing_is_taken_back(bare_editor):
    """A budget with nothing to measure from cannot refuse anything, and must
    not: that would be a limit invented out of a missing number."""
    part, state = bare_editor
    part.submit_ff_dd.value = "gfn2"
    state["thermal_e0"] = None
    state["thermal_for"] = None

    assert part._thermal_wall("2\nx\nC 0 0 0\nC 1.9 0 0\n", -15.0, [1]) is None


def test_a_drag_that_ends_takes_its_marks_with_it(bare_editor):
    """Left standing, they would meet the next drag with the last one's
    geometry -- a structure the molecule has since moved away from."""
    part, state = bare_editor
    state["thermal_safe"] = {1: [1.6, 0.0, 0.0]}
    state["thermal_walled"] = True

    part._end_gfn_follow()

    assert state["thermal_safe"] == {}
    assert not state.get("thermal_walled")


def test_the_hand_is_held_in_the_one_place_that_moves_it():
    """Every path that drags an atom goes through applyTranslate, so the wall
    belongs there rather than in the mousemove handler that calls it."""
    from delfin.dashboard import tab_submit

    js = tab_submit.submit_manip_bootstrap_js()
    body = js.split("function applyTranslate(")[1].split("\n    }")[0]
    # With the index, which is what the kernel is given: see
    # test_the_number_that_travels_for_a_held_atom_is_its_index, which
    # measures that.  Keyed by serial this found nothing wherever the two
    # differ, and the wall silently never fired.
    assert "if (thermalWallBlocks(scopeKey, a, i, deltaWorld)) continue;" in body
    assert "targets.indexOf(a.serial) < 0" in body
    # Further away is refused, closer is allowed -- that is the whole rule.
    rule = js.split("function thermalWallBlocks(")[1].split("\n    }")[0]
    assert "> far(atom.x, atom.y, atom.z)" in rule
    assert "var mark = wall[index];" in rule
    assert "setThermalWall: setThermalWall," in js


def test_the_grab_remembers_where_to_come_back_to(editor, monkeypatch):
    """Before the first answer there is nothing priced yet, so the geometry on
    screen stands in: it is the last one the budget agreed to, which makes it
    its own confirmation."""
    refs = editor
    state = refs["editor_state"]
    xyz = "2\ntwo atoms\nC 0.000 0.000 0.000\nC 1.379 0.000 0.000\n"
    refs["coords_widget"].value = xyz
    state["current_xyz_for_copy"] = {"content": xyz}
    refs["submit_ff_dd"].value = "gfn2"
    state["thermal_e0"] = -15.0
    # The whole question the anchor answers, the way the anchor press stamps
    # it: an anchor guarded only on the method is read against energies of a
    # different charge, spin or solvent, which is not a difference at all.
    asked = (int(refs["submit_gfn_charge"].value or 0),
             0, str(refs["submit_gfn_solvent"].value or "") or None,
             "alpb")
    state["thermal_asked"] = asked
    state["thermal_for"] = None
    refs["submit_thermal_btn"].value = True
    state["thermal_e0"] = -15.0
    state["thermal_asked"] = asked
    state["thermal_for"] = refs["structure_fingerprint"](xyz) \
        if "structure_fingerprint" in refs else state.get("thermal_for")
    state.pop("thermal_good", None)

    refs["submit_cmd_sync"].value = "gfngrab:1:"

    # Either it has something to come back to, or the budget had no anchor to
    # judge by -- never a drag that is running with neither.
    assert state.get("thermal_good") or state.get("thermal_e0") is None \
        or state.get("thermal_for") is None


def test_no_budget_means_no_leash_at_the_grab(editor, monkeypatch):
    """A leash from a missing anchor would be a limit invented out of nothing,
    and it would hold hardest exactly where the number is least trustworthy."""
    import time as _time

    from delfin.dashboard import tab_submit

    monkeypatch.setattr(tab_submit._gfn, "find_binary", lambda _m=None: "/x/xtb")
    state = editor["editor_state"]
    editor["submit_ff_dd"].value = "gfn2"
    state["thermal_e0"] = None
    state["thermal_for"] = None
    editor["submit_gfn_wall"].value = ""

    editor["submit_cmd_sync"].value = "gfngrab:2:0"
    _time.sleep(0.3)

    assert editor["submit_gfn_wall"].value == ""
# Real chemistry, and un-skipped by PR #70: it runs xtb and reads the
# result, so it belongs in slow-tests.yml rather than the fast gate.
# #70 moved it into the gate on the claim that it never consumed xtb
# OUTPUT. The measurement could not support that claim: DELFIN's resolver
# searches its own tool directory and XTBHOME BEFORE the PATH, so the
# stand-in on PATH never stood in for anything -- the test ran against a
# real xtb on the measuring machine and passed because that build
# converged. On CI (xtb 6.7.1 under delfin/qm_tools/.mamba_env) the SCF
# does not always converge, and main went red on it.
@pytest.mark.slow


@_needs_xtb
@_needs_real_xtb
def test_the_budget_prices_the_geometry_the_user_made(bare_editor):
    """The follow's own energy is about a structure nobody built.

    xtb does not hold the dragged atom -- it cannot, "$fix atoms:" is broken
    in 6.7.1 and "$constrain atoms:" naming one atom does nothing, both
    measured elsewhere in this file.  The hold is the page's: it keeps the
    dragged atom where the cursor has it and takes the rest from what comes
    back.  So the relaxation pulls that atom straight home and reports the
    energy of the repaired structure.

    Measured here on a benzene with one hydrogen dragged out, which is the
    whole reason the budget never moved:

        C-H at     single point     relax_steps(5)
        1.58 A         +38.9            -0.8
        2.08 A         +82.7            -0.1
        2.58 A        +110.3            -1.2

    A budget fed the right-hand column never exceeds a kcal or two however far
    the hand goes, and a proton comes off with the line underneath saying
    everything is fine.
    """
    import math

    from delfin.dashboard import gfn_optimize as gfn
    from delfin.dashboard.structure_editor import _HARTREE_TO_KCAL

    benzene = (
        "12\nbenzene\n"
        "C -0.461862 0.762637 -0.238321\nC -0.838289 0.154318 0.927507\n"
        "C 0.092243 -0.385321 1.788509\nC 1.417041 -0.289502 1.431542\n"
        "C 1.837785 0.320768 0.256083\nC 0.881377 0.859473 -0.599674\n"
        "H -1.187136 1.189385 -0.920678\nH -1.902087 0.101819 1.169357\n"
        "H -0.256407 -0.857624 2.701396\nH 2.142563 -0.706502 2.095963\n"
        "H 2.885967 0.388017 -0.010677\nH 1.160238 1.344948 -1.527129\n")
    flat = gfn.coordinates_of(benzene)
    symbols = [line.split()[0] for line in gfn.atom_lines(benzene)]
    anchor = gfn.optimize_with_gfn(benzene, "gfn2", optimise=False)["energy"]

    held = 6                                   # the hydrogen on carbon 0
    away = [flat[3 * held + k] - flat[k] for k in range(3)]
    reach = math.sqrt(sum(v * v for v in away))
    pulled = list(flat)
    for k in range(3):
        pulled[3 * held + k] = flat[k] + away[k] / reach * (reach + 1.0)

    text = ("12\npulled\n" + "\n".join(
        f"{symbols[i]} {pulled[3*i]:.6f} {pulled[3*i+1]:.6f} {pulled[3*i+2]:.6f}"
        for i in range(12)) + "\n")

    single = gfn.optimize_with_gfn(text, "gfn2", optimise=False)
    followed = gfn.relax_steps(text, method="gfn2", cycles=5, timeout=60)
    assert single["ok"] and followed["ok"]

    priced = (single["energy"] - anchor) * _HARTREE_TO_KCAL
    reported = (followed["energy"] - anchor) * _HARTREE_TO_KCAL
    assert priced > 60, f"a hydrogen an angstrom out has to be expensive: {priced:.1f}"
    assert abs(reported) < 10, (
        f"and the relaxation has to be the one that hides it: {reported:.1f}")

    # And the follow prices the geometry rather than the repair.
    follow = SUBMIT_SOURCE.split("def _gfn_follow_step")[1].split("\n    def ")[0]
    assert "optimise=False," in follow
    assert "state['thermal_now'] = priced.get('energy')" in follow
    # Two refusals ride along with the budget now: a hold that does not
    # determine the drag, and a contact squeezed inside two thirds of a bond.
    # Neither is the temperature refusing, so they are named apart from it.
    assert "came_back = _thermal_wall(" in follow
    assert "aside = (slipped > _SLIP_LOOSE) or crowded" in follow
    assert "refuse=aside" in follow
    # And the wall is asked about the geometry that will survive the step --
    # not about the page's model, whose energy belongs to nothing that was
    # calculated. What it hands back is what gets drawn and what gets kept.
    assert "reached," in follow
    assert "settled = came_back if came_back is not None else reached" in follow


def test_every_field_the_page_reads_is_on_the_page(editor):
    """A widget that is not in the tree is not in the DOM.

    The wall field was created, given its class and written to, and never
    placed.  So the leash lived in the kernel's memory alone: the status line
    said the budget was spent and the atom went on moving, because nothing on
    the other side had ever seen a wall.  Every part of it worked and the
    thing did nothing.

    Checked for all three channels rather than the one that was missing --
    they are the same mistake waiting in three places.
    """
    def below(widget):
        for child in getattr(widget, "children", ()) or ():
            yield child
            yield from below(child)

    placed = {id(w) for w in below(editor["submit_manip_toolbar"])}
    for name in ("submit_gfn_frame", "submit_gfn_wall",
                 "submit_manip_sync", "submit_cmd_sync"):
        assert id(editor[name]) in placed, (
            f"{name} is read off the page and is not on it")


def test_the_line_is_told_how_steep_the_ground_is(bare_editor):
    """All that is left of the leash, and the part worth keeping.

    "+8 per A" and "+160 per A" are two different situations, and knowing
    which one you are in is the difference between working with the chemistry
    and against it.
    """
    part, state = bare_editor
    state.pop("thermal_last", None)
    state.pop("thermal_slope", None)
    here = "2\ntwo atoms\nC 0.000 0.000 0.000\nC 1.500 0.000 0.000\n"
    further = "2\ntwo atoms\nC 0.000 0.000 0.000\nC 1.600 0.000 0.000\n"

    # One answer says nothing about a slope; two do.
    part._thermal_slope(10.0, here, [1])
    assert state.get("thermal_slope") is None
    part._thermal_slope(26.0, further, [1])
    assert state["thermal_slope"] == pytest.approx(160.0, rel=0.05)


@_needs_xtb
@_needs_real_xtb
def test_a_drag_with_the_budget_on_answers_at_all(editor):
    """The whole chain, once, with the budget switched on.

    Every test of the follow drove it with the budget off, so a name read
    before it was assigned *inside* the budget's own branch broke nothing any
    of them touched: with the budget off the branch never runs.  With it on
    the follow thread died on the first step, no frame ever came back, and the
    molecule simply did not move -- which is indistinguishable from the wall
    doing its job, so it survived three pushes and was reported as "with
    thermal it does not work any more".

    This drives it the way the page does and asks only that an answer comes
    back at all.  That is the assertion the whole feature rests on.
    """
    import json as _json
    import time as _time

    refs = editor
    state = refs["editor_state"]
    propane = (
        "11\npropane\n"
        "C 1.16 0.48 -0.22\nC 0.13 -0.61 0.01\nC -1.26 -0.02 0.21\n"
        "H 2.15 0.03 -0.37\nH 0.92 1.07 -1.11\nH 1.22 1.16 0.63\n"
        "H 0.41 -1.20 0.89\nH 0.11 -1.29 -0.85\nH -1.99 -0.82 0.38\n"
        "H -1.28 0.64 1.08\nH -1.58 0.55 -0.66\n"
    )
    refs["coords_widget"].value = propane
    state["current_xyz_for_copy"] = {"content": propane}
    refs["submit_ff_dd"].value = "gfn2"
    refs["submit_thermal_btn"].value = True

    deadline = _time.time() + 90
    while _time.time() < deadline and state.get("thermal_e0") is None:
        _time.sleep(0.05)
    assert state.get("thermal_e0") is not None, (
        f"the budget found no anchor: {refs['mol_status'].value}")

    refs["submit_relax_btn"].value = True
    refs["submit_cmd_sync"].value = "gfngrab:1:"
    rows = [line.split() for line in gfn.atom_lines(propane)]
    rows[0][1] = f"{float(rows[0][1]) - 0.12:.6f}"
    refs["submit_manip_sync"].value = (
        "11\nDELFIN drag-follow held=0\n"
        + "\n".join(" ".join(r) for r in rows) + "\n")

    deadline = _time.time() + 90
    while _time.time() < deadline and not (
            _json.loads(refs["submit_gfn_frame"].value or "{}").get("frames")):
        _time.sleep(0.05)
    frames = _json.loads(refs["submit_gfn_frame"].value or "{}").get("frames")
    assert frames, (
        "no frame came back with the budget on: "
        + str(refs["mol_status"].value))


def test_a_barrier_is_a_rise_out_of_a_minimum_not_a_height_above_the_start(
        bare_editor):
    """A scan's first point is not necessarily a minimum, and measured against
    it a barrier comes out wrong in whichever direction the start is wrong.

    A push made that unmissable.  Its first point relaxes what the hand posed,
    so every later point sits *below* the start, the highest point on the path
    is the start itself, and the answer came back as "it wants about 3 K" --
    the temperature of no barrier at all, on a path that had just crossed one.

    Measured from the lowest point before the top instead, the two ways of
    walking the same Diels-Alder agree.  Butadiene and ethylene 3.13 A apart
    under GFN2, twenty points each:

        walk the value   top +6.4 kcal/mol at 2.305 A, rise 6.4
        push with force  top +6.3 kcal/mol at 2.364 A, rise 6.3

    Which is the check worth having: the coordinate that was driven and the
    force that was applied are different experiments, and they find the same
    barrier.
    """
    part, _state = bare_editor
    climbed = part._climbed

    # A path that starts at a minimum: the rise is the height.
    assert climbed([0.0, 2.0, 9.0, 4.0]) == (9.0, 9.0)
    # One that starts strained and relaxes into its basin first: the rise is
    # out of the basin, not out of the strain.
    assert climbed([3.0, 0.0, 9.0, 4.0]) == (9.0, 9.0)
    # And a push, whose start is the highest thing on the path: nothing has
    # been climbed, and that is what has to be said rather than a temperature.
    top, rise = climbed([0.0, -4.0, -60.0, -58.0])
    assert top == 0.0 and rise == 0.0
    # The minimum *before* the top, never one after it -- otherwise the fall
    # into the product would be counted as part of the climb.
    assert climbed([0.0, 5.0, -60.0]) == (5.0, 5.0)


def test_under_a_server_method_the_hand_is_a_force_too(bare_editor):
    """Which is where it matters most, and where it was missing.

    The browser's field is refused outright under a GFN method -- a UFF
    relaxation under a molecule whose method box says GFN is a different
    calculation wearing the right label -- so the pull, built on that field,
    did not exist in the one mode the budget and the scan live in.  Dragging
    there went on setting coordinates: the atom was placed, the answer was
    told to meet the value, and there was nothing the chemistry could refuse.

    xtb holds internal coordinates and not positions, so the force is applied
    where the drag can be expressed: the coordinates
    :func:`gfn_optimize.contacts_holding` works out the hand is changing
    become pushes with a ceiling, and where they settle is the answer.
    """
    from delfin.dashboard import gfn_optimize as gfn

    part, _state = bare_editor
    force = part._pull_force
    slider = part.submit_pull_slider

    # Zero is the rigid hand, and it says so by not being a force at all.
    slider.value = 0.0
    assert force() is None
    # Otherwise a share of what a bond holds -- one number for a C-C (112), a
    # C-H (98) and a C-O (120), measured by pushing until each gives way.
    slider.value = 1.0
    assert force() == pytest.approx(gfn.A_BOND_HOLDS)
    slider.value = 0.5
    assert force() == pytest.approx(gfn.A_BOND_HOLDS / 2)

    # And the coordinates the hand changed are turned into forces, held no
    # further than a reach from where they stand.
    pushed = gfn.as_pushes(
        [{'kind': 'distance', 'atoms': [0, 1], 'value': 4.0, 'mode': 'drag'}],
        'reference', 22.0, value_of=lambda _x, _e: 2.0)
    assert pushed[0]['mode'] == 'push'
    assert pushed[0]['value'] == pytest.approx(2.0 + gfn.PUSH_REACH)
    # Two reaches out, so twice as hard: the hand grows with the drag while
    # what it asks for stays within reach.
    assert pushed[0]['force'] == pytest.approx(gfn.push_constant(44.0))
    # Asking for less than the reach is asking for exactly that, at the
    # strength it was set to.
    near = gfn.as_pushes(
        [{'kind': 'distance', 'atoms': [0, 1], 'value': 2.4, 'mode': 'drag'}],
        'reference', 22.0, value_of=lambda _x, _e: 2.0)
    assert near[0]['value'] == pytest.approx(2.4)
    assert near[0]['force'] == pytest.approx(gfn.push_constant(22.0))


def test_the_temperature_says_how_hard_the_hand_may_pull(bare_editor):
    """The thermal limit made into something that cannot be got round.

    Before this the budget could only refuse a geometry after the hand had
    already made it -- the ring was open, and what came back was that it
    should not have been.  A force applied over the reach does work, so the
    most the hand may pull with is what the ceiling can pay for, and a
    deformation the temperature cannot afford simply does not happen.

    A temperature grants an energy, and that is the whole of what it says.
    Steepness follows from it on its own: a steep part of the surface spends
    the budget in a short distance, so at a low temperature a steep path
    simply does not go far, and there is nothing left for a force ceiling to
    add.

    It capped the force as well for a while, derived from the ceiling over a
    chosen length -- and that needs a length no temperature supplies, and it
    forbade what the temperature allows: sized as a distance it left the hand
    too weak to turn a torsion, so a molecule could not be put into its own
    conformers at room temperature.

    What enforces the temperature is the wall, which prices the structure that
    was actually reached and hands back the last one inside the budget.  That
    is exact, coordinate-independent, and needs no length at all.
    """
    from delfin.dashboard import gfn_optimize as gfn

    part, _state = bare_editor
    part.submit_pull_slider.value = 3.0
    part.submit_thermal_btn.value = True
    part.submit_temperature.value = 298.15

    # Nothing caps the hand, at any temperature: the slider is the hand and
    # the wall is the limit, and the two do not have to agree about anything.
    assert part._pull_most() is None
    part.submit_temperature.value = 1500.0
    assert part._pull_most() is None
    part.submit_thermal_btn.value = False
    assert part._pull_most() is None

    # What the temperature is worth as a slope is still said, because that is
    # the part of it a drag can be felt against -- said beside the hand's own
    # setting rather than as a cap on it.
    from delfin.dashboard.structure_editor import thermal_ceiling
    room = gfn.push_force_for(thermal_ceiling(298.15, 3600.0))
    assert room == pytest.approx(44.6, abs=2.0), room
    hot = gfn.push_force_for(thermal_ceiling(1500.0, 3600.0))
    assert hot == pytest.approx(234.0, abs=6.0), hot
    assert 'That is a slope of about ' in EDITOR_SOURCE


def test_the_page_sends_the_wish_and_draws_the_answer(bare_editor):
    """Two different things the moment the hand is a force.

    The page used to move the atom itself and name it as held, and whoever
    answered had to put it back exactly there -- so the picture showed the
    cursor's geometry whatever the calculation said.  Under a pull it moves
    nothing: it accumulates where the hand *wants* the atom, sends that in
    place of the coordinate so the kernel can see what is being asked for,
    and draws only what comes back.
    """
    from delfin.dashboard.molecule_viewer import submit_manip_bootstrap_js

    js = submit_manip_bootstrap_js()
    # The wish is clamped to the reach before it is sent -- the same clamp the
    # browser's engine applies, so the hand has one ceiling and not two, and
    # so what travels is a geometry rather than a point five angstroms inside
    # somebody else's atom.
    assert 'function pullWishes(scopeKey, viewer)' in js
    assert 'var f = (d > PULL_REACH) ? PULL_REACH / d : 1;' in js
    assert 'serializeXyz(viewer, note,' in js
    assert 'function serializeXyz(viewer, header, swap)' in js
    assert 'var p = (swap && swap[i]) ? swap[i] : a;' in js

    # And the pull is set up before the engine is asked about, because under a
    # server method there is no engine on the page at all.
    begin = js.split('function ffBeginDrag(')[1].split('\n    }')[0]
    assert begin.index('state.ffPull =') < begin.index('if (!ffEnabled(state))')

    # The playback draws the pulled atoms rather than leaving them alone.
    source = EDITOR_SOURCE
    assert "if(st&&st.ffPull) return [];" in source
    # And the kernel lays its answer onto what is *not* held, so the molecule
    # stays where it is and only what was pulled has moved.  Worked out before
    # the budget is asked about the step, because the budget has to be asked
    # about the geometry that is going to survive it.
    assert 'laid = _gfn.settle_onto(' in source
    assert 'reached = laid' in source
    assert 'rest = [i for i in range(count) if i not in grabbed]' in source

    # Only where there is something to push, though.  The answer owning the
    # atom and no force acting on it is a free relaxation drawn over the drag,
    # which undoes it on every step -- so with no coordinate to push, or under
    # a method that has none to give, the hand stays a placement.
    assert 'if pull is not None and contacts:' in source
    assert ('pull = (_pull_force()\n'
            '                            if not stale '
            'and not _surff.placing(method)\n'
            '                            else None)') in source


def test_without_the_budget_the_hand_is_the_users_alone(bare_editor):
    """Nothing else may quietly limit a drag.

    With the budget off there is no temperature to answer to, so the slider is
    the whole story: its top is three times what a bond holds and takes any
    structure apart, and zero is the rigid hand that places an atom outright.
    With the budget on, the temperature is the ceiling and the slider can only
    ask for less than it -- a ceiling, not a setting that fights the user.

    And the two agree at the default.  It opened at a tenth of a bond, which
    is gentler than the budget's own hand at room temperature, so switching
    the budget *on* made the drag stronger.  A ceiling that strengthens what
    it limits is not a ceiling.
    """
    from delfin.dashboard import gfn_optimize as gfn
    from delfin.dashboard.molecule_viewer import submit_manip_bootstrap_js

    part, _state = bare_editor
    force, most = part._pull_force, part._pull_most
    slider = part.submit_pull_slider
    part.submit_thermal_btn.value = False

    # The whole range, and nothing at all between the slider and the drag.
    slider.value = 3.0
    assert force() == pytest.approx(3.0 * gfn.A_BOND_HOLDS)
    assert force() > 2 * gfn.A_BOND_HOLDS, "the top has to take things apart"
    assert most() is None, "and nothing may cap it"
    slider.value = 0.0
    assert force() is None, "zero is the rigid hand"

    # The default is what room temperature is worth as a slope, so the two
    # are the same hand and switching the budget on is not felt as a change
    # of feel.
    slider.value = 0.4
    assert force() == pytest.approx(gfn.push_force_for(22.3), rel=0.06)

    # And the budget does not move the hand at all -- it limits the energy,
    # which the wall enforces on what was actually reached.
    part.submit_thermal_btn.value = True
    part.submit_temperature.value = 298.15
    assert force() == pytest.approx(0.4 * gfn.A_BOND_HOLDS)
    assert most() is None
    slider.value = 3.0
    assert force() == pytest.approx(3.0 * gfn.A_BOND_HOLDS)

    # And the slider opens there.
    source = EDITOR_SOURCE
    assert 'value=0.4, min=0.0, max=3.0, step=0.05,' in source
    assert 'var DEFAULT_PULL_SHARE = 0.4;' in submit_manip_bootstrap_js()


def test_moving_an_atom_and_pulling_on_one_are_both_offered(bare_editor):
    """Two questions, so two settings -- not one behaviour that replaced
    another.

    Moving is the older hand and it is not a worse one: the atom goes exactly
    where the cursor puts it and the rest settles around it.  That is what
    placing something *is*, and it is the right tool for building -- putting a
    ligand where you want it, closing a ring, setting up a geometry to start
    from.  A force cannot do that, because the whole point of a force is that
    the chemistry gets a say.

    Pulling is the right tool for asking: drag, and how far the atom gets is
    the answer.
    """
    part, _state = bare_editor
    hand, force = part.submit_hand_dd, part._pull_force

    # Pulling: the slider is the hand and it is on screen.
    hand.value = 'pull'
    part.submit_pull_slider.value = 0.4
    assert force() == pytest.approx(0.4 * 110.0, rel=0.01)
    assert part.submit_pull_slider.layout.display == ''

    # Moving: not a force at all, which is what None says -- the coordinate is
    # set and whoever is calculating is told to meet it.
    hand.value = 'move'
    assert force() is None
    # And the slider belongs to the other hand, so it goes away with it.
    assert part.submit_pull_slider.layout.display == 'none'
    # The page is told the same thing, and by the same number it uses itself:
    # zero is the rigid hand there as it is here, so the two sides never
    # disagree about which one is in the user's hand.
    assert part._hand_share() == 0.0
    hand.value = 'pull'
    assert part._hand_share() == pytest.approx(0.4)

    source = EDITOR_SOURCE
    assert 'submit_hand_dd = widgets.Dropdown(' in source
    assert "('move the atom', 'move')" in source
    assert 'def on_submit_hand_changed(change):' in source
    assert "submit_hand_dd.observe(on_submit_hand_changed" in source
    # Every place that tells the page about the hand goes through the one
    # function, or one of them would keep sending the slider on its own.
    assert source.count('setPullStrength(') == 3
    assert source.count('_hand_share()') == 4


def test_a_drag_keeps_up_and_the_top_of_the_slider_means_keep_up(bare_editor):
    """Two ways the picture fell behind what had been computed.

    A drag queued its answers and drew them at the slider's pace, and then
    dropped whatever was still queued when the hand let go -- which is the
    springing back, and is why it looks more alive the moment the mouse is
    up.  A drag is not a replay: a frame held back during one is a frame the
    picture is behind the hand by, so while the hand is down the player runs
    live whatever the slider says.

    And the top of the slider was 60 frames a second, which is one frame per
    animation frame -- so a burst of thirty answers put the picture half a
    second behind and it never caught up.  The top is not a speed, it is
    "keep up": zero, which the page reads as everything that has arrived,
    this frame.
    """
    part, _state = bare_editor
    sent = []
    part.submit_play_speed.value = int(part.submit_play_speed.max)
    # What the page is told at the top, and what it is told below it.
    from delfin.dashboard import structure_editor as _se
    source = EDITOR_SOURCE
    assert "asked >= int(submit_play_speed.max)" in source
    assert "pace = (0 if asked" in source
    assert 'The picture keeps up with the calculation' in source

    # The player itself: a hand on the structure is live, and zero drains the
    # whole queue in one frame rather than dividing by it.
    assert "'    if(play.held) return 0;" in source
    assert "if(play.pace!==undefined&&play.pace!==null) return play.pace;" in source
    assert "'      if(ms<=0){" in source
    assert "play.last=play.queue[play.queue.length-1];" in source
    # And the drain counts every frame it skipped past, or the count that
    # decides which frame a grab keeps would drift.
    assert "play.shown=(play.shown||0)+play.queue.length;" in source
    assert sent == []


# ---------------------------------------------------------------------------
# the player, driven
# ---------------------------------------------------------------------------
#
# There is no browser on the machine these were written on, and the player is
# the one part of the editor a unit test cannot reach by calling a function:
# it lives on an animation frame, reads a widget value off the DOM and writes
# positions into 3Dmol.  So it is run in node over a page that is faked down
# to the last method it touches, with the clock turned by hand a frame at a
# time.  What it draws is recorded: a frame here is three numbers whose first
# is the frame's index in the run, so the position handed to setPositions *is*
# the index that was drawn, and a whole run comes back as a list of numbers
# that can be read.

_needs_node = pytest.mark.skipif(not shutil.which("node"),
                                 reason="node not installed")

_PAGE_JS = r"""
'use strict';
const fs = require('fs');
const playerSrc = fs.readFileSync(process.argv[2], 'utf8');
const spec = JSON.parse(fs.readFileSync(process.argv[3], 'utf8'));
const SCOPE = spec.scope;

class FakeField {
  constructor(tag) { this._v = ''; this.tagName = tag || 'TEXTAREA'; }
  get value() { return this._v; }
  set value(x) { this._v = x; }
  dispatchEvent() { return true; }
  querySelector() { return null; }
}

const frameField = new FakeField('TEXTAREA');
const wallField = new FakeField('TEXTAREA');
const cmdInput = new FakeField('TEXTAREA');
const cmdWrap = { tagName: 'DIV', querySelector: () => cmdInput };

const flags = { follow: false, optimise: true, all: false, climb: false };
const button = (name) => ({
  tagName: 'BUTTON',
  classList: { contains: (c) => c === 'mod-active' && flags[name] },
});
const followHolder = { tagName: 'DIV', querySelector: () => button('follow') };
// Three toggles wear the switch class -- Optimize, Optimize all and Climb to
// TS -- and the page asks all of them whether a walk still has a switch
// behind it.  A page faked down to one of them cannot tell a rule that reads
// every switch from one that reads the first.
const switchNames = ['optimise', 'all', 'climb'];

const root = {
  querySelectorAll(sel) {
    if (sel.indexOf('submit-gfn-frame') >= 0) return [frameField];
    if (sel.indexOf('submit-gfn-wall') >= 0) return [wallField];
    if (sel.indexOf('submit-cmd-sync') >= 0) return [cmdWrap];
    if (sel.indexOf('submit-gfn-follow') >= 0) return [followHolder];
    if (sel.indexOf('submit-optimize-switch') >= 0)
      return switchNames.map((n) => ({ tagName: 'DIV',
                                       querySelector: () => button(n) }));
    return [];
  },
  querySelector(sel) {
    const many = root.querySelectorAll(sel);
    return many.length ? many[0] : null;
  },
};

const drawn = [];
// When each of those was drawn.  Smoothness is not how many frames come out
// but how evenly they are spaced and how far the picture moves in each one,
// and neither can be read off the values alone.
const stamps = [];
const notes = [];
let pushes = 0;
let pending = null;
let tick = 0;
let now = 0;

global.window = {
  requestAnimationFrame(cb) { pending = cb; },
  HTMLTextAreaElement: FakeField,
  HTMLInputElement: FakeField,
  _submitManipStateByScope: {},
  __delfinSubmitManip: {
    // The first number is the frame's index in the run for the tests that
    // number their frames, and the whole array for the ones that hand over
    // real coordinates and measure the geometry that was drawn.
    setPositions(scope, out) {
      drawn.push(spec.whole ? Array.prototype.slice.call(out) : out[0]);
      stamps.push(now);
      return true;
    },
    pushXyz() { pushes += 1; return true; },
    setThermalWall() {},
  },
};
global.document = {
  querySelectorAll() { return [root]; },
  querySelector() { return null; },
};
global.Event = class Event { constructor(kind) { this.type = kind; } };
Object.defineProperty(cmdInput, 'value', {
  get() { return this._v; },
  set(x) { this._v = x; notes.push(x); },
});

eval(playerSrc);
const play = global.window.__delfinGfnPlay[SCOPE];

const byTick = new Map();
for (const ev of spec.events || []) {
  if (!byTick.has(ev.tick)) byTick.set(ev.tick, []);
  byTick.get(ev.tick).push(ev);
}

const STEP = 1000 / 60;
for (tick = 0; tick < spec.ticks; tick += 1) {
  now = tick * STEP;
  for (const ev of byTick.get(tick) || []) {
    if (ev.payload !== undefined) frameField.value = JSON.stringify(ev.payload);
    if (ev.grab !== undefined) {
      // movedEnough tells a drag from a tap: a press that has not passed
      // the slop has moved nothing, and the player leaves it alone.  A grab
      // in these events means a hand that is moving the structure.
      global.window._submitManipStateByScope[SCOPE] = ev.grab
        ? { drag: { kind: 'translate', targets: [],
                    movedEnough: ev.grab !== 'tap' } } : null;
    }
    if (ev.follow !== undefined) flags.follow = ev.follow;
    if (ev.optimise !== undefined) flags.optimise = ev.optimise;
    if (ev.all !== undefined) flags.all = ev.all;
    if (ev.climb !== undefined) flags.climb = ev.climb;
    if (ev.pace !== undefined) play.pace = ev.pace;
  }
  const cb = pending;
  pending = null;
  if (cb) cb(now);
}

process.stdout.write(JSON.stringify({
  drawn, stamps, pushes, notes,
  play: { seen: play.seen, run: play.run, shown: play.shown,
          queue: play.queue.length, pace: play.pace,
          stopped: play.stopped || 0 },
}));
"""


class _Window:
    """What ``_push_frames`` sends: a window starting where the last began.

    Every frame therefore goes out in two consecutive writes, which is the
    insurance against a read the page was too busy to make.
    """

    def __init__(self, run, offset=0):
        self.run = run
        self.offset = offset
        self.start = 0
        self.end = 0

    def push(self, walked, final=False):
        start = self.start
        self.start = self.end
        self.end = walked
        out = {'run': self.run, 'from': start,
               'frames': [[self.offset + i, 0, 0] for i in range(start, walked)]}
        if final:
            out['final'] = 1
        return out


def _drive(tmp_path, program, events, ticks=200, cap=None, whole=False):
    """Turn the clock by hand and report what the player drew.

    With *whole*, what comes back is every coordinate of every drawn geometry
    rather than the frame number -- which is what a test about bond lengths
    needs and what one about cadence does not.
    """
    import json
    import re
    import subprocess

    if cap is not None:
        program = program.replace('100000', str(cap))
    scope = re.search(r'var scope="([^"]+)"', program).group(1)
    player = tmp_path / 'player.js'
    player.write_text(program, encoding='utf-8')
    page = tmp_path / 'page.js'
    page.write_text(_PAGE_JS, encoding='utf-8')
    spec = tmp_path / 'spec.json'
    spec.write_text(json.dumps(
        {'scope': scope, 'ticks': ticks, 'events': events, 'whole': whole}),
        encoding='utf-8')
    done = subprocess.run(
        ['node', str(page), str(player), str(spec)],
        capture_output=True, text=True, timeout=120)
    assert not done.returncode, done.stderr
    return json.loads(done.stdout)


def _reached(drawn):
    """The frames the structure actually arrived at.

    The player interpolates between two frames to make the motion continuous,
    so most of what it draws is a position between two computed geometries.
    Only the whole numbers are frames of the trajectory.
    """
    return [v for v in drawn if float(v).is_integer()]


def _never_goes_back(drawn):
    """No frame is drawn after a later one has been: no jump back, no replay."""
    return all(b >= a for a, b in zip(drawn, drawn[1:]))


@pytest.fixture
def player_program(tmp_path):
    """The player as one script, ready to run.

    ``player_js`` starts inside the function for the sake of the tests that
    read it as text; this is the whole part, which is what node needs.
    """
    pytest.importorskip("ipywidgets")
    from delfin.dashboard import tab_submit

    for name in ("calc", "archive", "office"):
        (tmp_path / name).mkdir()
    ctx = DashboardContext(
        calc_dir=tmp_path / "calc",
        archive_dir=tmp_path / "archive",
        office_dir=tmp_path / "office",
    )
    ctx.run_js = lambda _script: None
    tab_submit.create_tab(ctx)
    part, = [one for one in ctx.init_js_parts if '__delfinGfnPlay' in one]
    return part


@_needs_node
def test_a_run_is_walked_once_from_end_to_end(player_program, tmp_path):
    """Forty frames arriving in four bursts, drawn at twelve a second.

    Driven in node, the clock turned a frame at a time: the whole path comes
    out in order, every frame once, and the last frame of the run is the one
    the picture is left on -- which is the geometry the coordinate box holds,
    so the next drag starts from what is on the screen.
    """
    events = [{'tick': 0, 'pace': 33}]
    window = _Window(1)
    for at, walked in ((6, 10), (12, 20), (18, 30), (24, 40)):
        events.append({'tick': at, 'payload': window.push(walked)})
    events.append({'tick': 30, 'payload': window.push(40, final=True)})

    got = _drive(tmp_path, player_program, events)
    assert _reached(got['drawn']) == list(range(40))


@_needs_node
def test_a_stop_does_not_walk_the_tail_of_the_run_it_stopped(
        player_program, tmp_path):
    """Stop, and the last thing the page hears from that run is the halt.

    A worker is told to stop between two xtb rounds, so it has frames computed
    and not yet written when it hears -- and it writes them.  The halt used to
    set the count of frames already seen from the halt payload, which carries
    none, so that late write looked like a run beginning: its window was taken
    up from the front and walked out over a picture that had already passed
    it.

    Driven in node with the picture caught up to frame 69 at the moment of the
    Stop, the last write in flight covering frames 56 to 69::

        before  ... 66, 67, 68, 69, 69, 56, 57, 58, ... 68, 69
        after   ... 66, 67, 68, 69

    -- the jump back to 56 and the tail of the trajectory a second time, which
    is what "es springt zurueck und nochmal Trajektorie" was.
    """
    events = [{'tick': 0, 'pace': 17}]
    window = _Window(1)
    for at, walked in ((4, 20), (30, 40), (55, 56), (75, 70)):
        events.append({'tick': at, 'payload': window.push(walked)})
    events += [
        {'tick': 95, 'payload': {'run': 1, 'halt': 1, 'frames': []}},
        {'tick': 100, 'payload': window.push(70, final=True)},
    ]

    got = _drive(tmp_path, player_program, events)
    reached = _reached(got['drawn'])
    assert _never_goes_back(got['drawn']), reached
    assert max(reached) == 69
    # Every frame once: the tail is not walked a second time.
    assert sorted(set(reached)) == sorted(set(range(70)) & set(reached))
    assert reached.count(69) == 1
    assert got['play']['stopped'] == 1


@_needs_node
def test_a_stop_with_the_picture_behind_stays_where_it_stopped(
        player_program, tmp_path):
    """The same Stop, with the pace set below the rate the frames arrive at.

    Where the picture has got to is where the user is, so a Stop keeps that
    frame and not the ones xtb had run on to.  Measured, stopping with the
    picture at frame 19 of 70::

        before  ... 17, 18, 19, 19, 56, 57, ... 69
        after   ... 17, 18, 19

    The forward jump is the same fault as the backward one: the count of what
    had been seen was thrown away, so a window from the middle of the run
    looked new.
    """
    events = [{'tick': 0, 'pace': 33}]
    window = _Window(1)
    for at, walked in ((4, 20), (8, 40), (12, 56), (16, 70)):
        events.append({'tick': at, 'payload': window.push(walked)})
    events += [
        {'tick': 44, 'payload': {'run': 1, 'halt': 1, 'frames': []}},
        {'tick': 50, 'payload': window.push(70, final=True)},
    ]

    got = _drive(tmp_path, player_program, events)
    reached = _reached(got['drawn'])
    assert _never_goes_back(got['drawn']), reached
    assert max(reached) == 19, reached


def _after(got, when_ms):
    """The frames drawn after that moment on the simulated clock."""
    return [value for value, at in zip(got['drawn'], got['stamps'])
            if at > when_ms]


def _a_walk_and_a_stop(*, switch, at_tick=40, halt=True, pace=83):
    """One walk of eighty frames, and its own switch coming up at *at_tick*.

    The same payloads whichever switch is behind them, because that is the
    thing being tested: a climb and a minimisation are one path walked in two
    directions, and the page has no business telling them apart.
    """
    events = [{'tick': 0, 'pace': pace, 'optimise': switch == 'optimise',
               'climb': switch == 'climb'}]
    window = _Window(1)
    for at, walked in ((4, 20), (10, 40), (16, 60), (22, 80)):
        events.append({'tick': at, 'payload': window.push(walked)})
    events.append({'tick': at_tick, switch: False})
    if halt:
        # The kernel hears a step later than the page does and says so.
        events.append({'tick': at_tick + 2,
                       'payload': {'run': 1, 'halt': 1, 'frames': []}})
    # And the write the stopped run still had in hand, arriving after both.
    events.append({'tick': at_tick + 6, 'payload': window.push(80, final=True)})
    return events


@_needs_node
def test_a_stop_of_the_climb_is_the_stop_a_minimisation_gets(
        player_program, tmp_path):
    """The same eighty frames, stopped by Climb to TS and by Optimize.

    "Ein Stop von Climb to TS laesst die ganze restliche Trajektorie noch
    nachspielen."  It did, and for one reason: the page abandons a queue when
    the switch behind it goes up, and the only switch it knew about was
    Optimize.  The climb therefore had to mark its frames as a followed hand
    to survive at all -- and a followed hand is exactly the thing that is
    never abandoned, so nothing stopped it.  The kernel said nothing either:
    the minimisation writes a halt when it notices the switch, and the climb
    had no such line.

    Driven in node, both switches taken up at the same tick over the same
    path, at twelve frames a second::

        Optimize     ... 10, 11, 12, 13   and nothing after
        Climb to TS  ... 10, 11, 12, 13   and nothing after

    Read as frame numbers rather than as counts, because "the rest played out"
    is a statement about which frames were drawn.
    """
    stop_ms = 40 * (1000.0 / 60.0)
    traces = {}
    for switch in ('optimise', 'climb'):
        got = _drive(tmp_path, player_program,
                     _a_walk_and_a_stop(switch=switch), ticks=400)
        traces[switch] = got
        reached = _reached(got['drawn'])
        assert _never_goes_back(got['drawn']), reached
        assert not _reached(_after(got, stop_ms)), (
            f'{switch}: the rest of the trajectory played out -- '
            f'{_reached(_after(got, stop_ms))}')
        assert got['play']['stopped'] == 1, switch
        assert got['play']['queue'] == 0, switch

    assert (_reached(traces['optimise']['drawn'])
            == _reached(traces['climb']['drawn'])), (
        'the same path stopped at the same moment drew two different things')


@_needs_node
def test_the_page_stops_the_climb_before_the_kernel_can_say_anything(
        player_program, tmp_path):
    """The halt is the second of two answers, not the only one.

    The page reads the toggle itself, which is instant; the kernel's halt is a
    round trip behind it.  Both have to be enough on their own, or a Stop is
    only as good as whichever arrives -- so this drives the climb's switch
    with no halt written at all.
    """
    stop_ms = 40 * (1000.0 / 60.0)
    got = _drive(tmp_path, player_program,
                 _a_walk_and_a_stop(switch='climb', halt=False), ticks=400)
    assert not _reached(_after(got, stop_ms)), _reached(_after(got, stop_ms))
    assert got['play']['queue'] == 0


@_needs_node
def test_the_slider_reaches_the_climb_exactly_as_it_reaches_a_minimisation(
        player_program, tmp_path):
    """"Und Speed brauchen wir auch."

    The climb's frames were marked as a followed hand, and that mark means
    something to the player: a hand is paced by how fast xtb answers, because
    no setting makes xtb answer faster.  A walked path is not, and the climb
    is a walked path.  Measured over one recorded release at the top of the
    slider, before this: the minimisation drew 56 frames in 3 draws with
    nothing ever in hand, the climb drew 113 in 71 and always had 1 to 4
    waiting -- one frame an animation frame, which is the arrival rate and not
    "everything that has arrived".

    Both ends of the slider, both switches, the same payloads: what is drawn
    has to be the same list at the same moments.
    """
    for pace in (83, 0):                        # Speed 12, and Speed 60
        got = {}
        for switch in ('optimise', 'climb'):
            got[switch] = _drive(
                tmp_path, player_program,
                _a_walk_and_a_stop(switch=switch, at_tick=300, pace=pace),
                ticks=400)
        assert got['optimise']['drawn'] == got['climb']['drawn'], (
            f'pace {pace}: the climb is drawn differently from the '
            f'minimisation over the same frames')
        assert got['optimise']['stamps'] == got['climb']['stamps'], (
            f'pace {pace}: the same frames were drawn at different moments')

    # And the two ends of the slider are two different pictures, or the
    # setting is not doing anything at all.  At the top there is never
    # anything in hand; at twelve a second the picture is behind on purpose.
    quick = _drive(tmp_path, player_program,
                   _a_walk_and_a_stop(switch='climb', at_tick=300, pace=0),
                   ticks=40)
    slow = _drive(tmp_path, player_program,
                  _a_walk_and_a_stop(switch='climb', at_tick=300, pace=83),
                  ticks=40)
    assert quick['play']['queue'] == 0, quick['play']
    assert slow['play']['queue'] > 20, slow['play']
    assert quick['play']['shown'] > slow['play']['shown'] * 3, (
        quick['play'], slow['play'])


@_needs_node
def test_a_run_started_by_optimise_all_is_not_read_as_a_switch_left_up(
        player_program, tmp_path):
    """Three toggles wear the switch class and the page read the first.

    inScope answers with the first element it finds, so "is a switch down"
    was always a question about Optimize.  A path walked by Optimize all --
    or, since this landed, by Climb to TS -- therefore read as a run whose
    switch was up, and the page threw its queue away as soon as it had queued
    any of it.
    """
    events = [{'tick': 0, 'pace': 83, 'optimise': False, 'all': True}]
    window = _Window(1)
    for at, walked in ((4, 20), (10, 40)):
        events.append({'tick': at, 'payload': window.push(walked)})
    events.append({'tick': 16, 'payload': window.push(40, final=True)})

    got = _drive(tmp_path, player_program, events, ticks=400)
    assert _reached(got['drawn'])[-1] == 39, _reached(got['drawn'])[-4:]
    assert got['play']['queue'] == 0


@_needs_node
def test_a_new_run_lands_the_old_one_and_then_only_goes_forward(
        player_program, tmp_path):
    """A second run starting while the first is still queued.

    The run that is ending is landed on its last frame first -- dropped where
    the picture had got to, the viewer and the kernel hold different
    geometries and the next drag hands back one that is behind.  After that
    nothing of the old run may be drawn again.

    The two runs are given frame numbers a hundred apart here, so a single
    reading of the trace answers both questions: nothing goes backwards, and
    the old run's last frame is drawn before the new run's first.
    """
    events = [{'tick': 0, 'pace': 100}]
    first = _Window(1)
    for at, walked in ((6, 10), (12, 20), (18, 30)):
        events.append({'tick': at, 'payload': first.push(walked)})
    second = _Window(2, offset=100)
    for at, walked in ((30, 8), (36, 16)):
        events.append({'tick': at, 'payload': second.push(walked)})

    got = _drive(tmp_path, player_program, events, ticks=260)
    reached = _reached(got['drawn'])
    assert _never_goes_back(got['drawn']), reached
    assert 29 in reached, "the run that ended was not landed on its last frame"
    assert reached[-1] == 115, reached


@_needs_node
def test_a_hand_on_the_structure_is_not_painted_over_by_the_run_it_ended(
        player_program, tmp_path):
    """Taking hold of an atom abandons the run under it, frames and all.

    The kernel says so -- a run number the page has never seen, carrying
    nothing, marked abandoned -- and it says it while the mouse is still down.
    Two things went wrong there.  The player stopped reading the moment a hand
    landed unless Relax was on, so it never heard; and the write the worker
    still had in hand arrived afterwards under the *old* run number, which
    the player read as a run beginning.

    Driven in node, a hand landing at frame 2 of a sixty-frame relaxation::

        before  0, 1, 2, 60, 61, 62, ... 69
        after   0, 1, 2

    Sixty-seven frames of a relaxation of a structure that no longer existed,
    walked across the user's drag.
    """
    events = [{'tick': 0, 'pace': 100}]
    window = _Window(1)
    for at, walked in ((6, 20), (12, 40), (18, 60)):
        events.append({'tick': at, 'payload': window.push(walked)})
    events += [
        {'tick': 24, 'grab': True},
        {'tick': 25, 'payload': {'run': 2, 'frames': [], 'abandoned': 1}},
        # the worker's last write, arriving after it was abandoned
        {'tick': 28, 'payload': window.push(70, final=True)},
        {'tick': 60, 'grab': False},
    ]

    got = _drive(tmp_path, player_program, events)
    reached = _reached(got['drawn'])
    assert _never_goes_back(got['drawn']), reached
    assert max(reached) <= 2, reached
    assert got['play']['run'] == 2


@_needs_node
def test_a_tap_on_an_atom_does_not_cut_the_run_a_grab_cuts(
        player_program, tmp_path):
    """A press that moved nothing is not a hand on the structure.

    The frame loop turns one predicate into two messages -- gfngrab when it
    goes up, gfnfree when it comes down -- and neither is an observation: the
    grab interrupts whatever is running and the release arms it again.  So a
    press and a release a tenth of a second apart cut a relaxation or a climb
    and started it over, and nothing on the screen connected that to the click.

    Any click always did that.  It stops being an accident now that a press
    which does not move is a gesture the user makes on purpose -- it is how the
    atom a climb is aimed at gets named -- so it happens while a walk is
    running, and often.

    The same sixty-frame relaxation as above, driven twice: once with a tap in
    the middle of it and once with a hand that really moved.  The hand throws
    the queue away and stops the picture where it landed; the tap does neither.
    """
    events = [{'tick': 0, 'pace': 100}]
    window = _Window(1)
    for at, walked in ((6, 20), (12, 40), (18, 60)):
        events.append({'tick': at, 'payload': window.push(walked)})
    events += [{'tick': 24, 'grab': 'tap'}, {'tick': 30, 'grab': False}]

    tap = _drive(tmp_path, player_program, events)
    # The same events with a hand that really moved, which is the control: the
    # queue is thrown away at the grab and the picture stops where the hand
    # landed.  Read as a pair, because what is under test is the difference
    # between the two presses and not the absolute number either one draws.
    moved = events[:-2] + [{'tick': 24, 'grab': True},
                           {'tick': 30, 'grab': False}]
    hand = _drive(tmp_path, player_program, moved)

    assert hand['play']['queue'] == 0, 'a grab throws away what is past it'
    assert max(_reached(hand['drawn'])) <= 2, hand['drawn']
    # The tap does none of that: nothing is thrown away and the relaxation
    # goes on being drawn straight through it.
    assert max(_reached(tap['drawn'])) > 2, tap['drawn']


@_needs_node
def test_the_queue_ceiling_drops_the_oldest_and_counts_what_it_dropped(
        player_program, tmp_path):
    """A pace far below the rate frames arrive at, with the ceiling lowered.

    The ceiling is a hundred thousand frames, far above any real path, so it
    is lowered to ten here to reach it at all.  Two things have to hold: what
    goes is the *oldest*, because the newest frame is where the calculation
    actually is; and the count of where the picture stands moves on by as many
    as were dropped, because that count is what a grab hands the kernel as the
    frame to keep.

    It did not.  Measured over eighty frames at one a second, the picture
    stood at frame 70 and reported frame 1 -- so taking hold of an atom would
    have cut the run 69 frames behind what was on the screen.
    """
    events = [{'tick': 0, 'pace': 1000}]
    window = _Window(1)
    for at, walked in ((6, 20), (12, 40), (18, 60), (24, 80)):
        events.append({'tick': at, 'payload': window.push(walked)})

    got = _drive(tmp_path, player_program, events, ticks=120, cap=10)
    reached = _reached(got['drawn'])
    assert _never_goes_back(got['drawn']), reached
    assert max(reached) == 70, reached
    # A count, not an index: the kernel reads it as walked[shown-1], so the
    # picture standing on path position 70 is the 71st frame drawn.  The first
    # frame of a run used to be drawn without being counted, which is what put
    # the two one apart everywhere.
    assert got['play']['shown'] == max(reached) + 1, (
        "the frame the picture stands on is not the one it would report")


@_needs_node
def test_the_top_of_the_slider_takes_everything_that_has_arrived(
        player_program, tmp_path):
    """Speed 60 has to mean the fastest the machine can go, and it did not.

    The pace reached the page through run_js alone, and run_js clears its
    output before it displays -- so the one write that carries it races the
    start-up script that builds the player, and a page that lost that race ran
    at the built-in 55 ms a frame whatever the slider said.  It rides on the
    frames now, and the player is built holding the slider's setting to begin
    with.

    Measured over one second of clock with six hundred frames arriving in it
    -- ten every animation frame, which is a GFN-FF relaxation of something
    small:

    =========================================  ========  =======  ======
    the pace                                   consumed  drawn to  queued
    =========================================  ========  =======  ======
    never arrived (the built-in pacing)             600      121     478
    arrived                                         600      599       0
    =========================================  ========  =======  ======

    112 frames a second against 554: the picture was 478 frames behind the
    calculation after one second and losing ground.
    """
    events = []
    window = _Window(1)
    made = 0
    for at in range(4, 64):
        made += 10
        payload = window.push(made)
        payload['pace'] = 0             # the top of the slider, on the payload
        events.append({'tick': at, 'payload': payload})

    got = _drive(tmp_path, player_program, events, ticks=66)
    reached = _reached(got['drawn'])
    assert _never_goes_back(got['drawn'])
    assert got['play']['seen'] == 600
    assert got['play']['queue'] == 0, "the queue is not being drained"
    assert max(reached) == 599, "the picture is behind the calculation"


@_needs_node
def test_the_player_starts_at_the_pace_the_slider_is_already_set_to(
        player_program, tmp_path):
    """Nothing has been sent yet, and the setting still applies.

    The player used to be built with no pace at all and wait to be told, so
    the first run after a page load was drawn at the built-in 55 ms a frame
    however the slider stood.
    """
    got = _drive(tmp_path, player_program, [], ticks=2)
    assert got['play']['pace'] == 83, "the slider's default is twelve a second"


@_needs_node
def test_a_write_from_a_run_the_page_has_left_is_refused(
        player_program, tmp_path):
    """Run numbers only go up, so anything older is stale by definition.

    Three writers keep the run number they started with and answer long after
    -- a hand being followed, the settle after a release, and the scan.  A
    late write naming a run the page has already left used to read as a run
    *beginning*: the player reset and walked the abandoned path over whatever
    had replaced it.
    """
    events = [{'tick': 0, 'pace': 33}]
    second = _Window(2, offset=100)
    events.append({'tick': 4, 'payload': second.push(6)})
    stale = _Window(1)
    events.append({'tick': 20, 'payload': stale.push(40)})

    got = _drive(tmp_path, player_program, events, ticks=120)
    reached = _reached(got['drawn'])
    assert _never_goes_back(got['drawn']), reached
    assert min(reached) >= 100, reached
    assert got['play']['run'] == 2


def test_every_frame_writer_asks_whether_its_run_is_still_the_one():
    """Five writers, and four of them never asked at the write.

    A hand being followed, the settle after a release, the scan and the
    saddle climb each keep the run number they were given when they started,
    and each goes on answering for as long as xtb or ORCA takes -- which is
    long enough for the run to have been replaced by another, or abandoned
    outright.  Only the optimisation checked.

    The climb is the one that looked as if it asked and did not: its guard was
    read in the worker thread, and the write it scheduled landed later still.
    A step is seconds; the run can move in between, and the frame is then a
    climb drawn over whatever replaced it.  It writes through _stream_frames
    now, along with the optimisation, so the two ask in one place and the
    question cannot be answered differently for each.
    """
    source = SUBMIT_SOURCE
    for name in ("_gfn_follow_step", "_gfn_settle_now", "on_submit_scan_run(",
                 # The saddle search from what is on screen. It was the whole
                 # of on_submit_saddle; that press now asks the two boxes
                 # beside it where to start and how to get there, and this is
                 # the half of it that ORCA climbs and draws.
                 "_saddle_from_here(", "_stream_frames("):
        body = source.split(f"def {name}")[1].split("\n    def ")[0]
        assert "_frame_run_is_current(" in body, f"{name} writes without asking"
    for walker in ("def _push_frames(frames, final=False):",
                   "def _climb_now():"):
        body = source.split(walker)[1].split("\n    def on_submit_")[0]
        assert "_stream_frames(" in body, f"{walker} has a writer of its own"


def test_stopping_moves_the_run_on_but_converging_does_not():
    """A Stop has to refuse the writes the stopped run still has in hand.

    Moving the run number on is what refuses them.  It must happen only for a
    real Stop, though: a run that converged sets its own token to None and
    then lifts the switch, and moving the number there would refuse that run's
    *final* write -- the one frame that has to land, because it is the
    geometry the coordinate box ends up holding.
    """
    source = SUBMIT_SOURCE
    handler = source.split(
        "def on_submit_optimize(change=None, every_frame=False)")[1]
    handler = handler.split("\n    def ")[0]
    stop = handler.split("if not button.value:")[1].split("return")[0]
    assert "running = state.get('optimize_run')" in stop
    assert "if running is not None:" in stop
    # Through the one function that hands out run numbers, which is also what
    # the climb's Stop calls: two Stops moving the counter by two different
    # lines is two chances for them to stop meaning the same thing.
    assert "_claim_the_frame_run()" in stop
    climb = source.split("def on_submit_climb(change=None):")[1]
    climb = climb.split("\n    def ")[0]
    off = climb.split("if not submit_climb_btn.value:")[1].split("return")[0]
    assert "_claim_the_frame_run()" in off
    claim = source.split("def _claim_the_frame_run():")[1].split("\n    def ")[0]
    assert "state['gfn_run'] = run" in claim


def test_a_stopped_run_never_writes_what_it_had_in_hand(editor, monkeypatch):
    """Driven through the kernel, not read off it.

    xtb is asked to stop between rounds, so a worker hears about a Stop with
    frames already computed and not yet written.  It writes them.  Every write
    that lands after the halt used to be taken up by the player, which is
    where the replay came from; the run number moves on at the Stop now and
    the write is refused before it leaves the kernel.
    """
    import json
    import time as _time

    from delfin.dashboard import tab_submit

    monkeypatch.setattr(tab_submit._gfn, "find_binary", lambda _m=None: "/x/xtb")
    editor["submit_ff_dd"].value = "gfn2"
    path = [[float(i)] * 9 for i in range(70)]
    ran: list[str] = []

    def fake(xyz, method, **kw):
        on = kw.get("on_frames")
        if on is None:
            # The one-cycle topology perception (relax_steps, max_steps=1)
            # that runs before the optimisation: a fraction of a second with
            # real xtb. Walked out here, it took the 30 s below and the Stop
            # landed on it instead of on the run under test.
            return {"ok": True, "xyz": xyz, "energy": -1.0,
                    "converged": True, "frames": [],
                    "status": "converged in 1 cycles"}
        stop = kw.get("should_stop") or (lambda: False)
        for cut in (20, 40, 56):
            on(path[:cut])
        ran.append("walking")
        deadline = _time.time() + 30
        while _time.time() < deadline and not stop():
            _time.sleep(0.01)
        ran.append("stopped" if stop() else "timed out")
        # Told to stop, with the rest of the path already computed.
        on(path)
        on(path)
        ran.append("done")
        return {"ok": True, "xyz": xyz, "energy": -1.0, "converged": False,
                "frames": path, "status": "stopped"}

    monkeypatch.setattr(tab_submit._gfn, "optimize_with_gfn", fake)
    seen: list[str] = []
    editor["submit_gfn_frame"].observe(
        lambda c: seen.append(c["new"]), names="value")

    editor["submit_optimize_btn"].value = True
    deadline = _time.time() + 30
    while _time.time() < deadline and "walking" not in ran:
        _time.sleep(0.01)
    assert "walking" in ran, editor["mol_status"].value

    editor["submit_optimize_btn"].value = False          # Stop
    deadline = _time.time() + 40
    while _time.time() < deadline and "done" not in ran:
        _time.sleep(0.01)
    assert "done" in ran
    assert ran == ["walking", "stopped", "done"], (
        f"the Stop did not reach the walking run: {ran}")
    _time.sleep(0.3)                                     # anything still queued

    payloads = [json.loads(text) for text in seen if text]
    halts = [i for i, one in enumerate(payloads) if one.get("halt")]
    assert halts, f"no halt was written: {payloads}"
    stopped_run = payloads[halts[0]].get("run")
    late = [one for one in payloads[halts[0] + 1:]
            if one.get("frames") and one.get("run") == stopped_run]
    assert not late, f"the stopped run wrote {len(late)} more times"


# ---------------------------------------------------------------------------
# one Stop, whichever optimiser was walking
# ---------------------------------------------------------------------------


def _a_walk_of_numbered_frames(count=60):
    """Frames of the water in the ``editor`` fixture, the oxygen on a ladder.

    Frame *i* has the oxygen at x = i/100, so the geometry that ends up in the
    coordinate box names the frame it came from.
    """
    return [[i / 100.0, 0.0, 0.0, 0.96, 0.0, 0.0, -0.24, 0.93, 0.0]
            for i in range(count)]


class _AClimbThatWalks:
    """A climb that walks numbered frames at a real climb's rate.

    A step of the real thing is about ten milliseconds -- a gradient -- which
    is the whole reason its Stop is a different problem from the
    minimisation's: the worker hears the switch long before a round trip to
    the browser and back can answer.
    """

    def __init__(self, xyz, method, **kw):
        self.steps = 0
        self.path = _a_walk_of_numbered_frames(400)
        # What ran the gradients, which the real one is asked for its count of
        # when the walk is written up.  None here: this one never ran any.
        self.engine = None

    def start(self, aimed_from=None):
        return {"ok": True}

    def step(self):
        import time as _time
        self.steps += 1
        _time.sleep(0.01)
        return {"converged": False, "steps": self.steps}

    def frame(self):
        return list(self.path[min(self.steps - 1, len(self.path) - 1)])

    def xyz(self, comment="Climbing to a transition state"):
        return ("3\n%s\nO 9.000000 0.000000 0.000000\n"
                "H 0.960000 0.000000 0.000000\n"
                "H -0.240000 0.930000 0.000000\n" % comment)

    def verdict(self, exact=True, held=None):
        raise AssertionError("a Stop must not pay for a Hessian")

    def close(self):
        pass


def _wait_for(test, seconds=30.0):
    import time as _time
    end = _time.time() + seconds
    while _time.time() < end:
        if test():
            return True
        _time.sleep(0.01)
    return False


@_needs_real_xtb
def test_a_stop_of_the_climb_halts_the_page_the_way_a_minimisation_does(
        editor, monkeypatch):
    """Driven through the kernel, not read off it.

    "Ein Stop von Climb to TS laesst die ganze restliche Trajektorie noch
    nachspielen."  The minimisation writes a halt the moment it notices the
    switch went up, and the page keeps the frame it is showing and drops the
    rest; the climb wrote nothing at all, so the page went on drawing a path
    of a hundred frames over a structure nothing was calculating any more.

    Both go through one function now, so this asks the climb for exactly what
    tests_a_stopped_run_never_writes_what_it_had_in_hand asks the
    minimisation: one halt, naming the run that was playing, and nothing
    carrying frames after it.
    """
    import json

    from delfin.dashboard import structure_editor, tab_submit

    monkeypatch.setattr(tab_submit._gfn, "find_binary", lambda _m=None: "/x/xtb")
    monkeypatch.setattr(structure_editor._climb, "Climb", _AClimbThatWalks)
    editor["submit_ff_dd"].value = "gfn2"
    state = editor["editor_state"]
    seen: list[str] = []
    editor["submit_gfn_frame"].observe(
        lambda c: seen.append(c["new"]), names="value")

    editor["submit_climb_btn"].value = True
    assert _wait_for(lambda: (state.get("climb_run") is not None
                              and len(seen) > 3)), "the climb never walked"

    editor["submit_climb_btn"].value = False             # Stop
    assert _wait_for(lambda: "stopped at the frame you were looking at"
                     in editor["mol_status"].value), editor["mol_status"].value
    # The page answers the Stop with where the picture had got to, and with
    # which walk it counted those frames along: a count on its own is a
    # plausible index into any path there is.
    editor["submit_cmd_sync"].value = (
        f"gfnplay:9:stopped at frame 12 of run {state['climb_frame_run']}")
    assert _wait_for(lambda: state.get("gfn_stopped_path") is None)

    payloads = [json.loads(text) for text in seen if text]
    halts = [i for i, one in enumerate(payloads) if one.get("halt")]
    assert len(halts) == 1, f"halts written: {len(halts)}"
    stopped_run = payloads[halts[0]].get("run")
    assert stopped_run == state.get("climb_frame_run"), (
        "the halt has to name the run that is playing, not whatever is current")
    late = [one for one in payloads[halts[0] + 1:] if one.get("frames")]
    assert not late, f"the stopped climb wrote {len(late)} more times"
    # And it is paced like every other write on that channel.  Built by hand
    # beside the frames, the halt was the one payload carrying no pace at all.
    assert payloads[halts[0]].get("pace") is not None


@_needs_real_xtb
def test_a_stop_leaves_the_box_holding_the_frame_the_picture_stopped_on(
        editor, monkeypatch):
    """Both optimisers, and the report arriving on either side of the worker.

    A Stop means the frame on screen.  Only the page knows which frame that
    is, and its message and the worker finishing are two answers racing: a
    climb steps every ten milliseconds and finishes first, an xtb round is
    seconds and finishes second.  Whichever is second lands the geometry, so
    the order cannot decide what the user is left with.

    Measured before this: a Stop left the picture standing at frame 14 and the
    coordinate box holding the structure the run had started from -- the write
    at the end of the run was refused by the very run number that had moved on
    to refuse the frames, and Copy, Submit and the next press all read a
    geometry that was not on the screen.
    """
    import time as _time

    from delfin.dashboard import structure_editor, tab_submit

    monkeypatch.setattr(tab_submit._gfn, "find_binary", lambda _m=None: "/x/xtb")
    monkeypatch.setattr(structure_editor._climb, "Climb", _AClimbThatWalks)
    editor["submit_ff_dd"].value = "gfn2"
    state = editor["editor_state"]

    # The climb: the worker finishes first and the page's word arrives after.
    # Waited for rather than slept through -- how many gradients fit in a
    # tenth of a second is the machine's business, and the frame the page is
    # about to name has to have been walked.
    walked = [0]

    def _count(change):
        import json as _json
        try:
            said = _json.loads(change["new"] or "{}")
        except ValueError:
            return
        walked[0] = max(walked[0], int(said.get("from") or 0)
                        + len(said.get("frames") or []))

    editor["submit_gfn_frame"].observe(_count, names="value")
    editor["submit_climb_btn"].value = True
    assert _wait_for(lambda: walked[0] >= 20), walked
    editor["submit_climb_btn"].value = False
    assert _wait_for(lambda: "stopped at the frame you were looking at"
                     in editor["mol_status"].value), editor["mol_status"].value
    editor["submit_cmd_sync"].value = (
        f"gfnplay:3:stopped at frame 12 of run {state['climb_frame_run']}")
    assert _wait_for(lambda: "stopped at the frame on screen"
                     in editor["coords_widget"].value)
    lines = editor["coords_widget"].value.splitlines()
    assert lines[1] == "stopped at the frame on screen", lines[1]
    assert abs(float(lines[2].split()[1]) - 0.11) < 1e-6, (
        f"the box holds {lines[2]!r}, not frame 12 of the climb")

    # The minimisation: the page's word arrives first and the worker lands it.
    path = _a_walk_of_numbered_frames(60)
    ran: list[str] = []

    def fake(xyz, method, **kw):
        on = kw.get("on_frames")
        stop = kw.get("should_stop")
        if stop is None:
            # The one-cycle run that perceives GFN-FF's topology, which has no
            # switch behind it and must not be waited out.
            return {"ok": True, "xyz": xyz, "energy": -1.0, "converged": True,
                    "frames": [], "status": "converged"}
        if on:
            on(path[:20])
        ran.append("walking")
        end = _time.time() + 30
        while _time.time() < end and not stop():
            _time.sleep(0.01)
        if on:
            on(path)
        return {"ok": True, "xyz": xyz, "energy": -1.0, "converged": False,
                "frames": path, "status": "stopped before converging"}

    monkeypatch.setattr(tab_submit._gfn, "optimize_with_gfn", fake)
    editor["submit_optimize_btn"].value = True
    assert _wait_for(lambda: "walking" in ran), editor["mol_status"].value
    editor["submit_cmd_sync"].value = (
        f"gfnplay:4:stopped at frame 7 of run {state.get('gfn_run')}")
    editor["submit_optimize_btn"].value = False
    assert _wait_for(lambda: state.get("optimize_run") is None)
    assert _wait_for(
        lambda: abs(float(editor["coords_widget"].value.splitlines()[2]
                          .split()[1]) - 0.06) < 1e-6), (
        f"the box holds {editor['coords_widget'].value.splitlines()[2]!r}, "
        f"not frame 7 of the run")
    assert (editor["coords_widget"].value.splitlines()[1]
            == "stopped at the frame on screen")


def test_the_pace_rides_with_the_frames_as_well_as_on_its_own():
    """run_js clears its output before it displays, so the write that carries
    the pace races the start-up script that builds the player -- and a page
    that lost that race played at the built-in 55 ms a frame however the
    slider stood.  The frames carry it too, and they cannot be lost.

    The slider is the pace a payload gets when it does not ask for one, which
    is every run that walks a path.  A run that names its own overrides it,
    and one does: a normal mode drawn out of a saddle has a period rather than
    a rate, and the top of the slider -- "do not fall behind the calculation"
    -- would draw the whole animation inside a single screen frame for a path
    that was finished before it was sent.
    """
    source = SUBMIT_SOURCE
    assert "def _play_pace():" in source
    assert ("json.dumps(dict(fields, run=run,\n"
            "                               pace=fields.get('pace', "
            "_play_pace())))") in source
    assert "if(data&&data.pace!==undefined&&data.pace!==null)" in source
    # and the player is built already holding it
    assert "pace:' + json.dumps(_play_pace())" in source


# ---------------------------------------------------------------------------
# a hand being followed, timed
# ---------------------------------------------------------------------------
#
# Smoothness is not the number of frames that come out.  It is the spacing of
# the draws and how far the picture moves in each one: a molecule redrawn
# every 17 ms moving a seventh of a step glides, and the same path redrawn
# every 117 ms moving a whole step is the same information delivered as a
# series of jerks.  So these turn the clock by hand and read the timestamps.

#: How far apart a followed answer really lands.  Measured follow steps on a
#: small molecule are 70-170 ms and never even; a whole drag is about half a
#: second of them.
_FOLLOW_GAPS = (70, 120, 95, 170, 140, 80, 110, 160, 90, 130,
                105, 150, 75, 115, 165, 85, 125, 100, 145, 78)

_FRAME_MS = 1000.0 / 60.0


def _at(ms):
    """Which animation frame a moment in milliseconds falls on."""
    return int(round(ms / _FRAME_MS))


def _spacing(stamps):
    """Milliseconds from one draw to the next."""
    return [b - a for a, b in zip(stamps, stamps[1:])]


def _motion(drawn):
    """How far the picture moved in each draw, in frames of the trajectory."""
    return [abs(b - a) for a, b in zip(drawn, drawn[1:])]


def _follow_writes(pace, held=False, gaps=_FOLLOW_GAPS):
    """The events a followed hand makes: one new frame at a time, unevenly."""
    events = [{'tick': 0, 'follow': True, 'grab': held}]
    window = _Window(1)
    at = 0.0
    for i, gap in enumerate(gaps):
        at += gap
        payload = window.push(i + 1)
        payload['follow'] = 1
        payload['pace'] = pace
        events.append({'tick': _at(at), 'payload': payload})
    return events


@_needs_node
def test_a_followed_hand_is_drawn_across_the_interval_whatever_the_slider_says(
        player_program, tmp_path):
    """One answer at a time is spread over the wait for the next one.

    The slider says how fast to walk a path that has already been computed.
    A hand being followed has no such path: it is paced by how fast xtb
    answers, and no setting makes xtb answer faster.  When the slider reached
    this case first it decided it, and at the top of the slider -- which is
    zero, "take everything that has arrived now" -- every raw answer was
    drawn the instant it landed.

    Driven in node over one synthetic drag, twenty single answers 70-170 ms
    apart, the same events for both settings::

        rule reached first        draws   spacing         moved per draw
        the slider, at Speed 60      20   117 ms +- 31    1.0 frame
        the arrival gap             138    17.5 ms +- 9   0.14 frame

    The second is the cadence this keeps.  It is also the one the player had
    whenever the pace failed to reach it -- which, before the pace rode on
    the frames, was most of the time but not all of it, because the channel
    that carried it raced the start-up script.  Driven over the same drag,
    that old player gave 17.5 ms +- 9 when the race was lost and 117 ms +- 31
    when it was won: the same code, two different molecules to watch, decided
    by something no one could see.  Which is worth knowing when someone says
    it used to be calmer and is no longer sure.


    The trajectory is still walked strictly forwards: no frame of it is drawn
    out of order.  The drawn position between two frames can settle back by a
    little, because the interval it is spread over is an average that is
    re-measured on every answer, and a longer measurement moves the fraction
    of the way there down.  Measured, once in a twenty-answer drag and by
    0.032 of a step -- and by exactly the same amount in the player from
    before, so it is the cadence being restored and not something added.
    """
    import statistics

    for pace in (83, 0):                      # Speed 12, and Speed 60
        got = _drive(tmp_path, player_program, _follow_writes(pace),
                     ticks=200)
        spacing = _spacing(got['stamps'])
        moved = _motion(got['drawn'])
        assert len(got['drawn']) > 100, (pace, len(got['drawn']))
        assert statistics.fmean(spacing) < 25, (pace, spacing)
        # Nothing stands still except the wait for the very first answer.
        assert max(spacing[1:]) <= 40, (pace, spacing)
        assert max(moved) < 0.5, (pace, max(moved))
        # And none of what was fixed with the pace is given up for it.
        reached = _reached(got['drawn'])
        assert _never_goes_back(reached), got['drawn']
        assert sorted(set(reached)) == list(range(len(set(reached)))), reached
        assert min(b - a for a, b in zip(got['drawn'], got['drawn'][1:])) \
            > -0.05, got['drawn']
        # What a grab would hand the kernel is never a frame nobody has seen.
        assert got['play']['shown'] <= len(set(reached)), got['play']


@_needs_node
def test_a_hand_on_the_structure_is_shown_each_answer_as_it_lands(
        player_program, tmp_path):
    """A drag is not smoothed, and that is deliberate rather than an oversight.

    Measured over the same twenty answers with the mouse down: twenty draws,
    one whole frame each, 117 ms apart -- the snappiest thing the player
    does, and identical in the player from before the pace reached the page,
    so it is not what changed.

    It is left that way because the drag pushes the *viewer's* coordinates
    back to the kernel about ten times a second as the structure the next
    xtb round starts from.  A position halfway between two answers would go
    over as a geometry and be computed on.  An in-between may be drawn; it
    may not be kept.
    """
    got = _drive(tmp_path, player_program, _follow_writes(0, held=True),
                 ticks=200)
    assert len(got['drawn']) == len(_FOLLOW_GAPS), got['drawn']
    assert set(_motion(got['drawn'])) == {1}, got['drawn']
    assert got['pushes'] > 0, "the drag never asked for an answer"


@_needs_node
def test_the_top_of_the_slider_still_empties_a_burst_as_fast_as_it_arrives(
        player_program, tmp_path):
    """Speed 60 means the arrival rate, and a burst is where that is tested.

    A relaxation pours out frames far faster than any screen shows them.
    Driven at 12000 frames a second for a second: 11600 drawn, 12210 a
    second.  The player from before the pace reached the page drew 181 of
    them -- 125 a second -- because it fell through to a fixed 8 ms a frame.
    Putting the followed hand above the slider must not cost that, and does
    not: a burst is not one answer at a time, so it never reaches that rule.
    """
    events = [{'tick': 0, 'follow': False, 'grab': False}]
    window = _Window(1)
    per_tick = 200                                   # 12000 frames a second
    ticks = 60
    for tick in range(1, ticks):
        payload = window.push(tick * per_tick)
        payload['pace'] = 0
        events.append({'tick': tick, 'payload': payload})

    got = _drive(tmp_path, player_program, events, ticks=ticks + 30)
    assert got['play']['shown'] > 10000, got['play']
    assert _never_goes_back(got['drawn'])


@_needs_node
def test_a_follow_that_outruns_the_picture_is_paced_by_the_slider_again(
        player_program, tmp_path):
    """The slower of the two paces is the one that is obeyed.

    Twelve answers every 100 ms is one every 8 ms, and the slider at twelve a
    second asks for one every 83: the slider is the slower of the two and it
    decides.  240 frames offered, 37 drawn over 3.2 s -- the rate that was
    asked for and not the rate they arrived at -- and the queue grows, which
    is what watching something slowly means.  The player from before the pace
    reached the page drew 218 of them, because a pace it never received left
    it on the backlog rules.
    """
    events = [{'tick': 0, 'follow': True, 'grab': False}]
    window = _Window(1)
    at = 0.0
    for i in range(20):
        at += 100
        payload = window.push((i + 1) * 12)
        payload['follow'] = 1
        payload['pace'] = 83                          # twelve a second
        events.append({'tick': _at(at), 'payload': payload})

    got = _drive(tmp_path, player_program, events, ticks=200)
    assert got['play']['seen'] == 240, got['play']
    assert 20 <= got['play']['shown'] <= 40, got['play']
    assert _never_goes_back(got['drawn'])


def test_the_slider_is_not_asked_about_a_hand_being_followed():
    """The order of the rules is the fix, so it is held in place here.

    Below the slider the follow rule was unreachable at the top of the
    slider, which is zero: "take everything now" answered first, and every
    answer was drawn the instant it landed.  The rule reads the slider itself
    now -- it takes whichever of the two paces is slower -- so it has to stand
    above the line that returns the slider and nowhere else.
    """
    source = SUBMIT_SOURCE
    step = source.split("function stepMs()")[1].split("function inScope")[0]
    assert (step.index("play.follow&&play.gap&&n<=12")
            < step.index("if(play.pace!==undefined")), \
        "the slider reaches a followed hand before the arrival gap does"


# ---------------------------------------------------------------------------
# a message that carries more than one answer
# ---------------------------------------------------------------------------
#
# A followed hand sends one answer at a time.  A relaxation does not: the
# kernel reads xtb's log twenty times a second and hands over everything
# walked since, so a settle sends two, three or four answers in one write.
# Recorded while xtb ran, a GFN2 settle of an ibuprofen sent 46 answers in 17
# writes 53 ms apart; one of a cholesterol sent 44 answers in 44 writes.

def _settle_writes(pace, answers=45, per_write=3, every=50.0):
    """The events a settle makes: a message every so often with several in it.

    ``from`` overlaps the way ``_push`` overlaps -- the tail goes out again
    every time -- so a read the page was too busy to make costs nothing.
    """
    events = [{'tick': 0, 'follow': True, 'grab': False, 'pace': pace}]
    at = 0.0
    walked = 0
    while walked < answers:
        walked = min(answers, walked + per_write)
        at += every
        first = max(0, walked - 8)
        events.append({'tick': _at(at), 'payload': {
            'run': 1, 'from': first, 'follow': 1, 'pace': pace,
            'frames': [[i, 0, 0] for i in range(first, walked)]}})
    return events


@_needs_node
def test_a_message_with_three_answers_in_it_is_drawn_as_three_steps(
        player_program, tmp_path):
    """The stutter: creep, creep, jump, stand still -- ten times a second.

    Three answers to a message is not a burst, it is what a settle looks like
    from here, and pacing the whole message as though it carried one answer
    drew a third of what arrived.  The queue then filled, and at four in hand
    the guard handed the playback back to the slider -- which at the top of
    the slider means "take everything now", so the queue went into a single
    animation frame.  The two rules took turns, once per message.

    Driven in node over a GFN2 settle's arrival pattern rounded to the clock
    -- three answers every 50 ms -- the advance per draw, in frames of the
    trajectory::

        guard                       draws   median   largest   largest/median
        three in the queue             29    0.333     5.333             16.0
        the slower of the two paces    45    1.000     2.000              2.0

    Over the recorded pattern itself -- 46 answers, 2.8 to a message, 53 ms
    apart, taken off an ibuprofen while xtb ran -- it is 36 draws at
    0.333/5.399 against 56 at 1.000/1.000.

    The same settle before any of this was drawn 15 times, a whole 3 frames
    each: even, and jerky, which is what the arrival-gap rule was introduced
    to fix.  What it must not do is be even for one message in two.

    On screen the jump is led by the hydrogens, which travel furthest per
    answer -- a methyl's three most visibly of all.  That is what "the CH3
    groups are acting up" was.
    """
    got = _drive(tmp_path, player_program,
                 _settle_writes(0, answers=45, per_write=3, every=50.0),
                 ticks=200)
    moved = [b - a for a, b in zip(got['drawn'], got['drawn'][1:])]
    forward = sorted(x for x in moved if x > 1e-9)
    assert forward, got['drawn']
    median = forward[len(forward) // 2]
    assert max(moved) <= 2.0, got['drawn']
    assert max(moved) / median <= 3.0, (median, max(moved))
    # and none of it is bought by falling behind or by stopping short: the
    # queue is empty at the end and the picture is standing on the last
    # answer.  (The first message of a follow run is trimmed to its newest
    # frame on purpose -- the answers before it are the user's own past -- so
    # what is shown is two short of what was sent, and always was.)
    assert got['play']['queue'] == 0, got['play']
    assert got['drawn'][-1] == 44, got['drawn'][-5:]
    assert got['play']['shown'] >= 42, got['play']
    assert _never_goes_back(got['drawn']), got['drawn']


@_needs_node
def test_a_settle_watched_slowly_is_still_watched_at_the_speed_asked_for(
        player_program, tmp_path):
    """The arrival rate does not override a slider that is slower than it.

    Both paces are limits, and obeying both means taking the longer interval:
    the answers cannot arrive faster than they arrive, and the slider says not
    to be shown more than so many frames a second.  Twelve a second over the
    same settle -- three answers every 50 ms, which is sixty a second -- draws
    at the slider's rate and lets the queue grow, which is what asking to
    watch slowly means.
    """
    got = _drive(tmp_path, player_program,
                 _settle_writes(83, answers=45, per_write=3, every=50.0),
                 ticks=200)
    # 200 ticks is 3.3 s, and at twelve a second that is forty frames at most.
    assert got['play']['seen'] == 45, got['play']
    assert got['play']['shown'] <= 40, got['play']
    assert got['play']['queue'] > 0, (
        "the picture is meant to be behind: that is what a slow setting is")
    assert _never_goes_back(got['drawn']), got['drawn']


# ---------------------------------------------------------------------------
# what a drawn in-between is, as a geometry
# ---------------------------------------------------------------------------
#
# The player interpolates between two answers in Cartesian coordinates, so a
# group that turns between them is drawn travelling along the chord rather
# than round the arc: bonds shorten and open out again across the interval.
# How much depends entirely on how far apart the two answers are, which is why
# it is measured at both ends of the range rather than argued about.

def _turning_methyl(degrees):
    """Two frames of an ethane whose methyl has turned by *degrees*.

    Exact tetrahedral geometry, C-C 1.53 A and C-H 1.09 A, so any change in a
    bond length in what is drawn between them is the drawing's doing.
    """
    import math

    def place(polar, phi, at_z):
        return [
            1.09 * math.sin(math.radians(polar)) * math.cos(math.radians(phi)),
            1.09 * math.sin(math.radians(polar)) * math.sin(math.radians(phi)),
            at_z + 1.09 * math.cos(math.radians(polar)),
        ]

    def frame(turn):
        out = [0.0, 0.0, 0.0, 0.0, 0.0, 1.53]
        for k in range(3):
            out += place(110.7, 120 * k + turn, 0.0)      # the one that turns
        for k in range(3):
            out += place(69.3, 120 * k + 60.0, 1.53)
        return out

    return frame(0.0), frame(degrees)


def _bond(flat, i, j):
    import math
    return math.dist(flat[3 * i:3 * i + 3], flat[3 * j:3 * j + 3])


def _shortest_ch(got):
    """The shortest C-H the playback ever put on the screen."""
    return min(min(_bond(one, 0, h) for h in (2, 3, 4)) for one in got['drawn'])


@_needs_node
def test_an_in_between_of_two_answers_keeps_the_bonds_they_agree_on(
        player_program, tmp_path):
    """A methyl that turns between two answers is drawn across the chord.

    That is a real defect of interpolating in Cartesian coordinates, and it is
    bounded by how far apart the two answers are.  Driven in node over an
    exact ethane, C-H 1.09 A, with the methyl turned by:

        turned between two answers    shortest C-H drawn
        14 degrees                    1.0829 A   (-0.007)
        30 degrees                    1.0577 A   (-0.032)
        120 degrees                   0.6390 A   (-0.451)

    So the collapse is real at 120 degrees and nothing at 14.  Which of those
    a user sees is decided by the size of one optimiser step, and that was
    measured rather than assumed: over seven real trajectories -- GFN-FF and
    GFN2, settles of a toluene, a tert-butylbenzene, an ibuprofen and a
    cholesterol, one of them after an atom had been shoved 55% of the way into
    another -- the largest turn a methyl made between two consecutive answers
    was 14.2 degrees, and the largest error any bond took anywhere inside an
    interval was 0.010 A.  At that scale the straight line is what xtb's own
    path looks like.

    Kept as a test because it is the assumption the smoothing rests on.  If
    answers ever do arrive that far apart -- a coarser optimiser, a scan that
    steps a torsion, frames lost between two writes -- the drawing has to stop
    being a straight line, and this says from where and by how much.
    """
    for turned, least in ((14.0, 1.0827), (30.0, 1.0576), (120.0, 0.6390)):
        a, b = _turning_methyl(turned)
        events = [{'tick': 0, 'payload': {
            'run': 1, 'from': 0, 'pace': 200, 'frames': [a, b]}}]
        got = _drive(tmp_path, player_program, events, ticks=40, whole=True)
        assert len(got['drawn']) > 8, len(got['drawn'])
        drawn = _shortest_ch(got)
        # near the chord's own low point: the draws land on the interval at
        # whatever fractions the clock gives them
        assert abs(drawn - least) <= 0.004, (turned, drawn)
        # the two ends themselves are exact, whatever happens between them
        assert abs(_bond(got['drawn'][0], 0, 2) - 1.09) < 1e-6
        assert abs(_bond(got['drawn'][-1], 0, 2) - 1.09) < 1e-6


@_needs_node
def test_a_step_the_budget_refuses_is_put_back_whole(player_program, tmp_path):
    """What the thermal wall does to the picture, since it does it by frames.

    A refused step comes back as a frame: the kernel sends the last structure
    the budget agreed to, so two consecutive answers are a step forward and
    the same step undone.  Drawn as an interpolation that would be the
    molecule sliding backwards through the geometries in between, which is a
    path nothing computed and a rollback nobody asked to watch.

    It cannot happen, and the reason is worth holding still: the budget only
    acts under a pull -- ``_thermal_live`` is the switch *and* ``_hand_pulls``
    -- so every rollback there is arrives while the mouse is down, and a hand
    on the structure is drawn answer by answer, whole.  Driven in node with a
    hand down over two answers and the refusal of the second: three draws, a
    whole frame each, and nothing between them.

    What a settle after the release does is a separate question and is the
    same for every method: it is paced like any other stream of answers.
    """
    events = [{'tick': 0, 'follow': True, 'grab': True}]
    window = _Window(1)
    for tick, walked in ((6, 1), (12, 2)):
        payload = window.push(walked)
        payload['follow'] = 1
        payload['pace'] = 0
        events.append({'tick': tick, 'payload': payload})
    # the third answer is the first one again: the budget refused the second
    events.append({'tick': 18, 'payload': {
        'run': 1, 'from': 2, 'follow': 1, 'pace': 0, 'frames': [[0, 0, 0]]}})

    got = _drive(tmp_path, player_program, events, ticks=40)
    assert got['drawn'] == [0, 1, 0], got['drawn']


def test_a_bond_drawn_by_hand_survives_the_lines_following_the_distances():
    """Perception answers where the atoms are, not what the user decided.

    Bond exists because distance is not a reliable answer in a crowded
    coordination sphere -- on a real Pt complex it counted two phenyl carbons
    as donors and invented a Pt-H bond instead -- so a drawn bond is a
    correction *of* perception. Letting perception overwrite it is the tool
    arguing with the person using it.

    It became reachable when the lines were set to follow the distances by
    default: perception then runs on every redraw, which is every frame of a
    drag, and it recomputes the bond list from scratch. Applied once and
    forgotten, a drawn bond survived until the next redraw and then went --
    while remaining in force everywhere else, which is the same defect
    ``applyBondEdits`` was written for, one layer further in.
    """
    from delfin.dashboard.molecule_viewer import submit_manip_bootstrap_js

    js = submit_manip_bootstrap_js()
    # Kept where perception can see them, not only applied once.
    kept = js.split('function applyBondEdits(', 1)[1].split('\n    function ', 1)[0]
    assert 'getState(scopeKey).bondEdits' in kept

    # And laid back over what the distances said, in the one place every drag
    # frame and every set of coordinates goes through.
    draw = js.split('function drawHighlightsNow(', 1)[1].split(
        '\n    function ', 1)[0]
    where = draw.index('perceiveBonds(viewer)')
    assert 'keepTheHandsBonds(scopeKey, viewer)' in draw[where:], (
        'the corrections have to go back on after perception, not before')

    holds = js.split('function keepTheHandsBonds(', 1)[1].split(
        '\n    function ', 1)[0]
    assert 'linkOne(' in holds and 'unlinkOne(' in holds, (
        'a bond that was cut has to stay cut for the same reason')


def _a_part(text, sent):
    """One structure editor over a coordinate box of its own.

    The whole tab does not draw a structure without a user gesture to draw it
    with, and what is being checked here is what the drawing says -- so the
    part is built directly and asked to draw.
    """
    import ipywidgets as widgets
    import tempfile
    from delfin.dashboard import structure_editor
    from delfin.dashboard.context import DashboardContext

    room = pathlib.Path(tempfile.mkdtemp())
    for name in ("calc", "archive", "office"):
        (room / name).mkdir()
    ctx = DashboardContext(calc_dir=room / "calc", archive_dir=room / "archive",
                           office_dir=room / "office")
    ctx.run_js = sent.append
    state = {}
    part = structure_editor.build(
        ctx, state=state, coords_widget=widgets.Textarea(value=text),
        viewer_height=560,
        schedule_ui_update=lambda func, *a, **k: func(*a, **k),
        update_view=lambda *a, **k: None,
        get_smiles_charge=lambda *a, **k: None)
    return part, state


def test_a_double_bond_is_two_lines_without_switching_the_field_on():
    """What kind each bond is, said for every structure that is drawn.

    An XYZ block carries no orders -- element and three numbers -- so 3Dmol
    builds every bond as a single one, and asking it to draw doubles draws
    nothing different.  The orders were handed over only where the live force
    field was set up, so until somebody pressed Dynamik Opt a benzene was six
    equal sticks: a cyclohexane, drawn over an aromatic ring.

    They come from the same perception that types the atoms for the force
    field, so the picture and the calculation are one opinion rather than two.
    """
    pytest.importorskip("ipywidgets")
    pytest.importorskip("rdkit")

    benzene = "\n".join([
        "12", "benzene",
        "C  1.3970  0.0000  0.0000", "C  0.6985  1.2098  0.0000",
        "C -0.6985  1.2098  0.0000", "C -1.3970  0.0000  0.0000",
        "C -0.6985 -1.2098  0.0000", "C  0.6985 -1.2098  0.0000",
        "H  2.4810  0.0000  0.0000", "H  1.2405  2.1487  0.0000",
        "H -1.2405  2.1487  0.0000", "H -2.4810  0.0000  0.0000",
        "H -1.2405 -2.1487  0.0000", "H  1.2405 -2.1487  0.0000",
    ]) + "\n"

    sent: list[str] = []
    part, _state = _a_part(benzene, sent)

    sent.clear()
    part._replace_mol_output_view(benzene)
    said = "".join(sent)
    assert "setBondOrders(" in said, "nothing was said about the bonds"
    orders = said.split("setBondOrders(")[1].split(");")[0]
    # Three of the six ring bonds are the double ones, Kekule.  Only what
    # differs from a plain stick is sent, so the C-H bonds are not in it.
    assert orders.count(", 2]") + orders.count(",2]") == 3, orders
    assert orders.rstrip().endswith("true"), orders

    # And off, the page is told to put every line back to one -- an answer,
    # not silence, or the doubles of the last structure stay on screen.
    sent.clear()
    part.submit_bond_kinds_btn.value = False
    said = "".join(sent)
    assert "setBondOrders(" in said, said[-300:]
    assert "[],false" in said.replace(" ", ""), said[-300:]


def test_all_is_offered_only_when_there_is_a_second_frame():
    """"all" minimises every loaded frame.  Over one structure that is what
    Optimize already does, so both presses would be the same press -- and the
    same press twice, with different names, is the interface asking the user
    to work out that they agree here and not elsewhere.
    """
    pytest.importorskip("ipywidgets")

    sent: list[str] = []
    part, state = _a_part(_WATER, sent)

    every = part.submit_optimize_all_btn
    assert every.layout.display == "none", "nothing is loaded yet"

    part._replace_mol_output_view(_WATER)
    assert every.layout.display == "none", "one structure is not a set"

    state["isomers"] = [_WATER, _WATER.replace("0.757", "0.760")]
    part._replace_mol_output_view(_WATER)
    assert every.layout.display == "", "two frames are what it is for"

    # A press in flight keeps it on screen whatever the count says: it is also
    # the way to stop that press, and a switch that vanishes mid-run leaves a
    # running optimisation with nothing to turn it off.  The press itself is
    # not what is being checked here -- it refuses at once without a method to
    # run, which is why the switch is put down by hand and the rule asked
    # directly.
    every.unobserve_all()
    state["isomers"] = []
    every.value = True
    part._refresh_optimize_all()
    assert every.layout.display == "", "a running press must stay stoppable"


_ORDERS_PAGE = r"""
'use strict';
const fs = require('fs');
// A page, faked down to the last method the bond bookkeeping touches.
function el(tag) {
  return {tagName: (tag || 'DIV').toUpperCase(), style: {}, className: '',
          children: [], _h: {},
          classList: {add(){}, remove(){}, contains(){ return false; }},
          addEventListener(t, fn){ (this._h[t] = this._h[t] || []).push(fn); },
          removeEventListener(){}, appendChild(c){ return c; }, removeChild(){},
          querySelector(){ return null; }, querySelectorAll(){ return []; },
          getBoundingClientRect(){ return {left:0, top:0, right:600, bottom:600,
                                           width:600, height:600}; },
          contains(){ return true; }, dispatchEvent(){ return true; }};
}
const cmdInput = el('input'); cmdInput.value = '';
const cmdWrap = el('div'); cmdWrap.querySelector = () => cmdInput;
const root = el('div');
root.querySelector = (sel) => (sel === '.submit-cmd-sync' ? cmdWrap : null);
globalThis.document = {
  querySelector: (sel) => (sel === '.s1' ? root : null),
  querySelectorAll: (sel) => (sel === '.s1' ? [root] : []),
  createElement: (t) => el(t), addEventListener(){},
  body: {appendChild(){}, removeChild(){}}, activeElement: null};
globalThis.window = {
  document: globalThis.document, addEventListener(){}, removeEventListener(){},
  requestAnimationFrame(fn){ fn(); return 1; }, cancelAnimationFrame(){},
  setTimeout(fn){ fn(); return 1; }, clearTimeout(){},
  getComputedStyle(){ return {position: 'relative'}; },
  HTMLInputElement: {prototype: {}}, HTMLTextAreaElement: {prototype: {}},
  Event: function(){}, performance: {now: () => 0}};
globalThis.setTimeout = window.setTimeout;

eval(fs.readFileSync(process.argv[2], 'utf8'));

// Ethene and two more carbons far enough away to be unbonded: the diene end
// of a Diels-Alder, before it closes.
const atoms = [
  {serial:0, elem:'C', x:0.00, y:0.00, z:0.00, bonds:[1], bondOrder:[1]},
  {serial:1, elem:'C', x:1.33, y:0.00, z:0.00, bonds:[0], bondOrder:[1]},
  {serial:2, elem:'C', x:0.00, y:3.00, z:0.00, bonds:[3], bondOrder:[1]},
  {serial:3, elem:'C', x:1.33, y:3.00, z:0.00, bonds:[2], bondOrder:[1]},
];
const model = {atoms, selectedAtoms: () => atoms};
const viewer = {atoms, getModel: () => model, selectedAtoms: () => atoms,
  addSphere: (o) => { shapes++; return {o}; },
  addLine: (o) => { shapes++; return {o}; },
  addArrow: (o) => { shapes++; arrows.push(o); return {o}; },
  addLabel: (o) => ({o}),
  removeShape(){ shapes--; }, removeAllLabels(){}, render(){}, setSlab(){},
  getSlab: () => ({near:-50, far:50}), setClickable(){}, setStyle(){},
  rotationGroup: {position: {z: 150},
                  matrix: {elements: [1,0,0,0,0,1,0,0,0,0,1,0,0,0,0,1]}},
  modelGroup: {matrixWorld: {elements: [1,0,0,0,0,1,0,0,0,0,1,0,0,0,0,1]},
               updateMatrixWorld(){}},
  camera: {fov: 20,
    matrixWorldInverse: {elements: [1,0,0,0,0,1,0,0,0,0,1,0,0,0,-150,1]},
    projectionMatrix: {elements: [1,0,0,0,0,1,0,0,0,0,-1,0,0,0,0,1]},
    updateMatrixWorld(){}}};
const SCOPE = 's1';
window._submitMolViewerByScope = {}; window._submitMolViewerByScope[SCOPE] = viewer;
window._submitManipStateByScope = {};
const api = window.__delfinSubmitManip;
api.onViewerReady(SCOPE, el('div'));
const st = window._submitManipStateByScope[SCOPE];

function flat() {
  const out = [];
  atoms.forEach(a => { out.push(a.x, a.y, a.z); });
  return out;
}
// The markers a pick leaves on the viewer, counted where they live.
let shapes = 0;
let arrows = [];
const said = [];
function note(what) { said.push({what, cmd: cmdInput.value,
                                 orders: atoms.map(a => (a.bondOrder||[]).slice())}); }

// The two double bonds, as Python would send them.  The channel carries the
// page's own hello from onViewerReady until something else is said on it.
cmdInput.value = '';
api.setBondOrders(SCOPE, [[0,1,2],[2,3,2]], true);
note('told');

// The hand closes the ring: 0-3 and 1-2 come within bonding distance.  The
// lines follow the distances, so perception makes the new bonds -- and it
// knows nothing about orders, so the old doubles are still drawn beside them.
api.setDynamicBonds(SCOPE, true);
atoms[2].y = 1.55; atoms[3].y = 1.55;
cmdInput.value = '';
api.setPositions(SCOPE, flat());
note('closed');

// Asked once, not once a frame.
cmdInput.value = '';
api.setPositions(SCOPE, flat());
note('again');

// An arrow hung on an atom has to travel with it.
api.setLoads(SCOPE, [[1, 0.0, 1.0, 0.0]]);
arrows = [];
api.setPositions(SCOPE, flat());
const restingAt = arrows.length ? arrows[arrows.length - 1].start : null;
// The atom is moved, the way a relaxation or a drag moves it.
atoms[1].x += 3.0;
arrows = [];
api.setPositions(SCOPE, flat());
const movedTo = arrows.length ? arrows[arrows.length - 1].start : null;
atoms[1].x -= 3.0;
api.setLoads(SCOPE, []);

// A band selects two atoms, and the markers go on the viewer.
api.setPicks(SCOPE, [0, 1]);
const withPicks = shapes;
// Then the structure is replaced -- the same call the editor makes when a
// press has removed the picked atoms and handed back what is left.  The
// handed-back structure no longer has those atoms, so their serials are gone
// from the viewer the rebuild reads; the selection is dropped because it can
// no longer be placed, and its markers come off with it.
atoms.splice(0, 2);
api.onViewerReady(SCOPE, el('div'));
console.log(JSON.stringify({said, withPicks, afterwards: shapes,
                            restingAt, movedTo}));
"""


@_needs_node
def test_the_orders_are_asked_for_again_when_a_bond_is_made(tmp_path):
    """A ring closed with the hand needs no render, and the orders were only
    ever worked out at one.

    So a Diels-Alder drawn in the viewer kept the diene's double bonds beside
    the two new sigma bonds it had just made, and the carbon at the join was
    drawn with five.  Perception rebuilds the bond list from the distances on
    every redraw and knows nothing about orders; only Python can say what the
    new ones are, so the page notices that the bonds are not the ones it was
    told about and asks.

    Once per connectivity, not once per frame: bonds appear and vanish as
    atoms are dragged past each other, and a question a frame is a question a
    frame.
    """
    import json
    import subprocess

    from delfin.dashboard.molecule_viewer import submit_manip_bootstrap_js

    boot = tmp_path / "manip.js"
    boot.write_text(submit_manip_bootstrap_js(), encoding="utf-8")
    page = tmp_path / "page.js"
    page.write_text(_ORDERS_PAGE, encoding="utf-8")
    done = subprocess.run(["node", str(page), str(boot)],
                          capture_output=True, text=True, timeout=120)
    assert not done.returncode, done.stderr
    ran = json.loads(done.stdout)
    steps = {one["what"]: one for one in ran["said"]}

    # What Python said is what is drawn: both double bonds, both ends.
    assert steps["told"]["orders"][0] == [2], steps["told"]["orders"]
    assert steps["told"]["orders"][1] == [2], steps["told"]["orders"]
    # And an answer is not itself a question.  Applying the orders goes
    # through the same function that notices a mismatch, so stamping the
    # bonds afterwards had every answer followed by a question about the
    # very bonds it had just answered for.
    assert steps["told"]["cmd"] == "", steps["told"]["cmd"]

    # The ring closes, and the page says so rather than drawing a five-bonded
    # carbon and waiting to be asked.
    assert steps["closed"]["cmd"].startswith("orders:"), steps["closed"]["cmd"]

    # And it does not go on saying it.
    assert steps["again"]["cmd"] == "", steps["again"]["cmd"]

    # The markers a pick leaves are taken off the viewer when the structure is
    # replaced, not merely forgotten.
    #
    # Dropping the references was enough while every new structure meant a new
    # viewer: the spheres went with the one being thrown away.  A structure
    # shown by swapping the model keeps its viewer, and removeAllModels removes
    # models -- so select atoms with the band, press Remove, and the atoms went
    # while their markers stayed behind over nothing.
    assert ran["withPicks"] > 0, "picking drew no markers"
    # An arrow hangs on an atom and travels with it: the relaxation moves the
    # atom, and the arrow starts where the atom now is rather than where it
    # was when the arrow was drawn.
    assert ran["restingAt"] is not None, 'no arrow was drawn at all'
    assert ran["movedTo"] is not None
    assert abs(ran["movedTo"]["x"] - ran["restingAt"]["x"] - 3.0) < 1e-6, (
        ran["restingAt"], ran["movedTo"])

    assert ran["afterwards"] == 0, (
        f'{ran["afterwards"]} marker(s) left on the viewer after the '
        f'structure was replaced')


def test_gfn1_is_offered_everything_gfn2_is():
    """GFN1 is the older Hamiltonian, not a lesser citizen of this toolbar.

    It is kept because a structure GFN2 cannot converge sometimes converges
    under it, and that is only worth having if everything else is the same
    press: the scan, the path between two ends, the saddle search, the
    trajectory the slider steps through.

    Compared rather than listed.  A list is a thing to forget to add to; the
    whole surface is measured under each method and the two are required to
    agree, so a gate written on 'gfn2' anywhere in here is caught by the check
    rather than by a user.
    """
    pytest.importorskip("ipywidgets")

    from delfin.dashboard import gfn_optimize as gfn_mod
    from delfin.dashboard import saddle

    # The gates the walking, the path and the climb are decided by.
    assert gfn_mod.is_gfn_method("gfn1"), "a scan needs this to be true"
    assert "gfn1" in saddle.SADDLE_METHODS
    # And it answers the free-energy probe with its own electrons rather than
    # borrowing GFN2's, which is what GFN-FF and g-xTB have to do.
    assert gfn_mod.can_measure_fod("gfn1")

    def surface(method):
        sent: list[str] = []
        part, _state = _a_part(_WATER, sent)
        part._replace_mol_output_view(_WATER)
        part.submit_ff_dd.value = method
        seen = {}
        for name in dir(part):
            if not name.startswith("submit_"):
                continue
            widget = getattr(part, name)
            layout = getattr(widget, "layout", None)
            if layout is None or not hasattr(widget, "disabled"):
                continue
            seen[name] = (getattr(layout, "display", None) != "none",
                          not bool(widget.disabled))
        return seen

    one, two = surface("gfn1"), surface("gfn2")
    assert one, "no controls were compared"
    apart = {k: (one.get(k), two.get(k))
             for k in set(one) | set(two) if one.get(k) != two.get(k)}
    assert not apart, apart
