"""The alignment section runs from its own module, reached through the tab.

``tab_calculations_browser`` is one 15,961-line ``create_tab`` on the base.
The XYZ alignment and atom-order mapping -- parsing the two structures,
superposing them, scoring the candidate mappings -- was 570 lines of it, and it
is now ``tab_calculations_browser_alignment``.  A move is worthless if it
changes what the button does or where a patch lands, so this file holds:

* the RMSD button still produces the same file, reached by clicking it in the
  tab that ``create_tab`` builds -- not by calling the module directly (this is
  the control: it passes on the base and on the branch);
* patching the section **in the new module** changes what the RMSD button runs;
* the frame-copy button, whose ``_calc_parse_xyz_lines`` call stayed behind in
  the browser, reads the coordinates through the module at call time -- that
  remaining call site is why the browser delegates the name instead of binding
  a local copy at build time;
* the section is in the module, and the browser no longer defines it.

Red on ``origin/main`` because ``tab_calculations_browser_alignment`` does not
exist there (except the control above, which is green on both trees).
"""

from __future__ import annotations

import inspect

import pytest

from delfin.dashboard.context import DashboardContext


_ALIGNMENT_NAMES = (
    "_calc_parse_xyz_line",
    "_calc_parse_xyz_lines",
    "_calc_build_xyz_from_symbols_coords",
    "_calc_parse_reference_xyz_input",
    "_calc_get_current_xyz_model",
    "_calc_kabsch_align",
    "_calc_sq_distance_matrix",
    "_calc_element_assignment_for_rotation",
    "_calc_generate_proper_axis_rotations",
    "_calc_random_rotation_matrices",
    "_calc_rdkit_best_alignment_from_xyz",
    "_calc_topology_mappings_from_xyz",
    "_calc_invert_mapping",
    "_calc_local_swap_optimize_mapping",
    "_calc_refine_alignment_with_mapping",
    "_calc_align_reference_to_target",
)


#: A three-atom target, and the same structure moved.  Small enough that the
#: alignment is decided by the direct Kabsch path alone, so the number below
#: does not depend on rdkit or scipy being installed.
_TARGET_XYZ = (
    "3\n"
    "target\n"
    "O 0.000000 0.000000 0.000000\n"
    "H 0.757000 0.586000 0.000000\n"
    "H -0.757000 0.586000 0.000000\n"
)

#: The same molecule in the reference box: the target rotated 90 degrees about
#: z and then translated by 5 A on x and y.  A correct superposition puts it
#: back on the target, so the RMSD it reports is zero to the last printed
#: digit.  (Written out rather than computed here, so the test states the
#: coordinates it means instead of re-deriving them with the code it checks.)
_REFERENCE_XYZ = (
    "3\n"
    "reference\n"
    "O 5.000000 5.000000 0.000000\n"
    "H 4.414000 5.757000 0.000000\n"
    "H 4.414000 4.243000 0.000000\n"
)


def _walk(widget):
    """Yield ``widget`` and every widget below it, once each."""
    seen = set()
    stack = [widget]
    while stack:
        current = stack.pop()
        if id(current) in seen:
            continue
        seen.add(id(current))
        yield current
        for child in getattr(current, "children", ()) or ():
            stack.append(child)


def _button(tab_widget, description):
    """A button found the way a reader finds it: in the built tab."""
    for widget in _walk(tab_widget):
        if getattr(widget, "description", None) == description:
            return widget
    raise AssertionError(
        f"no widget in the tab is described {description!r}; the panel the "
        "alignment section serves is not in the built tree"
    )


def _rmsd_button(tab_widget):
    return _button(tab_widget, "RMSD")


def _copy_button(tab_widget):
    """The trajectory frame's copy button (not the coord-preview one).

    Both buttons carry the same description; the frame one sits in the
    trajectory controls row, whose frame input is classed ``calc-xyz-frame-input``.
    """
    for widget in _walk(tab_widget):
        children = list(getattr(widget, "children", ()) or ())
        if not any("calc-xyz-frame-input" in str(
                getattr(c, "_dom_classes", ())) or any(
                "calc-xyz-frame-input" in str(getattr(d, "_dom_classes", ()))
                for d in _walk(c)) for c in children):
            continue
        for child in children:
            if getattr(child, "description", None) == "📋 Copy Coordinates":
                return child
    raise AssertionError(
        "no frame-copy button beside the trajectory frame input was found in "
        "the built tab"
    )


#: The reference box's own placeholder -- what tells it apart from the several
#: other blank text areas in the tab.  Selecting it by that string rather than
#: by position keeps this test from silently typing into the wrong box.
_REFERENCE_PLACEHOLDER = "Paste reference coordinates here"


def _reference_box(tab_widget):
    """The box a reader pastes the reference coordinates into."""
    for widget in _walk(tab_widget):
        placeholder = getattr(widget, "placeholder", "") or ""
        if _REFERENCE_PLACEHOLDER in placeholder:
            return widget
    raise AssertionError(
        f"no widget in the tab is placeheld {_REFERENCE_PLACEHOLDER!r}; the "
        "reference input the alignment section is fed from is not in the tree"
    )


#: The five names the tab's own body calls.  Everything else in the section is
#: reached through these, so these are the whole interface and the only ones
#: the tab keeps a definition for.
_CALLED_FROM_THE_TAB = (
    "_calc_parse_xyz_lines",
    "_calc_build_xyz_from_symbols_coords",
    "_calc_parse_reference_xyz_input",
    "_calc_get_current_xyz_model",
    "_calc_align_reference_to_target",
)


@pytest.fixture
def tab(tmp_path, monkeypatch):
    from delfin.dashboard import tab_calculations_browser

    for name in ("calc", "archive", "office"):
        (tmp_path / name).mkdir()
    monkeypatch.setenv("DELFIN_VOILA_ROOT_DIR", str(tmp_path))
    job = tmp_path / "calc" / "Job"
    job.mkdir()
    (job / "mol.xyz").write_text(_TARGET_XYZ, encoding="utf-8")

    ctx = DashboardContext(
        calc_dir=tmp_path / "calc",
        archive_dir=tmp_path / "archive",
        office_dir=tmp_path / "office",
    )
    sent = []
    ctx.run_js = lambda script, **_kwargs: sent.append(script)
    tab_widget, refs = tab_calculations_browser.create_tab(ctx)
    refs["sheet_state"]["current_path"] = "Job"
    refs["calc_list_directory"]()
    return {"tab": tab_widget, "refs": refs, "job": job,
            "browser": tab_calculations_browser, "sent": sent}


def _open_target(tab):
    """Select mol.xyz in the listing, the way opening it does."""
    refs = tab["refs"]
    listing = refs["calc_file_list"]
    label = next(
        str(option[1] if isinstance(option, tuple) else option)
        for option in listing.options
        if "mol.xyz" in str(option)
    )
    listing.value = (label,)
    return refs


def _run_rmsd(tab):
    """Click RMSD on mol.xyz with the reference typed in, as a reader would."""
    _open_target(tab)
    _reference_box(tab["tab"]).value = _REFERENCE_XYZ
    _rmsd_button(tab["tab"]).click()
    return tab["job"]


def test_the_rmsd_button_aligns_and_writes_the_aligned_reference(tab):
    """Clicked in the real tab, RMSD produces the file it always produced.

    This is the control: it passes on ``origin/main`` and on the branch.
    """
    job = _run_rmsd(tab)

    written = sorted(p.name for p in job.glob("*_aligned_ref*.xyz"))
    assert written, (
        f"clicking RMSD wrote no aligned reference beside mol.xyz; "
        f"the folder holds {sorted(p.name for p in job.iterdir())}"
    )

    text = (job / written[0]).read_text(encoding="utf-8")
    lines = text.splitlines()
    assert lines[0].strip() == "3", "the aligned reference is a 3-atom XYZ"
    assert "RMSD=0.000000" in lines[1], (
        f"a rotated, translated copy of the target must align at RMSD 0, "
        f"and the comment says {lines[1]!r}"
    )


def test_patching_the_section_in_its_new_module_changes_what_the_button_runs(
    tab, monkeypatch
):
    """The moved code is what the button executes, not a copy left behind."""
    from delfin.dashboard import tab_calculations_browser_alignment as alignment

    calls = []

    def spy(*args, **kwargs):
        calls.append(args)
        raise AssertionError("stopped by the test, after recording the call")

    monkeypatch.setattr(alignment, "_calc_align_reference_to_target", spy)

    job = _run_rmsd(tab)

    assert calls, (
        "the RMSD button did not go through "
        "tab_calculations_browser_alignment._calc_align_reference_to_target"
    )
    assert not sorted(job.glob("*_aligned_ref*.xyz")), (
        "the patched function was bypassed and the real one wrote its file"
    )


def test_the_frame_copy_button_reads_coordinates_through_the_module(
    tab, monkeypatch
):
    """The one call site left in the browser resolves the module per call.

    ``_calc_parse_xyz_lines`` is the one moved name with a caller outside the
    section (the frame-copy button).  A patch on the module -- a fix shipped in
    it -- must reach that button without rebuilding the tab.
    """
    from delfin.dashboard import tab_calculations_browser_alignment as alignment

    _open_target(tab)
    tab["sent"].clear()
    _copy_button(tab["tab"]).click()
    assert tab["sent"], "the frame-copy button sent no clipboard script"
    assert "0.00000000" in tab["sent"][-1], (
        "the frame-copy button did not format the coordinates through the "
        "alignment module's parser and writer"
    )

    calls = []

    def spy(*args, **kwargs):
        calls.append(args)
        raise RuntimeError("spied: stop before the coordinates are read")

    monkeypatch.setattr(alignment, "_calc_parse_xyz_lines", spy)
    tab["sent"].clear()
    _copy_button(tab["tab"]).click()

    assert calls, (
        "the frame-copy button did not reach _calc_parse_xyz_lines through "
        "tab_calculations_browser_alignment; the browser kept its own copy"
    )
    assert "0.00000000" not in tab["sent"][-1], (
        "the spy was bypassed and the real parser formatted the coordinates"
    )


def test_the_tab_reaches_the_section_through_the_module_at_call_time(tab):
    """What the tab runs is read off the module when the button is clicked.

    The five names the tab's body calls are thin delegations, not copies, so a
    patch on the module -- and a fix shipped in it -- takes effect without
    rebuilding the tab.
    """
    module = inspect.getsource(tab["browser"])
    for name in _CALLED_FROM_THE_TAB:
        assert f"return _alignment.{name}(" in module, (
            f"{name} is not delegated to the alignment module in the tab's source"
        )

    from delfin.dashboard import tab_calculations_browser_alignment as alignment

    calls = []

    def spy(*args, **kwargs):
        calls.append(args)
        raise AssertionError("stopped by the test, after recording the call")

    # Patched after the tab was built: a delegation is looked up per call.
    original = alignment._calc_parse_xyz_lines
    alignment._calc_parse_xyz_lines = spy
    try:
        job = _run_rmsd(tab)
    finally:
        alignment._calc_parse_xyz_lines = original

    assert calls, (
        "the tab did not reach _calc_parse_xyz_lines through the module when "
        "the button was clicked; it kept its own reference to it"
    )
    assert not sorted(job.glob("*_aligned_ref*.xyz"))


def test_the_kabsch_superposition_is_the_same_math_after_the_move():
    """The module's Kabsch superposition still solves the same problem.

    This pins the math the RMSD number is made of, not just its end value.
    Through the button alone a broken superposition can hide: when RDKit is
    installed its own transform wins the candidate scoring at RMSD 0, so the
    written file cannot tell that ``_calc_kabsch_align`` turned the structure
    the wrong way.  Here the function is called with what it promises --
    two coordinate sets -- and a rotated, translated copy of the target must
    superpose onto it at RMSD zero, anywhere, with or without RDKit.
    """
    import numpy as np

    from delfin.dashboard import tab_calculations_browser_alignment as alignment

    target = np.array([
        [0.000000, 0.000000, 0.000000],
        [0.757000, 0.586000, 0.000000],
        [-0.757000, 0.586000, 0.000000],
    ])
    # Same molecule rotated 90 degrees about z, then translated by 5 A in x/y.
    reference = np.array([
        [5.000000, 5.000000, 0.000000],
        [4.414000, 5.757000, 0.000000],
        [4.414000, 4.243000, 0.000000],
    ])

    aligned, rmsd = alignment._calc_kabsch_align(reference, target)

    assert rmsd < 1e-9, (
        f"a rotated, translated copy must superpose at RMSD 0; got {rmsd!r} "
        "-- a transposed or sign-flipped rotation lands far from the target"
    )
    assert np.allclose(aligned, target, atol=1e-9), (
        "the returned coordinates are not the reference brought onto the "
        "target; the rotation is applied the wrong way"
    )


def test_the_kabsch_rotation_stays_proper_for_a_mirrored_structure():
    """A mirror image is not reachable by rotation, and the code says so.

    ``_calc_kabsch_align`` corrects the SVD when its raw result is a
    reflection.  Dropping that correction makes the mirrored case look
    *better* (RMSD 0 by reflecting), which is exactly the silent chemistry
    error: two mirror-image structures reported as identical.  A hand-built
    chiral arrangement (a carbon at each pair of alternating cube corners)
    and its mirror decide the contract: the returned rotation must be proper
    (det +1) and the mirrored RMSD must be clearly above zero.
    """
    import numpy as np

    from delfin.dashboard import tab_calculations_browser_alignment as alignment

    reference = np.array([
        [1.0, 1.0, 1.0],
        [1.0, -1.0, -1.0],
        [-1.0, 1.0, -1.0],
        [-1.0, -1.0, 1.0],
    ])
    mirrored = reference.copy()
    mirrored[:, 0] *= -1.0                       # reflect through the yz plane

    _aligned, rmsd, rotation = alignment._calc_kabsch_align(
        reference, mirrored, return_rotation=True
    )

    assert abs(float(np.linalg.det(rotation)) - 1.0) < 1e-9, (
        f"the returned rotation is not proper (det {np.linalg.det(rotation)!r}); "
        "without the reflection correction the function maps a structure onto "
        "its mirror image, which no rotation can do"
    )
    assert rmsd > 0.1, (
        f"a mirror image superposed by a proper rotation cannot sit at "
        f"RMSD {rmsd!r}; reporting it near zero hides chirality"
    )


def test_the_section_left_the_browser(tab):
    """The section is in the module, and the browser no longer defines it.

    The 16 names were closure locals of ``create_tab`` on the base -- they had
    no module-level path there either, so this asserts the move, not the
    absence of a path that never existed.  What must not happen is a copy of
    the section left behind in the browser: two implementations of one
    alignment drift apart and the browser's would be the one running.
    """
    from delfin.dashboard import tab_calculations_browser_alignment as alignment

    provided = {name for name in _ALIGNMENT_NAMES if hasattr(alignment, name)}
    assert provided == set(_ALIGNMENT_NAMES), (
        f"the alignment module is missing {sorted(set(_ALIGNMENT_NAMES) - provided)}"
    )

    browser_source = inspect.getsource(tab["browser"])
    redeclared = [
        name for name in _ALIGNMENT_NAMES
        if f"def {name}(" in browser_source
        and name not in _CALLED_FROM_THE_TAB
    ]
    assert not redeclared, (
        "the browser still defines parts of the alignment section, so there "
        f"are two copies of {redeclared}"
    )
