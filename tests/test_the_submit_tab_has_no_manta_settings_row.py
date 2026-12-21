"""The MANTA settings row is gone from the Submit tab.

The user decided the whole row goes: the GFN2-xTB energy order is worse
than WEDDELL's own (SORT FRAMES already gives that order), relaxing
duplicates the editor's Optimize / Optimize all buttons, and in a job
GUPPY runs the xTB step.  The MANTA button then builds with today's
defaults -- exactly what pressing MANTA without touching the row gave.
"""


def _a_manta_editor():
    """The same one-editor build the older MANTA-button test uses."""
    import tempfile
    from pathlib import Path

    import ipywidgets as widgets

    from delfin.dashboard import structure_editor
    from delfin.dashboard.context import DashboardContext

    room = Path(tempfile.mkdtemp())
    for name in ("calc", "archive", "office"):
        (room / name).mkdir()
    ctx = DashboardContext(calc_dir=room / "calc", archive_dir=room / "archive",
                           office_dir=room / "office")
    ctx.run_js = lambda _script: None
    return structure_editor.build(
        ctx, state={}, coords_widget=widgets.Textarea(value=""),
        viewer_height=560,
        schedule_ui_update=lambda func, *a, **k: func(*a, **k),
        update_view=lambda *a, **k: None, get_smiles_charge=lambda *a, **k: None)


def test_the_submit_tab_has_no_manta_settings_row():
    from delfin.dashboard import structure_editor as se

    part = _a_manta_editor()
    # The row is not built any more, and nothing under its old name is
    # handed to a tab: no attribute, no exported widget.
    assert not hasattr(part, "manta_settings_row")
    assert "manta_settings_row" not in part.exported
    for gone in ("manta_sort", "manta_opt", "manta_spin"):
        assert not hasattr(part, gone), gone


def test_the_manta_button_builds_with_today_defaults():
    from delfin.dashboard import structure_editor as se

    kwargs = se._manta_button_kwargs()
    # No rank, no opt: what pressing MANTA without the row gave today.
    assert kwargs["rank"] is False
    assert kwargs["opt_topn"] == -1
    assert kwargs["spin"] == "auto"
    # The construction is still the best one, for MANTA, AUTO and BEST.
    assert kwargs["construction"] == "best"
    assert kwargs["method"] == "gfn2"


def test_the_manta_cli_flags_still_parse():
    # The row is gone from the tab, but the command line keeps its knobs:
    # delfin-manta --rank / --opt / --spin.
    from delfin.dashboard import structure_editor as se

    chosen = se._manta_button_kwargs(sort_by_energy=True, optimise="Best 5",
                                     spin="3")
    assert chosen["rank"] is True and chosen["opt_topn"] == 5
    assert chosen["spin"] == "3"


def test_the_delfin_manta_parser_still_parses_rank_opt_spin():
    # The row's knobs survive on the command line: the parser behind
    # delfin-manta still takes --rank / --opt / --spin, with the same
    # defaults the MANTA button now builds with (rank False, opt None,
    # spin auto).
    from delfin import cli_manta

    ranked = cli_manta._build_parser().parse_args(
        ['CC(=O)O', '--rank', '--opt', '5', '--spin', '3'])
    assert ranked.rank is True and ranked.opt == 5 and ranked.spin == '3'
    bare = cli_manta._build_parser().parse_args(['CC(=O)O'])
    assert bare.rank is False and bare.opt is None and bare.spin == 'auto'
