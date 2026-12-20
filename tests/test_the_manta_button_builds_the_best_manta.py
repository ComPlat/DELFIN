"""The MANTA button builds the best MANTA DELFIN ships, named in one place.

``delfin.cli_manta.best_construction`` names the current best shipped MANTA
(today MANTA2). The dashboard's MANTA button reads it at every press and
``delfin-manta`` takes every setting not given on its command line from it, so
shipping a better version means changing that one definition: no widget
default, no CLI default. The settings row asks only what a chemist decides
(sort by energy, optimise, spin); everything else stays on the command line.

The build is faked here (the construction is not what is tested); the real
build of the two entry points is compared byte for byte in
tests/test_cli_dashboard_parity.py.
"""

from __future__ import annotations

import os
import re

import pytest

from delfin import cli_manta

_ONE_ATOM = [("Cu       0.000000     0.000000     0.000000", "linear")]
#: The build keywords the resolver sets, as the build receives them.
_BUILD_KEYS = {"quality_mode": "quality_mode", "seeds_override": "seeds_override",
               "num_confs": "num_confs", "max_isomers": "max_isomers",
               "collapse": "collapse_label_variants", "deterministic": "deterministic",
               "apply_uff": "apply_uff"}


def _dashboard_build(monkeypatch, **settings):
    """What the MANTA button hands the build: (build keywords, environment)."""
    from delfin.dashboard import input_processing as ip
    from delfin.dashboard import structure_editor as se

    seen = []

    def fake(smiles, kwargs, timeout=None, env=None):
        seen.append((dict(kwargs), dict(env or {})))
        return list(_ONE_ATOM), None

    monkeypatch.setattr(ip, "_isolation_wanted", lambda: True)
    monkeypatch.setattr(ip, "_build_isomers_isolated", fake)
    result = se._run_smiles_build("[Cu]", **se._manta_button_kwargs(**settings))
    assert not result.get("error"), result
    return seen[0]


def _cli_build(monkeypatch, tmp_path, *argv):
    """What delfin-manta hands the build for *argv*: (build keywords, environment)."""
    from delfin.common import manta_build

    seen = []

    def fake(smiles, kwargs, timeout=None, env=None):
        seen.append((dict(kwargs), dict(env or {})))
        return list(_ONE_ATOM), None

    monkeypatch.setattr(manta_build, "build_isomers_isolated", fake)
    assert cli_manta.main(["[Cu]", "-o", str(tmp_path / "out"), "-q", *argv]) == 0
    return seen[0]


def _without_delfin_env(monkeypatch):
    for key in list(os.environ):
        if key.startswith("DELFIN_"):
            monkeypatch.delenv(key, raising=False)


def _assert_builds(best, kwargs, env, *, charge):
    for key, build_key in _BUILD_KEYS.items():
        assert kwargs.get(build_key) == best[key], (key, kwargs.get(build_key), best[key])
    want = cli_manta.construction_env(best["construction"], charge=charge,
                                      manta2=best["manta2_rebuild"])
    assert env == want


def test_the_button_builds_what_the_resolver_names(monkeypatch, tmp_path):
    _without_delfin_env(monkeypatch)
    best = cli_manta.best_construction()
    # Today: MANTA2 -- the champion construction with the rebuild, deterministic,
    # quality extreme, the complete manifold.
    assert best["construction"] == "champion" and best["manta2_rebuild"] is True
    assert best["quality_mode"] == "extreme" and best["deterministic"] is True
    assert best["max_isomers"] == cli_manta._ALL_ISOMERS
    kwargs, env = _dashboard_build(monkeypatch)
    _assert_builds(best, kwargs, env, charge=0)
    assert env["DELFIN_MANTA2"] == "1"
    # delfin-manta with no option builds the same.
    cli_kwargs, cli_env = _cli_build(monkeypatch, tmp_path)
    for build_key in _BUILD_KEYS.values():
        assert cli_kwargs.get(build_key) == kwargs.get(build_key), build_key
    assert cli_env == {k: v for k, v in env.items() if k != "DELFIN_GFNFF_CHARGE"}


def test_changing_the_resolver_alone_changes_the_button_and_the_cli(monkeypatch, tmp_path):
    """A newer best version needs this one definition and nothing else."""
    _without_delfin_env(monkeypatch)
    newer = dict(cli_manta.best_construction(), construction="builder",
                 manta2_rebuild=False, quality_mode="max", seeds_override=17,
                 max_isomers=7, collapse=True, deterministic=False, apply_uff=False)
    asked = []

    def newer_best(smiles=None):
        asked.append(smiles)
        return dict(newer)

    monkeypatch.setattr(cli_manta, "best_construction", newer_best)
    kwargs, env = _dashboard_build(monkeypatch)
    # The resolver is asked with the SMILES, so a routing entry ("auto") fits in.
    assert asked == ["[Cu]"]
    _assert_builds(newer, kwargs, env, charge=0)
    assert env["DELFIN_MANTA2"] == "0" and "DELFIN_FFFREE_BUILDER" in env
    cli_kwargs, cli_env = _cli_build(monkeypatch, tmp_path / "cli")
    for build_key in _BUILD_KEYS.values():
        assert cli_kwargs.get(build_key) == kwargs.get(build_key), build_key
    assert cli_env == {k: v for k, v in env.items() if k != "DELFIN_GFNFF_CHARGE"}
    assert asked == ["[Cu]", "[Cu]"]


def test_the_cli_knobs_still_win_over_the_resolver(monkeypatch, tmp_path):
    _without_delfin_env(monkeypatch)
    kwargs, env = _cli_build(monkeypatch, tmp_path, "--quality", "fast", "--seeds", "5",
                             "--max-isomers", "3", "--no-deterministic",
                             "--no-manta2-rebuild", "--construction", "builder")
    assert kwargs["quality_mode"] == "fast" and kwargs["seeds_override"] == 5
    assert kwargs["max_isomers"] == 3 and kwargs["deterministic"] is False
    assert env == cli_manta.construction_env("builder", manta2=False)
    # An environment opt-out of the rebuild still holds on the command line.
    monkeypatch.setenv("DELFIN_MANTA2", "0")
    _kwargs, env = _cli_build(monkeypatch, tmp_path / "optout")
    assert env["DELFIN_MANTA2"] == "0"


def test_sort_optimise_and_spin_reach_the_build(monkeypatch):
    from delfin.dashboard import structure_editor as se

    plain = se._manta_button_kwargs()
    assert plain["rank"] is False and plain["opt_topn"] == -1 and plain["spin"] == "auto"
    chosen = se._manta_button_kwargs(sort_by_energy=True, optimise="Best 5", spin="3")
    assert chosen["rank"] is True and chosen["method"] == "gfn2"
    assert chosen["opt_topn"] == 5 and chosen["spin"] == "3"
    assert se._manta_button_kwargs(optimise="All")["opt_topn"] == 0
    # The construction is the best one whatever is chosen here: named, not chosen.
    assert chosen["construction"] == plain["construction"] == "best"
    assert not set(cli_manta.best_construction()) - {"construction", "apply_uff"} & set(chosen)


def _a_manta_editor():
    pytest.importorskip("ipywidgets")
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
        ctx, state={}, coords_widget=widgets.Textarea(value=""), viewer_height=560,
        schedule_ui_update=lambda func, *a, **k: func(*a, **k),
        update_view=lambda *a, **k: None, get_smiles_charge=lambda *a, **k: None)


def _row_controls(box):
    """Every control under *box*, with whether it is shown."""
    out = []

    def walk(widget, shown):
        shown = shown and getattr(widget.layout, "display", None) != "none"
        children = getattr(widget, "children", None)
        if children:
            for child in children:
                walk(child, shown)
        elif type(widget).__name__ != "HTML":
            out.append((widget, shown))
    walk(box, True)
    return out


def _row_text(box):
    """The words a user can see in *box*: labels, tooltips, placeholders, headings."""
    import ipywidgets as widgets

    words = []
    for widget, shown in _row_controls(box):
        if shown:
            words += [str(getattr(widget, "description", "")),
                      str(getattr(widget, "tooltip", "") or ""),
                      str(getattr(widget, "placeholder", "") or "")]
    stack = [box]
    while stack:
        widget = stack.pop()
        if isinstance(widget, widgets.HTML):
            words.append(re.sub("<[^>]+>", " ", widget.value))
        stack.extend(getattr(widget, "children", ()) or ())
    return " ".join(words)


def test_the_settings_row_asks_only_what_a_chemist_decides():
    part = _a_manta_editor()
    shown = [w.description for w, visible in _row_controls(part.manta_settings_row) if visible]
    assert shown == ["Sort by energy", "Optimise:"]
    assert part.manta_opt.options == ("No", "Best 5", "All")
    # The spin appears when an energy is computed, and only then.
    part.manta_sort.value = True
    assert part.manta_spin.layout.display == ""
    part.manta_sort.value = False
    assert part.manta_spin.layout.display == "none"
    part.manta_opt.value = "Best 5"
    assert part.manta_spin.layout.display == ""
    for gone in ("manta_quality", "manta_seeds", "manta_max_iso", "manta_rank",
                 "manta_det", "manta_m2", "manta_more"):
        assert not hasattr(part, gone), gone


def test_the_rows_use_no_internal_names():
    part = _a_manta_editor()
    part.manta_sort.value = True                   # the spin too
    text = _row_text(part.manta_settings_row) + " " + _row_text(part.weddell_check_row)
    for internal in ("champion", "MANTA2", "rebuild", "seed", "Seed", "Quality",
                     "Determinism", "gfnff", "paper_2026", "Judge:"):
        assert internal not in text, internal
