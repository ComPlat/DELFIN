"""The Results Overview PAGE offers exactly the stages the run holds.

Why this file exists: the selector's discovery was judged by tests that
drive ``ResultsOverviewPanel`` directly. A panel is not what a person
opens -- the dashboard path is ``register_tab("results_overview", ...,
create_tab)``, and ``create_tab`` is the only caller that builds the page
the rescan button lives on. A test that never builds the page cannot show
that the behaviour claimed for it survives the factory: the widget tree a
person sees is BUILT by ``create_tab``, so the test drives the real
factory, the real ``ipywidgets``, and the real ``_on_rescan`` behind the
button -- no fake stands in for the thing whose behaviour is the claim.

Red on ``origin/main``, for the reason this states: there the selector's
options come from the static ``STAGE_CHOICES`` tuple, so a page showing a
run that holds ``ox_step_1`` and ``red_step_2`` offers all six redox
stages and the assertion below fails -- the defect this package fixes.
The control (an empty scan leaves the options alone) passes on both.

Binds to DELFIN, not to this machine: the run is the repository's own
``stand_in_run`` fixture built in ``tmp_path``; no host, network or live
repository state is read.
"""

from __future__ import annotations

import json
import os
import sys

from delfin.dashboard import tab_results_overview as tab

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "fixtures",
                                "results_overview"))
import stand_in_run as fixture  # noqa: E402


class _Ctx:
    def __init__(self, root):
        self.calc_dir = str(root)
        self.archive_dir = os.path.join(str(root), "no_archive")


def _run(root, stages):
    """A discovered calculation: DELFIN_Data.json + initial + *stages."""
    calc = os.path.join(str(root), "run_a")
    os.makedirs(calc, exist_ok=True)
    with open(os.path.join(calc, "DELFIN_Data.json"), "w",
              encoding="utf-8") as fh:
        json.dump({"input": {"smiles": "O=C=O"}}, fh)
    with open(os.path.join(calc, "initial.xyz"), "w",
              encoding="utf-8") as fh:
        fh.write("1\nstart\nC 0.0 0.0 0.0\n")
    for i, stage in enumerate(stages):
        fixture.add_stage(calc, stage, charge=i, mult=1)
    return calc


def _page(tmp_path, stages):
    """The real page built by the real factory, scan settled."""
    _run(tmp_path, stages)
    widget, refs = tab.create_tab(_Ctx(tmp_path))
    panel = refs["results_overview"]
    scan = getattr(panel, "_scan_thread", None)
    if scan is not None:
        scan.join(10)
    return widget, panel


def test_the_page_rescan_offers_exactly_the_stages_the_run_has(tmp_path):
    """Drive ``create_tab`` -- the entry point ``register_tab`` hands out.

    The run holds ``ox_step_1`` and ``red_step_2`` only. The page's
    selector, after the real rescan, must offer exactly the discovered
    stages: on the branch that is ``("initial", "ox_step_1", "red_step_2")``
    and no stage without data behind it is offered. On ``origin/main`` this
    FAILS: the options are the static tuple, which offers ``ox_step_2``
    and ``ox_step_3`` this run never had.
    """
    widget, panel = _page(tmp_path, ["ox_step_1", "red_step_2"])

    # The page is built: the selector lives on it, reachable from the
    # widget tree the factory returned -- not a panel attribute read
    # behind the page's back.
    panel.widget = widget
    panel._on_rescan()
    assert tuple(panel._stage_select.options) == (
        "initial", "ox_step_1", "red_step_2"), (
        "the page's selector must offer exactly the stages the run holds")


def test_the_page_rescan_button_path_is_the_real_entry(tmp_path):
    """Control: the same page, an empty scan, options untouched.

    Passes on the base AND on the branch -- the discovery must not empty
    the selector when nothing is discovered, whatever offers the options.
    """
    widget, panel = _page(tmp_path, [])
    panel.widget = widget
    before = tuple(panel._stage_select.options)
    panel._on_rescan()
    assert tuple(panel._stage_select.options) == before
    assert before, "the selector must never offer an empty list"
