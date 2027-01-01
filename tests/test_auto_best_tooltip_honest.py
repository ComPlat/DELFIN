"""F1 red test: the AUTO tooltip must say what the preview really builds.

The preview in the dashboard is a best-MANTA manifold; the funnel pair
runs in the job (smiles_converter=AUTO).  The old tooltip promised the
preview was the pair -- preview != job.

Run: nice -n 15 ~/micromamba/envs/delfin-ci/bin/python -m pytest
     tests/test_auto_best_tooltip_honest.py -q
"""
import inspect

import pytest

se = pytest.importorskip("delfin.dashboard.structure_editor")

SOURCE = inspect.getsource(se)
# The AUTO tooltip text lives in constructor_preview (the editor module is
# at its size budget); the editor must use it for the AUTO button.
from delfin.dashboard.constructor_preview import AUTO_BUTTON_TOOLTIP  # noqa: E402


def test_the_auto_button_uses_the_shared_tooltip():
    assert "tooltip=_constructor_preview.AUTO_BUTTON_TOOLTIP" in SOURCE


def test_auto_tooltip_names_the_preview_and_the_job():
    assert "Press BUILD for" in AUTO_BUTTON_TOOLTIP, (
        "the AUTO tooltip must say what BUILD previews")
    assert "The preview here draws the best MANTA only" in AUTO_BUTTON_TOOLTIP, (
        "the AUTO tooltip must name the preview as a best-MANTA manifold")
    assert "The preview here draws" in AUTO_BUTTON_TOOLTIP, (
        "the AUTO tooltip must separate the dashboard preview from the job build")
    assert "build the SMILES with the measured builder pair" not in SOURCE, (
        "the tooltip must not promise the preview builds the funnel pair")


def test_auto_tooltip_says_what_the_job_builds_for_an_organic_smiles():
    # Since 31.12.2026 AUTO builds a metal-free SMILES ETKDG first
    # (AUTO_ORGANIC_ROUTE on by default); the tooltip must not promise the
    # metal pair for it, and must say the preview is another frame.
    assert "metal-free SMILES with ETKDG first" in AUTO_BUTTON_TOOLTIP
    assert "the job usually passes on another frame" in AUTO_BUTTON_TOOLTIP
    assert "AUTO: the job builds the measured builder pair (MANTA2 + " not in SOURCE


def test_best_tooltip_stays_honest():
    # BEST builds the resolver's MANTA both in the preview and in the job;
    # its tooltip already said so and stays pinned.
    assert "best MANTA DELFIN ships" in SOURCE
    assert "smiles_converter=BEST" in SOURCE
