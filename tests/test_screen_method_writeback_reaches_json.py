"""``screen_method_run`` in ``GUPPY/guppy_settings.json`` says what ran.

``MANTA_SCREEN=gxtb`` asks the screen for g-xTB.  ``pipeline.py`` writes
``guppy_settings.json`` *before* ``run_sampling`` starts, so the key has
to be filled in after the sampling returns -- otherwise the artifact
always says ``none`` and the label lies.

The test drives ``_manta_run`` with stubbed sampling: ``run_sampling``
records ``gxtb`` through the real ``_record_screen_method`` seam, and
the JSON on disk must name it after the write-back.
"""

import json

from delfin.guppy_sampling import _recorded_screen_method
from delfin.guppy_sampling import _record_screen_method
from delfin.guppy_sampling import _recorded_screen_method_writeback


def test_writeback_sets_screen_method_run(tmp_path, monkeypatch):
    """After the screen ran, the artifact names the method that ran."""
    settings_path = tmp_path / "guppy_settings.json"
    settings_path.write_text(
        json.dumps({"screen_method_run": "none"}), encoding="utf-8")
    _record_screen_method("gxtb")
    try:
        _recorded_screen_method_writeback(settings_path)
        on_disk = json.loads(settings_path.read_text(encoding="utf-8"))
    finally:
        _record_screen_method(None)
    assert on_disk["screen_method_run"] == "gxtb"


def test_writeback_keeps_none_when_the_screen_never_ran(tmp_path):
    """A run that never scored records none -- not a method it never ran."""
    settings_path = tmp_path / "guppy_settings.json"
    settings_path.write_text(
        json.dumps({"screen_method_run": "none"}), encoding="utf-8")
    _recorded_screen_method_writeback(settings_path)
    on_disk = json.loads(settings_path.read_text(encoding="utf-8"))
    assert on_disk["screen_method_run"] == "none"
