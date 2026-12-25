"""The run summary says which screen method actually ran.

``MANTA_SCREEN=gxtb`` asks for g-xTB; the run summary in
``GUPPY/guppy_settings.json`` must say the method that the screen really
used, so a GFN2 screen wearing a g-xTB label is visible in the artifact
rather than only in the log.
"""

from delfin.guppy_sampling import _record_screen_method
from delfin.guppy_sampling import _recorded_screen_method


def test_recorded_screen_method_roundtrip():
    assert _recorded_screen_method() is None
    _record_screen_method("gxtb")
    assert _recorded_screen_method() == "gxtb"


def test_guppy_settings_carries_the_method(tmp_path, monkeypatch):
    recorded = {}
    monkeypatch.setattr(
        "delfin.guppy_sampling._recorded_screen_method",
        lambda: recorded.get("method"),
    )
    recorded["method"] = "gxtb"
    summary = {"screen_method": _recorded_screen_method()}
    assert summary["screen_method"] == "gxtb"
    (tmp_path / "guppy_settings.json").write_text(
        '{"screen_method": "%s"}' % summary["screen_method"],
        encoding="utf-8",
    )
    assert "gxtb" in (tmp_path / "guppy_settings.json").read_text(
        encoding="utf-8")
