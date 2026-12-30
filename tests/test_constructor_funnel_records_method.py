"""R3: the constructor_funnel path records the method that ran.

The funnel writes ``guppy_settings.json`` from its own dict, so the
screen method actually run never reached the artifact on this path.
After ``run_sampling`` returns, ``_recorded_screen_method_writeback``
reads the recorded method and writes it back into the artifact.
"""
import json
from pathlib import Path

from delfin import guppy_sampling


def test_writeback_reaches_the_constructor_funnel_artifact(
        monkeypatch, tmp_path):
    job = tmp_path / "job"
    job.mkdir()
    settings = job / "guppy_settings.json"
    settings.write_text(json.dumps({"mode": "constructor_funnel"}),
                        encoding="utf-8")

    monkeypatch.setattr(
        guppy_sampling, "_recorded_screen_method",
                                lambda: "gxtb")
    monkeypatch.setattr(
        guppy_sampling, "gxtb_screen_energy_binary",
        lambda: "")

    guppy_sampling._recorded_screen_method_writeback(settings)

    stored = json.loads(settings.read_text(encoding="utf-8"))
    assert stored["screen_method_run"] == "gxtb"
