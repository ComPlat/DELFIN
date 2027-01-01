"""The retry glob follows the input file's own stem.

``OrcaInputModifier.apply_recovery`` names retry inputs from the input
file (``inp_file.with_suffix``), so a step whose ``inp_path`` stem
differs from ``step_name`` writes ``<stem>.retry<N>.inp``.  The glob
used ``step_name`` and missed those -- the forced-frequency recovery
never fired for such a step.
"""

from pathlib import Path

from delfin.workflows.engine.verified_minimum import _skip_freq_retry


def _write_retry(home: Path, stem: str, bang: str) -> None:
    (home / f"{stem}.retry2.inp").write_text(f"! {bang}\n", encoding="utf-8")


def test_finds_retry_input_when_stem_differs_from_step_name(tmp_path):
    _write_retry(tmp_path, "ox1", "OPT")
    found = _skip_freq_retry("ox_step_1", Path("ox1.inp"), tmp_path)
    assert found is not None, "the retry glob must follow inp_path.stem"


def test_highest_retry_number_wins(tmp_path):
    (tmp_path / "ox1.retry1.inp").write_text("! OPT\n", encoding="utf-8")
    _write_retry(tmp_path, "ox1", "OPT")
    found = _skip_freq_retry("ox_step_1", Path("ox1.inp"), tmp_path)
    assert found is not None and found.name == "ox1.retry2.inp"


def test_none_when_no_retry_exists(tmp_path):
    assert _skip_freq_retry("ox_step_1", Path("ox1.inp"), tmp_path) is None
