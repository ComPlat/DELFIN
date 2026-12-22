"""A run's provenance record survives a crash mid-run, and a resume continues it.

THE DEFECT. ``build_record``/``write_record`` had exactly one product caller --
``delfin/cli.py``, at the END of the pipeline. A run killed mid-way left no
``PROVENANCE.json`` at all, so the record of what it had been computing from
was gone exactly in the case a person needs to reconstruct it. The numbers on
disk survive a crash; the provenance did not.

WHAT IS MEASURED, in three parts:

1. **An injected crash leaves a readable record.** The pipeline is made to
   raise after the run has started, and the ``running`` record written before
   it is still on disk, parses, and names the input files with their sha256.
2. **A resume continues the same record.** Finishing after that crash keeps the
   ``step_id`` the provisional record already had (the inputs did not change,
   and the id is content-derived) and names it in ``resumed_from``, instead of
   minting a new
   identity for a run that was already half-recorded.
3. **A completed run is not silently replaced.** A second run in a folder that
   holds a finished record sets that record aside rather than losing it -- a
   provenance record is not reconstructable.

The control (a run that completes normally still writes its record) is green on
both sides, so a red here means the crash path broke, not that provenance is
untested.

RED on the base (measured): ``begin_record``/``finish_record`` do not exist
there, so part 1 has no record at all after the injected crash and part 2's id
comparison has nothing to compare. The module is imported lazily inside each
test so the control still collects on the base.
"""

from __future__ import annotations

import json
import os
from pathlib import Path

import pytest


def _run_folder(tmp_path: Path) -> Path:
    """A run folder with a CONTROL the real reader accepts, as a run has.

    The CONTROL carries the values ``delfin.config.read_control_file``
    requires (method, charge, solvent with its implicit model), so the CLI
    reaches the crash point instead of refusing at validation.
    """
    run = tmp_path / "run"
    run.mkdir()
    (run / "CONTROL.txt").write_text(
        "# CONTROL\n"
        "method=classic\n"
        "input_file=input.xyz\n"
        "NAME=water\n"
        "charge=0\n"
        "implicit_solvation_model=CPCM\n"
        "solvent=water\n",
        encoding="utf-8")
    (run / "input.xyz").write_text(
        "3\nwater\nO 0.0 0.0 0.0\nH 0.0 0.0 0.96\nH 0.93 0.0 -0.24\n",
        encoding="utf-8")
    return run


def _module():
    """The module under test, imported on use so the base still collects."""
    from delfin import provenance_record

    return provenance_record


class TestACrashLeavesAReadableRecord:
    """The record written before the pipeline is on disk after a crash."""

    def test_the_running_record_survives_an_injected_crash(self, tmp_path):
        pr = _module()
        run = _run_folder(tmp_path)

        pr.begin_record(run)                     # before the pipeline

        # The "crash": the pipeline raises after the run has started. Nothing
        # after begin_record() runs -- no finish, no cleanup -- exactly what a
        # wall-time kill or an OOM leaves behind.
        with pytest.raises(RuntimeError):
            raise RuntimeError("injected crash mid-run")

        record = pr.read_record(run)             # must exist and parse
        assert record["result"]["phase"] == pr.PHASE_RUNNING, (
            "a run that never finished must not claim to be complete: "
            f"{record['result']!r}")
        paths = {f["path"] for f in record["input_files"]}
        assert "CONTROL.txt" in paths, (
            f"the record must name the control file it was made from: {paths}")
        assert record["input_files"], "at least one input digest is recorded"
        for entry in record["input_files"]:
            assert entry.get("sha256"), (
                f"every recorded input carries its sha256: {entry!r}")

    def test_the_record_names_no_absolute_home_path(self, tmp_path):
        """The PR-public rule holds on the crash path too."""
        pr = _module()
        run = _run_folder(tmp_path)
        pr.begin_record(run)
        text = (run / pr.PROVENANCE_FILE).read_text(encoding="utf-8")
        assert str(tmp_path) not in text, (
            "the record must not carry an absolute path from this machine: "
            f"{text[:400]!r}")


class TestAResumeContinuesTheSameRecord:
    """Finishing after the crash keeps the identity already written."""

    def test_finishing_keeps_the_step_id_the_crash_left(self, tmp_path):
        pr = _module()
        run = _run_folder(tmp_path)

        pr.begin_record(run)
        after_crash = pr.read_record(run)
        assert after_crash["result"]["phase"] == pr.PHASE_RUNNING

        pr.finish_record(run)                    # the resumed run completes
        finished = pr.read_record(run)

        assert finished["result"]["phase"] == pr.PHASE_COMPLETE
        assert finished["step_id"] == after_crash["step_id"], (
            "a resumed run is the SAME result continuing, so its record keeps "
            f"the id the crash left: {after_crash['step_id']!r} -> "
            f"{finished['step_id']!r}")
        assert finished.get("resumed_from", {}).get("step_id") == \
            after_crash["step_id"], (
                "the continuity must be visible in the record, not only implied "
                f"by equal ids: {finished.get('resumed_from')!r}")

    def test_a_finished_record_is_set_aside_not_lost(self, tmp_path):
        """A second run in the same folder keeps the first run's record."""
        pr = _module()
        run = _run_folder(tmp_path)

        pr.begin_record(run)
        pr.finish_record(run)
        first = pr.read_record(run)
        assert first["result"]["phase"] == pr.PHASE_COMPLETE

        # A NEW run starts in the same folder (a recalc): it must not destroy
        # the finished run's record, which is not reconstructable.
        pr.begin_record(run)
        aside = sorted(run.glob("PROVENANCE.complete-*.json"))
        assert len(aside) == 1, (
            "the finished run's record must be kept aside, not overwritten: "
            f"{[p.name for p in run.iterdir()]}")
        kept = json.loads(aside[0].read_text(encoding="utf-8"))
        assert kept["result"]["phase"] == pr.PHASE_COMPLETE
        assert kept["step_id"] == first["step_id"]


    def test_a_recalc_from_changed_inputs_gets_its_own_content_id(self, tmp_path):
        """``step_id`` is content-derived (``compute_step_id``): the same
        inputs give the same id, so a downstream result can name its ancestor.
        A recalc in the same folder from an EDITED CONTROL is a different
        calculation; handing it the finished run's id made two different
        contents answer to one id, and a link to the first run then resolved
        to the second. The continuity belongs in ``resumed_from``."""
        pr = _module()
        run = _run_folder(tmp_path)
        pr.begin_record(run)
        pr.finish_record(run)
        first = pr.read_record(run)

        control = run / "CONTROL.txt"
        control.write_text(control.read_text(encoding="utf-8")
                           .replace("charge=0", "charge=1"), encoding="utf-8")
        pr.begin_record(run)
        pr.finish_record(run)
        second = pr.read_record(run)

        assert second["step_id"] == pr.build_record(run)["step_id"], (
            "the record's id is not the id of what it was made of: "
            f"{second['step_id']!r}")
        assert second["step_id"] != first["step_id"], (
            "a calculation from different inputs carries the earlier run's id")
        assert second.get("resumed_from", {}).get("step_id") == first["step_id"]

class TestTheControlAFinishedRunStillWritesItsRecord:
    """Green on both sides: the ordinary finish path is unchanged."""

    def test_a_run_that_completes_writes_a_complete_record(self, tmp_path):
        pr = _module()
        run = _run_folder(tmp_path)
        pr.begin_record(run)
        pr.finish_record(run)
        record = pr.read_record(run)
        assert record["schema_version"] == pr.SCHEMA_VERSION
        assert record["result"]["phase"] == pr.PHASE_COMPLETE
        assert record.get("step_id", "").startswith("pv1:")


class TestTheProductCallsItThroughTheCli:
    """The hook is in ``cli.main``, not only in the module.

    An import is not a caller. This drives the entry point a person runs and
    crashes the pipeline AFTER the record has been started, then reads the
    record off disk -- the crash-survival claim measured end to end.
    """

    def test_cli_main_leaves_a_running_record_when_the_pipeline_crashes(
            self, tmp_path, monkeypatch):
        pr = _module()
        run = _run_folder(tmp_path)

        import delfin.cli as cli_mod

        started: list[Path] = []
        real_begin = pr.begin_record

        def spy_begin(result_dir, **kwargs):
            out = real_begin(result_dir, **kwargs)
            started.append(out)
            return out

        monkeypatch.setattr(pr, "begin_record", spy_begin)

        # The CLI's imports set DELFIN_* defaults as a side effect. Snapshot the
        # environment and put it back, so the run under test leaves the process
        # exactly as it found it (the suite flags a leaked DELFIN_* flag, and a
        # leak here would be the test's, not the product's).
        before = {k: v for k, v in os.environ.items() if k.startswith("DELFIN_")}

        def _restore() -> None:
            for key in [k for k in os.environ
                        if k.startswith("DELFIN_") and k not in before]:
                os.environ.pop(key, None)
            for key, value in before.items():
                os.environ[key] = value

        monkeypatch.setenv("DELFIN_GLOBAL_LOG", str(run / "delfin_run.log"))
        monkeypatch.setenv("DELFIN_RECALC", "0")

        # The crash lands one step AFTER the record is started:
        # _run_inputs_as_read has already returned and begin_record has run, so
        # the record exists; _normalize_input_file raises before any job can
        # start. This is the shape of a real crash -- the run got as far as
        # reading its inputs and then died.
        def boom(*_a, **_k):
            raise RuntimeError("injected crash after the record was started")

        monkeypatch.setattr(cli_mod, "_normalize_input_file", boom)

        rc = cli_mod.main([
            str(run),
            "--control", str(run / "CONTROL.txt"),
        ])
        _restore()

        assert started, (
            "cli.main must call begin_record -- the hook is what makes a "
            f"crashed run keep its provenance (rc={rc})")
        assert rc != 0, (
            f"the injected crash must fail the run, not pass silently (rc={rc})")

        # The claim, measured on the file the crash left behind:
        record = pr.read_record(run)
        assert record["result"]["phase"] == pr.PHASE_RUNNING
        paths = {f["path"] for f in record["input_files"]}
        assert "CONTROL.txt" in paths, (
            f"the crashed run's record names its control file: {paths}")

