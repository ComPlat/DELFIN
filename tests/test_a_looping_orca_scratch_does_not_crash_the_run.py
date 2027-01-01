"""A broken ORCA scratch (symlink loop, a file in the way) does not crash a run.

``_run_orca_isolated`` puts its isolated directory on $DELFIN_SCRATCH /
$ORCA_SCRDIR.  On Python <= 3.12 ``Path.resolve`` raises RuntimeError on a
symlink loop, which went uncaught out of ``_path_is_within``; on 3.13 the
check passes and ``mkdir`` on the loop raises instead.  Either way the run
now stays in its own job folder, as without a scratch, with a warning.
"""

from __future__ import annotations

from pathlib import Path

from delfin import orca


def _loop(tmp_path: Path) -> Path:
    a, b = tmp_path / "a", tmp_path / "b"
    a.symlink_to(b)
    b.symlink_to(a)
    return a


def test_a_symlink_loop_is_not_inside_anything(tmp_path: Path):
    job = tmp_path / "job"
    job.mkdir()
    assert orca._path_is_within(job, _loop(tmp_path)) is False
    assert orca._path_is_within(job, job) is True


def test_a_resolve_that_raises_reads_outside(tmp_path: Path, monkeypatch):
    """Python <= 3.12: resolve() raises RuntimeError on a loop."""
    job = tmp_path / "job"
    job.mkdir()

    def boom(self, strict=False):
        raise RuntimeError("Symlink loop from %r" % str(self))

    monkeypatch.setattr(Path, "resolve", boom)
    assert orca._path_is_within(job, tmp_path / "scratch") is False


def test_a_looping_scratch_keeps_the_run_in_its_job_folder(tmp_path: Path, caplog):
    job = tmp_path / "job"
    job.mkdir()
    with caplog.at_level("WARNING"):
        assert orca._isolation_base(job, str(_loop(tmp_path))) == job
    assert any("cannot be used" in r.getMessage() for r in caplog.records)


def test_a_file_in_the_way_keeps_the_run_in_its_job_folder(tmp_path: Path):
    job = tmp_path / "job"
    job.mkdir()
    blocker = tmp_path / "scratch"
    blocker.write_text("not a directory")
    assert orca._isolation_base(job, str(blocker)) == job


def test_a_good_scratch_is_used_and_a_job_on_it_stays_put(tmp_path: Path):
    job = tmp_path / "job"
    job.mkdir()
    scratch = tmp_path / "scratch" / "deep"
    assert orca._isolation_base(job, str(scratch)) == scratch
    assert scratch.is_dir()
    on_scratch = scratch / "run" / "job"
    on_scratch.mkdir(parents=True)
    assert orca._isolation_base(on_scratch, str(scratch)) == on_scratch
    assert orca._isolation_base(job, None) == job
    assert orca._isolation_base(job, "") == job
