"""A staged tool path keeps the smart-recalc fingerprint.

Section 7b stages the orca-mlips venv onto node-local SSD, under a name that
carries the job id (``delfin_mlips_venv_9403825``), and rewrites the job's
input so that ``ProgExt`` names that copy.  The copy is unpacked anew for every
job, which means its size and its mtime are new in every job.

``compute_fingerprint`` hashes ``<dependency>:<size>:<mtime_ns>`` for every
dependency, and ``_collect_input_dependencies`` turns the quoted ``ProgExt``
argument into one.  Held at the staged copy, those numbers were two jobs'
worth of difference for one unchanged input: every finished MLIP job was
rerun once (reviewer repro: the same input mapped to
``delfin_mlips_venv_111`` and to ``_222`` gave ``ae0a31b7...`` and
``b6f78d20...``).

What the fingerprint has to hold is the file the input *asks for* -- the
source tree behind the stage -- so the stat is taken on
``unmap_staged(path)``, which is the identity when no map is set.  These tests
pin that with real files: the two staged copies get different sizes and
different mtimes on purpose, because that is exactly what the difference
between two jobs looks like, and a fixture without them would pass on the
broken code.
"""
import os

from delfin import smart_recalc

SOURCE_BODY = '#!/bin/sh\nexec orca-mlips --model x "$@"\n'
#: The same tree as job 111 unpacked it, one line longer than the source.
FIRST_BODY = SOURCE_BODY + "# copy of job 111\n"
#: And as job 222 unpacked it: another size again.
SECOND_BODY = SOURCE_BODY + "# copy of job 222, which has a longer header\n"


def _write(path, body, seconds):
    """Write *body* to *path* and stamp it with *seconds* since the epoch."""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(body)
    stamp = int(seconds * 1_000_000_000)
    os.utime(path, ns=(stamp, stamp))
    return path


class Scene:
    """A source venv, two jobs' staged copies of it, and inputs that name them.

    Everything lives under ``tmp_path`` and nothing carries a machine path:
    the map is built from the tmp tree, as Section 7b builds it from HOME and
    the node's SSD.
    """

    def __init__(self, tmp_path):
        self.root = tmp_path.resolve()
        self.tree = self.root / "src" / "mlip-envs" / "orca-mlips-venv"
        self.source = _write(
            self.tree / "bin" / "orca-mlips-aimnet2", SOURCE_BODY, 1_500_000_000)
        ssd = self.root / "ssd"
        self.first = _write(
            ssd / "delfin_mlips_venv_111" / "bin" / "orca-mlips-aimnet2",
            FIRST_BODY, 1_600_000_001.25)
        self.second = _write(
            ssd / "delfin_mlips_venv_222" / "bin" / "orca-mlips-aimnet2",
            SECOND_BODY, 1_700_000_002.75)
        self.job = self.root / "job"
        self.job.mkdir()
        # The fixture is only meaningful if the copies really differ.
        assert (self.first.stat().st_size != self.second.stat().st_size
                and self.first.stat().st_mtime_ns != self.second.stat().st_mtime_ns)
        assert self.source.stat().st_size not in (
            self.first.stat().st_size, self.second.stat().st_size)

    def staged_map(self, copy):
        """``DELFIN_STAGED_PATH_MAP`` as the job that staged *copy* exports it."""
        return f"{self.tree}=>{copy.parent.parent}"

    def inp(self, name, progext):
        """An input whose ``ProgExt`` names *progext*, in the job folder."""
        path = self.job / name
        path.write_text(
            "! Opt ExtOpt\n"
            "%pal nprocs 4 end\n"
            "%maxcore 2000\n"
            "%method\n"
            f'  ProgExt "{progext}"\n'
            '  Ext_Params "--model x --solvent water"\n'
            "end\n"
            "\n"
            "*xyz 0 1\n"
            "O 0.0 0.0 0.0\n"
            "H 0.0 0.0 0.96\n"
            "*\n"
        )
        return path


class TestTheFingerprintHoldsTheSourceNotThisJobsCopy:
    def test_two_jobs_with_one_input_agree(self, tmp_path, monkeypatch):
        scene = Scene(tmp_path)
        monkeypatch.setenv("DELFIN_STAGED_PATH_MAP", scene.staged_map(scene.first))
        first = smart_recalc.compute_fingerprint(scene.inp("first.inp", scene.first))
        monkeypatch.setenv("DELFIN_STAGED_PATH_MAP", scene.staged_map(scene.second))
        second = smart_recalc.compute_fingerprint(scene.inp("second.inp", scene.second))
        assert first == second, (
            "the fingerprint moved with the job id, so every finished MLIP job "
            "is rerun once"
        )

    def test_a_staged_input_hashes_like_the_source_input(self, tmp_path, monkeypatch):
        scene = Scene(tmp_path)
        monkeypatch.delenv("DELFIN_STAGED_PATH_MAP", raising=False)
        direct = smart_recalc.compute_fingerprint(scene.inp("direct.inp", scene.source))
        monkeypatch.setenv("DELFIN_STAGED_PATH_MAP", scene.staged_map(scene.first))
        staged = smart_recalc.compute_fingerprint(scene.inp("staged.inp", scene.first))
        assert staged == direct

    def test_a_changed_source_changes_the_fingerprint(self, tmp_path, monkeypatch):
        """The staged copy is this job's; the source is what the input asks for."""
        scene = Scene(tmp_path)
        monkeypatch.setenv("DELFIN_STAGED_PATH_MAP", scene.staged_map(scene.first))
        before = smart_recalc.compute_fingerprint(scene.inp("before.inp", scene.first))
        scene.source.write_text(SOURCE_BODY.replace("--model x", "--model uma-s-1p1"))
        assert smart_recalc.compute_fingerprint(
            scene.inp("after.inp", scene.first)) != before

    def test_without_a_map_the_real_file_is_still_hashed(self, tmp_path, monkeypatch):
        """An unset map is the identity: the fingerprint keeps its old blindness-free behaviour."""
        scene = Scene(tmp_path)
        monkeypatch.delenv("DELFIN_STAGED_PATH_MAP", raising=False)
        before = smart_recalc.compute_fingerprint(scene.inp("before.inp", scene.source))
        scene.source.write_text(SOURCE_BODY.replace("--model x", "--model uma-s-1p1"))
        assert smart_recalc.compute_fingerprint(
            scene.inp("after.inp", scene.source)) != before
