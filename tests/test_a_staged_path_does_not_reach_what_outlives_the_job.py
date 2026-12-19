"""A staged path reaches ORCA and nothing else.

The staged trees are named after the job -- ``delfin_xtb_env_9403825``,
``delfin_mlips_venv_9403825`` -- and they are deleted when it ends.  The
staged spelling therefore belongs in exactly one place: the input ORCA
executes.  Two things outlive the job and must not carry it:

* the smart-recalc fingerprint, which hashes the input text.  With the job id
  in it, the same unchanged input hashes differently in every job, so every
  finished MLIP job is rerun once; and
* the provenance record (``XTB_GOAT.method.json``, ``mlip_preopt_provenance
  .json``), which would name a directory nobody can look at afterwards.

``unmap_staged`` is the reverse of ``remap_staged`` over the same map: the
tests here establish the inverse, that the fingerprint and the GOAT change
check ignore the job id, and that the records hold the source path.
"""
import json
import os
import pathlib

REPO = pathlib.Path(__file__).resolve().parents[1]

#: Two spellings of the same src tree and one of the xtb env, as Section 7b
#: writes them: the symlink spelling and its realpath share the one dst.
MAP_A = (
    "/src/mlip-envs/orca-mlips-venv=>/ssd/delfin_mlips_venv_111;"
    "/src/mlip-envs/orca-mlips-venv-real=>/ssd/delfin_mlips_venv_111;"
    "/src/qm_tools/.mamba_env/xtb=>/ssd/delfin_xtb_env_111"
)
#: The same two trees staged by a DIFFERENT job: another job id, so other dsts.
MAP_B = (
    "/src/mlip-envs/orca-mlips-venv=>/ssd/delfin_mlips_venv_222;"
    "/src/mlip-envs/orca-mlips-venv-real=>/ssd/delfin_mlips_venv_222;"
    "/src/qm_tools/.mamba_env/xtb=>/ssd/delfin_xtb_env_222"
)


def _inp_text(map_text):
    """The same input, written against the staged trees of ``map_text``."""
    from delfin.common.staged_paths import remap_staged

    progext = remap_staged(
        "/src/mlip-envs/orca-mlips-venv/bin/orca-mlips-aimnet2", map_text)
    xtb = remap_staged("/src/qm_tools/.mamba_env/xtb/bin/xtb", map_text)
    return (
        "! Opt ExtOpt\n"
        "%pal nprocs 8 end\n"
        "%maxcore 2000\n"
        "%method\n"
        f'  ProgExt "{progext}"\n'
        f'  Ext_Params "--model x --xtb-cmd {xtb} --solvent water"\n'
        "end\n"
        "\n"
        "*xyz 0 1\n"
        "O 0.0 0.0 0.0\n"
        "H 0.0 0.0 0.96\n"
        "*\n"
    )


class TestUnmapIsTheInverseOfRemap:
    def test_a_staged_path_names_its_source_again(self):
        from delfin.common.staged_paths import remap_staged, unmap_staged

        source = "/src/qm_tools/.mamba_env/xtb/bin/xtb"
        staged = remap_staged(source, MAP_A)
        assert staged == "/ssd/delfin_xtb_env_111/bin/xtb"
        assert unmap_staged(staged, MAP_A) == source

    def test_the_tail_is_kept_not_dropped(self):
        from delfin.common.staged_paths import unmap_staged

        assert (unmap_staged("/ssd/delfin_mlips_venv_111/lib/python3.11/x.py", MAP_A)
                == "/src/mlip-envs/orca-mlips-venv/lib/python3.11/x.py")

    def test_a_dst_with_two_srcs_maps_back_to_the_first(self):
        """B4 writes the symlink spelling and its realpath onto one dst.

        The record has to name the spelling DELFIN resolved -- the first one
        the map lists -- because that is what a later job's map knows again.
        """
        from delfin.common.staged_paths import unmap_staged

        assert (unmap_staged("/ssd/delfin_mlips_venv_111/bin/orca-mlips", MAP_A)
                == "/src/mlip-envs/orca-mlips-venv/bin/orca-mlips")

    def test_whole_components_like_the_forward_direction(self):
        from delfin.common.staged_paths import unmap_staged

        # "/ssd/delfin_xtb_env_1111" is not under "/ssd/delfin_xtb_env_111".
        assert (unmap_staged("/ssd/delfin_xtb_env_1111/bin/xtb", MAP_A)
                == "/ssd/delfin_xtb_env_1111/bin/xtb")
        assert (unmap_staged("/ssd/delfin_xtb_env_111", MAP_A)
                == "/src/qm_tools/.mamba_env/xtb")

    def test_unset_map_is_the_identity(self, monkeypatch):
        from delfin.common.staged_paths import unmap_staged

        monkeypatch.delenv("DELFIN_STAGED_PATH_MAP", raising=False)
        path = "/ssd/delfin_xtb_env_111/bin/xtb"
        assert unmap_staged(path) == path
        assert unmap_staged("") == ""
        assert unmap_staged(None) == ""

    def test_unmap_of_unmap_is_stable(self):
        """Unmapping a path that is already a source leaves it alone."""
        from delfin.common.staged_paths import unmap_staged

        source = "/src/qm_tools/.mamba_env/xtb/bin/xtb"
        assert unmap_staged(source, MAP_A) == source


class TestFingerprintIgnoresTheJobId:
    """Review point 2: a finished MLIP job must not be rerun for a job id."""

    def _fingerprint(self, tmp_path, name, text):
        from delfin import smart_recalc

        inp = tmp_path / name
        inp.write_text(text)
        return smart_recalc.compute_fingerprint(inp)

    def test_two_job_ids_give_one_fingerprint(self, tmp_path, monkeypatch):
        monkeypatch.setenv("DELFIN_STAGED_PATH_MAP", MAP_A)
        first = self._fingerprint(tmp_path, "a.inp", _inp_text(MAP_A))
        monkeypatch.setenv("DELFIN_STAGED_PATH_MAP", MAP_B)
        second = self._fingerprint(tmp_path, "b.inp", _inp_text(MAP_B))
        assert first == second, (
            "the fingerprint changed with the job id: every finished MLIP job "
            "is rerun once"
        )

    def test_a_staged_input_hashes_like_the_unstaged_one(self, tmp_path, monkeypatch):
        monkeypatch.delenv("DELFIN_STAGED_PATH_MAP", raising=False)
        unstaged = self._fingerprint(tmp_path, "home.inp", _inp_text(""))
        monkeypatch.setenv("DELFIN_STAGED_PATH_MAP", MAP_A)
        staged = self._fingerprint(tmp_path, "staged.inp", _inp_text(MAP_A))
        assert unstaged == staged

    def test_a_real_change_is_still_seen(self, tmp_path, monkeypatch):
        """The normalisation must not make the fingerprint blind."""
        monkeypatch.setenv("DELFIN_STAGED_PATH_MAP", MAP_A)
        before = self._fingerprint(tmp_path, "a.inp", _inp_text(MAP_A))
        changed = _inp_text(MAP_A).replace("--model x", "--model uma-s-1p1")
        after = self._fingerprint(tmp_path, "b.inp", changed)
        assert before != after

    def test_the_map_being_set_but_unused_changes_nothing(self, tmp_path, monkeypatch):
        """A DFT job in a staged MLIP run keeps its fingerprint stable."""
        monkeypatch.delenv("DELFIN_STAGED_PATH_MAP", raising=False)
        plain = "! Opt\n*xyz 0 1\nC 0 0 0\n*\n"
        before = self._fingerprint(tmp_path, "plain1.inp", plain)
        monkeypatch.setenv("DELFIN_STAGED_PATH_MAP", MAP_A)
        after = self._fingerprint(tmp_path, "plain2.inp", plain)
        assert before == after


class TestTheGoatInputIsThisJobsButNotAChange:
    """Review point 2, second half: a recalc does not rerun a finished GOAT.

    ``XTB_GOAT.inp`` has to name THIS job's staged trees -- last job's
    ``delfin_xtb_env_111`` is deleted with that job, and ORCA would fail on
    it.  So the file is written.  What must not happen is a change being
    reported where there is none: the mtime is kept, because the
    smart-recalc fingerprint holds the dependency's mtime and a new one
    reruns a finished GOAT.
    """

    def test_another_job_id_rewrites_the_path_but_keeps_the_mtime(
            self, tmp_path, monkeypatch):
        from delfin import xtb_crest

        on_disk = tmp_path / "XTB_GOAT.inp"
        on_disk.write_text(_inp_text(MAP_A))
        stamp = on_disk.stat().st_mtime_ns

        fresh = tmp_path / "fresh" / "XTB_GOAT.inp"
        fresh.parent.mkdir()
        fresh.write_text(_inp_text(MAP_B))
        monkeypatch.setenv("DELFIN_STAGED_PATH_MAP", MAP_B)

        xtb_crest._replace_if_changed(fresh, on_disk)

        # This job's tree is what ORCA must read: the old one is gone.
        assert "/ssd/delfin_xtb_env_222/bin/xtb" in on_disk.read_text()
        assert "/ssd/delfin_xtb_env_111" not in on_disk.read_text()
        # And nothing that watches the input sees a change.
        assert on_disk.stat().st_mtime_ns == stamp, "a finished GOAT would rerun"

    def test_the_fingerprint_does_not_move_either(self, tmp_path, monkeypatch):
        """The mtime is not the only thing watched: the hash must agree too."""
        from delfin import smart_recalc, xtb_crest

        goat = tmp_path / "XTB2_GOAT"
        goat.mkdir()
        inp = goat / "XTB_GOAT.inp"
        inp.write_text(_inp_text(MAP_A))
        monkeypatch.setenv("DELFIN_STAGED_PATH_MAP", MAP_A)
        before = smart_recalc.compute_fingerprint(inp)

        fresh = tmp_path / "fresh" / "XTB_GOAT.inp"
        fresh.parent.mkdir()
        fresh.write_text(_inp_text(MAP_B))
        monkeypatch.setenv("DELFIN_STAGED_PATH_MAP", MAP_B)
        xtb_crest._replace_if_changed(fresh, goat / "XTB_GOAT.inp")

        assert smart_recalc.compute_fingerprint(inp) == before

    def test_a_real_change_still_replaces(self, tmp_path, monkeypatch):
        from delfin import xtb_crest

        monkeypatch.setenv("DELFIN_STAGED_PATH_MAP", MAP_B)
        on_disk = tmp_path / "XTB_GOAT.inp"
        on_disk.write_text(_inp_text(MAP_A))
        fresh = tmp_path / "fresh" / "XTB_GOAT.inp"
        fresh.parent.mkdir()
        fresh.write_text(_inp_text(MAP_B).replace("--model x", "--model uma-s-1p1"))
        xtb_crest._replace_if_changed(fresh, on_disk)
        assert "--model uma-s-1p1" in on_disk.read_text()

    def test_an_unstaged_change_still_replaces(self, tmp_path, monkeypatch):
        from delfin import xtb_crest

        monkeypatch.delenv("DELFIN_STAGED_PATH_MAP", raising=False)
        on_disk = tmp_path / "XTB_GOAT.inp"
        on_disk.write_text("! Opt\n")
        fresh = tmp_path / "fresh" / "XTB_GOAT.inp"
        fresh.parent.mkdir()
        fresh.write_text("! Opt\n%maxcore 900\n")
        xtb_crest._replace_if_changed(fresh, on_disk)
        assert on_disk.read_text() == "! Opt\n%maxcore 900\n"

    def test_a_missing_destination_is_written(self, tmp_path, monkeypatch):
        from delfin import xtb_crest

        monkeypatch.setenv("DELFIN_STAGED_PATH_MAP", MAP_A)
        fresh = tmp_path / "fresh" / "XTB_GOAT.inp"
        fresh.parent.mkdir()
        fresh.write_text(_inp_text(MAP_A))
        dst = tmp_path / "gone" / "XTB_GOAT.inp"
        dst.parent.mkdir()
        xtb_crest._replace_if_changed(fresh, dst)
        assert dst.read_text() == _inp_text(MAP_A)


def _patch_provider(monkeypatch, *, progext):
    """Make the GOAT plan choose the orca-mlips provider with ``progext``.

    ``plan_goat`` and ``resolve_progext`` are imported inside
    ``_xtb_goat_mlip``, so neither is a module attribute of ``xtb_crest`` and
    patching it there would do nothing; the patches land on the modules the
    function looks them up in.
    """
    from delfin.mlp_tools import mlip_goat, orca_mlips

    plan = mlip_goat.GoatPlan(
        provider="orca-mlips", nworkers=4, workers=1, server_processes=1,
        reason="test", nprocs=1, fast_client=False)
    monkeypatch.setattr(mlip_goat, "plan_goat", lambda *a, **k: plan)
    monkeypatch.setattr(orca_mlips, "resolve_progext", lambda backend: progext)


class TestProvenanceRecordsTheSourcePath:
    """Review point 2, third part: ``XTB_GOAT.method.json``."""

    def test_the_goat_record_holds_the_unstaged_progext(self, tmp_path, monkeypatch):
        from delfin import xtb_crest

        monkeypatch.setenv("DELFIN_STAGED_PATH_MAP", MAP_A)
        staged = "/ssd/delfin_mlips_venv_111/bin/orca-mlips-aimnet2"
        monkeypatch.setattr(xtb_crest, "_gpu_visible", lambda: True)
        _patch_provider(monkeypatch, progext=staged)

        run_dir = tmp_path / "job"
        run_dir.mkdir()
        (run_dir / "input.txt").write_text("3\nwater\nO 0 0 0\nH 0 0 .9\nH 0 .8 0\n")

        def fake_orca(inp, out, **kwargs):
            (pathlib.Path(kwargs["working_dir"]) / "XTB_GOAT.globalminimum.xyz").write_text(
                "3\nwater\nO 0 0 0\nH 0 0 .9\nH 0 .8 0\n")
            pathlib.Path(out).write_text("****ORCA TERMINATED NORMALLY****\n")
            return True

        monkeypatch.setattr(xtb_crest, "run_orca", fake_orca)
        xtb_crest.XTB_GOAT(1, 0, {"xTB_method": "XTB2", "PAL": 8,
                                  "input_file": str(run_dir / "input.txt"),
                                  "global_opt_method": "mlip:aimnet2"})
        meta = json.loads(
            (run_dir / "XTB2_GOAT" / "XTB_GOAT.method.json").read_text())
        assert meta["progext"] == "/src/mlip-envs/orca-mlips-venv/bin/orca-mlips-aimnet2"
        assert "delfin_mlips_venv_111" not in json.dumps(meta), (
            "the record names a directory the job deleted"
        )
        assert meta["progext_staged_from_ssd"] is True

    def test_an_unstaged_goat_records_no_staging(self, tmp_path, monkeypatch):
        from delfin import xtb_crest

        monkeypatch.delenv("DELFIN_STAGED_PATH_MAP", raising=False)
        home = "/src/mlip-envs/orca-mlips-venv/bin/orca-mlips-aimnet2"
        monkeypatch.setattr(xtb_crest, "_gpu_visible", lambda: True)
        _patch_provider(monkeypatch, progext=home)

        run_dir = tmp_path / "job2"
        run_dir.mkdir()
        (run_dir / "input.txt").write_text("3\nwater\nO 0 0 0\nH 0 0 .9\nH 0 .8 0\n")

        def fake_orca(inp, out, **kwargs):
            (pathlib.Path(kwargs["working_dir"]) / "XTB_GOAT.globalminimum.xyz").write_text(
                "3\nwater\nO 0 0 0\nH 0 0 .9\nH 0 .8 0\n")
            pathlib.Path(out).write_text("****ORCA TERMINATED NORMALLY****\n")
            return True

        monkeypatch.setattr(xtb_crest, "run_orca", fake_orca)
        xtb_crest.XTB_GOAT(1, 0, {"xTB_method": "XTB2", "PAL": 8,
                                  "input_file": str(run_dir / "input.txt"),
                                  "global_opt_method": "mlip:aimnet2"})
        meta = json.loads(
            (run_dir / "XTB2_GOAT" / "XTB_GOAT.method.json").read_text())
        assert meta["progext"] == home
        assert meta["progext_staged_from_ssd"] is False

    def test_the_pre_opt_record_holds_source_paths_and_the_flag(self, monkeypatch):
        from delfin.dashboard import mlip_preopt

        monkeypatch.setenv("DELFIN_STAGED_PATH_MAP", MAP_A)
        parsed = mlip_preopt.read_final_input(
            "! Opt\n%pal nprocs 4 end\n*xyz 0 1\nO 0 0 0\n*\n")
        record = mlip_preopt.provenance(
            parsed, backend="aimnet2", model_version=None,
            progext="/ssd/delfin_mlips_venv_111/bin/orca-mlips-aimnet2",
            xtb_cmd="/ssd/delfin_xtb_env_111/bin/xtb",
            device="cpu", delfin_commit=None,
        )
        assert record["progext"] == (
            "/src/mlip-envs/orca-mlips-venv/bin/orca-mlips-aimnet2")
        assert record["staged_from_ssd"] is True
        assert "delfin_xtb_env_111" not in json.dumps(record)

    def test_the_pre_opt_record_without_staging(self, monkeypatch):
        from delfin.dashboard import mlip_preopt

        monkeypatch.delenv("DELFIN_STAGED_PATH_MAP", raising=False)
        parsed = mlip_preopt.read_final_input(
            "! Opt\n%pal nprocs 4 end\n*xyz 0 1\nO 0 0 0\n*\n")
        record = mlip_preopt.provenance(
            parsed, backend="aimnet2", model_version=None,
            progext="/src/v/bin/orca-mlips-aimnet2",
            xtb_cmd="/src/x/bin/xtb", device="cpu", delfin_commit=None,
        )
        assert record["progext"] == "/src/v/bin/orca-mlips-aimnet2"
        assert record["staged_from_ssd"] is False
