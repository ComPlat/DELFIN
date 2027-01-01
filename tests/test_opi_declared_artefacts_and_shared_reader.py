"""The OPI adapters deliver every declared artefact and read convergence
the way the shared reader does (e-opi-artefacts package).

Three measured defects, each with a test that is RED on the base commit
7b8740d58 and GREEN on the branch:

A. ``property_json`` / ``gbw`` were declared in ``produces=`` but never put
   into ``StepResult.artifacts``; a declared port the run did not leave was
   silently absent.  ``collect_declared_artifacts`` fills every declared port
   whose file exists and reports the missing ones; ``step_result_from``
   hands them to the result and reports gaps in ``data['missing_artifacts']``.

B. ``read_mlip_opt`` decided terminated / geometry-converged by substring
   anywhere in the output.  A stale banner from an earlier pass read as the
   verdict; the shared reader (``delfin.orca_read``) reads the LAST occurrence
   from a bounded tail (manual 6.1.1, 4.1.12).

C. Discovery re-executed an already-imported adapter module, overwriting
   attributes a test set before the first ``get()``/``run_step()``.

Every run here is driven through the product entry point ``run_step`` with a
stand-in (fake) ORCA -- no live ORCA, no network, no host state.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from delfin.tools._types import StepResult, StepStatus
from delfin.tools.opi_chain import (
    OpiChainResult,
    step_result_from,
)


def _collect(work_dir: Path, base_name: str, produces):
    """Lazy import of the branch-only collector so the module imports (and
    the control test passes) on the base, where the name does not exist yet."""
    from delfin.tools.opi_chain import collect_declared_artifacts
    return collect_declared_artifacts(work_dir, base_name, produces)


# ---------------------------------------------------------------------------
# Stand-in (fake) ORCA: a finished OPT run that leaves the files a declared
# contract promises.  Written by the test, never by a live ORCA.
# ---------------------------------------------------------------------------

WATER_XYZ = (
    "3\nwater\n"
    "O 0.0 0.0 0.1173\nH 0.0 0.7572 -0.4692\nH 0.0 -0.7572 -0.4692\n"
)


def _fake_finished_opt_run(work_dir: Path, base_name: str = "calc",
                           *, with_property_json: bool = True,
                           with_gbw: bool = True) -> Path:
    """A finished OPT run's leftovers: .out (converged), .xyz, .hess,
    optionally .gbw and .property.json."""
    out = work_dir / f"{base_name}.out"
    out.write_text(
        "FINAL SINGLE POINT ENERGY       -76.580817770531\n"
        "        THE OPTIMIZATION HAS CONVERGED\n"
        "****ORCA TERMINATED NORMALLY****\n"
    )
    (work_dir / f"{base_name}.xyz").write_text(WATER_XYZ)
    (work_dir / f"{base_name}.hess").write_text("$hess fake\n")
    if with_gbw:
        (work_dir / f"{base_name}.gbw").write_text("fake gbw\n")
    if with_property_json:
        (work_dir / f"{base_name}.property.json").write_text('{"k": 1}\n')
    return out


class _FakeAdapter:
    """A minimal stand-in adapter: the contract the collector asks about."""

    def __init__(self, produces):
        self.name = "fake_opt_opi"
        self.produces = tuple(produces)


# ---------------------------------------------------------------------------
# A. the collector fills declared ports and reports the missing ones
# ---------------------------------------------------------------------------


class TestCollectDeclaredArtifacts:
    """collect_declared_artifacts: the contract's ports, not just the scan."""

    def test_declared_property_json_and_gbw_are_collected(self, tmp_path):
        _fake_finished_opt_run(tmp_path)
        artifacts, missing = _collect(
            tmp_path, "calc", ("gbw", "qc_output", "property_json"))
        # the declared ports the run left are in artifacts ...
        assert artifacts["gbw"] == tmp_path / "calc.gbw"
        assert artifacts["property_json"] == tmp_path / "calc.property.json"
        # ... qc_output is surfaced by the pipeline from output_file, never a
        # file, so it is not collected and NOT counted missing.
        assert "qc_output" not in artifacts
        assert missing == ()

    def test_missing_declared_port_is_reported_not_absent(self, tmp_path):
        # A run that left no .property.json: the port is declared, so the gap
        # is REPORTED, never silently absent.
        _fake_finished_opt_run(tmp_path, with_property_json=False)
        artifacts, missing = _collect(
            tmp_path, "calc", ("gbw", "property_json"))
        assert "property_json" not in artifacts
        assert "property_json" in missing

    def test_hessian_is_collected_under_the_hess_key(self, tmp_path):
        _fake_finished_opt_run(tmp_path)
        artifacts, _missing = _collect(
            tmp_path, "calc", ("hessian",))
        # the wiring rule reads the artifact key "hess" (delfin/tools/_wiring.py)
        assert artifacts.get("hess") == tmp_path / "calc.hess"

    def test_declared_hessian_with_a_hess_file_is_not_missing(self, tmp_path):
        # The .hess file is stored under the artifact key "hess"; the declared
        # port is "hessian".  The port -> key map (_DECLARED_PORT_FILES) must
        # be read, else a present Hessian is reported missing.
        _fake_finished_opt_run(tmp_path)
        _artifacts, missing = _collect(tmp_path, "calc", ("hessian",))
        assert missing == ()

    def test_declared_hessian_without_a_hess_file_is_missing(self, tmp_path):
        (tmp_path / "calc.out").write_text("****ORCA TERMINATED NORMALLY****\n")
        artifacts, missing = _collect(tmp_path, "calc", ("hessian",))
        assert "hess" not in artifacts
        assert missing == ("hessian",)


class TestStepResultFrom:
    """step_result_from drives run_step's returned result (point D)."""

    def test_step_result_carries_declared_artifacts_and_reports_gaps(
            self, tmp_path):
        # A run that left no .property.json: the declared port that exists
        # (gbw) is in artifacts, the missing one is REPORTED, never absent.
        _fake_finished_opt_run(tmp_path, with_property_json=False)
        res = OpiChainResult(
            ok=True,
            work_dir=tmp_path,
            meaningful=True,
            terminated_normally=True,
            scf_converged=True,
            energy_Eh=-76.58,
            output_file=tmp_path / "calc.out",
            artifacts={},
        )
        adapter = _FakeAdapter(("gbw", "qc_output", "property_json"))
        result = step_result_from(adapter, res, tmp_path, 0.0)
        assert isinstance(result, StepResult)
        assert result.status is StepStatus.SUCCESS
        # the declared artifact that exists reached the result ...
        assert result.artifacts["gbw"] == tmp_path / "calc.gbw"
        # ... the declared port that is missing is reported, not absent.
        assert "property_json" not in result.artifacts
        assert result.data["missing_artifacts"] == ["property_json"]

    def test_artifacts_only_in_res_survive_the_declared_collection(
            self, tmp_path):
        # step_result_from merges the declared collection into res.artifacts;
        # a key the chain result carried that the disk scan does not produce
        # must survive.
        _fake_finished_opt_run(tmp_path)
        extra = tmp_path / "calc.engrad"
        extra.write_text("fake engrad\n")
        res = OpiChainResult(
            ok=True,
            work_dir=tmp_path,
            meaningful=True,
            terminated_normally=True,
            scf_converged=True,
            energy_Eh=-76.58,
            output_file=tmp_path / "calc.out",
            artifacts={"engrad": extra},
        )
        adapter = _FakeAdapter(("gbw", "property_json"))
        result = step_result_from(adapter, res, tmp_path, 0.0)
        assert result.artifacts["engrad"] == extra
        assert result.artifacts["gbw"] == tmp_path / "calc.gbw"

    def test_declared_artifacts_use_the_output_files_base_name(self, tmp_path):
        # The product adapters run with base_name="calc" by default but the
        # chain reads whatever base name ORCA actually wrote; step_result_from
        # must collect the declared ports under THAT base name, not a default.
        # A run that left only run2.* files and reports output_file=run2.out.
        _fake_finished_opt_run(tmp_path, base_name="run2")
        res = OpiChainResult(
            ok=True,
            work_dir=tmp_path,
            meaningful=True,
            terminated_normally=True,
            scf_converged=True,
            energy_Eh=-76.58,
            output_file=tmp_path / "run2.out",
            artifacts={},
        )
        adapter = _FakeAdapter(("gbw", "property_json"))
        result = step_result_from(adapter, res, tmp_path, 0.0)
        # The base name comes from the output file, so the gbw collected is
        # run2.gbw -- a hard-coded default base name ("calc") would find
        # nothing here and the declared port would vanish.
        assert result.artifacts["gbw"] == tmp_path / "run2.gbw"
        assert result.artifacts["property_json"] == tmp_path / "run2.property.json"
        assert "missing_artifacts" not in result.data

    def test_declared_artifacts_are_not_replaced_by_empty_on_a_failed_run(
            self, tmp_path):
        # A failed run hands on no artifacts and reports NO missing ports (the
        # missing-port report is for a successful run's contract only).  The
        # collector block is guarded so a failed run keeps res.artifacts (empty)
        # and never enters the declared-port scan.
        res = OpiChainResult(
            ok=False,
            work_dir=tmp_path,
            output_file=None,
            artifacts={},
            error="run failed",
        )
        adapter = _FakeAdapter(("property_json",))
        result = step_result_from(adapter, res, tmp_path, 0.0)
        assert result.status is StepStatus.FAILED
        assert result.artifacts == {}
        assert "missing_artifacts" not in result.data


# ---------------------------------------------------------------------------
# B. read_mlip_opt reads the LAST verdict from a bounded tail
# ---------------------------------------------------------------------------

MLIP_INP = (
    "! Opt ExtOpt\n"
    "%method\n"
    '  ProgExt "orca-mlips-fake"\n'
    "end\n"
    "* xyzfile 0 1 extopt.xyz\n"
)


def _write_mlip_run(tmp_path: Path, out_text: str) -> None:
    (tmp_path / "extopt.inp").write_text(MLIP_INP)
    (tmp_path / "extopt.out").write_text(out_text)
    (tmp_path / "extopt.xyz").write_text(
        "3\nwater\nO 0.0 0.0 0.0\nH 0.757 0.586 0.0\nH -0.757 0.586 0.0\n")


class TestReadMlipOptConvergence:
    """The stale-banner defect: the shared reader reads the LAST verdict."""

    def test_stale_converged_banner_does_not_outrank_cycle_limit(self, tmp_path):
        from delfin.tools.adapters.orca_mlip_opt_opi import read_mlip_opt

        # An earlier pass printed THE OPTIMIZATION HAS CONVERGED, but the run
        # stopped at the cycle limit.  The shared reader lets the explicit
        # negative outrank the converged banner wherever they sit (manual
        # 6.1.1, 4.1.12).  The base's "substring anywhere" read says converged.
        _write_mlip_run(tmp_path, (
            "FINAL SINGLE POINT ENERGY       -76.0\n"
            "        THE OPTIMIZATION HAS CONVERGED\n"          # stale banner
            "        The optimization did not converge but reached the maximum\n"
            "        number of optimization cycles.\n"
            "****ORCA TERMINATED NORMALLY****\n"
        ))
        res = read_mlip_opt(tmp_path)
        assert res["terminated_normally"] is True
        assert res["geometry_converged"] is not True

    def test_converged_run_reads_converged(self, tmp_path):
        # A genuinely converged run: the shared reader and the base's substring
        # rule must BOTH read it converged -- this is the control that the
        # shared reader did not break the happy path (passes on base and branch).
        from delfin.tools.adapters.orca_mlip_opt_opi import read_mlip_opt

        _write_mlip_run(tmp_path, (
            "FINAL SINGLE POINT ENERGY       -76.026632737078\n"
            "        THE OPTIMIZATION HAS CONVERGED\n"
            "****ORCA TERMINATED NORMALLY****\n"
        ))
        res = read_mlip_opt(tmp_path)
        assert res["terminated_normally"] is True
        assert res["geometry_converged"] is True

    def test_converged_run_with_phase_marker_only_reads_converged(self, tmp_path):
        # A run whose optimiser printed only the phase marker "OPTIMIZATION RUN
        # DONE" (a pass ended; ORCA's banner for a converged OPT) and no failure
        # line.  The shared reader treats that as converged (manual 6.1.1,
        # 4.1.12); the base's "THE OPTIMIZATION HAS CONVERGED" substring read
        # misses it and reports not-converged.  RED on base, GREEN on branch.
        from delfin.tools.adapters.orca_mlip_opt_opi import read_mlip_opt

        _write_mlip_run(tmp_path, (
            "FINAL SINGLE POINT ENERGY       -76.026632737078\n"
            "        OPTIMIZATION RUN DONE\n"
            "****ORCA TERMINATED NORMALLY****\n"
        ))
        res = read_mlip_opt(tmp_path)
        assert res["terminated_normally"] is True
        assert res["geometry_converged"] is True


# ---------------------------------------------------------------------------
# C. discovery does not re-execute an already-imported module
# ---------------------------------------------------------------------------


class TestDiscoveryDoesNotReexec:
    """A consumer's attribute set on an imported adapter survives discovery.

    The measured defect: ``_reexec_module`` re-ran the module body, which
    REBINDS every name the body defines -- a monkeypatched ``build_goat_input``
    (a body-defined function) set before the first ``get()`` was overwritten
    by discovery.  A sentinel attribute the body does not define survives
    re-exec, so the test patches a BODY-DEFINED name: the one case re-exec
    actually breaks.
    """

    def test_repopulate_does_not_rebind_body_defined_names(self, monkeypatch):
        import delfin.tools._registry as reg
        import delfin.tools.adapters.orca_mlip_opt_opi as mod

        # build_mlip_opt_input is DEFINED in the module body; a re-execution
        # rebinds it to the real function and the patch is lost.
        sentinel = lambda *a, **k: "SENTINEL"  # noqa: E731
        monkeypatch.setattr(mod, "build_mlip_opt_input", sentinel)

        saved_registry = dict(reg._REGISTRY)
        saved_discovered = reg._DISCOVERED
        try:
            reg._REGISTRY.clear()
            reg._DISCOVERED = False
            reg._discover_builtin_adapters()
            # On the branch the module is already imported and is NOT
            # re-executed, so the patched name is still the sentinel.
            # On the base the module body re-runs and rebinds the name.
            assert mod.build_mlip_opt_input is sentinel
        finally:
            # Restore the exact pre-test registry AND discovery flag so a
            # later test in the same batch is not handed a half-populated
            # registry (the bug this test once introduced: forcing
            # _DISCOVERED=True with an empty registry starved later steps).
            reg._REGISTRY.clear()
            reg._REGISTRY.update(saved_registry)
            reg._DISCOVERED = saved_discovered

    def test_cleared_registry_is_repopulated_from_the_record(self):
        # Point C, the batch-order half: an EMPTY registry in a process whose
        # adapter modules are already imported must re-populate WITHOUT
        # re-executing any module body.  The base re-executes (its
        # _reexec_module), which rebinds body-defined names and destroys a
        # consumer's patch; the branch serves the record instead.  RED on base
        # (the patched name is rebound), GREEN on branch (still the sentinel).
        import delfin.tools._registry as reg
        import delfin.tools.adapters.orca_mlip_opt_opi as mod

        saved_registry = dict(reg._REGISTRY)
        saved_discovered = reg._DISCOVERED
        sentinel = lambda *a, **k: "SENTINEL"  # noqa: E731
        real = mod.build_mlip_opt_input
        mod.build_mlip_opt_input = sentinel
        try:
            reg._REGISTRY.clear()
            reg._DISCOVERED = False
            names = reg.list_steps()
            # the batch-order case: an empty registry must re-populate
            assert "orca_opt_opi" in names
            assert "orca_freq_opi" in names
            # ... and re-populating must NOT have re-executed the already
            # imported module: the patched name is still the sentinel.
            assert mod.build_mlip_opt_input is sentinel
        finally:
            mod.build_mlip_opt_input = real
            reg._REGISTRY.clear()
            reg._REGISTRY.update(saved_registry)
            reg._DISCOVERED = saved_discovered

    def test_a_recorded_fake_is_not_resurrected_as_a_shipped_adapter(self):
        # The guard on _registry.py:122 (the e-opi-artefacts point-C fix):
        # discovery re-populates an empty registry from the record ONLY for a
        # recorded adapter whose module is a shipped adapters/<stem>.py file.
        # A registered adapter whose __module__ is spoofed into the shipped
        # namespace with NO matching file (the measured defect:
        # test_one_step_name_one_adapter's "_collision_probe") must NOT be
        # re-served, or a later discovery inflates the shipped count and
        # reports an uncategorized entry.
        #
        # Driven through the product entry point register(): it records the
        # adapter for discovery to re-serve.  RED on the base (no record, so
        # re-discovery leaves the registry empty and the name is absent — the
        # measured batch-order defect) and RED on the negated guard (the fake
        # IS re-served); GREEN on the fix (the guard skips it, and the shipped
        # adapters are still re-served).
        import delfin.tools._registry as reg

        class _SpoofedFake:
            """A stand-in adapter whose module claims a shipped stem."""

            def __init__(self):
                self.name = "fake_spoofed_opi"

            # _origin reads __module__ off the CLASS; the stem has NO matching
            # adapters/<stem>.py file (as the real "_collision_probe" did), so
            # shipped_mods does not contain it and the guard skips it.
            __module__ = "delfin.tools.adapters._no_such_shipped_file"

        saved_registry = dict(reg._REGISTRY)
        saved_recorded = dict(getattr(reg, "_RECORDED", {}))
        saved_discovered = reg._DISCOVERED
        try:
            fake = _SpoofedFake()
            reg.register(fake)  # product entry point: records it for discovery
            reg._REGISTRY.clear()
            reg._DISCOVERED = False
            names = reg.list_steps()
            # The fix re-serves the SHIPPED adapters but not the fake: its
            # module is not a shipped adapters/<stem>.py file.
            assert "orca_opt_opi" in names
            assert "fake_spoofed_opi" not in names
        finally:
            reg._REGISTRY.clear()
            reg._REGISTRY.update(saved_registry)
            if hasattr(reg, "_RECORDED"):
                # Restore the record, but never let it go EMPTY when the live
                # process has since discovered: an earlier test's entry snapshot
                # can predate discovery, and writing it back would wipe the
                # record this test's own list_steps() just populated, so a LATER
                # test's re-discovery would re-serve nothing (the measured
                # batch-order leak: test_cleared_registry_is_repopulated_from_the_
                # record failed when this test ran before it).  Merge the entry
                # snapshot back in WITHOUT clearing, and drop the fake this test
                # registered so it is not left in the live record.
                live = reg._RECORDED
                for k, v in saved_recorded.items():
                    live.setdefault(k, v)
                live.pop(fake.name, None)
            reg._DISCOVERED = saved_discovered