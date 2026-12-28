"""An entry the pool cancelled is an error of the batch, not a silent gap.

hyperpol_xtb and tadf_xtb run a multi-molecule batch on the shared pool and
then print and rank what came back. ``wait_for_completion`` returns False
when an awaited job failed or was cancelled (shutdown, interrupt); the
batches ignored it and reported the rest as if it were everything (review of
the GJM fixes, 2026-12-27, B/M2). A cancelled entry now lands in ``errors``
(the run exits 1 and says which entry never ran); the ranking of what did
finish is unchanged.

Nothing is computed: the pool, the workflow and the result printing are fakes.
"""

from __future__ import annotations

import json
from types import SimpleNamespace

import pytest

from delfin import hyperpol, tadf_xtb


def _pool_that_cancels_the_second_job():
    jobs = []

    def run_first_then_report_the_cancel(timeout=None, job_ids=None):
        jobs[0].execute_func(cores=1)   # the first ran ...
        return False                    # ... the second was cancelled

    return SimpleNamespace(
        jobs=jobs,
        submit_job=lambda job: jobs.append(job) or job.job_id,
        wait_for_completion=run_first_then_report_the_cancel,
    )


@pytest.mark.parametrize("module, workflow", [
    (hyperpol, "run_single_hyperpol_workflow"),
    (tadf_xtb, "run_single_tadf_xtb"),
])
def test_the_cancelled_entry_is_reported(module, workflow, monkeypatch, tmp_path, capsys):
    pool = _pool_that_cancels_the_second_job()
    fake_manager = SimpleNamespace(ensure_initialized=lambda config: None,
                                   get_pool=lambda: pool)
    monkeypatch.setattr(module, "get_global_manager", lambda: fake_manager)
    monkeypatch.setattr(module, "_collect_preflight_checks", lambda **_: [])
    monkeypatch.setattr(module, "_load_entries",
                        lambda *a, **k: [SimpleNamespace(label="first"),
                                         SimpleNamespace(label="second")])
    monkeypatch.setattr(module, "_resolve_global_limits", lambda cores, maxcore: (cores, maxcore))
    monkeypatch.setattr(module, workflow, lambda entry, **_: SimpleNamespace(label=entry.label))
    monkeypatch.setattr(module, "_print_result", lambda result: None)
    if hasattr(module, "_payload_with_notes"):
        monkeypatch.setattr(module, "_payload_with_notes",
                            lambda results, errors: {"results": [r.label for r in results],
                                                     "errors": errors})
    else:
        monkeypatch.setattr(module, "asdict", lambda item: {"label": item.label})

    rc = module.run_cli(["--smiles", "C", "--smiles", "CC", "--parallel-jobs", "2",
                         "--workdir", str(tmp_path)])

    out = capsys.readouterr().out
    payload = json.loads(out[out.index("{"):])
    assert rc == 1
    assert "second" in payload["errors"]
    assert "cancelled" in payload["errors"]["second"]
    assert "first" not in payload["errors"]


def test_a_cancelled_manta_refinement_run_is_a_failed_run(monkeypatch, tmp_path):
    """GUPPY's top-k refinement: a run the pool cancelled is a failed run.

    The ranking of the runs that finished is untouched; the cancelled one is
    named in the failed runs (allow_partial decides what follows) instead of
    vanishing from the ranking.
    """
    from delfin import guppy_sampling

    pool = _pool_that_cancels_the_second_job()
    fake_manager = SimpleNamespace(ensure_initialized=lambda config: None,
                                   get_pool=lambda: pool)
    monkeypatch.setattr(guppy_sampling, "get_global_manager", lambda: fake_manager)
    monkeypatch.setattr(guppy_sampling, "get_current_job_id", lambda: None)
    monkeypatch.setattr(guppy_sampling, "_execute_single_goat_run",
                        lambda candidate, **_: (True, candidate, None))
    ranked = [(-1.0, 3, ["H 0 0 0"], 7, "frame7", "s"),
              (-0.9, 3, ["H 0 0 0"], 9, "frame9", "s")]
    results, failed = guppy_sampling._run_topk_refinement(
        ranked_results=ranked, resolved_charge=0, multiplicity=1, pal=2, maxcore=100,
        method="XTB2", workdir=tmp_path, smiles="[H]", mol_template=None, topk=2,
        parallel_jobs=2)
    assert [r[3] for r in results] == [7]
    assert failed == ["09"]
