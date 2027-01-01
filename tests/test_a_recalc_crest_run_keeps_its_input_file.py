"""A recalc with CREST=yes passes the pipeline's input file on to CREST.

The pipeline calls ``run_crest_workflow(PAL, solvent, charge, multiplicity,
input_file)``; the recalc wrapper used to take only four arguments, so every
CREST stage under ``--recalc`` raised a TypeError.
"""
import inspect

from delfin import cli_recalc, xtb_crest


def test_the_recalc_crest_wrapper_forwards_the_input_file(monkeypatch):
    seen = []
    monkeypatch.setattr(xtb_crest, "run_crest_workflow",
                        lambda *a, **k: seen.append(a) or "ok")
    wrappers, _ = cli_recalc.setup_recalc_mode()
    got = wrappers["run_crest_workflow"](12, "water", 0, 1, "input.txt")
    assert got == "ok"
    assert seen == [(12, "water", 0, 1, "input.txt", "CREST", None)]
    # The CONTROL reaches CREST under --recalc too (its stereo gate reads it).
    wrappers["run_crest_workflow"](12, "water", 0, 1, "input.txt", config={"k": "v"})
    assert seen[-1][-1] == {"k": "v"}


def test_the_wrapper_takes_every_argument_the_real_function_takes():
    real = inspect.signature(xtb_crest.run_crest_workflow).parameters
    wrappers, _ = cli_recalc.setup_recalc_mode()
    wrapped = inspect.signature(wrappers["run_crest_workflow"]).parameters
    assert list(wrapped) == list(real)
