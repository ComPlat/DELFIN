"""A batch submit never writes into a job folder that is already there.

The single-job path refuses a taken folder.  The batch path created its
folders with ``exist_ok=True`` and wrote CONTROL.txt and input.txt over
whatever stood there -- so re-submitting a batch list under the same prefix
(the suggested prefix is the fixed word "batch") replaced the earlier job's
input record while its outputs stayed beside the new inputs.
"""

from __future__ import annotations

import types

import pytest


class _Backend:
    def __init__(self):
        self.calls = []

    def submit_delfin(self, **kw):
        self.calls.append(kw)
        return types.SimpleNamespace(returncode=0, stdout="Submitted batch job 4242",
                                     stderr="")


@pytest.fixture()
def tab(tmp_path):
    pytest.importorskip("ipywidgets")
    from delfin.dashboard import tab_submit
    from delfin.dashboard.constants import DEFAULT_CONTROL
    from delfin.dashboard.context import DashboardContext

    for name in ("calc", "archive", "office"):
        (tmp_path / name).mkdir()
    ctx = DashboardContext(calc_dir=tmp_path / "calc", archive_dir=tmp_path / "archive",
                           office_dir=tmp_path / "office")
    ctx.default_control = DEFAULT_CONTROL
    ctx.run_js = lambda _script: None
    ctx.backend = _Backend()
    _widget, refs = tab_submit.create_tab(ctx)
    return refs, ctx


def _submit_batch(refs, text):
    from delfin.config import set_control_value

    control = refs["control_widget"].value
    for key, value in (("charge", "0"), ("solvent", "water"), ("method", "classic"),
                       ("smiles_converter", "QUICK")):
        control = set_control_value(control, key, value)
    refs["control_widget"].value = control
    refs["job_name_widget"].value = "batch"
    refs["smiles_batch_widget"].value = text
    refs["handle_submit"](object())


def test_a_taken_folder_is_refused_and_left_as_it_was(tab, capsys):
    refs, ctx = tab
    taken = ctx.calc_dir / "batch_Ni_1"
    taken.mkdir()
    (taken / "CONTROL.txt").write_text("the earlier run's CONTROL\n")
    (taken / "input.txt").write_text("CC\n")
    (taken / "job.out").write_text("the earlier run's output\n")

    _submit_batch(refs, "Ni_1;CCO\nNi_2;CCN\n")

    assert (taken / "CONTROL.txt").read_text() == "the earlier run's CONTROL\n"
    assert (taken / "input.txt").read_text() == "CC\n"
    assert "batch_Ni_1 already exists" in capsys.readouterr().out
    # The entry whose folder is free still goes.
    assert [c["job_name"] for c in ctx.backend.calls] == ["batch_Ni_2"]
    assert (ctx.calc_dir / "batch_Ni_2" / "input.txt").read_text() == "CCN\n"


def test_two_entries_with_one_name_do_not_share_a_folder(tab):
    refs, ctx = tab
    _submit_batch(refs, "Ni_1;CCO\nNi_1;CCN\n")
    assert [c["job_name"] for c in ctx.backend.calls] == ["batch_Ni_1"]
    assert (ctx.calc_dir / "batch_Ni_1" / "input.txt").read_text() == "CCO\n"



def test_a_refused_entry_can_be_submitted_again(tab):
    """A job the cluster refused leaves no folder, so the refusal above does
    not block the retry (the single-job path does the same)."""
    refs, ctx = tab
    refused = types.SimpleNamespace(returncode=1, stdout="", stderr="sbatch: no")
    ctx.backend.submit_delfin = lambda **kw: refused
    _submit_batch(refs, "Ni_1;CCO\n")
    assert not (ctx.calc_dir / "batch_Ni_1").exists()

    ctx.backend = _Backend()
    _submit_batch(refs, "Ni_1;CCO\n")
    assert [c["job_name"] for c in ctx.backend.calls] == ["batch_Ni_1"]
