"""A lab dry run writes nothing, and a run id cannot leave the runs folder.

Two holes on the path to the devices:

* ``delfin-agent lab run WF --dry-run --resume`` ran the workflow: the guard
  was ``if args.dry_run and not args.resume``, so adding the flag a person
  is told to add after an approval switched a device on under --dry-run;
* ``workflow.run_dir`` joined the run id onto ``<lab>/runs/`` as given, and
  the id is a model's ``lab_run`` argument or ``--run-id``: ``../../x``
  or an absolute path created the run's directory -- checkpoint, record,
  export -- anywhere the account can write.

Driven through the CLI's ``main`` and the model's own tool dispatch on the
simulator manifest; the device state and the lab tree are read back.
"""
from __future__ import annotations

import json

import pytest

from _lab_support import call, lab_fixture, sim  # noqa: F401


def _doc(tmp_path, wid="wf-dry"):
    doc = tmp_path / f"{wid}.json"
    doc.write_text(json.dumps({"id": wid, "steps": [
        {"id": "s1", "op": "set", "device": "stirrer", "channel": "power",
         "value": "on"}]}), encoding="utf-8")
    return doc


@pytest.mark.parametrize("extra", [[], ["--resume"]])
def test_a_dry_run_writes_nothing_with_or_without_resume(lab, tmp_path,
                                                         capsys, extra):
    from delfin.lab import cli
    rc = cli.main(["run", str(_doc(tmp_path)), "--dry-run", *extra])
    out = capsys.readouterr().out
    assert rc == 0
    assert '"ran": false' in out and "nothing was written" in out
    assert sim("stirrer").get("power") != "on"


@pytest.mark.parametrize("bad", ["../../escaped", "..", ".hidden", "a/b",
                                 "ABSOLUTE"])
def test_a_run_id_that_is_not_one_name_is_refused(lab, tmp_path, bad):
    from delfin.lab import workflow
    if bad == "ABSOLUTE":
        bad = str(tmp_path / "escaped")
    with pytest.raises(ValueError):
        workflow.run_dir(bad)
    got = call(lab, "lab_run", {
        "workflow": {"id": "wf-x", "steps": [
            {"id": "s1", "op": "set", "device": "stirrer",
             "channel": "power", "value": "on"}]},
        "dry_run": False, "run_id": bad})
    assert got.get("ran") is False and "plain name" in str(got.get("error"))
    assert sim("stirrer").get("power") != "on"
    assert not (tmp_path / "escaped").exists()


def test_a_cli_run_id_that_escapes_is_refused(lab, tmp_path, capsys):
    from delfin.lab import cli
    rc = cli.main(["run", str(_doc(tmp_path)), "--run-id", "../../escaped"])
    assert rc == 1
    assert "plain name" in capsys.readouterr().err
    assert sim("stirrer").get("power") != "on"


def test_a_plain_run_id_still_runs(lab, tmp_path):
    from delfin.lab import workflow
    assert workflow.run_dir("run-1.a_b") == tmp_path / "lab" / "runs" / "run-1.a_b"
