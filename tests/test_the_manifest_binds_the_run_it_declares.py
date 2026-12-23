"""The manifest binds the run it declares.

An independent review found the frozen declaration and the executed run
standing beside each other rather than bound together: a manifest declaring
xTB measurements, two operators and three RNG seeds accompanied a run that
scored QED from four hard-coded seeds under --seed 5, and the record
attested to that manifest anyway. The second half of the finding: the whole
protection disappeared when --manifest was left out, so a later undeclared
run overwrote the declared run record and left the freeze file beside it.

What is bound, and what is not, is stated in
delfin.chemdarwin.campaign.run_mismatches -- the prose declarations have no
machine-readable counterpart and the budget section declares accounting in
words, so neither is claimed to be checked here.
"""
from __future__ import annotations

import json

from delfin.main import main
from test_chemdarwin_a_manifest_missing_a_required_field_refuses_the_run import (
    valid_manifest,
)


def _write(tmp_path, manifest, name="manifest.json"):
    path = tmp_path / name
    path.write_text(json.dumps(manifest, indent=1), encoding="utf-8")
    return path


def _run(tmp_path, out, *extra, manifest=None):
    """The product path: delfin chemdarwin run, QED, budget 3, seed 5."""
    argv = ["chemdarwin", "run", "--oracle", "qed", "--budget", "3",
            "--seed", "5", "--out", str(out)]
    if manifest is not None:
        argv += ["--manifest", str(manifest)]
    return main(argv + list(extra))


def test_a_manifest_that_declares_another_measurement_refuses(tmp_path,
                                                              capsys):
    """--oracle qed under a manifest declaring xTB is refused by name.

    The manifest here is the shared one with its measurement section put
    back to what it declared before this check existed. Measured on the
    base: exit 0, and run.json carried the xTB manifest and its digest.
    """
    manifest = valid_manifest()
    manifest["measurement"]["method_version"] = "xtb-6.7.1/gfn2"
    manifest["objective"]["formula"] = "-homo_lumo_gap_ev"
    rc = _run(tmp_path, tmp_path / "run",
              manifest=_write(tmp_path, manifest))
    assert rc == 4
    err = capsys.readouterr().err
    assert "measurement.method_version" in err
    assert "qed" in err
    assert not (tmp_path / "run" / "run.json").exists()


def test_a_seed_the_manifest_does_not_declare_refuses(tmp_path, capsys):
    """A campaign declaring three RNG seeds is not run on a fourth."""
    manifest = valid_manifest()
    manifest["comparison"]["random_seeds"] = [1, 2, 3]
    rc = _run(tmp_path, tmp_path / "run",
              manifest=_write(tmp_path, manifest))
    assert rc == 4
    err = capsys.readouterr().err
    assert "comparison.random_seeds" in err
    assert "--seed 5" in err


def test_an_operator_the_manifest_does_not_declare_refuses(tmp_path, capsys):
    """An edit the campaign never declared is refused before any work."""
    rc = _run(tmp_path, tmp_path / "run", "--operators", "morphing:ruleset",
              manifest=_write(tmp_path, valid_manifest()))
    assert rc == 4
    err = capsys.readouterr().err
    assert "comparison.operators" in err
    assert "morphing:ruleset" in err


def test_the_run_starts_from_the_molecules_the_manifest_declares(tmp_path):
    """The declared initial candidates ARE the run's seeds.

    The manifest declares CCO and benzene; the route's own four seeds
    (which include CCCO and acetic acid) are not used. Measured on the
    base: the run started from all four regardless of the declaration.
    """
    out = tmp_path / "run"
    assert _run(tmp_path, out, manifest=_write(tmp_path, valid_manifest())) == 0
    record = json.loads((out / "run.json").read_text(encoding="utf-8"))
    declared = set(valid_manifest()["comparison"]["initial_candidates"])
    parents = {p for gen in record["generations"] for p in gen["parents"]}
    assert parents <= declared, f"the run bred from {parents - declared}"
    scored = {call["smiles"] for call in record["oracle_calls"]}
    undeclared = scored & {"CC(=O)O", "CCCO"}
    assert not undeclared, (
        f"the run scored {sorted(undeclared)}, which the manifest never "
        f"declared: the route's own seeds were used instead of the "
        f"campaign's")


def test_an_undeclared_run_does_not_overwrite_a_declared_record(tmp_path,
                                                                capsys):
    """Omitting --manifest must not overwrite a frozen campaign's record.

    Measured on the base: the second run exited 0, rewrote run.json and the
    evidence, and left campaign_freeze.json in place, so the directory
    advertised a declaration its record no longer followed.
    """
    out = tmp_path / "run"
    assert _run(tmp_path, out, manifest=_write(tmp_path, valid_manifest())) == 0
    before = (out / "run.json").read_bytes()
    freeze = out / "campaign_freeze.json"
    assert freeze.is_file()

    rc = _run(tmp_path, out)
    assert rc == 4
    assert "campaign_freeze.json" in capsys.readouterr().err
    assert (out / "run.json").read_bytes() == before
    assert freeze.is_file()


def test_control_the_same_declared_campaign_runs_again(tmp_path):
    """Control: a second run of the SAME declared campaign is allowed.

    It rewrites the same bytes, which is what the freeze discipline
    promises -- the refusals above must not make a reproducible run
    impossible. Passes before and after the binding.
    """
    out = tmp_path / "run"
    manifest = _write(tmp_path, valid_manifest())
    assert _run(tmp_path, out, manifest=manifest) == 0
    first = (out / "run.json").read_bytes()
    assert _run(tmp_path, out, manifest=manifest) == 0
    assert (out / "run.json").read_bytes() == first
