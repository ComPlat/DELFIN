"""A campaign manifest missing ANY required field refuses the run, naming it.

The rule this pins: a manifest field left out is never defaulted -- the run
refuses (exit 4) and the refusal names every offending dotted field path in
one message. Package cd-manifest; product path ``delfin chemdarwin run
--manifest FILE`` through ``delfin.main.main`` (the console-script entry
point), never a helper call.

RED ON THE BASE: ``delfin chemdarwin run`` on origin/main has no
``--manifest`` flag, so every test that passes one dies in argparse's
SystemExit(2) before any refusal logic can answer; the schema test imports
``delfin.chemdarwin.campaign``, which does not exist there at all. The two
controls import no campaign module and pass on both sides -- they show a
base failure is the missing discipline, not a broken environment.

The manifest literals here are written OUT FULL, field by field, and are
NOT derived from the code's schema: a mutant that deletes a section from
``REQUIRED_SECTIONS`` must meet a manifest that still declares it, or the
mutation would shrink the test's input along with itself and survive.

The input that would make each test fail is named in its docstring.
"""

from __future__ import annotations

import copy
import json

import pytest

from delfin.main import main

BASE = {
    "chemical_domain": {
        "seed_structure": "CCO",
        "allowed_edits": ["mutation:oh_to_nh2", "crossover:biaryl"],
        "edit_radius": 1,
        "element_limits": ["C", "H", "N", "O"],
        "size_limits": {"min_heavy": 4, "max_heavy": 30},
        "charge_limits": {"min": 0, "max": 0},
        "spin_limits": {"multiplicity": [1]},
        "identity_rule": "canonical SMILES, tautomer-invariant",
        "deduplication_rule": "drop exact canonical duplicates",
        "rejection_rules": ["drop charges outside charge_limits"],
    },
    "measurement": {
        "method_version": "rdkit-2025.03/qed",
        "settings": {"gfn": 2, "accuracy": 1.0},
        "solvent": "none",
        "convergence_checks": ["scf_residual_below_1e-6"],
        "conformer_seeds": [11, 22],
        "pruning_rule": "RMSD 0.25 A window",
        "aggregation_rule": "Boltzmann at 298.15 K",
        "partial_failure_rule": "valid iff >=80% conformers converge",
    },
    "map": {
        "descriptor_implementations": [
            {"name": "twist", "version": "1.0"},
            {"name": "exposure", "version": "1.0"},
        ],
        "twist_geometry": "b3lyp-d3bz/opt",
        "bin_edges": [0.0, 30.0, 60.0, 90.0],
        "out_of_range_rule": "clamp to nearest edge cell",
        "cell_replacement_rule": "first occupancy wins",
        "tie_rule": "lower free energy wins; equal: SMILES order",
    },
    "objective": {
        "formula": "qed",
        "nature": "measured",
        "proxies": [],
        "units": "dimensionless",
        # QED: the engine keeps the highest score the oracle returns, so
        # the declared direction on the plain quantity is "maximize". This
        # fixture declared "minimize qed" -- a run searching for the worst
        # molecule it measured -- and nothing checked the pair.
        "direction": "maximize",
        "constraints": ["soluble_in_water"],
        "normalisation": "z-score over the training set",
    },
    "comparison": {
        "arms": ["ga", "random"],
        "initial_candidates": ["CCO", "c1ccccc1"],
        "random_seeds": [1, 2, 3, 5],
        "operators": ["mutation:oh_to_nh2", "crossover:biaryl"],
        "hyperparameters": {"population": 8},
        "primary_endpoint": "best_score_after_budget",
        "improvement_margin": "0.1 units on the endpoint",
        "inconclusive_rule": "within margin: report inconclusive, do not "
                             "pick a winner",
    },
    "budget": {
        "shared_meter_accounting": "one meter across all agents",
        "cache_hit_charge": 0,
        "failed_attempt_charge": 1,
        "retries": {"max_per_call": 2},
        "stopping_rules": ["budget exhausted", "no valid offspring x3"],
        "audit_allocation": "10% of the meter, ring-fenced",
        "total_concurrency": 4,
        "total_threads": 16,
        "total_memory": "32 GB across ALL agents",
        "total_timeouts": "4 h wall per campaign",
    },
    "audit": {
        "sampling_algorithm": "stratified poisson",
        "sampling_seed": 20261201,
        "strata": ["map cell"],
        "independent_protocol": "re-measure at half-dataset PBE0/def2-SVP",
        "tolerances": {"energy_kcal": 1.0},
        "rejection_criteria": ["outside tolerance: flag cell unscored"],
    },
    "evidence_contract": {
        "required_links": ["geometry", "output", "score_source",
                           "audit_record"],
    },
}


def valid_manifest() -> dict:
    """A complete manifest (deep copy; mutate freely in a test)."""
    return copy.deepcopy(BASE)


def _write(tmp_path, manifest, name="manifest.json"):
    path = tmp_path / name
    path.write_text(json.dumps(manifest, indent=1), encoding="utf-8")
    return path


def _drive(tmp_path, manifest, out=None):
    out_dir = tmp_path / (out or "run")
    rc = main(["chemdarwin", "run", "--oracle", "qed", "--budget", "3",
               "--seed", "5", "--manifest", str(_write(tmp_path, manifest)),
               "--out", str(out_dir)])
    return rc, out_dir


# -- controls: pass on origin/main and on this branch ----------------------

def test_control_a_plain_run_still_works_and_records_no_campaign(tmp_path):
    """A run WITHOUT --manifest behaves exactly as on main: rc 0, no
    campaign keys in run.json. Passes on both sides; a failure here means
    the environment or the old path broke, not the new discipline.
    """
    out = tmp_path / "plain"
    rc = main(["chemdarwin", "run", "--oracle", "qed", "--budget", "3",
               "--seed", "5", "--out", str(out)])
    assert rc == 0
    record = json.loads((out / "run.json").read_text(encoding="utf-8"))
    assert "campaign_manifest_hash" not in record


# -- the refusal itself -----------------------------------------------------

def test_missing_whole_section_refuses_and_names_it(tmp_path, capsys):
    """Delete evidence_contract: rc 4, stderr names the section, and NO
    output directory is created. Fails if validation defaults it away or
    if the refusal still measures.
    """
    manifest = valid_manifest()
    del manifest["evidence_contract"]

    rc, out_dir = _drive(tmp_path, manifest)

    err = capsys.readouterr().err
    assert rc == 4
    assert "evidence_contract" in err
    assert not out_dir.exists(), "a refused manifest must leave no run dir"


MISSING = [
    ("chemical_domain", "edit_radius"),
    ("chemical_domain", "identity_rule"),
    ("measurement", "partial_failure_rule"),
    ("measurement", "solvent"),
    ("map", "twist_geometry"),
    ("map", "tie_rule"),
    ("objective", "direction"),
    ("comparison", "improvement_margin"),
    ("budget", "failed_attempt_charge"),
    ("budget", "total_timeouts"),
    ("audit", "sampling_seed"),
    ("audit", "independent_protocol"),
    ("evidence_contract", "required_links"),
]


@pytest.mark.parametrize("section,field", MISSING)
def test_each_required_field_is_required(tmp_path, capsys, section, field):
    """Removing any one required field refuses and names THAT field.

    Fails if a field becomes optional, or if the refusal names something
    else. Covers at least one field from every section of the brief.
    """
    manifest = valid_manifest()
    del manifest[section][field]

    rc, _ = _drive(tmp_path, manifest)

    err = capsys.readouterr().err
    assert rc == 4, f"{section}.{field} removal must refuse, got rc {rc}"
    assert f"{section}.{field}" in err, (
        f"refusal must name {section}.{field}: {err}")


def test_empty_string_field_refuses_and_names_it(tmp_path, capsys):
    """A field present but "" is a missing answer, not a declared one:
    refuses naming measurement.solvent. Fails if emptiness is treated as
    a value.
    """
    manifest = valid_manifest()
    manifest["measurement"]["solvent"] = ""

    rc, _ = _drive(tmp_path, manifest)

    err = capsys.readouterr().err
    assert rc == 4
    assert "measurement.solvent" in err


def test_zero_is_a_declared_value_not_an_empty_one(tmp_path):
    """edit_radius 0 and sampling_seed 0 are real rules and must pass.

    The input that makes this fail: an emptiness check written as
    ``if not value``, which refuses the honest manifest -- the exact
    mutant this test kills.
    """
    manifest = valid_manifest()
    manifest["chemical_domain"]["edit_radius"] = 0
    manifest["audit"]["sampling_seed"] = 0

    rc, out_dir = _drive(tmp_path, manifest)

    assert rc == 0
    assert (out_dir / "run.json").is_file()


def test_unknown_section_refuses(tmp_path, capsys):
    """A second objective smuggled in as section 'objective2' refuses:
    the schema is exact, so an invented name cannot quietly ride along.
    """
    manifest = valid_manifest()
    manifest["objective2"] = {"formula": "whatever"}

    rc, _ = _drive(tmp_path, manifest)

    err = capsys.readouterr().err
    assert rc == 4
    assert "objective2" in err


def test_corrupt_manifest_json_refuses_without_traceback(tmp_path, capsys):
    """Unparsable manifest: rc 4 with the path in the message, fail closed
    -- never 'no manifest given' and never a stack trace.
    """
    bad = tmp_path / "broken.json"
    bad.write_text("{not json", encoding="utf-8")
    out = tmp_path / "run"

    rc = main(["chemdarwin", "run", "--oracle", "qed", "--budget", "3",
               "--seed", "5", "--manifest", str(bad), "--out", str(out)])

    err = capsys.readouterr().err
    assert rc == 4
    assert "not valid JSON" in err
    assert not out.exists()


def test_the_schema_declares_every_section_of_the_brief():
    """The module names all eight brief sections and the evidence contract.

    Imports the campaign module: RED on the base, where it does not exist.
    Fails if a section is renamed or a headline field of the brief goes
    undeclared.
    """
    from delfin.chemdarwin.campaign import REQUIRED_SECTIONS

    assert sorted(REQUIRED_SECTIONS) == [
        "audit", "budget", "chemical_domain", "comparison",
        "evidence_contract", "map", "measurement", "objective"]
    assert "partial_failure_rule" in REQUIRED_SECTIONS["measurement"]
    assert "audit_allocation" in REQUIRED_SECTIONS["budget"]
    assert "total_concurrency" in REQUIRED_SECTIONS["budget"]
    assert "sampling_seed" in REQUIRED_SECTIONS["audit"]
    assert REQUIRED_SECTIONS["evidence_contract"] == ("required_links",)


# -- mutation kill: campaign.py:155 drop_constant_element -------------------

def test_both_directions_validate_and_an_unknown_one_refuses(tmp_path,
                                                             capsys):
    """Kill the mutant that deletes a member of _DIRECTIONS: BOTH documented
    directions ("minimize", "maximize") must validate with rc 0, and a
    direction outside the tuple must refuse naming the allowed set and the
    offending value. Input that would make it fail: dropping "maximize"
    from _DIRECTIONS refuses the maximize manifest below; dropping the
    membership check lets a nonsense direction through.
    """
    # The formula carries the sign the direction needs: the run maximises
    # what the oracle returns, so "minimize" is only declarable on the
    # negated quantity. Both pairs are honest declarations of the same run.
    for direction, formula in (("minimize", "-qed"), ("maximize", "qed")):
        manifest = valid_manifest()
        manifest["objective"]["direction"] = direction
        manifest["objective"]["formula"] = formula
        rc, out_dir = _drive(tmp_path, manifest,
                             out=f"run-{direction}")
        captured = capsys.readouterr()
        assert rc == 0, (
            f"direction {direction!r} must validate; stderr: "
            f"{captured.err}")
        record = json.loads((out_dir / "run.json").read_text(
            encoding="utf-8"))
        assert record["campaign_manifest_hash"]

    manifest = valid_manifest()
    manifest["objective"]["direction"] = "minimise"
    rc, out_dir = _drive(tmp_path, manifest, out="run-bad")
    captured = capsys.readouterr()
    assert rc == 4
    assert "objective.direction must be one of" in captured.err
    assert "minimise" in captured.err
    assert not out_dir.exists()


# -- mutation kill: campaign.py:188 drop_raise ------------------------------

def test_a_manifest_that_is_not_an_object_refuses_as_a_manifest_error(
        tmp_path, capsys):
    """Kill the mutant that drops the non-dict raise at the top of
    validate_manifest: a JSON list (or a bare string) manifest must refuse
    with ManifestError naming 'must be a JSON object', exit 4, no output
    directory. Input that would make it fail: without the raise, a list
    manifest flows into the unknown-section loop and dies with a TypeError
    (or iterates a string's characters), not a refusal.
    """
    for bad in ([1, 2, 3], "ethanol"):
        path = tmp_path / "bad.json"
        path.write_text(json.dumps(bad), encoding="utf-8")
        out_dir = tmp_path / f"run-{type(bad).__name__}"
        rc = main(["chemdarwin", "run", "--oracle", "qed", "--budget", "3",
                   "--seed", "5", "--manifest", str(path),
                   "--out", str(out_dir)])
        captured = capsys.readouterr()
        assert rc == 4, f"{bad!r} must refuse with exit 4, got {rc}"
        assert "must be a JSON object" in captured.err
        assert not out_dir.exists()
