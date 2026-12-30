"""Hand-calculated benchmark weights and failure/identity regression cases."""

import copy
from pathlib import Path

import pytest

from delfin.xcfit.benchmark import weighted_metrics
from delfin.xcfit.runner import run
from delfin.xcfit.schema import Candidate, Settings, read_json

SPEC = {
    "schema_version": 1,
    "source": "synthetic analytical test",
    "revision": "1",
    "scale_kcal_mol": 56.84,
    "subsets": {"A": 10.0, "B": 100.0},
}
ROWS = [
    {"id": "a", "subset": "A", "status": "ok", "error_kcal_mol": 1.0},
    {"id": "b", "subset": "A", "status": "ok", "error_kcal_mol": -3.0},
    {"id": "c", "subset": "B", "status": "ok", "error_kcal_mol": 10.0},
]


def test_unequal_subset_sizes_use_reaction_weights():
    result = weighted_metrics(ROWS, SPEC)
    assert result["selected_wtmad2_kcal_mol"] == pytest.approx(56.84 * 0.5 / 3)
    assert result["subset_counts"] == {"A": 2, "B": 1}


def test_failures_are_not_dropped():
    rows = copy.deepcopy(ROWS)
    rows[0]["status"] = "failed"
    assert weighted_metrics(rows, SPEC) is None


@pytest.mark.parametrize("value", [0, -1, True, float("nan"), float("inf")])
def test_invalid_normalizer(value):
    spec = copy.deepcopy(SPEC)
    spec["subsets"]["A"] = value
    with pytest.raises(ValueError):
        weighted_metrics(ROWS, spec)


def test_revision_and_scale_are_part_of_identity():
    other = {**SPEC, "revision": "corrected", "scale_kcal_mol": 57.82}
    a, b = weighted_metrics(ROWS, SPEC), weighted_metrics(ROWS, other)
    assert a["benchmark_sha256"] != b["benchmark_sha256"]
    assert b["selected_wtmad2_kcal_mol"] / a[
        "selected_wtmad2_kcal_mol"
    ] == pytest.approx(57.82 / 56.84)


def test_empty_duplicate_and_unknown_subset_rejected():
    for rows in ([], ROWS + [ROWS[0]], [{**ROWS[0], "subset": "unknown"}]):
        with pytest.raises(ValueError):
            weighted_metrics(rows, SPEC)


def test_native_runner_includes_benchmark():
    dataset = read_json(Path(__file__).parents[1] / "examples/xcfit/smoke.json")
    dataset["benchmark"] = {
        **SPEC,
        "subsets": {r["subset"]: 10.0 for r in dataset["reactions"]},
    }
    result = run(
        dataset,
        Candidate("pbe", "libxc"),
        Settings(),
        evaluator=lambda *args: {"status": "ok", "energy_hartree": 0.0},
    )
    assert result["metrics"]["benchmark"]["reaction_count"] == len(dataset["reactions"])


def test_curated_import_preserves_reference_and_rejects_leakage(tmp_path):
    import csv
    import json

    from delfin.xcfit.import_benchmark import import_dataset

    dataset = read_json(Path(__file__).parents[1] / "examples/xcfit/smoke.json")
    species = tmp_path / "species.json"
    species.write_text(json.dumps(dataset["species"]))
    reactions = tmp_path / "reactions.csv"
    rows = dataset["reactions"]

    def write_rows(items):
        with reactions.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            for row in items:
                writer.writerow(
                    {**row, "stoichiometry": json.dumps(row["stoichiometry"])}
                )

    write_rows(rows)
    result = import_dataset(reactions, species, name="test", source="synthetic")
    assert result["reactions"] == rows
    assert "SHA-256" in result["source"]
    write_rows(rows + [{**rows[0], "id": "leak", "split": "test"}])
    with pytest.raises(ValueError, match="leaks"):
        import_dataset(reactions, species, name="test", source="synthetic")


def test_import_hashes_the_same_bytes_it_parses(tmp_path, monkeypatch):
    import csv
    import hashlib
    import json

    from delfin.xcfit.import_benchmark import import_dataset

    dataset = read_json(Path(__file__).parents[1] / "examples/xcfit/smoke.json")
    species = tmp_path / "species.json"
    reactions = tmp_path / "reactions.csv"
    species.write_text(json.dumps(dataset["species"]))
    with reactions.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(dataset["reactions"][0]))
        writer.writeheader()
        for row in dataset["reactions"]:
            writer.writerow({**row, "stoichiometry": json.dumps(row["stoichiometry"])})
    original = {p: p.read_bytes() for p in (species, reactions)}
    read_bytes = Path.read_bytes
    reads = []

    def changing_read(path):
        data = read_bytes(path)
        if path in original:
            reads.append(path)
            # Replace after the importer's read, as another process could do.
            if path == species:
                changed = json.loads(data)
                next(iter(changed.values()))["charge"] += 2
                path.write_text(json.dumps(changed))
            else:
                path.write_text(data.decode().replace("validation", "train"))
        return data

    monkeypatch.setattr(Path, "read_bytes", changing_read)
    result = import_dataset(reactions, species, name="test", source="synthetic")
    assert result["species"] == dataset["species"]
    assert result["reactions"] == dataset["reactions"]
    for path in original:
        assert reads.count(path) == 1
        assert hashlib.sha256(original[path]).hexdigest() in result["source"]


def test_weighted_overflow_fails_trial_without_losing_species():
    import json

    dataset = read_json(Path(__file__).parents[1] / "examples/xcfit/smoke.json")
    dataset["reactions"][0]["reference_kcal_mol"] = 1.0
    dataset["benchmark"] = {
        **SPEC,
        "scale_kcal_mol": 1e308,
        "subsets": {r["subset"]: 1e-308 for r in dataset["reactions"]},
    }
    result = run(
        dataset,
        Candidate("pbe", "libxc"),
        Settings(),
        evaluator=lambda *a: {"status": "ok", "energy_hartree": 0.0},
    )
    assert result["status"] == "failed"
    assert result["metrics"] is None
    assert "scoring_error" in result
    assert all(row["status"] == "ok" for row in result["species"].values())
    json.dumps(result, allow_nan=False)


def test_large_finite_errors_have_a_finite_mean():
    from delfin.xcfit.runner import score

    reactions = [
        {
            "id": str(i),
            "subset": "A",
            "stoichiometry": {"x": 1},
            "reference_kcal_mol": 1e308,
        }
        for i in range(3)
    ]
    _, metrics = score(reactions, {"x": {"status": "ok", "energy_hartree": 0.0}})
    assert metrics["mae_kcal_mol"] == pytest.approx(1e308)
    assert metrics["subset_mae_kcal_mol"]["A"] == pytest.approx(1e308)
