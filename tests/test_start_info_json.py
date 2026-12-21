"""start_info.json beside start.txt: the writer contract shared by both routes.

The constructor funnel and the old MANTA route both write start_info.json
next to start.txt. Nothing reads it yet except the dashboard's calculation
browser, which shows it when present. start.txt itself is untouched:
coordinates only, byte-identical to what the routes wrote before.
"""
import json

import pytest

from delfin.workflows.pipeline import write_start_info_json

REQUIRED_KEYS = [
    "constructor",
    "constructor_version",
    "frame_label",
    "isomer_key",
    "isomer_rank",
    "weddell_verdict",
    "weddell_config",
    "methods",
    "energy",
    "multiplicity",
    "point_group",
    "smiles",
]


def _payload(**overrides):
    base = {
        "constructor": "MANTA",
        "constructor_version": "1.0.0",
        "frame_label": "frame_1",
        "isomer_key": "cis",
        "isomer_rank": 1,
        "weddell_verdict": {"hard": 0, "soft": 2},
        "weddell_config": "best",
        "methods": {"screen": "XTB2", "opt": "XTB2", "refine": None},
        "energy": {"value": -12.3, "method": "XTB2"},
        "multiplicity": {
            "value": 1,
            "note": "geometry-only; OCCUPIER decides the spin",
        },
        "point_group": {"symbol": "C1", "tolerance": 0.1},
        "smiles": "CCO",
    }
    base.update(overrides)
    return base


def test_write_start_info_json_writes_beside_start(tmp_path):
    start = tmp_path / "start.txt"
    start.write_text(
        "O 0.0 0.0 0.0\nH 0.9 0.0 0.0\nH -0.45 0.78 0.0\n", encoding="utf-8"
    )

    out = write_start_info_json(start, _payload())

    assert out == tmp_path / "start_info.json"
    data = json.loads(out.read_text(encoding="utf-8"))
    for key in REQUIRED_KEYS:
        assert key in data, f"missing key: {key}"


def test_schema_is_stable_and_deterministic(tmp_path):
    start = tmp_path / "start.txt"
    start.write_text("O 0.0 0.0 0.0\n", encoding="utf-8")

    first = write_start_info_json(start, _payload())
    second = write_start_info_json(start, _payload())

    assert first.read_text(encoding="utf-8") == second.read_text(encoding="utf-8")
    data = json.loads(first.read_text(encoding="utf-8"))
    assert list(data.keys()) == REQUIRED_KEYS


def test_multiplicity_is_marked_geometry_only(tmp_path):
    start = tmp_path / "start.txt"
    start.write_text("O 0.0 0.0 0.0\n", encoding="utf-8")

    write_start_info_json(start, _payload())
    data = json.loads(
        (tmp_path / "start_info.json").read_text(encoding="utf-8")
    )

    assert data["multiplicity"]["note"] == "geometry-only; OCCUPIER decides the spin"


def test_missing_required_value_raises(tmp_path):
    start = tmp_path / "start.txt"
    start.write_text("O 0.0 0.0 0.0\n", encoding="utf-8")

    with pytest.raises(ValueError):
        write_start_info_json(start, {"constructor": "MANTA", "smiles": "CCO"})


def test_writer_leaves_start_txt_byte_identical(tmp_path):
    start = tmp_path / "start.txt"
    coordinates = "O 0.0 0.0 0.0\nH 0.9 0.0 0.0\nH -0.45 0.78 0.0\n"
    start.write_text(coordinates, encoding="utf-8")

    write_start_info_json(start, _payload())

    assert start.read_text(encoding="utf-8") == coordinates
