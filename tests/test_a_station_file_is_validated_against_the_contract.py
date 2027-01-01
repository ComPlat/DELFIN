"""A station file is validated against the 'station' contract kind.

A station file declares ONE specialist's linear stations: each station
names a registered preset (``preset:``) or a harness step (``harness: run |
read``), its checks, and whether its result is scientific or text. This
file drives the product entrances:

* ``delfin-agent plugins validate <dir>`` (``cli.main``), which validates a
  plugin's ``stations/*.yaml`` through ``stations.spec.load_station_file``;
* the ``station`` kind of ``plugin_contract.validate``.

RED on origin/main: the 'station' kind is not in ``plugin_contract.SCHEMAS``
and ``stations/`` does not exist, so every case here fails -- the valid one
on the missing station line, the broken ones on the unknown-kind error.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from delfin.agent.cli import main as cli_main


def _run(argv):
    """cli.main through the real entry point; SystemExit caught."""
    try:
        return cli_main(argv)
    except SystemExit as e:
        return e.code


def _station_file(tmp_path: Path, text: str, name: str = "probe.yaml") -> Path:
    """A plugin dir with one station file; the dir is the containment root."""
    d = tmp_path / "plugin"
    (d / "stations").mkdir(parents=True, exist_ok=True)
    p = d / "stations" / name
    p.write_text(text, encoding="utf-8")
    return d


def _valid_text() -> str:
    return (
        "id: probe\n"
        "version: 1\n"
        "description: a linear probe graph\n"
        "stations:\n"
        "  - name: plan\n"
        "    preset: explore\n"
        "    checks: [evidence_present]\n"
        "  - name: run\n"
        "    harness: run\n"
        "  - name: read\n"
        "    harness: read\n"
        "    result: scientific\n"
    )


def test_a_valid_station_file_passes_plugins_validate(tmp_path, capsys):
    d = _station_file(tmp_path, _valid_text())
    rc = _run(["plugins", "validate", str(d)])
    out = capsys.readouterr().out
    assert rc == 0, out
    assert "stations/probe.yaml: ok" in out, out
    assert "0 invalid file(s)" in out, out


def test_an_unknown_preset_is_refused_naming_the_field(tmp_path, capsys):
    text = _valid_text().replace("preset: explore", "preset: ghost-preset")
    d = _station_file(tmp_path, text)
    rc = _run(["plugins", "validate", str(d)])
    out = capsys.readouterr().out
    assert rc == 1, out
    assert "stations/probe.yaml:" in out
    assert "preset" in out and "ghost-preset" in out, out


def test_an_unregistered_key_is_refused(tmp_path, capsys):
    text = _valid_text().replace(
        "    harness: read\n", "    harness: read\n    output_file: x.out\n")
    d = _station_file(tmp_path, text)
    rc = _run(["plugins", "validate", str(d)])
    out = capsys.readouterr().out
    assert rc == 1, out
    assert "output_file" in out and "unknown key" in out, out


def test_eight_stations_are_refused(tmp_path, capsys):
    stations = "".join(
        f"  - name: s{i}\n    harness: run\n" for i in range(8))
    text = ("id: probe\nversion: 1\ndescription: d\nstations:\n" + stations)
    d = _station_file(tmp_path, text)
    rc = _run(["plugins", "validate", str(d)])
    out = capsys.readouterr().out
    assert rc == 1, out
    assert "stations" in out and "7" in out, out


def test_a_duplicate_station_name_is_refused(tmp_path, capsys):
    text = ("id: probe\nversion: 1\ndescription: d\nstations:\n"
            "  - name: run\n    harness: run\n"
            "  - name: run\n    harness: read\n")
    d = _station_file(tmp_path, text)
    rc = _run(["plugins", "validate", str(d)])
    out = capsys.readouterr().out
    assert rc == 1, out
    assert "duplicate station name" in out, out


def test_a_department_manager_may_be_a_station(tmp_path, capsys):
    """Rule A2: a preset with a non-empty may_delegate_to is allowed ONLY
    when it is the department's own manager (reactivity-department)."""
    text = _valid_text().replace("preset: explore",
                                 "preset: reactivity-department")
    text = text.replace("id: probe", "id: manager")
    d = _station_file(tmp_path, text, name="manager.yaml")
    rc = _run(["plugins", "validate", str(d)])
    out = capsys.readouterr().out
    assert rc == 0, out
    assert "stations/manager.yaml: ok" in out, out


def test_a_both_preset_and_harness_station_is_refused(tmp_path, capsys):
    text = _valid_text().replace(
        "  - name: run\n    harness: run\n",
        "  - name: run\n    harness: run\n    preset: explore\n")
    d = _station_file(tmp_path, text)
    rc = _run(["plugins", "validate", str(d)])
    out = capsys.readouterr().out
    assert rc == 1, out
    assert "both" in out and "preset" in out and "harness" in out, out


def test_a_station_with_neither_preset_nor_harness_is_refused(tmp_path,
                                                              capsys):
    text = ("id: probe\nversion: 1\ndescription: d\nstations:\n"
            "  - name: run\n")
    d = _station_file(tmp_path, text)
    rc = _run(["plugins", "validate", str(d)])
    out = capsys.readouterr().out
    assert rc == 1, out
    assert "neither" in out, out


def test_a_symlink_out_of_the_plugin_directory_is_refused(tmp_path, capsys):
    d = _station_file(tmp_path, _valid_text())
    outside = tmp_path / "outside.yaml"
    outside.write_text(_valid_text().replace("id: probe", "id: outside"),
                       encoding="utf-8")
    link = d / "stations" / "outside.yaml"
    try:
        link.symlink_to(outside)
    except OSError:
        pytest.skip("symlinks not supported here")
    rc = _run(["plugins", "validate", str(d)])
    out = capsys.readouterr().out
    assert rc == 1, out
    assert "stations/outside.yaml:" in out
    assert "outside the plugin directory" in out or "symlink" in out, out


def test_a_non_yaml_station_file_is_refused(tmp_path, capsys):
    d = _station_file(tmp_path, "id: probe\n  bad: [unclosed\n")
    rc = _run(["plugins", "validate", str(d)])
    out = capsys.readouterr().out
    assert rc == 1, out
    assert "not valid YAML" in out, out


def test_result_absent_reads_as_scientific(tmp_path):
    """Goodhart #12: not-checkable can never silently become text.

    The declaration is read back through the product's own parser
    (``load_station_file``) -- the object a run would act on.
    """
    from delfin.agent.plugin_contract import validate
    from delfin.agent.stations.spec import load_station_file

    text = ("id: probe\nversion: 1\ndescription: d\nstations:\n"
            "  - name: run\n    harness: run\n")
    data = {
        "id": "probe", "version": 1, "description": "d",
        "stations": [{"name": "run", "harness": "run"}],
    }
    assert validate("station", data) == []
    d = _station_file(tmp_path, text)
    spec = load_station_file(d / "stations" / "probe.yaml", d)
    assert not isinstance(spec, list), spec
    assert spec.stations[0].result == "scientific", spec.stations[0]


def test_the_station_schema_carries_no_numeric_default():
    """Goodhart #6: a schema that could carry a number would smuggle a
    threshold into a data file. A check parameter the file does not give
    is 'not supplied', never a built-in number."""
    from delfin.agent import plugin_contract as pc

    def _walk(node, path="$"):
        if isinstance(node, dict):
            if "default" in node:
                v = node["default"]
                assert isinstance(v, str), (
                    f"{path} carries a non-string default {v!r}")
            for k, v in node.items():
                _walk(v, f"{path}.{k}")
        elif isinstance(node, list):
            for i, v in enumerate(node):
                _walk(v, f"{path}[{i}]")

    _walk(pc.SCHEMAS["station"])
    _walk(pc.STATION_SCHEMA)


def test_a_write_glob_on_pack_stations_is_refused_by_validate_preset():
    """Goodhart #13 load-time half, green on main and branch: the existing
    protected-prefix rule already refuses delfin/agent/pack/stations/**."""
    from delfin.agent import subagents as SA
    text = ("---\nname: probe-station-writer\ndescription: probe\n"
            "mode: default\ntools: [read_file]\n"
            "write_globs: delfin/agent/pack/stations/**\n---\nbody\n")
    problems = SA.validate_preset(text)
    assert any("protected" in p or "write_globs" in p for p in problems), \
        problems


def test_a_preset_with_a_whitelist_that_is_not_the_manager_is_refused(
        tmp_path, capsys, monkeypatch):
    """Rule A2's other half: a whitelisted preset that is NOT its
    department's manager may not be named by a station.

    The shipped registry has only the real manager with a whitelist, so a
    preset carrying one is planted into the live registry (the object the
    parser reads) to exercise the refusal.
    """
    from delfin.agent import subagents as SA
    import dataclasses

    base = SA.SUBAGENT_PRESETS["ts-finder"]
    fake = dataclasses.replace(base, name="fake-delegator",
                               department="reactivity",
                               may_delegate_to=("ts-finder",))
    monkeypatch.setitem(SA.SUBAGENT_PRESETS, "fake-delegator", fake)
    text = _valid_text().replace("preset: explore", "preset: fake-delegator")
    d = _station_file(tmp_path, text)
    rc = _run(["plugins", "validate", str(d)])
    out = capsys.readouterr().out
    assert rc == 1, out
    assert "fake-delegator" in out and "not a department manager" in out, out


#: A station file in the tree: the shape a plugin or the pack ships.
_FIXTURE_PACK = Path(__file__).resolve().parent / "fixtures" / "station_pack"


def test_the_station_file_in_the_tree_passes_plugins_validate(capsys):
    """The in-tree example validates through the command a person runs, and
    the loader returns its four stations in order with the defaults filled
    in: ``result`` absent reads as ``scientific``."""
    from delfin.agent.stations.spec import load_station_file

    assert _run(["plugins", "validate", str(_FIXTURE_PACK)]) == 0
    out = capsys.readouterr().out
    assert "stations/review-then-verify.yaml: ok" in out, out
    spec = load_station_file(_FIXTURE_PACK / "stations" / "review-then-verify.yaml",
                             _FIXTURE_PACK)
    assert not isinstance(spec, list), spec
    assert [s.name for s in spec.stations] == ["review", "run", "read", "verify"]
    assert spec.presets() == ("code-reviewer", "verifier")
    assert [s.result for s in spec.stations] == ["text", "scientific", "scientific",
                                                 "scientific"]


def test_the_station_file_in_the_tree_is_refused_once_it_names_no_preset(tmp_path, capsys):
    """The same file with one preset renamed to one nobody registered: the
    command exits non-zero and names the station and the field."""
    text = (_FIXTURE_PACK / "stations" / "review-then-verify.yaml").read_text()
    d = _station_file(tmp_path, text.replace("preset: verifier", "preset: no-such-preset"),
                      name="review-then-verify.yaml")
    assert _run(["plugins", "validate", str(d)]) != 0
    out = capsys.readouterr().out
    assert "$.stations[3].preset" in out and "no-such-preset" in out, out


def test_plugins_validate_applies_the_pinned_station_schema(tmp_path, capsys,
                                                            monkeypatch):
    """The command reads the contract's ``station`` kind, not only the
    extra rules: a field the pinned schema requires is refused by
    ``plugins validate`` and by ``load_station_file``. RED while the loader
    called ``check_station_document`` alone and the schema never ran."""
    import copy
    from delfin.agent import plugin_contract as pc
    from delfin.agent.stations.spec import load_station_file

    stricter = copy.deepcopy(pc.SCHEMAS["station"])
    stricter["required"] = list(stricter["required"]) + ["owner"]
    monkeypatch.setitem(pc.SCHEMAS, "station", stricter)
    d = _station_file(tmp_path, _valid_text())
    rc = _run(["plugins", "validate", str(d)])
    out = capsys.readouterr().out
    assert rc == 1, out
    assert "owner" in out, out
    spec = load_station_file(d / "stations" / "probe.yaml", d)
    assert isinstance(spec, list) and any("owner" in e for e in spec), spec
