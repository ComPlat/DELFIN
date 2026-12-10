"""A real run showed the construction batch cannot run MeCoBi, in three places.

D2a: prepare._TOOL_PACKAGE had no 'mecobi' key, so ``delfin cluster prepare --tool mecobi``
died with KeyError inside cbatch_tool_missing;
D2b: env_probe.PACKAGES had no 'mecobi' entry, so an installed MeCoBi environment was
reported missing by the very probe that decides that;
D3: the runner hard-coded which worker runs (mace -> mace_worker, a fixed smiles trio ->
smiles_worker, everything else -> bench_worker), so mecobi fell into the else branch and
bench_worker rejected it.  The dispatcher now reads the worker from
provenance.TOOLS[tool]['worker'] -- one source of truth -- and the command lines of the
tools that ran before stay byte-identical (mace keeps --geoms, the smiles and bench
workers keep --mode).

No real tool runs: dummy paths, monkeypatched environment, argv checked literally.
"""
from __future__ import annotations

from delfin.cluster_bench import runner
from delfin.cluster_bench.provenance import TOOLS, WORKERS_DIR
from delfin.cluster_bench.prepare import cbatch_tool_missing


def test_cbatch_tool_missing_for_mecobi_reads_the_probe_dict():
    """No KeyError; present in the probed packages -> None, absent -> the install hint."""
    present = cbatch_tool_missing("mecobi",
                                  {"packages": {"mecobi": "0.1.1"}, "executable": "/py/tool"})
    assert present is None

    missing = cbatch_tool_missing("mecobi", {"packages": {}, "executable": "/py/tool"})
    from delfin.common import external_builders as eb

    assert isinstance(missing, str)
    assert "MeCoBi" in missing
    assert missing == eb.not_installed_message("mecobi", "/py/tool")


def test_env_probe_packages_lists_mecobi():
    from delfin.cluster_bench.tool_workers import env_probe

    assert "mecobi" in env_probe.PACKAGES


def _man(tool, mode):
    return {"tool": tool, "settings": {"mode": mode, "tool_python": "/py/tool"}}


def test_the_runner_builds_the_smiles_worker_command_for_mecobi(tmp_path, monkeypatch):
    """D3: the worker comes from TOOLS['mecobi']['worker']; both modes land on
    smiles_worker.py with --mode, exactly like the other three constructors."""
    monkeypatch.delenv("DELFIN_CLUSTER_TOOL_PYTHON", raising=False)
    w = str(WORKERS_DIR)
    specs, archive, work = (str(p) for p in (tmp_path / "specs.jsonl",
                                             tmp_path / "archive", tmp_path / "work"))

    assert runner.cbatch_tool_command(_man("mecobi", "relax"), "R1", specs, archive, work) == [
        "/py/tool", w + "/smiles_worker.py", "mecobi", "R1", specs, archive, work,
        "--mode", "relax"]
    assert runner.cbatch_tool_command(_man("mecobi", "construction"), "R1", specs, archive, work) == [
        "/py/tool", w + "/smiles_worker.py", "mecobi", "R1", specs, archive, work,
        "--mode", "construction"]


def test_the_commands_of_the_tools_that_ran_before_are_byte_identical(tmp_path, monkeypatch):
    """Every pre-existing command line, written out literally: mace keeps --geoms (and no
    tool name), the smiles trio and the bench pair keep --mode and their tool name."""
    monkeypatch.delenv("DELFIN_CLUSTER_TOOL_PYTHON", raising=False)
    w = str(WORKERS_DIR)
    specs, archive, work = (str(p) for p in (tmp_path / "specs.jsonl",
                                             tmp_path / "archive", tmp_path / "work"))

    cases = [
        ("mace", "paper",
         ["/py/tool", w + "/mace_worker.py", "R1", specs, archive, work, "--geoms", "paper"]),
        ("rxembed", "default",
         ["/py/tool", w + "/smiles_worker.py", "rxembed", "R1", specs, archive, work,
          "--mode", "default"]),
        ("molassembler", "default",
         ["/py/tool", w + "/smiles_worker.py", "molassembler", "R1", specs, archive, work,
          "--mode", "default"]),
        ("metallogen", "common",
         ["/py/tool", w + "/smiles_worker.py", "metallogen", "R1", specs, archive, work,
          "--mode", "common"]),
        ("architector", "full",
         ["/py/tool", w + "/bench_worker.py", "architector", "R1", specs, archive, work,
          "--mode", "full"]),
        ("molsimplify", "full",
         ["/py/tool", w + "/bench_worker.py", "molsimplify", "R1", specs, archive, work,
          "--mode", "full"]),
    ]
    for tool, mode, expected in cases:
        assert runner.cbatch_tool_command(_man(tool, mode), "R1", specs, archive, work) == expected, tool


def test_every_tools_entry_names_a_worker_that_exists():
    """The dispatcher trusts TOOLS[tool]['worker']; every named worker is a real file
    (manta runs manta_child.py in the runner and names no tool_workers worker)."""
    for tool, entry in TOOLS.items():
        if tool == "manta":
            assert entry["worker"] is None, tool
            continue
        worker = WORKERS_DIR / entry["worker"]
        assert worker.is_file(), (tool, worker)
