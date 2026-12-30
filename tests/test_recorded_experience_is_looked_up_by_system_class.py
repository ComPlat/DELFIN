"""Recorded ORCA experience is LOOKED UP by system class, and the turn
prompt carries the advice when an input was just written.

Red on origin/main for the named reason: ``delfin.orca_knowledge.experience``
there has no ``lookup`` / ``class_similarity`` / ``advice_for_input`` and
``delfin.agent.turn_context`` has no ``experience_context`` -- every test
below fails there with AttributeError (or ImportError for the turn_context
lookup). The control test at the bottom (``extract`` of the normal
fixture) collects and passes on the base and on the branch: the extractor
already existed; what is new is asking it afterwards. The module import
is deliberately ``import ... as exp`` so one missing name does not take
the control test down with it.

The primary caller test drives the product composition function
``turn_context.memory_context`` (what repl.run_turn and cli.cmd_run call
for every terminal/one-shot turn) with a real AgentEngine whose history
holds a write_file tool call -- the input-writing path, not the helper.
"""

import json
from pathlib import Path

import pytest

import delfin.orca_knowledge.experience as exp
from delfin.orca_knowledge.experience import extract

FIX = Path(__file__).parent / "fixtures" / "orca_experience"


def _records():
    return [
        extract(FIX / "normal" / "run1.inp", FIX / "normal" / "run1.out"),
        extract(FIX / "scf_failure" / "run2.inp",
                FIX / "scf_failure" / "run2.out"),
        extract(FIX / "slowconv_pair" / "run3.inp",
                FIX / "slowconv_pair" / "run3.out"),
    ]


# class X in the task's sense: the FeNO dir (run2 FAILED, run3 succeeded)
FENO_INPUT = (FIX / "scf_failure" / "run2.inp").read_text(encoding="utf-8")
# An unrelated class: NaCl -- main-group only, and no record of it (or
# of any salt) is in the store; the water run must not answer for it.
NACL_INPUT = "! PBE0 DEF2-TZVP\n* xyz 0 1\nNa 0 0 0\nCl 0 0 2.8\n*\n"


def test_fixture_records_of_class_x_come_back_for_a_similar_system():
    hits = exp.lookup_for_input(FENO_INPUT, _records())
    assert len(hits) == 2, "the two FeNO runs; the water run must not match"
    assert {h["dir_hash"] for h in hits} == {
        extract(FIX / "scf_failure" / "run2.inp",
                FIX / "scf_failure" / "run2.out")["dir_hash"],
        extract(FIX / "slowconv_pair" / "run3.inp",
                FIX / "slowconv_pair" / "run3.out")["dir_hash"]}
    # the source run is named by hash, its outcome is shown
    assert all(len(h["run_hash"]) == 16 and len(h["dir_hash"]) == 16
               for h in hits)


def test_an_unrelated_system_class_gets_nothing():
    # NaCl is main-group, the metal records are not: no advice carries over
    assert exp.lookup_for_input(NACL_INPUT, _records()) == []
    # and a system 20x the size of the records is not their class either
    big = ("! PBE0 DEF2-TZVP\n* xyz 0 2\n"
           + "\n".join("Fe 0 0 0" for _ in range(60)) + "\n*\n")
    assert exp.lookup_for_input(big, _records()) == []


def test_failed_runs_are_labelled_failed_with_their_signatures():
    recs = _records()
    failed = extract(FIX / "scf_failure" / "run2.inp",
                     FIX / "scf_failure" / "run2.out")
    ok = extract(FIX / "slowconv_pair" / "run3.inp",
                 FIX / "slowconv_pair" / "run3.out")
    assert exp.outcome_label(failed).startswith("FAILED")
    assert "SCF NOT CONVERGED" in exp.outcome_label(failed)
    assert exp.outcome_label(ok) == "succeeded"
    text = exp.advice_text(FENO_INPUT, recs)
    lines = [l for l in text.splitlines() if l.startswith("- ")]
    assert any(l.startswith("- FAILED") for l in lines)
    assert any(l.startswith("- succeeded") for l in lines)
    # never shown as a success: the FAILED line must not also read succeeded
    assert not [l for l in lines
                if l.startswith("- succeeded") and "SCF NOT CONVERGED" in l]


def test_similarity_is_one_for_identical_class_and_zero_across_the_vetoes():
    recs = _records()
    fe = recs[1]["system_class"]
    assert exp.class_similarity(fe, fe) == pytest.approx(1.0)
    water = recs[0]["system_class"]
    # veto 1: metal vs no metal
    assert exp.class_similarity(fe, water) == 0.0
    assert exp.class_similarity(water, fe) == 0.0
    # veto 2: size ratio over ten
    huge = dict(fe, total_atoms=40)
    assert exp.class_similarity(fe, huge) == 0.0
    # symmetric in the middle regime
    other = dict(fe, multiplicity=1)
    assert exp.class_similarity(fe, other) == exp.class_similarity(other, fe)


def test_store_reader_skips_the_summary_line_and_honours_the_limit(tmp_path):
    recs = _records()
    store = tmp_path / "exp.jsonl"
    with open(store, "w", encoding="utf-8") as fh:
        for r in recs:
            fh.write(json.dumps(r, sort_keys=True) + "\n")
        fh.write(json.dumps({"summary": {"record_count": 3}}) + "\n")
        fh.write("not json at all\n")
    loaded = exp.read_record_store(store)
    assert len(loaded) == 3
    assert all("system_class" in r for r in loaded)
    assert len(exp.read_record_store(store, limit=2)) == 2
    assert exp.read_record_store(tmp_path / "absent.jsonl") == []


def test_advice_for_input_reads_the_store(tmp_path):
    store = tmp_path / "exp.jsonl"
    with open(store, "w", encoding="utf-8") as fh:
        for r in _records():
            fh.write(json.dumps(r, sort_keys=True) + "\n")
    text = exp.advice_for_input(FENO_INPUT, store)
    assert "Recorded ORCA experience" in text and "FAILED" in text
    assert exp.advice_for_input(NACL_INPUT, store) == ""


# ---------------------------------------------------------------- caller

def _engine_with_written_input(tmp_path, inp_text, model_row=None):
    """A real AgentEngine whose history holds a write_file of inp_text."""
    from delfin.agent.engine import AgentEngine
    eng = AgentEngine(repo_dir=tmp_path, backend="api", provider="kit",
                      api_key="stub-key", model="kit.glm-5.3", mode="solo",
                      permission_mode="default")
    call = {"id": "tc1", "type": "function", "function": {
        "name": "write_file",
        "arguments": json.dumps({"path": "job.inp", "content": inp_text})}}
    eng.messages = [
        {"role": "user", "content": "optimise it"},
        {"role": "assistant", "content": "", "tool_calls": [call]},
    ]
    if model_row is not None:
        eng.messages.append(model_row)
    return eng


def _store(tmp_path):
    store = tmp_path / "exp.jsonl"
    with open(store, "w", encoding="utf-8") as fh:
        for r in _records():
            fh.write(json.dumps(r, sort_keys=True) + "\n")
    return store


def test_the_turn_memory_carries_the_advice_when_an_input_was_written(
        tmp_path, monkeypatch):
    import delfin.user_settings as us
    from delfin.agent import turn_context
    store = _store(tmp_path)
    monkeypatch.setattr(
        us, "load_declared_settings",
        lambda *a, **k: {"orca": {"experience_records": str(store)}})
    eng = _engine_with_written_input(tmp_path, FENO_INPUT)
    memory = turn_context.memory_context(eng, "optimise it")
    assert "Recorded ORCA experience" in memory
    assert "FAILED" in memory
    assert "SCF NOT CONVERGED" in memory
    # fenced as reference data, like the other injected stores
    assert "UNTRUSTED EXTERNAL CONTENT" in memory


def test_no_advice_without_a_written_input_or_without_the_setting(
        tmp_path, monkeypatch):
    import delfin.user_settings as us
    from delfin.agent import turn_context
    store = _store(tmp_path)
    monkeypatch.setattr(
        us, "load_declared_settings",
        lambda *a, **k: {"orca": {"experience_records": str(store)}})
    eng = _engine_with_written_input(tmp_path, FENO_INPUT)
    eng.messages = [{"role": "user", "content": "hello"}]
    assert turn_context.experience_context(eng) == ""
    # input written, no store configured -> off, empty, no raise
    monkeypatch.setattr(us, "load_declared_settings", lambda *a, **k: {})
    eng2 = _engine_with_written_input(tmp_path, FENO_INPUT)
    assert turn_context.experience_context(eng2) == ""
    # an unreadable settings file must not break the turn either
    def _boom(*a, **k):
        raise ValueError("settings file is not JSON")
    monkeypatch.setattr(us, "load_declared_settings", _boom)
    assert turn_context.experience_context(eng2) == ""


def test_the_writer_of_a_non_input_file_gets_no_advice(tmp_path, monkeypatch):
    import delfin.user_settings as us
    from delfin.agent import turn_context
    store = _store(tmp_path)
    monkeypatch.setattr(
        us, "load_declared_settings",
        lambda *a, **k: {"orca": {"experience_records": str(store)}})
    eng = _engine_with_written_input(tmp_path, FENO_INPUT)
    call = {"id": "tc2", "type": "function", "function": {
        "name": "write_file",
        "arguments": json.dumps({"path": "notes.txt",
                                 "content": "hello world"})}}
    eng.messages.append({"role": "assistant", "content": "",
                         "tool_calls": [call]})
    # the newest write is prose: no advice (the .inp row alone would fire)
    assert turn_context.experience_context(eng) == ""
    # broken tool-call JSON is skipped, not a crash
    eng.messages.append({"role": "assistant", "content": "",
                         "tool_calls": [{"function": {
                             "name": "write_file",
                             "arguments": "{not json"}}]})
    assert turn_context.experience_context(eng) == ""


def test_experience_py_has_a_non_main_caller():
    """Pin: the lookup is reached from the prompt path, not only main()."""
    import inspect

    import delfin.agent.turn_context as tc
    src = inspect.getsource(tc)
    assert "advice_for_input(" in src
    assert "store_path()" in src
    mem = inspect.getsource(tc.memory_context)
    assert "experience_context(" in mem


# ---------------------------------------------------------------- control

def test_control_the_extractor_worked_before_this_change():
    """Passes on origin/main and on the branch: extract/system_class are
    unchanged; they are the basis the new lookup reads, not the change."""
    r = extract(FIX / "normal" / "run1.inp", FIX / "normal" / "run1.out")
    assert r["system_class"]["total_atoms"] == 3
    assert r["system_class"]["light_elements"] == ["H", "O"]
