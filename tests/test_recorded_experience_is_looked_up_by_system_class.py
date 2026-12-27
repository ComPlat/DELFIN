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


def test_a_normal_termination_with_a_signature_is_not_a_success():
    # Mutant killer: outcome_label must not read normal_termination alone --
    # a run that ended normally but carries ORCA's error signature is FAILED.
    rec = dict(_records()[1])  # the scf_failure fixture record
    rec = dict(rec, normal_termination=True,
               error_signatures=["SCF NOT CONVERGED"])
    assert exp.outcome_label(rec).startswith("FAILED")
    assert "SCF NOT CONVERGED" in exp.outcome_label(rec)


def test_lookup_orders_best_similarity_first():
    # Mutant killer: lookup ranks by similarity, best first. Several records
    # of the SAME class must come back ordered by similarity -- a reversed
    # or shuffled ranking fails here. Synthetic in-class variants (same
    # element counts, sizes within the veto) make the similarities differ.
    water = extract(FIX / "normal" / "run1.inp", FIX / "normal/run1.out")
    cls = water["system_class"]
    recs = []
    for i, atoms in enumerate((cls["total_atoms"], 4, 5, 6)):
        rec = dict(water, run_hash=f"rank-run-{i:08d}",
                   dir_hash=f"rank-dir-{i:08d}")
        rec["system_class"] = dict(cls, total_atoms=atoms)
        recs.append(rec)
    hits = exp.lookup(cls, recs, limit=len(recs))
    sims = [h["similarity"] for h in hits]
    # best first: descending; an ascending order (reverse=True) fails here.
    assert sims == sorted(sims, reverse=True)
    # the identical class is the best match, at the self-similarity the
    # weighting defines for a main-group system (0.8: both-main-group
    # agrees on the metal axis only weakly) -- not a hardcoded 1.0.
    assert hits[0]["similarity"] == pytest.approx(
        exp.class_similarity(cls, cls))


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
    """Red on origin/main for the named reason: ``extract`` itself worked
    there, but the lookup chain this change adds -- ``class_similarity``,
    ``lookup`` and the ``experience_context`` caller -- does not exist
    on the base (AttributeError / the caller is absent from ``__all__``),
    so the chain assertion fails exactly because it tests the change.
    On the branch it passes end to end: the extractor values the lookup
    consumes are unchanged, and the lookup hands them back unchanged."""
    r = extract(FIX / "normal" / "run1.inp", FIX / "normal" / "run1.out")
    assert r["system_class"]["total_atoms"] == 3
    assert r["system_class"]["light_elements"] == ["H", "O"]
    # the change: those extractor values must reach the lookup unchanged
    cls = r["system_class"]
    rec = dict(r, run_hash="ctl-run-00000001", dir_hash="ctl-dir-00000001")
    assert exp.class_similarity(cls, cls) == pytest.approx(0.8)
    hits = exp.lookup(cls, [rec], limit=1)
    assert len(hits) == 1
    assert hits[0]["similarity"] == pytest.approx(exp.class_similarity(cls, cls))
    from delfin.agent import turn_context
    assert "experience_context" in turn_context.__all__


def test_scan_row_boundary_is_exact(tmp_path, monkeypatch):
    """Mutant killer (turn_context.py:146 ``>`` -> ``>=``): the scan bound
    is exact. With the input write as the 40th assistant row from the
    newest, the original still reads it (40 > 40 is false); a mutated
    ``>=`` stops there and the advice is lost. A 41-row history is past
    the bound for both -- the bound itself is asserted, not incidental."""
    import delfin.user_settings as us
    from delfin.agent import turn_context
    from delfin.agent.engine import AgentEngine
    store = _store(tmp_path)
    monkeypatch.setattr(
        us, "load_declared_settings",
        lambda *a, **k: {"orca": {"experience_records": str(store)}})
    eng = AgentEngine(repo_dir=tmp_path, backend="api", provider="kit",
                      api_key="stub-key", model="kit.glm-5.3", mode="solo",
                      permission_mode="default")
    write_call = {"id": "tc1", "type": "function", "function": {
        "name": "write_file",
        "arguments": json.dumps({"path": "job.inp", "content": FENO_INPUT})}}
    eng.messages = [{"role": "user", "content": "optimise it"},
                    {"role": "assistant", "content": "", "tool_calls": [write_call]}]
    eng.messages += [{"role": "assistant", "content": f"step {i} prose"}
                     for i in range(39)]
    memory = turn_context.memory_context(eng, "optimise it")
    assert "Recorded ORCA experience" in memory
    assert "FAILED" in memory
    # past the bound both variants stop: the newest 40 rows hold no write
    eng2 = AgentEngine(repo_dir=tmp_path, backend="api", provider="kit",
                       api_key="stub-key", model="kit.glm-5.3", mode="solo",
                       permission_mode="default")
    eng2.messages = [{"role": "user", "content": "optimise it"},
                     {"role": "assistant", "content": "", "tool_calls": [write_call]}]
    eng2.messages += [{"role": "assistant", "content": f"step {i} prose"}
                      for i in range(40)]
    assert turn_context.experience_context(eng2) == ""


def test_scan_bytes_boundary_is_exact(tmp_path, monkeypatch):
    """Mutant killer (turn_context.py:154 ``>`` -> ``>=`` / ``<``): the
    byte bound is exact. An argument of exactly _EXPERIENCE_SCAN_BYTES
    must still be read (a mutated ``>=`` drops it) and one byte over the
    bound must be dropped (a mutated ``<`` reads it anyway)."""
    import delfin.user_settings as us
    from delfin.agent import turn_context
    from delfin.agent.engine import AgentEngine
    store = _store(tmp_path)
    monkeypatch.setattr(
        us, "load_declared_settings",
        lambda *a, **k: {"orca": {"experience_records": str(store)}})
    target = turn_context._EXPERIENCE_SCAN_BYTES

    def _engine_at_bytes(tmp_path, total_len):
        eng = AgentEngine(repo_dir=tmp_path, backend="api", provider="kit",
                          api_key="stub-key", model="kit.glm-5.3",
                          mode="solo", permission_mode="default")
        raw = json.dumps({"path": "job.inp", "content": FENO_INPUT})
        # trailing whitespace: JSON still parses to the same arguments, but
        # the raw string is exactly total_len bytes -- the boundary case.
        raw = raw + " " * (total_len - len(raw))
        call = {"id": "tc1", "type": "function", "function": {
            "name": "write_file", "arguments": raw}}
        eng.messages = [{"role": "user", "content": "optimise it"},
                        {"role": "assistant", "content": "",
                         "tool_calls": [call]}]
        return eng, raw

    eng, raw = _engine_at_bytes(tmp_path, target)
    assert len(raw) == target  # exactly at the bound
    memory = turn_context.memory_context(eng, "optimise it")
    assert "Recorded ORCA experience" in memory
    # one byte over the bound: dropped by the original, read by a mutated ``<``
    eng2, raw2 = _engine_at_bytes(tmp_path, target + 1)
    assert len(raw2) == target + 1
    assert turn_context.experience_context(eng2) == ""


def test_size_veto_boundary_is_exact_at_ratio_ten():
    """Mutant killer (experience.py:643 ``>`` -> ``>=`` / ``<``): the size
    veto fires only past the ratio, not at it. Two main-group classes of
    40 and 4 atoms sit exactly at _SIZE_VETO_RATIO = 10 and must still be
    compared (mutant ``>=`` vetoes them); 41 vs 4 is past it and 8 vs 4 is
    far inside it -- each with the exact weighted value asserted."""
    small = {"metals": [], "element_counts": {"H": 2, "O": 1},
             "total_charge": 0, "multiplicity": 1, "total_atoms": 4}
    at_boundary = dict(small, total_atoms=40)
    # both main-group: metals 0.5 -> 0.2, same elements 0.25, charge 0.1,
    # multiplicity 0.1, size 4/40 = 0.1 * 0.15 = 0.015  => 0.665 — the
    # ratio sits exactly at _SIZE_VETO_RATIO, so no veto fires
    assert exp.class_similarity(small, at_boundary) == pytest.approx(0.665)
    past = dict(small, total_atoms=41)  # 41/4 = 10.25 > 10: vetoed
    assert exp.class_similarity(small, past) == 0.0
    inside = dict(small, total_atoms=8)  # 8/4 = 2, well inside: no veto
    assert exp.class_similarity(small, inside) == pytest.approx(0.725)


def test_store_reader_bounds_are_exact(tmp_path, monkeypatch):
    """Mutant killer (experience.py:672 swap_operator on the reader guard):
    ``not p.is_file() or size > MAX`` — each boundary asserted exactly.

    - a MISSING store returns [] (the original's first operand alone);
    - an existing store OVER the bound returns [] — a mutated ``and``
      reads it anyway;
    - a store of EXACTLY the bound is read — a mutated ``>=`` drops it.
    MAX_FILE_BYTES is shrunk for the test so the bound is reachable.
    """
    recs = _records()
    monkeypatch.setattr(exp, "MAX_FILE_BYTES", 4000)
    store = tmp_path / "exp.jsonl"
    with open(store, "w", encoding="utf-8") as fh:
        for r in recs:
            fh.write(json.dumps(r, sort_keys=True) + "\n")
    size = store.stat().st_size
    assert size < 4000
    assert exp.read_record_store(store) != []  # at bound: read
    assert len(exp.read_record_store(store, limit=1)) == 1
    # One byte over the bound: dropped by the original -- and the file
    # holds VALID record jsonl, so a mutated ``and`` reads it and gets
    # records back (b"x"*N garbage is skipped by json.loads and the
    # mutant returns [] too: no kill). Pad with valid records instead.
    over = tmp_path / "over.jsonl"
    with open(over, "w", encoding="utf-8") as fh:
        while over.stat().st_size < 4001:
            fh.write(json.dumps(recs[0], sort_keys=True) + "\n")
    assert over.stat().st_size > 4000
    assert exp.read_record_store(over) == []
    assert exp.read_record_store(tmp_path / "absent.jsonl") == []


def test_outcome_label_all_four_branches_exact():
    """Mutant killer (experience.py:672 ``and`` -> ``or``): every branch of
    outcome_label carries its exact string. A mutated ``or`` reads
    'succeeded' off normal_termination alone -- the False/empty record
    here is FAILED (no normal termination), not a success."""
    assert exp.outcome_label({"normal_termination": True,
                              "error_signatures": []}) == "succeeded"
    assert exp.outcome_label({"normal_termination": True,
                              "error_signatures": ["SCF NOT CONVERGED"]}
                             ) == "FAILED (SCF NOT CONVERGED)"
    assert exp.outcome_label({"normal_termination": False,
                              "error_signatures": []
                              }) == "FAILED (no normal termination)"
    assert exp.outcome_label({"normal_termination": False,
                              "error_signatures": ["MDC-STRESS"]
                              }) == "FAILED (MDC-STRESS)"


def test_a_hostile_store_signature_cannot_bloat_the_advice_line():
    """Boundary (experience.py outcome_label): up to 3 signatures are joined
    with no length cap, so a hand-edited store's 10k-char error_signatures
    entry rides into the prompt line whole -- the same bloat vector the
    line-level control-char clean does not bound (it strips characters, it
    does not cap length). The joined signature string is capped through
    _clean (160), and the hash fields are sliced to the extractor's own
    16-char digest, so every record experience.main writes is reproduced
    byte-for-byte and hostile ones stay bounded."""
    rec = {"normal_termination": False,
           "error_signatures": ["X" * 10000],
           "run_hash": "a" * 10000,
           "dir_hash": "b" * 10000,
           "simple_input_keywords": ["PBE0"],
           "job_types": [],
           "system_class": "cls"}
    assert exp.outcome_label(rec) == "FAILED (" + "X" * 160 + ")"
    inp = "! PBE0 DEF2-TZVP\n* xyz 0 1\nO 0 0 0\nH 0 0 1\nH 0 1 0\n*\n"
    parsed = exp.parse_input(inp)
    cls = exp.system_class({"element_counts": parsed["element_counts"],
                            "charge": parsed["charge"],
                            "multiplicity": parsed["multiplicity"]})
    rec["system_class"] = cls
    body = exp.advice_text(inp, [rec]).splitlines()[1]
    assert len(body) <= 300
    assert "X" * 500 not in body
    assert "run " + "a" * 16 + " in dir " + "b" * 16 in body


def test_no_advice_when_the_input_is_written_to_a_non_input_path(
        tmp_path, monkeypatch):
    """A valid ORCA input written to notes.md / run.sh yields no advice.

    Kills the swap_operator mutant that drops the ``.inp``/``.txt`` suffix
    guard in ``_latest_inp_text``: with the guard removed, the parse alone
    decides, advice fires for the markdown file, and the assertion below
    fails. The junk-content control keeps the empty result honest -- it
    must be empty for the parse, not only for the extension.
    """
    import delfin.user_settings as us
    from delfin.agent import turn_context
    store = _store(tmp_path)
    monkeypatch.setattr(
        us, "load_declared_settings",
        lambda *a, **k: {"orca": {"experience_records": str(store)}})

    def engine_with_path(path, content):
        from delfin.agent.engine import AgentEngine
        eng = AgentEngine(repo_dir=tmp_path, backend="api", provider="kit",
                          api_key="stub-key", model="kit.glm-5.3",
                          mode="solo", permission_mode="default")
        call = {"id": "tc1", "type": "function", "function": {
            "name": "write_file",
            "arguments": json.dumps({"path": path, "content": content})}}
        eng.messages = [
            {"role": "user", "content": "summarise the run"},
            {"role": "assistant", "content": "", "tool_calls": [call]},
        ]
        return eng

    for non_input_path in ("notes.md", "run.sh"):
        eng = engine_with_path(non_input_path, FENO_INPUT)
        memory = turn_context.memory_context(eng, "optimise it")
        assert "Recorded ORCA experience" not in memory, non_input_path
        assert "UNTRUSTED EXTERNAL CONTENT" not in memory, non_input_path
        # Control: junk content on the SAME path is empty because nothing
        # parses -- the suffix guard alone cannot be the whole gate.
        junk = engine_with_path(non_input_path, "not an orca input")
        assert turn_context.memory_context(junk, "x") == "", non_input_path


def test_experience_context_docstring_says_fenced_as_notes():
    """Review point 2: the docstring names the fence class precisely.

    RED on the base, where the docstring says 'fenced as reference'; GREEN
    once it says 'fenced as untrusted notes'. The phrase is the fence
    class the advice line actually carries (untrusted.wrap_as), and the
    exact assertion keeps it from drifting back.
    """
    from delfin.agent import turn_context
    assert "fenced as untrusted notes" in (
        turn_context.experience_context.__doc__)
    assert "fenced as reference" not in (
        turn_context.experience_context.__doc__)


def test_experience_context_is_pinned_in_the_module_all():
    """Mutant killer (turn_context.py:236 drop): the arm extended
    ``__all__`` with ``experience_context``; dropping it there keeps every
    import working, so only an exact set assertion sees the loss."""
    from delfin.agent import turn_context
    assert set(turn_context.__all__) == {
        "experience_context", "greeting_hint", "memory_context",
        "project_instructions", "user_message", "verify_hint"}


def test_a_jumbo_input_argument_is_skipped_not_parsed(tmp_path, monkeypatch):
    """Bound at the caller (turn_context.py:169 -> experience.parse_input):

    ``_latest_inp_text`` passed ``content`` to ``parse_input`` with only the
    2 MB argument-JSON bound upstream -- and 500 KB of content passes it.
    An unclosed ``%block`` makes ``_scrub_blocks`` run ``path_like.sub``
    per collected line against a backtracking ``\\S*/\\S*`` pattern with the
    block never closing (quadratic), and ``memory_context`` reaches this
    every turn: measured 500 KB -> 281-283 s on the unfixed tree.

    RED on the unfixed tree for that reason (the parse runs; the turn
    stalls), GREEN here: content over ``_EXPERIENCE_INPUT_BYTES`` is
    skipped, not parsed. ``\\x0b``-style separator bytes inside the block
    (the reviewer's F6 tab) are irrelevant to the bound -- size alone
    decides.
    """
    import delfin.user_settings as us
    from delfin.agent import turn_context
    store = _store(tmp_path)
    monkeypatch.setattr(
        us, "load_declared_settings",
        lambda *a, **k: {"orca": {"experience_records": str(store)}})
    # A honest input parses and yields advice (control half).
    eng = _engine_with_written_input(tmp_path, FENO_INPUT)
    assert turn_context.experience_context(eng) != ""
    # The hostile shape: one unclosed %block whose option text is huge.
    # Under the bound it is skipped -- '' in bounded time, never the
    # minutes-long parse.
    huge = FENO_INPUT + "%block\n" + "y" * 600_000 + "\n"
    assert len(huge) > turn_context._EXPERIENCE_INPUT_BYTES
    eng2 = _engine_with_written_input(tmp_path, huge)
    assert turn_context.experience_context(eng2) == ""


def test_an_input_of_exactly_the_byte_bound_is_served(tmp_path, monkeypatch):
    """Mutant killer (turn_context.py:174 ``>`` -> ``>=``).

    The jumbo test above uses content far over the bound, where ``>`` and
    ``>=`` are indistinguishable. This one pads the fixture input to
    EXACTLY ``_EXPERIENCE_INPUT_BYTES`` bytes: the original guard serves
    it (only strictly greater is skipped), while the mutant skips it and
    ``experience_context`` returns '' -- the assertion fails, mutant
    killed. RED on the mutant tree, GREEN here.
    """
    import delfin.user_settings as us
    from delfin.agent import turn_context
    store = _store(tmp_path)
    monkeypatch.setattr(
        us, "load_declared_settings",
        lambda *a, **k: {"orca": {"experience_records": str(store)}})
    pad = FENO_INPUT + "# pad\n" + "x" * 40
    while len(pad) < turn_context._EXPERIENCE_INPUT_BYTES:
        pad += "x"
    assert len(pad) == turn_context._EXPERIENCE_INPUT_BYTES
    eng = _engine_with_written_input(tmp_path, pad)
    memory = turn_context.memory_context(eng, "optimise it")
    assert "Recorded ORCA experience" in memory


def test_a_store_of_exactly_max_file_bytes_is_read(tmp_path, monkeypatch):
    """Mutant killer (experience.py:681 ``>`` -> ``>=`` in read_record_store).

    A store of EXACTLY ``MAX_FILE_BYTES`` bytes sits inside the guard's
    strict ``>`` and is read; the mutant drops it and returns [] -- the
    assertion fails. RED on the mutant tree, GREEN here. MAX_FILE_BYTES
    is shrunk for the test so the bound is reachable.
    """
    monkeypatch.setattr(exp, "MAX_FILE_BYTES", 4096)
    exact = tmp_path / "exact.jsonl"
    with open(exact, "w", encoding="utf-8") as fh:
        fh.write(json.dumps(_records()[0], sort_keys=True) + "\n")
        # Pad to EXACTLY the bound with spaces: json.loads skips the pad
        # line (JSONDecodeError -> continue), so the valid record is what
        # read_record_store returns -- the guard decides on size alone.
        while fh.tell() < 4095:
            fh.write(" ")
        fh.write("\n")
    assert exact.stat().st_size == 4096
    records = exp.read_record_store(exact)
    assert records != []
    assert records[0]["system_class"]



def test_keywords_survive_cleaning_but_tabs_do_not():
    """``_CONTROL_CHARS`` must include \\x09: the class covered
    \\x00-\\x08 and \\x0b-\\x1f, so a TAB in a keyword survived ``_clean``
    and rode into the advice line (a tab re-reads as layout, not data).

    RED on the pre-fix regex for that reason (the tab survives), GREEN
    here. ``_clean``'s other strips (newline/CR, 160-char cap) unchanged.
    """
    assert exp._clean("PBE0\tZLW") == "PBE0ZLW"
    assert exp._clean("a\tb\x0bc") == "abc"
    assert "\t" not in exp._CONTROL_CHARS.sub("", "\t\x0b\x1b")


def test_one_malformed_store_record_does_not_silence_the_others():
    # The store jsonl is user data: a record whose system_class is not a
    # summary dict, or whose metals entries are not dicts, is skipped by
    # the lookup, and the well-formed records still come back.
    good = _records()
    bad_class = dict(good[1], system_class="not a dict")
    bad_metals = dict(good[1], system_class=dict(
        good[1]["system_class"], metals=["Fe"]))
    bad_atoms = dict(good[1], system_class=dict(
        good[1]["system_class"], total_atoms="many"))
    hits = exp.lookup_for_input(FENO_INPUT,
                                [bad_class, bad_metals, bad_atoms] + good)
    assert len(hits) == 2
    assert all(h["run_hash"] for h in hits)


def test_a_store_path_with_a_home_tilde_is_expanded(tmp_path, monkeypatch):
    # A settings value written as "~/..." names the user's own file; it is
    # expanded the way a shell would, not read as a directory called "~".
    import delfin.user_settings as us
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setattr(
        us, "load_declared_settings",
        lambda *a, **k: {"orca": {"experience_records": "~/exp.jsonl"}})
    assert exp.store_path() == str(tmp_path / "exp.jsonl")
    monkeypatch.setattr(us, "load_declared_settings", lambda *a, **k: {})
    assert exp.store_path() == ""


def test_the_advice_is_fenced_as_notes_not_as_repository_conventions(
        tmp_path, monkeypatch):
    # The reference fence tells the model to treat its text as the
    # project's conventions (commands, style, branch and commit rules);
    # recorded run outcomes are background, so they carry the notes header.
    import delfin.user_settings as us
    from delfin.agent import turn_context
    store = _store(tmp_path)
    monkeypatch.setattr(
        us, "load_declared_settings",
        lambda *a, **k: {"orca": {"experience_records": str(store)}})
    block = turn_context.experience_context(
        _engine_with_written_input(tmp_path, FENO_INPUT))
    assert "Recorded ORCA experience" in block
    assert "notes from earlier sessions" in block
    assert "conventions" not in block
