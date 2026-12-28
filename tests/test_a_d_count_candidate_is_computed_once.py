"""A d-count OCCUPIER candidate is computed once, and nothing finished is overwritten.

With OCCUPIER_candidates=dcount the candidate index names the spin
configuration (input105 is m=5, input1051 BrokenSym 5,1), so a candidate keeps
its files when the list around it changes, and its files never meet the fixed
sequence's input1..input7.  A d-count candidate is decided by the input
written now -- never by an input left on disk under its index, and no
pre-scheduling shortcut marks it done -- so an index cannot take over another
candidate's calculation.  The same calculation finished under the fixed
sequence is taken over; a finished output of another input is kept aside.

The six cases of the specification: stop and resume, a redox step added
afterwards, the fixed list switched to the d-count list, a candidate inserted,
a new generator version under the same CONTROL, and the fixed path unchanged.
"""

from __future__ import annotations

import os
from pathlib import Path

import pytest

from delfin import occupier_flat_extraction as ofe
from delfin import smart_recalc
from delfin.occupier_dcount import dcount_sequence

OK = "\nFINAL SINGLE POINT ENERGY      {e}\n\n                             ****ORCA TERMINATED NORMALLY****\n"
PARENT = {"status": "ok", "reason": "", "metal": "Fe", "n_metals": 1, "os": 3, "d": 5, "source": "CONTROL SMILES"}
FIXED_EVEN = [
    {"index": 1, "m": 1, "BS": "", "from": 0},
    {"index": 2, "m": 1, "BS": "1,1", "from": 1},
    {"index": 3, "m": 1, "BS": "2,2", "from": 2},
    {"index": 4, "m": 3, "BS": "", "from": 1},
    {"index": 5, "m": 3, "BS": "3,1", "from": 4},
    {"index": 6, "m": 3, "BS": "4,2", "from": 5},
    {"index": 7, "m": 5, "BS": "", "from": 4},
]


def _fob_stem(idx):
    return "input" if idx == 1 else f"input{idx}"


def _fob_out(idx):
    return "output.out" if idx == 1 else f"output{idx}.out"


class _Orca:
    """Writes what the input generator and ORCA would: an input from its source geometry, an output, a geometry."""

    def __init__(self):
        self.ran = []
        self.kill = set()

    def generator(self, src_idx, inp_name, charge, mult, solvent, metals, mbs, main, config, broken_sym,
                  work_dir=None, **kwargs):
        folder = Path(work_dir)
        source = folder / ("input0.xyz" if src_idx == 0 else f"{_fob_stem(src_idx)}.xyz")
        coords = source.read_text().splitlines()[2:]
        text = ("! PBE0 def2-SVP OPT\n%pal nprocs 4 end\n" + (broken_sym + "\n" if broken_sym else "")
                + f"* xyz {charge} {mult}\n" + "\n".join(coords) + "\n*\n")
        (folder / inp_name).write_text(text)

    def run(self, inp, out, **kwargs):
        inp, out = Path(inp), Path(out)
        self.ran.append(inp.name)
        if inp.name in self.kill:
            out.write_text("... killed at the walltime\n")
            return False
        text = inp.read_text()
        mult = int(text.split("* xyz ")[1].split()[1])
        out.write_text(OK.format(e=-100.0 - mult / 1000.0))
        inp.with_suffix(".xyz").write_text(f"1\nCoordinates from ORCA-job {inp.stem} E -100\nFe 0 0 {mult / 10:.1f}\n")
        smart_recalc.store_fingerprint(inp)
        return True


@pytest.fixture
def orca(monkeypatch):
    fake = _Orca()
    monkeypatch.setattr(ofe, "read_and_modify_file_OCCUPIER", fake.generator)
    monkeypatch.setattr(ofe, "run_orca_with_intelligent_recovery", fake.run)
    monkeypatch.setattr(ofe, "_wait_for_geometry_source", lambda *a, **k: None)
    monkeypatch.setattr(ofe, "check_and_warn_competing_processes", lambda *a, **k: None)
    monkeypatch.setenv("DELFIN_SMART_RECALC", "1")
    return fake


def _dcount_stage(root: Path, name: str = "ox_step_1_OCCUPIER") -> Path:
    stage = root / name
    stage.mkdir(exist_ok=True)
    (stage / "input0.xyz").write_text("1\n\nFe 0 0 0\n")
    return stage


def _run_stage(stage, sequence, monkeypatch, *, recalc, dcount=True, charge=1, until=None):
    monkeypatch.setenv("DELFIN_RECALC", "1" if recalc else "0")
    config = {"OCCUPIER_compare": "FSPE", "enable_auto_recovery": "no"}
    if dcount:
        config.update({"OCCUPIER_candidates": "dcount", "_occupier_dcount_parent": PARENT})
    prefix = stage.name.replace("_OCCUPIER", "")
    jobs, _best = ofe._create_occupier_fob_jobs(
        folder_name=stage.name, folder_path=stage, stage_prefix=prefix,
        sequence=sequence, sequence_label="even_seq" if charge % 2 else "odd_seq", total_cores=8,
        global_config=config, ensure_setup=lambda: stage, source_folder=None, metals=["Fe"],
        metal_basisset=None, main_basisset="def2-SVP", solvent="", occ_results={}, stage_charge=charge,
    )
    by_id = {j.job_id: j for j in jobs}
    pre = {}
    for n, entry in enumerate(sequence):
        if until is not None and n >= until:
            break
        job = by_id[f"{prefix}_fob_{entry['index']}"]
        pre[entry["index"]] = bool(job.precomplete_check and job.precomplete_check())
        if not pre[entry["index"]]:
            try:
                job.work(8)
            except RuntimeError:
                pass  # the killed FoB
    return pre


def _outputs_now(stage):
    return {p.name: (p.read_bytes(), p.stat().st_mtime_ns) for p in stage.glob("output*.out")}


# ------------------------------------------------------------ 1 stop, resume

def test_a_stopped_stage_computes_only_what_did_not_finish(tmp_path, orca, monkeypatch):
    stage = _dcount_stage(tmp_path)
    seq = dcount_sequence(d_parent=5, delta=1, metal="Fe", electrons_even=True)
    orca.kill = {f"input{seq[2]['index']}.inp"}
    _run_stage(stage, seq, monkeypatch, recalc=False, until=3)     # stopped at the third, killed there
    finished = {n: v for n, v in _outputs_now(stage).items() if b"TERMINATED" in v[0]}
    orca.ran.clear()
    orca.kill = set()

    pre = _run_stage(stage, seq, monkeypatch, recalc=True)

    assert not any(pre.values()), "a d-count candidate is never marked done before its input is written"
    assert orca.ran == [f"input{e['index']}.inp" for e in seq[2:]]
    after = _outputs_now(stage)
    assert all(after[n] == v for n, v in finished.items()), "a finished output is not touched"


# ------------------------------------------------------- 2 a redox step added

def test_a_redox_step_added_afterwards_leaves_the_finished_stages_alone(tmp_path, orca, monkeypatch):
    first = _dcount_stage(tmp_path, "ox_step_1_OCCUPIER")
    seq1 = dcount_sequence(d_parent=5, delta=1, metal="Fe", electrons_even=True)
    _run_stage(first, seq1, monkeypatch, recalc=False)
    before = _outputs_now(first)
    orca.ran.clear()

    _run_stage(first, seq1, monkeypatch, recalc=True)
    second = _dcount_stage(tmp_path, "ox_step_2_OCCUPIER")
    seq2 = dcount_sequence(d_parent=5, delta=2, metal="Fe", electrons_even=False)
    _run_stage(second, seq2, monkeypatch, recalc=True, charge=2)

    assert orca.ran == [f"input{e['index']}.inp" for e in seq2]
    assert _outputs_now(first) == before
    # the second step's list depends only on the parent d count, not on the first step's winner
    assert seq2 == dcount_sequence(d_parent=5, delta=2, metal="Fe", electrons_even=False)


# ------------------------------------------------- 3 fixed list -> d-count list

def test_switching_to_the_d_count_list_computes_only_new_candidates(tmp_path, orca, monkeypatch):
    stage = _dcount_stage(tmp_path)
    _run_stage(stage, FIXED_EVEN, monkeypatch, recalc=False, dcount=False)
    fixed_files = {p.name: p.read_bytes() for p in stage.iterdir() if p.is_file()}
    orca.ran.clear()

    seq = dcount_sequence(d_parent=5, delta=1, metal="Fe", electrons_even=True)
    pre = _run_stage(stage, seq, monkeypatch, recalc=True)

    assert not any(pre.values())
    # m=1, 3, 5 from the same geometries as fixed FoBs 1, 4, 7: taken over, not computed
    for idx, fixed in ((101, 1), (103, 4), (105, 7)):
        assert (stage / _fob_out(idx)).read_bytes() == (stage / _fob_out(fixed)).read_bytes()
        assert f"input{idx}.inp" not in orca.ran
    # new: m=7, and the broken-symmetry states now started from their high-spin partner
    assert sorted(orca.ran) == sorted(f"input{e['index']}.inp" for e in seq if e["index"] not in (101, 103, 105))
    for name, data in fixed_files.items():
        assert (stage / name).read_bytes() == data, f"{name} of the fixed list was changed"


# -------------------------------------------------------- 4 a candidate inserted

def test_a_candidate_inserted_is_the_only_one_computed(tmp_path, orca, monkeypatch):
    stage = _dcount_stage(tmp_path, "red_step_2_OCCUPIER")
    without = dcount_sequence(d_parent=6, delta=-2, metal="Fe", electrons_even=True, ligand_radical_pairs=False)
    with_pairs = dcount_sequence(d_parent=6, delta=-2, metal="Fe", electrons_even=True)
    _run_stage(stage, without, monkeypatch, recalc=False, charge=-2)
    before = _outputs_now(stage)
    orca.ran.clear()

    _run_stage(stage, with_pairs, monkeypatch, recalc=True, charge=-2)

    old = {e["index"]: e for e in without}
    new = [e for e in with_pairs if e["index"] not in old or old[e["index"]] != e]
    assert new, "the pair option adds candidates"
    assert sorted(orca.ran) == sorted(f"input{e['index']}.inp" for e in new)
    now = _outputs_now(stage)
    for name, value in before.items():
        assert now[name] == value


# ------------------------------------------ 5 a new generator version, same CONTROL

def test_a_changed_list_never_lets_an_index_take_over_another_calculation(tmp_path, orca, monkeypatch):
    stage = _dcount_stage(tmp_path)
    v1 = [{"index": 103, "m": 3, "BS": "", "from": 0}, {"index": 105, "m": 5, "BS": "", "from": 103}]
    v2 = [{"index": 101, "m": 1, "BS": "", "from": 0}, {"index": 103, "m": 3, "BS": "", "from": 101},
          {"index": 105, "m": 5, "BS": "", "from": 103}]
    _run_stage(stage, v1, monkeypatch, recalc=False)
    first_103 = (stage / "output103.out").read_bytes()
    orca.ran.clear()

    pre = _run_stage(stage, v2, monkeypatch, recalc=True)

    assert not any(pre.values())
    # 103 now starts from 101's geometry: a new calculation; 105 starts from 103's
    # geometry, which is the same, so it is kept
    assert orca.ran == ["input101.inp", "input103.inp"]
    assert (stage / "output103.out.before-rerun").read_bytes() == first_103, "the finished output is kept"


# ---------------------------------------------------------- 6 the fixed path

def test_the_fixed_path_writes_and_skips_as_before(tmp_path, orca, monkeypatch):
    plain = _dcount_stage(tmp_path, "a_OCCUPIER")
    keyed = _dcount_stage(tmp_path, "b_OCCUPIER")
    _run_stage(plain, FIXED_EVEN, monkeypatch, recalc=False, dcount=False)
    monkeypatch.setenv("DELFIN_RECALC", "0")
    jobs, _ = ofe._create_occupier_fob_jobs(
        folder_name=keyed.name, folder_path=keyed, stage_prefix="b", sequence=FIXED_EVEN,
        sequence_label="even_seq", total_cores=8,
        global_config={"OCCUPIER_compare": "FSPE", "enable_auto_recovery": "no",
                       "OCCUPIER_candidates": "auto"},
        ensure_setup=lambda: keyed, source_folder=None, metals=["Fe"], metal_basisset=None,
        main_basisset="def2-SVP", solvent="", occ_results={}, stage_charge=1,
    )
    for job in jobs[:len(FIXED_EVEN)]:
        job.work(8)

    names = sorted(p.name for p in plain.glob("input*.inp"))
    assert names == sorted(p.name for p in keyed.glob("input*.inp"))
    assert names == sorted(f"{_fob_stem(e['index'])}.inp" for e in FIXED_EVEN)
    for name in names:
        assert (plain / name).read_bytes() == (keyed / name).read_bytes()
    # the fixed path keeps its pre-scheduling shortcut in a recalc
    orca.ran.clear()
    pre = _run_stage(plain, FIXED_EVEN, monkeypatch, recalc=True, dcount=False)
    assert all(pre.values()) and orca.ran == []


# ------------------------------------- B1 an adopted output shares no file with its source

def test_an_adopted_calculation_is_a_copy_and_a_rerun_leaves_the_original_alone(tmp_path, orca, monkeypatch):
    from delfin.occupier_dcount_source import adopt_finished_candidate, keep_output_aside

    stage = _dcount_stage(tmp_path)
    _run_stage(stage, FIXED_EVEN, monkeypatch, recalc=False, dcount=False)
    original = {n: (stage / n).read_bytes() for n in ("output7.out", "input7.xyz")}
    # the d-count m=5 candidate, written from the same source geometry as fixed FoB 7
    (stage / "input105.inp").write_text((stage / "input7.inp").read_text())
    assert adopt_finished_candidate(stage, 105) == 7
    for mine, theirs in (("output105.out", "output7.out"), ("input105.xyz", "input7.xyz")):
        assert not (stage / mine).samefile(stage / theirs)
        assert (stage / mine).stat().st_nlink == 1

    # the input changes afterwards (e.g. OCCUPIER_compare=G wants a frequency run):
    # the adopted output is not complete for it and is NOT moved aside; ORCA opens it with "w"
    (stage / "input105.inp").write_text((stage / "input105.inp").read_text().replace("OPT", "OPT FREQ"))
    monkeypatch.setattr("delfin.smart_recalc.outputs_complete", lambda *a, **k: False)
    keep_output_aside(stage / "input105.inp", stage / "output105.out")
    with open(stage / "output105.out", "w") as fh:
        fh.write("a rerun that died at once\n")
    (stage / "input105.xyz").write_text("rewritten\n")

    for name, data in original.items():
        assert (stage / name).read_bytes() == data, f"{name} of the fixed list was changed"


def test_a_shared_output_name_is_kept_aside_before_a_rerun(tmp_path):
    from delfin.occupier_dcount_source import keep_output_aside

    # a hard link from another candidate, or from a backup (cp -al, rsync --link-dest)
    (tmp_path / "output7.out").write_text("finished\n")
    os.link(tmp_path / "output7.out", tmp_path / "output105.out")
    (tmp_path / "input105.inp").write_text("! x\n")
    kept = keep_output_aside(tmp_path / "input105.inp", tmp_path / "output105.out")
    assert kept == tmp_path / "output105.out.before-rerun" and kept.read_text() == "finished\n"
    assert not (tmp_path / "output105.out").exists()
    with open(tmp_path / "output105.out", "w") as fh:  # what ORCA does next
        fh.write("rerun\n")
    assert (tmp_path / "output7.out").read_text() == "finished\n"
    assert kept.read_text() == "finished\n"


# ------------------------------- the winner of a d-count stage reaches the next stage

@pytest.mark.parametrize("winner, m, bs", [(105, 5, ""), (1051, 5, "5,1")])
def test_a_d_count_winner_is_handed_on_by_its_index(tmp_path, orca, monkeypatch, winner, m, bs):
    from delfin.common.control_validator import validate_control_config  # noqa: F401 - parser warm-up
    from delfin.config import parse_control_text, set_control_value, shift_control_charge
    from delfin.copy_helpers import read_occupier_file
    from delfin.define import TEMPLATE
    from delfin.occupier_dcount import is_dcount_sequence
    from delfin.occupier_dcount_source import record_parent
    from delfin.occupier_sequences import resolve_sequences_for_delta, write_species_delta_marker

    root = tmp_path / "run"
    root.mkdir()
    text = TEMPLATE
    for key, value in (("charge", "0"), ("method", "OCCUPIER"), ("solvent", "water"),
                       ("smiles_converter", "NORMAL"), ("SMILES", "Cl[Fe](Cl)Cl")):
        text = set_control_value(text, key, value)
    text += "\nOCCUPIER_candidates=dcount\n"
    (root / "CONTROL.txt").write_text(text)
    root_config = parse_control_text(text)
    assert record_parent(root_config, root)["d"] == 5

    stage = _dcount_stage(root, "red_step_1_OCCUPIER")
    stage_text = set_control_value(shift_control_charge(text, -1)[0], "input_file", "input.xyz")
    (stage / "CONTROL.txt").write_text(stage_text)
    (stage / "input.xyz").write_text("1\n\nFe 0 0 0\n")
    write_species_delta_marker(stage, -1)
    monkeypatch.chdir(stage)
    stage_config = parse_control_text(stage_text)
    sequence = resolve_sequences_for_delta(stage_config, -1, "even")["even_seq"]
    assert is_dcount_sequence(sequence) and winner in {e["index"] for e in sequence}

    # the stub's energies: the configuration under test is the lowest
    real_run = orca.run

    def run(inp, out, **kwargs):
        ok = real_run(inp, out, **kwargs)
        if ok:
            idx = int(Path(inp).stem[5:] or 1)
            energy = -200.0 if idx == winner else -100.0 - idx / 1e5
            Path(out).write_text(OK.format(e=energy))
            smart_recalc.store_fingerprint(Path(inp))
        return ok

    monkeypatch.setattr(ofe, "run_orca_with_intelligent_recovery", run)
    monkeypatch.setenv("DELFIN_RECALC", "0")
    jobs, best_id = ofe._create_occupier_fob_jobs(
        folder_name=stage.name, folder_path=stage, stage_prefix="red_step_1", sequence=sequence,
        sequence_label="even_seq", total_cores=8, global_config=dict(root_config),
        ensure_setup=lambda: stage, source_folder=None, metals=["Fe"], metal_basisset=None,
        main_basisset="def2-SVP", solvent="", occ_results={}, stage_charge=-1,
    )
    for job in jobs:
        job.work(8)

    lines = (stage / "OCCUPIER.txt").read_text().splitlines()
    assert lines[-2].strip().startswith("(Preferred Index:") and f"{winner}" in lines[-2]
    assert lines[-1].strip().startswith("(Electron number:")
    source = [i for i, line in enumerate(lines) if line.startswith("Sequence source:")]
    assert len(source) == 1 and "d count: parent Fe(III) d5" in lines[source[0]]
    assert source[0] < len(lines) - 2, "the last two lines stay Preferred Index and Electron number"

    monkeypatch.chdir(root)
    mult, broken_sym, index, _gbw = read_occupier_file(stage.name, "OCCUPIER.txt", None, None, None,
                                                       dict(root_config), verbose=False)
    assert (index, mult) == (winner, m)
    assert broken_sym == (f"%scf BrokenSym {bs} end" if bs else "")
    assert (root / f"input_{stage.name}.xyz").is_file()


# ------------------------------------- 6b the fixed path, against origin/main's behaviour

GOLDEN = Path(__file__).parent / "fixtures" / "occupier_fixed_path_golden_main.json"


@pytest.mark.parametrize("source", [None, "same", "new_only"])
def test_the_fixed_path_matches_what_main_computed(tmp_path, monkeypatch, source):
    """Golden from an origin/main snapshot (agent_workspace OCC_DCOUNT_2712/golden_fixed_path.py)."""
    import json

    from delfin.config import parse_control_text, set_control_value
    from delfin.define import TEMPLATE
    from delfin.occupier_sequences import resolve_sequences_for_delta
    from delfin.common.control_validator import validate_control_config

    # None: only the older OCCUPIER_method; "same": OCCUPIER_candidates says the same as it;
    # "new_only": only OCCUPIER_candidates (validated, so OCCUPIER_method follows it)
    extra_key = source
    golden = json.loads(GOLDEN.read_text())
    for method in ("auto", "manually"):
        text = set_control_value(set_control_value(TEMPLATE, "charge", "0"), "method", "OCCUPIER")
        text = set_control_value(text, "solvent", "water")
        if extra_key != "new_only":
            text += f"\nOCCUPIER_method={method}\n"
        if extra_key is not None:
            text += f"\nOCCUPIER_candidates={method}\n"
        for delta in range(-3, 4):
            config = parse_control_text(text)
            if extra_key == "new_only":
                config = validate_control_config(config)
            got = json.loads(json.dumps(resolve_sequences_for_delta(config, delta)))
            assert got == golden["resolver"][f"{method}:{delta}"], (method, delta)

    calls, ran = [], []

    def generator(src_idx, inp_name, charge, mult, solvent, metals, mbs, main, config, broken_sym,
                  work_dir=None, **kwargs):
        folder = Path(work_dir)
        calls.append([src_idx, inp_name, charge, mult, broken_sym])
        source_xyz = folder / ("input0.xyz" if src_idx == 0 else f"{_fob_stem(src_idx)}.xyz")
        coords = source_xyz.read_text().splitlines()[2:]
        (folder / inp_name).write_text(
            "! PBE0 def2-SVP OPT\n%pal nprocs 4 end\n" + (broken_sym + "\n" if broken_sym else "")
            + f"* xyz {charge} {mult}\n" + "\n".join(coords) + "\n*\n")

    def run(inp, out, **kwargs):
        inp, out = Path(inp), Path(out)
        ran.append(inp.name)
        mult = int(inp.read_text().split("* xyz ")[1].split()[1])
        out.write_text(OK.format(e=-100.0 - mult / 1000.0))
        inp.with_suffix(".xyz").write_text(f"1\nCoordinates from ORCA-job {inp.stem} E -100\nFe 0 0 {mult / 10:.1f}\n")
        smart_recalc.store_fingerprint(inp)
        return True

    monkeypatch.setattr(ofe, "read_and_modify_file_OCCUPIER", generator)
    monkeypatch.setattr(ofe, "run_orca_with_intelligent_recovery", run)
    monkeypatch.setattr(ofe, "_wait_for_geometry_source", lambda *a, **k: None)
    monkeypatch.setattr(ofe, "check_and_warn_competing_processes", lambda *a, **k: None)
    monkeypatch.setenv("DELFIN_SMART_RECALC", "1")
    stage = tmp_path / "a_OCCUPIER"
    stage.mkdir()
    (stage / "input0.xyz").write_text("1\n\nFe 0 0 0\n")
    for phase, recalc in (("first", "0"), ("recalc", "1")):
        monkeypatch.setenv("DELFIN_RECALC", recalc)
        calls.clear()
        ran.clear()
        jobs, _best = ofe._create_occupier_fob_jobs(
            folder_name=stage.name, folder_path=stage, stage_prefix="a", sequence=FIXED_EVEN,
            sequence_label="even_seq", total_cores=8,
            global_config={"OCCUPIER_compare": "FSPE", "enable_auto_recovery": "no", **({} if extra_key is None else {"OCCUPIER_candidates": "auto"})},
            ensure_setup=lambda: stage, source_folder=None, metals=["Fe"], metal_basisset=None,
            main_basisset="def2-SVP", solvent="", occ_results={}, stage_charge=1,
        )
        pre = {}
        for job in jobs[:len(FIXED_EVEN)]:
            done = bool(job.precomplete_check and job.precomplete_check())
            pre[job.job_id] = done
            if not done:
                job.work(8)
        want = golden["flat_stage"][phase]
        assert calls == want["generator_calls"]
        assert ran == want["orca_calls"]
        assert pre == want["precomplete"]
        assert {p.name: p.read_text() for p in sorted(stage.glob("input*.inp"))} == want["inputs"]
