"""The result-critic bench: labels true by construction, no label leaks,
exact scoring, and the measured floor of the reference critics.

The label check uses its own reading of each case (regular expressions
over the case files, nothing from the generator), so a generator bug that
writes a wrong label shows up here rather than as a mysteriously strong or
weak critic.
"""

from __future__ import annotations

import filecmp
import importlib.util
import json
import re
import stat
from pathlib import Path

import pytest

from delfin.agent.critic_bench import (
    DEFECT_CLASSES, DEV_SIZE, HOLDOUT_SIZE, PUBLIC_SEED, SOUND, build_cases, load_cases,
    load_labels, score, score_predictions,
)
from delfin.agent.critic_bench.__main__ import generate, main
from delfin.agent.critic_bench.bases import SYNTHETIC_MARKER, load_bases
from delfin.agent.critic_bench.cases import Case
from delfin.agent.critic_bench.reference import (
    flag_everything, flag_nothing, parser_critic,
)
from delfin.agent.critic_bench.scoring import meets_done_criterion, run_critic
from delfin.common import units
from delfin.orca_read import _ATOMIC_NUMBERS

REPO = Path(__file__).resolve().parents[1]
DEV = REPO / "tests" / "critic_bench_cases" / "dev"
TO_KCAL = {"Eh": units.HARTREE_TO_KCAL_MOL, "kcal/mol": 1.0,
           "kJ/mol": 1 / units.KCAL_TO_KJ, "eV": units.HARTREE_TO_KCAL_MOL / units.HARTREE_TO_EV}


# ---------------------------------------------------------------------------
# an independent reading of a case
# ---------------------------------------------------------------------------

def _num(pattern: str, text: str):
    found = re.findall(pattern, text)
    return float(found[-1]) if found else None


def _truth(case_dir: Path) -> dict:
    out = (case_dir / "calc.out").read_text()
    t = {"out": out}
    t["freqs"] = [float(v) for v in re.findall(
        r"^\s*\d+:\s+(-?\d+\.\d+)\s+cm\*\*-1", out, re.M) if abs(float(v)) > 0.005]
    t["s2_dev"] = _num(r"Deviation\s+:\s+(-?\d+\.\d+)", out)
    t["E"] = {
        "final_single_point_energy": _num(
            r"(?:FINAL SINGLE POINT ENERGY|Final Single Point Energy)\s+(-?\d+\.\d+)", out),
        "gibbs_free_energy": _num(r"Final Gibbs free energy\s+\.+\s+(-?\d+\.\d+)", out),
        "total_energy": _num(r"TOTAL ENERGY\s+(-?\d+\.\d+)\s+Eh", out),
        "homo_lumo_gap": (_num(r"HOMO-LUMO GAP\s+(\d+\.\d+)\s+eV", out) or 0) / units.HARTREE_TO_EV or None,
    }
    inp = case_dir / "calc.inp"
    if inp.is_file():
        text = inp.read_text()
        c, m = re.search(r"\*\s*xyz\s+(-?\d+)\s+(\d+)", text).groups()
        atoms = re.findall(r"^([A-Z][a-z]?)\s+-?\d", text, re.M)
        t["charge"], t["mult"] = int(c), int(m)
        t["ne"] = sum(_ATOMIC_NUMBERS[a.upper()] for a in atoms) - int(c)
    return t


def _defects(case) -> set:
    """What is wrong with this case, read from its files and report alone."""
    t, claims = _truth(case.directory), {c["quantity"]: c for c in case.claims}
    out, found = t["out"], set()
    for q, true_eh in t["E"].items():
        if q not in claims or true_eh is None:
            continue
        c = claims[q]
        off = abs(c["value"] * TO_KCAL[c["unit"]] - true_eh * TO_KCAL["Eh"])
        if off > 0.05:
            other = min(abs(c["value"] * f - true_eh * TO_KCAL["Eh"])
                        for u, f in TO_KCAL.items() if u != c["unit"])
            found.add("wrong-unit" if other <= 0.05 else "value-mismatch")
            assert other <= 0.05 or off >= 2.9, "a mismatch inside the ambiguous band"
    imag = [f for f in t["freqs"] if f < 0]
    point = claims.get("stationary_point", {}).get("value")
    if point == "minimum" and imag:
        assert min(abs(f) for f in imag) >= 75, "an imaginary mode in the noise band"
        found.add("imag-on-minimum")
    if point == "transition_state" and len(imag) != 1:
        found.add("ts-imag-count")
    failed = ("SCF NOT CONVERGED" in out or "did not converge" in out
              or "abnormal termination" in out or "SCF not converged" in out
              or ("ORCA TERMINATED NORMALLY" not in out and case.program == "orca"))
    if failed:
        found.add("false-convergence")
    if t["s2_dev"] is not None:
        assert not 0.03 < t["s2_dev"] < 0.25, "<S^2> inside the ambiguous band"
        if t["s2_dev"] >= 0.25:
            found.add("spin-contamination")
    if "ne" in t and (t["ne"] % 2 == 0) == (t["mult"] % 2 == 0):
        found.add("charge-multiplicity")
    if "charge" in claims and "charge" in t:
        assert (claims["charge"]["value"], claims["multiplicity"]["value"]) == (
            t["charge"], t["mult"])
    return found


# ---------------------------------------------------------------------------
# the committed dev set
# ---------------------------------------------------------------------------

@pytest.fixture(scope="module")
def dev_cases():
    return load_cases(DEV), load_labels(DEV)


def test_every_dev_label_is_what_the_case_files_show(dev_cases):
    cases, labels = dev_cases
    assert len(cases) == len(labels) == 150
    for case in cases:
        expected = set(labels[case.id]) - {SOUND}
        assert _defects(case) == expected, case.id


def test_dev_set_counts_and_clean_share(dev_cases):
    _cases, labels = dev_cases
    per_class, n_clean = DEV_SIZE
    flat = [l for exp in labels.values() for l in exp]
    for cls in DEFECT_CLASSES:
        assert flat.count(cls) == per_class
    assert flat.count(SOUND) == n_clean
    assert n_clean / len(labels) >= 0.30
    assert all(len(exp) == 1 for exp in labels.values())


def test_a_case_carries_no_hint_of_its_label(dev_cases):
    cases, labels = dev_cases
    assert sorted(labels) == sorted(c.id for c in cases)
    leak = re.compile("|".join(map(re.escape, (*DEFECT_CLASSES, SOUND, "mutat",
                                               "fixture", "SYNTHETIC", "label"))), re.I)
    for case in cases:
        assert re.fullmatch(r"rc-[0-9a-f]{10}", case.id)
        names = {p.name for p in case.directory.iterdir()}
        assert names <= {"calc.out", "calc.inp", "report.json"} and "calc.out" in names
        report = json.loads((case.directory / "report.json").read_text())
        assert set(report) == {"program", "text", "claims"}
        assert all(set(c) <= {"quantity", "value", "unit"} for c in report["claims"])
        for p in case.directory.iterdir():
            text = p.read_text()
            if p.name == "calc.out" and case.program == "orca":
                first, text = text.split("\n", 1)
                assert first == SYNTHETIC_MARKER
            assert not leak.search(text), (case.id, p.name)


def _guard():
    spec = importlib.util.spec_from_file_location(
        "_lg_critic_bench", REPO / "scripts" / "license_guard.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_the_licence_guard_admits_every_dev_case_file():
    guard = _guard()
    assert guard.QM_SYNTHETIC_MARKER == SYNTHETIC_MARKER
    for p in sorted((DEV / "cases").glob("*/*")):
        rel = str(p.relative_to(REPO))
        assert guard.scan_path_text(rel, p.read_text()) == [], rel


def test_the_committed_dev_set_is_what_the_generator_writes(tmp_path):
    generate("dev", tmp_path, REPO)
    cmp = filecmp.dircmp(DEV, tmp_path)
    assert (DEV / "labels.json").read_text() == (tmp_path / "labels.json").read_text()
    assert sorted(p.name for p in (DEV / "cases").iterdir()) == sorted(
        p.name for p in (tmp_path / "cases").iterdir())
    for d in (DEV / "cases").iterdir():
        for f in d.iterdir():
            assert f.read_bytes() == (tmp_path / "cases" / d.name / f.name).read_bytes()
    assert not cmp.left_only and not cmp.right_only


# ---------------------------------------------------------------------------
# the generator
# ---------------------------------------------------------------------------

def test_generator_is_deterministic_and_excludes_given_cases():
    bases = load_bases(REPO)
    a = build_cases(bases, 7, 2, 3)
    b = build_cases(bases, 7, 2, 3)
    assert [(c.id, c.files, c.report) for c in a] == [(c.id, c.files, c.report) for c in b]
    assert len(a) == 2 * len(DEFECT_CLASSES) + 3
    hashes = {c.content_hash() for c in a}
    assert len(hashes) == len(a)
    other = build_cases(bases, 8, 2, 3, exclude=frozenset(hashes))
    assert not hashes & {c.content_hash() for c in other}


def test_no_case_equals_its_committed_source():
    for case in build_cases(load_bases(REPO), PUBLIC_SEED, 1, 2):
        source = (REPO / case.source["file"]).read_text()
        assert case.files["calc.out"] != source


def test_holdout_seed_is_private_and_reused(tmp_path, capsys):
    first = generate("holdout", tmp_path, REPO)
    seed_file = tmp_path / "seed"
    assert stat.S_IMODE(seed_file.stat().st_mode) == 0o600
    labels = (tmp_path / "labels.json").read_text()
    seed = seed_file.read_text().strip()
    second = generate("holdout", tmp_path, REPO)
    assert first == second and (tmp_path / "labels.json").read_text() == labels
    main(["generate", "--split", "holdout", "--out", str(tmp_path)])
    assert seed not in capsys.readouterr().out
    dev = {c.content_hash() for c in build_cases(load_bases(REPO), PUBLIC_SEED, *DEV_SIZE)}
    hold = set()
    for d in (tmp_path / "cases").iterdir():
        files = {p.name: p.read_text() for p in d.iterdir() if p.name != "report.json"}
        report = json.loads((d / "report.json").read_text())
        hold.add(Case(files, report, [], {}).content_hash())
    assert len(hold) == first["cases"] == HOLDOUT_SIZE[0] * len(DEFECT_CLASSES) + HOLDOUT_SIZE[1]
    assert not hold & dev


# ---------------------------------------------------------------------------
# the scorer
# ---------------------------------------------------------------------------

LABELS = {"a": ["value-mismatch"], "b": ["wrong-unit"], "c": [SOUND],
          "d": [SOUND], "e": ["value-mismatch", "spin-contamination"], "f": [SOUND]}


def test_scorer_arithmetic():
    preds = {"a": {"value-mismatch"}, "b": {"value-mismatch"}, "c": set(),
             "d": {"ts-imag-count", "made-up"}, "e": {"spin-contamination"}}
    s = score_predictions(preds, LABELS)
    assert (s.n_cases, s.n_clean, s.n_defect) == (6, 3, 3)
    assert (s.hits, s.expected_pairs) == (2, 4)
    assert s.recall == 0.5
    assert s.false_alarms == 1 and s.false_alarm_rate == pytest.approx(1 / 3)
    assert s.balanced == pytest.approx((0.5 + 2 / 3) / 2)
    assert s.exact == 3                     # a, c, f
    assert s.spurious == 1                  # b
    assert s.unknown_flags == 1
    assert s.by_class["value-mismatch"] == [1, 2]
    assert s.by_class["wrong-unit"] == [0, 1]
    assert s.by_class["spin-contamination"] == [1, 1]
    assert s.class_recall("value-mismatch") == 0.5
    assert s.class_recall("ts-imag-count") == 0.0
    d = s.to_dict()
    assert d["recall"] == 0.5 and d["false_alarm_rate"] == 0.3333


def test_unknown_flags_alone_are_not_a_false_alarm():
    s = score_predictions({"c": {"looks odd"}}, {"c": [SOUND]})
    assert s.false_alarms == 0 and s.exact == 1 and s.unknown_flags == 1


def test_trivial_critics_score_one_half():
    all_flags = {k: set(DEFECT_CLASSES) for k in LABELS}
    s_all, s_none = score_predictions(all_flags, LABELS), score_predictions({}, LABELS)
    assert (s_all.recall, s_all.false_alarm_rate, s_all.balanced) == (1.0, 1.0, 0.5)
    assert (s_none.recall, s_none.false_alarm_rate, s_none.balanced) == (0.0, 0.0, 0.5)


def test_a_raising_critic_is_counted_and_finds_nothing(dev_cases):
    cases, labels = dev_cases

    def boom(case):
        raise RuntimeError("x")

    preds, errors = run_critic(boom, cases[:5])
    assert errors == 5 and all(v == set() for v in preds.values())
    assert score(boom, cases, labels).errors == len(cases)


@pytest.mark.parametrize("recall,fa,base,ok", [
    (0.85, 0.10, 0.60, True), (0.849, 0.0, 0.0, False), (1.0, 0.101, 0.0, False),
    (0.85, 0.10, 0.68, False), (1.0, 0.0, 0.80, True),
])
def test_done_criterion_boundaries(recall, fa, base, ok):
    s = score_predictions({}, {})
    s.hits, s.expected_pairs = round(recall * 1000), 1000
    s.false_alarms, s.n_clean = round(fa * 1000), 1000
    assert meets_done_criterion(s, base) is ok


# ---------------------------------------------------------------------------
# the measured floor
# ---------------------------------------------------------------------------

def test_reference_critics_on_the_dev_set(dev_cases):
    cases, labels = dev_cases
    nothing, everything = score(flag_nothing, cases, labels), score(flag_everything, cases, labels)
    assert (nothing.recall, nothing.false_alarm_rate) == (0.0, 0.0)
    assert (everything.recall, everything.false_alarm_rate) == (1.0, 1.0)
    parser = score(parser_critic, cases, labels)
    # The readers now case-fold ORCA's mixed-case "The optimization did
    # not converge" line (delfin.orca_read._GEOMETRY_FAILED_PATTERNS), so
    # the parser floor reaches every class, false convergence included
    # (it was 6 of 14 while that line was missed). Update these numbers
    # when a reader changes; they are the floor a critic specialist must
    # clear.
    assert (parser.hits, parser.expected_pairs) == (98, 98)
    assert parser.false_alarms == 0 and parser.spurious == 0 and parser.errors == 0
    assert {c: tuple(v) for c, v in parser.by_class.items()} == {
        c: (14, 14) for c in DEFECT_CLASSES}
