"""Charge and multiplicity of an ORCA input come from ONE header reader.

Measured behaviour (behaviour "op11-9"):

* ``delfin.orca_read.coord_header`` (public; ``_coord_header`` is the same
  function object) and ``coord_header_text`` read "* xyz c m",
  "*xyz c m", "* xyzfile c m geom.xyz", "* XYZFile c m" and a header with a
  trailing comment; ``_coord_header`` keeps its old answer for an old caller.
* The four product readers that held their own regex --
  ``control_survey.system``, ``run_evidence.collect``,
  ``delfin_collector.parse_charge_multiplicity``/``parse_initial_inp`` and
  ``results_overview.orca_inp_charge``/``state_geometries`` -- now answer the
  same for every spelling DELFIN itself writes (``*xyz`` in tadf_xtb.py:437
  and guppy_sampling.py:903; ``*xyzfile`` in guppy_sampling.py:942).
* The output-banner reader ``energy_profile.total_charge`` is a different
  mechanism and is NOT part of this owner.
"""
from __future__ import annotations

import ast
from pathlib import Path

import pytest

from delfin.analysis import results_overview as ro
from delfin.agent import run_evidence
from delfin.orca_knowledge import control_survey as cs
from delfin import orca_read
from delfin.reporting import delfin_collector as dc

#: Every spelling DELFIN or a hand-written input uses for the header.
SPELLINGS = {
    "* xyz 0 1": (0, 1),
    "*xyz 0 1": (0, 1),
    "* xyzfile 0 2 geom.xyz": (0, 2),
    "* XYZFile 1 2 g.xyz": (1, 2),
    "* xyz 0 1 # note": (0, 1),
    "* xyz -1 2": (-1, 2),
}
MISSING = "* xyz 0\nC 0 0 0\nO 0 0 1.2\n*\n"


def _inp(header: str) -> str:
    return f"! PBE0 def2-SVP\n{header}\nC 0 0 0\nO 0 0 1.2\n*\n"


# ---------------------------------------------------------------------------
# The owner
# ---------------------------------------------------------------------------

def test_the_old_private_name_is_the_same_function_object():
    assert orca_read._coord_header is orca_read.coord_header
    assert orca_read.coord_header.__module__ == "delfin.orca_read"


@pytest.mark.parametrize("header,expected", sorted(SPELLINGS.items()))
def test_coord_header_reads_every_spelling_up_from_one_file(tmp_path, header,
                                                            expected):
    p = tmp_path / "input.inp"
    p.write_text(_inp(header), encoding="utf-8")
    assert orca_read.coord_header(p) == expected


@pytest.mark.parametrize("header,expected", sorted(SPELLINGS.items()))
def test_coord_header_text_reads_every_spelling(header, expected):
    assert orca_read.coord_header_text(_inp(header)) == expected


def test_a_commented_or_quoted_header_is_not_the_header():
    """Only a line that STARTS with ``*`` is the geometry header.

    A comment ``# * xyz 0 1`` or prose that mentions the spelling carries
    no charge: the header below it does. Unanchored, the first match won.
    """
    text = ("! PBE0 def2-SVP\n# was: * xyz 0 1\n"
            "%base \"run * xyz 0 1\"\n* xyz 2 3\nC 0 0 0\n*\n")
    assert orca_read.coord_header_text(text) == (2, 3)
    assert orca_read.coord_header_text("# * xyz 0 1\n") is None


def test_coord_header_returns_none_without_a_two_number_header(tmp_path):
    p = tmp_path / "input.inp"
    p.write_text(MISSING, encoding="utf-8")
    assert orca_read.coord_header(p) is None
    assert orca_read.coord_header(tmp_path / "absent.inp") is None


def test_orca_read_quantity_charge_and_mult_use_the_same_header(tmp_path):
    d = tmp_path / "run"
    d.mkdir()
    (d / "job.inp").write_text(_inp("* xyzfile 0 2 geom.xyz"), encoding="utf-8")
    (d / "job.out").write_text(
        "Program Version 6.1.1\n" + "*" * 60 + "\n"
        "FINAL SINGLE POINT ENERGY  -76.0\n\n"
        + "*" * 60 + "\nORCA TERMINATED NORMALLY\n" + "*" * 60 + "\n",
        encoding="utf-8")
    assert orca_read.read(d, "job", orca_read.Quantity.CHARGE).value == 0
    assert orca_read.read(d, "job",
                          orca_read.Quantity.MULTIPLICITY).value == 2


# ---------------------------------------------------------------------------
# The four in-scope product readers
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("header,expected", sorted(SPELLINGS.items()))
def test_control_survey_system_reads_the_header(tmp_path, header, expected):
    (tmp_path / "CONTROL.txt").write_text("method=classic\n", encoding="utf-8")
    (tmp_path / "input.inp").write_text(_inp(header), encoding="utf-8")
    (tmp_path / "input.xyz").write_text("2\nt\nC 0 0 0\nO 0 0 1.2\n",
                                        encoding="utf-8")
    out = cs.system(str(tmp_path))
    assert (out["charge"], out["multiplicity"]) == expected
    assert out["charge_source"] == "orca_input"


def test_control_survey_system_still_says_none_without_a_header(tmp_path):
    (tmp_path / "input.inp").write_text(_inp(""), encoding="utf-8")
    out = cs.system(str(tmp_path))
    assert out["charge"] is None and out["multiplicity"] is None


def test_control_survey_falls_back_to_initial_inp(tmp_path):
    """The file pick order of the survey is kept: input.inp first, then
    initial.inp when only that one exists."""
    (tmp_path / "initial.inp").write_text(_inp("* xyz 1 2"), encoding="utf-8")
    out = cs.system(str(tmp_path))
    assert (out["charge"], out["multiplicity"]) == (1, 2)
    assert out["charge_source"] == "orca_input"


def test_control_survey_prefers_input_inp_over_initial_inp(tmp_path):
    (tmp_path / "input.inp").write_text(_inp("* xyz 2 1"), encoding="utf-8")
    (tmp_path / "initial.inp").write_text(_inp("* xyz 1 2"), encoding="utf-8")
    out = cs.system(str(tmp_path))
    assert (out["charge"], out["multiplicity"]) == (2, 1)


def test_control_survey_skips_an_oversized_input(tmp_path, monkeypatch):
    """The MAX_FILE_SIZE bound of the moved caller is kept."""
    monkeypatch.setattr(cs, "MAX_FILE_SIZE", 10)
    (tmp_path / "input.inp").write_text(_inp("* xyz 1 2"), encoding="utf-8")
    out = cs.system(str(tmp_path))
    assert out["charge"] is None and out["multiplicity"] is None


@pytest.mark.parametrize("header,expected", sorted(SPELLINGS.items()))
def test_run_evidence_collect_reads_the_header(tmp_path, header, expected):
    (tmp_path / "job.inp").write_text(_inp(header), encoding="utf-8")
    ev = run_evidence.collect(tmp_path)
    step = next(s for s in ev.steps if s["input"] == "job.inp")
    assert (step["charge"], step["multiplicity"]) == expected


def test_run_evidence_collect_still_says_none_without_a_header(tmp_path):
    (tmp_path / "job.inp").write_text(_inp(""), encoding="utf-8")
    ev = run_evidence.collect(tmp_path)
    step = next(s for s in ev.steps if s["input"] == "job.inp")
    assert step["charge"] is None and step["multiplicity"] is None


@pytest.mark.parametrize("header,expected", sorted(SPELLINGS.items()))
def test_collector_parse_charge_multiplicity_reads_the_header(tmp_path, header,
                                                              expected):
    p = tmp_path / "initial.inp"
    p.write_text(_inp(header), encoding="utf-8")
    assert dc.parse_charge_multiplicity(p) == {
        "charge": expected[0], "multiplicity": expected[1]}


def test_collector_parse_charge_multiplicity_is_none_without_a_header(tmp_path):
    p = tmp_path / "initial.inp"
    p.write_text(_inp(""), encoding="utf-8")
    assert dc.parse_charge_multiplicity(p) is None


@pytest.mark.parametrize("header,expected", sorted(SPELLINGS.items()))
def test_collector_parse_initial_inp_reads_the_header(tmp_path, header,
                                                      expected):
    (tmp_path / "initial.inp").write_text(_inp(header), encoding="utf-8")
    meta = dc.parse_initial_inp(tmp_path)
    assert (meta["charge"], meta["multiplicity"]) == expected


def test_collector_parse_initial_inp_keeps_the_0_1_default_without_a_header(
        tmp_path):
    (tmp_path / "initial.inp").write_text(_inp(""), encoding="utf-8")
    meta = dc.parse_initial_inp(tmp_path)
    assert (meta["charge"], meta["multiplicity"]) == (0, 1)


@pytest.mark.parametrize("header,expected", sorted(SPELLINGS.items()))
def test_results_overview_orca_inp_charge_reads_the_header(tmp_path, header,
                                                           expected):
    p = tmp_path / "ox_step_1.inp"
    p.write_text(_inp(header), encoding="utf-8")
    assert ro.orca_inp_charge(str(p)) == expected[0]


def test_results_overview_orca_inp_charge_is_none_without_a_header(tmp_path):
    p = tmp_path / "ox_step_1.inp"
    p.write_text(_inp(""), encoding="utf-8")
    assert ro.orca_inp_charge(str(p)) is None


def test_state_geometries_carries_the_stage_charge_from_a_xyzfile_header(
        tmp_path):
    (tmp_path / "ox_step_1.inp").write_text(
        _inp("* xyzfile 1 2 geom.xyz"), encoding="utf-8")
    (tmp_path / "ox_step_1.xyz").write_text("2\nt\nC 0 0 0\nO 0 0 1.2\n",
                                            encoding="utf-8")
    entry = next(e for e in ro.state_geometries(str(tmp_path))
                 if e["stage"] == "ox_step_1")
    assert entry["charge"] == 1


# ---------------------------------------------------------------------------
# The output-banner reader is NOT this mechanism
# ---------------------------------------------------------------------------

def test_the_output_banner_reader_is_a_different_mechanism():
    """``energy_profile.total_charge`` reads the ``Total Charge`` banner from
    an ORCA OUTPUT; it is not the input-header reader and must not delegate
    here."""
    from delfin.agent import energy_profile

    assert energy_profile.total_charge(
        "Total Charge           Charge          ....          -2\n"
    ) == -2
    assert energy_profile.total_charge("* xyz 0 1\n") is None


# ---------------------------------------------------------------------------
# Structural scan: the mechanism lives in one place
# ---------------------------------------------------------------------------

REPO = Path(__file__).resolve().parent.parent
DELFIN = REPO / "delfin"
OWNER = "delfin/orca_read.py"

#: Where a pair-shaped header regex may still live, each with its reason.
#: ONLY the owner and the sites the brief keeps separate / outside its list.
ALLOW = {
    OWNER: "the owner: coord_header_text / coord_header read the pair",
    "delfin/agent/critic_bench/bases.py":
        "fixture builder: _ECHO_CM WRITES/mutates the ORCA echo '| 1> * xyz' "
        "line of synthetic outputs (brief KEEP)",
    "delfin/agent/calc_policy.py":
        "SLURM sizing: _ORCA_GEOM_RE also captures the xyzfile NAME/token and "
        "other coord kinds (int/gzmtfile/pdbfile); out of the brief's site list",
    "delfin/api.py":
        "input VALIDATION: the match feeds ValidationIssue ('no_xyz_block') "
        "and a mult<1 check; out of the brief's site list",
    "delfin/ts_goat.py":
        "falls back to '%charge'/'%mult' tags when no header line matches -- "
        "a wider reader than this owner answers; out of the brief's site list",
    "delfin/imag.py":
        "_XYZFILE_RE needs the referenced FILE NAME (group 3) to collect "
        "xyzfile targets, not the pair",
    "delfin/tools/adapters/orca_th_opi.py":
        "line-matched header detector inside the OPI-equivalence adapter "
        "(match-per-line); out of the brief's site list",
    "delfin/orca_knowledge/experience.py":
        "_XYZ_HEAD is the run-experience ledger's per-job line scanner "
        "(counts elements, multi-job) -- a pre-existing copy outside this "
        "package's site list",
    "delfin/cli_imag.py":
        "string-based copy: line.startswith('* xyz') + parts[2]/parts[3] in "
        "the --imag mode; a pre-existing copy outside the site list",
}

_REGEX_CALLS = ("compile", "search", "match", "fullmatch", "findall",
                "finditer", "sub")


def _regex_strings(tree: ast.Module):
    """Every literal PATTERN passed to a re.* call (re or _re)."""
    out = []
    for node in ast.walk(tree):
        if not (isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute)
                and node.func.attr in _REGEX_CALLS
                and isinstance(node.func.value, ast.Name)
                and node.func.value.id in ("re", "_re") and node.args):
            continue
        first = node.args[0]
        if isinstance(first, ast.Constant) and isinstance(first.value, str):
            out.append(first.value)
    return out


def _groups_of(pattern: str):
    """Top-level (...) groups of a regex literal, by a linear scan."""
    out, depth, start, i = [], 0, None, 0
    while i < len(pattern):
        ch = pattern[i]
        if ch == "\\":
            i += 2
            continue
        if ch == "(":
            if depth == 0:
                start = i + 1
            depth += 1
        elif ch == ")":
            if depth > 0:
                depth -= 1
                if depth == 0 and start is not None:
                    out.append(pattern[start:i])
                    start = None
        i += 1
    return out


def _is_pair_mechanism(pattern: str) -> bool:
    """A regex that matches a coordinate header (\\* + xyz/xyzfile) AND
    captures a signed charge and a multiplicity from it."""
    if len(pattern) > 4000:
        return False
    if "\\*" not in pattern or "xyz" not in pattern.lower():
        return False
    groups = [g for g in _groups_of(pattern) if "\\d" in g]
    if len(groups) < 2:
        return False
    return any("-?" in g or "[-" in g for g in groups)


def _string_reader_functions(tree: ast.Module):
    """Functions that locate a line by ``startswith('* xyz...')`` and turn a
    ``parts[i]`` token of it into an int -- the string-based copy shape."""
    for fn in ast.walk(tree):
        if not isinstance(fn, (ast.FunctionDef, ast.AsyncFunctionDef)):
            continue
        is_start = False
        for n in ast.walk(fn):
            if (isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute)
                    and n.func.attr == "startswith" and n.args):
                a = n.args[0]
                if isinstance(a, ast.Constant) and isinstance(a.value, str):
                    v = a.value.strip()
                    if v.startswith("*") and "xyz" in v.lower():
                        is_start = True
        if not is_start:
            continue
        splits = set()
        for n in ast.walk(fn):
            if (isinstance(n, ast.Assign) and isinstance(n.value, ast.Call)
                    and isinstance(n.value.func, ast.Attribute)
                    and n.value.func.attr == "split"
                    and n.targets and isinstance(n.targets[0], ast.Name)):
                splits.add(n.targets[0].id)
        for n in ast.walk(fn):
            if (isinstance(n, ast.Call) and isinstance(n.func, ast.Name)
                    and n.func.id == "int" and n.args
                    and isinstance(n.args[0], ast.Subscript)
                    and isinstance(n.args[0].value, ast.Name)
                    and n.args[0].value.id in splits):
                yield fn.name
                break


def _module_tree(relpath: str):
    return ast.parse((REPO / relpath).read_text(encoding="utf-8"))


def _walk_py():
    for p in sorted(DELFIN.rglob("*.py")):
        if "__pycache__" in str(p):
            continue
        yield p.relative_to(REPO).as_posix(), p


def test_the_owner_actually_carries_the_mechanism():
    """The scan is meaningful only if the owner really holds the regex."""
    assert any(_is_pair_mechanism(p)
               for p in _regex_strings(_module_tree(OWNER))), OWNER


@pytest.mark.parametrize("relpath", sorted(ALLOW))
def test_every_allowed_file_still_needs_its_excuse(relpath):
    """Rotguard: an ALLOW entry is earned by a pair-shaped regex (or a
    string-based reader) still in that file."""
    tree = _module_tree(relpath)
    assert (any(_is_pair_mechanism(p) for p in _regex_strings(tree))
            or any(_string_reader_functions(tree))), relpath


def test_no_copy_of_the_input_header_reader_lives_outside_its_owner():
    offenders = []
    for relpath, path in _walk_py():
        if relpath == OWNER:
            continue
        try:
            src = path.read_text(encoding="utf-8", errors="replace")
        except OSError:
            continue
        try:
            tree = ast.parse(src)
        except SyntaxError:
            continue
        for pat in _regex_strings(tree):
            if _is_pair_mechanism(pat):
                offenders.append((relpath, "regex", pat))
        for name in _string_reader_functions(tree):
            offenders.append((relpath, "string", name))
    unexpected = [(f, k, d) for f, k, d in offenders
                  if f not in ALLOW]
    assert not unexpected, (
        "the input-header charge/mult mechanism was copied outside its "
        f"owner ({OWNER}); delegate to coord_header / coord_header_text "
        f"instead: {unexpected}")
