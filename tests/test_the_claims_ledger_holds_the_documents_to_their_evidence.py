"""The claims ledger holds README, manual and website to their evidence.

``docs/claims/claims.yaml`` is the one place a marked claim is written;
``scripts/claims.py --check`` is what CI runs. A check that passes on
everything would let a hand edit, a vanished test or a lost marker through
unseen, so every defect it names is driven here on a crafted tree that holds
exactly that defect (red) and on its clean twin (green). The real tree is
held green, and ``measure`` is held to explain its difference from the
marker-free text sentence by sentence.
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

from scripts import claims
from scripts.docs_measure import mdtext

ROOT = Path(__file__).resolve().parents[1]

_TEXT = "DELFIN ships 34 backends behind one interface for every engine."
_LEDGER = """\
- id: calc.backends
  status: built
  used_in: [README.md]
  text: |-
    {text}
  evidence:
    - file: "delfin/calc.py"
      match: "BACKENDS = 34"
    - test: "tests/test_calc.py::test_count"
"""


def _tree(tmp_path: Path, *, readme: str | None = None, ledger: str | None = None,
          files: dict[str, str] | None = None) -> Path:
    content = {
        "README.md": readme if readme is not None else (
            "# T\n\nIntro.\n\n| a | <!-- claim:calc.backends -->" + _TEXT
            + "<!-- /claim --> |\n\nThe agent automatically repairs every failed job.\n"),
        "docs/claims/claims.yaml": ledger if ledger is not None else _LEDGER.format(text=_TEXT),
        "delfin/calc.py": "BACKENDS = 34\n",
        "tests/test_calc.py": "def test_count():\n    assert True\n",
    }
    content.update(files or {})
    for rel, text in content.items():
        p = tmp_path / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(text, encoding="utf-8")
    return tmp_path


def _check(root: Path) -> list[str]:
    return claims.check(root)


def test_the_clean_twin_is_green(tmp_path):
    assert _check(_tree(tmp_path)) == []
    assert claims.main(["--check", "--root", str(tmp_path)]) == 0


# ----------------------------------------------------- red inputs, each alone

def test_a_missing_evidence_file_is_named(tmp_path):
    root = _tree(tmp_path)
    (root / "delfin" / "calc.py").unlink()
    assert any("delfin/calc.py" in p and "not found" in p for p in _check(root))
    assert claims.main(["--check", "--root", str(root)]) == 1


def test_evidence_text_that_left_the_file_is_named(tmp_path):
    root = _tree(tmp_path, files={"delfin/calc.py": "BACKENDS = 35\n"})
    assert any("does not contain 'BACKENDS = 34'" in p for p in _check(root))


@pytest.mark.parametrize("ref, word", [
    ("tests/test_calc.py::test_count", ""),
    ("tests/test_calc.py::TestGroup::test_inner", ""),
    ("tests/test_calc.py::test_gone", "defines no such test"),
    ("tests/test_calc.py::TestGroup", "defines no such test"),
    ("tests/test_calc.py::TestGroup::test_gone", "defines no such test"),
    ("tests/test_gone.py::test_count", "test file not found"),
    ("delfin/calc.py::test_count", "test file not found"),
])
def test_a_test_that_does_not_exist_is_named(tmp_path, ref, word):
    root = _tree(tmp_path, ledger=_LEDGER.format(text=_TEXT).replace(
        "tests/test_calc.py::test_count", ref), files={"tests/test_calc.py": (
            "def test_count():\n    pass\n\n\nclass TestGroup:\n"
            "    def test_inner(self):\n        pass\n")})
    problems = _check(root)
    assert (problems == []) if not word else any(word in p for p in problems), problems


def test_evidence_outside_the_repository_is_refused(tmp_path):
    root = _tree(tmp_path / "repo", ledger=_LEDGER.format(text=_TEXT).replace(
        '"delfin/calc.py"', '"../outside.py"'))
    (tmp_path / "outside.py").write_text("BACKENDS = 34\n")
    assert any("../outside.py" in p and "not found in the repository" in p
               for p in _check(root))


def test_a_region_edited_by_hand_is_named_and_render_restores_it(tmp_path):
    clean = _tree(tmp_path / "a")
    edited = _tree(tmp_path / "b")
    readme = edited / "README.md"
    readme.write_text(readme.read_text().replace("34 backends", "40 backends"))
    assert _check(clean) == []
    assert any("calc.backends differs from the ledger" in p for p in _check(edited))
    assert claims.render(edited) == ["README.md"]
    assert readme.read_bytes() == (clean / "README.md").read_bytes()
    assert claims.render(edited) == []


def test_a_claim_with_no_marker_is_named(tmp_path):
    root = _tree(tmp_path, readme="# T\n\n" + _TEXT + "\n")
    assert _check(root) == ["claim calc.backends: no <!-- claim:calc.backends --> "
                            "region in README.md"]


def test_a_marker_the_ledger_does_not_know_is_named(tmp_path):
    root = _tree(tmp_path, readme=(
        "<!-- claim:calc.backends -->" + _TEXT + "<!-- /claim -->\n"
        "<!-- claim:made.up -->The agent never fails.<!-- /claim -->\n"))
    assert _check(root) == ["README.md:2: claim:made.up is not in docs/claims/claims.yaml"]


@pytest.mark.parametrize("readme, word", [
    ("<!-- claim:calc.backends -->" + _TEXT + "\n", "never closed"),
    ("<!-- claim:calc.backends -->" + _TEXT + "<!-- /claim --><!-- /claim -->\n", "closes nothing"),
    ("<!-- claim:calc.backends --><!-- claim:calc.backends -->" + _TEXT
     + "<!-- /claim -->\n", "opens inside"),
])
def test_a_broken_marker_is_named(tmp_path, readme, word):
    assert any(word in p for p in _check(_tree(tmp_path, readme=readme)))


def test_a_region_in_a_file_the_claim_does_not_list_is_named(tmp_path):
    root = _tree(tmp_path, files={"docs/USER_MANUAL.md": (
        "<!-- claim:calc.backends -->" + _TEXT + "<!-- /claim -->\n")})
    assert _check(root) == ["docs/USER_MANUAL.md:1: claim:calc.backends does not "
                            "list docs/USER_MANUAL.md in used_in"]


@pytest.mark.parametrize("old, new, word", [
    ("  evidence:\n    - file: \"delfin/calc.py\"\n      match: \"BACKENDS = 34\"\n"
     "    - test: \"tests/test_calc.py::test_count\"\n", "  evidence: []\n", "no evidence"),
    ("status: built", "status: proven", "is not one of"),
    ("status: built", "status: measured", "names the artifact"),
    ("status: built", "status: planned", "worded as a goal"),
    ('file: "delfin/calc.py"', 'file: "../outside.py"', "not found in the repository"),
    ('    - test: "tests/test_calc.py::test_count"\n', '    - test: "tests/test_calc.py"\n',
     "defines no such test"),
    ('      match: "BACKENDS = 34"\n', "", "names the text it points at"),
    ("used_in: [README.md]", "used_in: [NOTES.md]", "used_in must list"),
])
def test_a_ledger_defect_is_named(tmp_path, old, new, word):
    text = _LEDGER.format(text=_TEXT)
    assert old in text
    root = _tree(tmp_path, ledger=text.replace(old, new))
    assert any(word in p for p in _check(root)), _check(root)


def test_a_measured_claim_with_its_artifact_and_a_goal_worded_plan_are_green(tmp_path):
    goal = "A pre-screening specialist is being built on top of the result critic."
    ledger = (_LEDGER.format(text=_TEXT).replace("status: built", "status: measured")
              + '    - artifact: "test-evidence/calc.json"\n'
              + _LEDGER.format(text=goal).replace("calc.backends", "calc.plan")
              .replace("status: built", "status: planned"))
    root = _tree(tmp_path, ledger=ledger, files={
        "test-evidence/calc.json": '{"backends": 34}\n',
        "README.md": ("<!-- claim:calc.backends -->" + _TEXT + "<!-- /claim -->\n\n"
                      "<!-- claim:calc.plan -->" + goal + "<!-- /claim -->\n")})
    assert _check(root) == []
    (root / "test-evidence" / "calc.json").write_text("  \n")
    assert any("artifact is empty" in p for p in _check(root))


# ----------------------------------------------------- count evidence

_COUNTED = """\
REGISTRY = {
    "a": 1,
    "b": 2,
    "c": 3,
}
"""


def _counted(tmp_path: Path, text: str, evidence: str, files=None) -> Path:
    ledger = (_LEDGER.format(text=text).split("  evidence:\n")[0]
              + "  evidence:\n" + evidence)
    content = {"delfin/reg.py": _COUNTED, "delfin/skills/x.md": "x",
               "delfin/skills/y.md": "y", "README.md": (
                   "<!-- claim:calc.backends -->" + text + "<!-- /claim -->\n")}
    content.update(files or {})
    return _tree(tmp_path, ledger=ledger, files=content)


_LITERAL = ('    - count: {file: "delfin/reg.py", literal: "REGISTRY"}\n'
            '      value: 3\n')
_GLOB = '    - count: {glob: "delfin/skills/*.md"}\n      value: 2\n'


@pytest.mark.parametrize("text, evidence", [
    ("Three backends are registered.", _LITERAL),
    ("DELFIN registers 3 backends.", _LITERAL),
    ("Two skills ship with DELFIN.", _GLOB),
])
def test_a_count_the_code_agrees_with_is_green(tmp_path, text, evidence):
    assert _check(_counted(tmp_path, text, evidence)) == []


def test_a_count_the_code_has_outgrown_is_named(tmp_path):
    """The defect the kind exists for: the text was true, the code moved on."""
    root = _counted(tmp_path, "Two skills ship with DELFIN.", _GLOB,
                    files={"delfin/skills/z.md": "z"})
    assert _check(root) == ["claim calc.backends: evidence count delfin/skills/*.md: "
                            "the code counts 3, the text states 2"]


@pytest.mark.parametrize("text, evidence, word", [
    ("Fourteen backends are registered.", _LITERAL, "does not state 3"),
    ("Backends 13 and 34 are registered.", _LITERAL, "does not state 3"),
    ("Three backends are registered.", _LITERAL.replace("value: 3", "value: 4"),
     "the code counts 3, the text states 4"),
    ("Three backends are registered.", _LITERAL.replace("value: 3", 'value: "3"'),
     "names the number the text states"),
    ("Three backends are registered.", _LITERAL.replace("REGISTRY", "GONE"),
     "binds no literal 'GONE'"),
    ("Three backends are registered.", _LITERAL.replace("delfin/reg.py", "../reg.py"),
     "not found"),
    ("Two skills ship.", _GLOB.replace("delfin/skills/*.md", "../*.md"),
     "inside the repository"),
    ("Two skills ship.", '    - count: {match: "x"}\n      value: 2\n',
     "names glob, or file + literal"),
])
def test_a_count_defect_is_named(tmp_path, text, evidence, word):
    problems = _check(_counted(tmp_path, text, evidence))
    assert any(word in p for p in problems), problems


# ----------------------------------------------------- measure (R3 / W1)

def test_a_region_hides_its_sentence_from_the_scan_and_nothing_else(tmp_path):
    """The table row keeps its other cell; only the claimed cell leaves."""
    text = "| one cell with some words | <!-- claim:x -->the claimed cell<!-- /claim --> |\n"
    assert [t for _, t in mdtext.sentences(text)] == ["one cell with some words"]
    assert len(mdtext.unclaimed(text).splitlines()) == 1


def test_measure_counts_a_failing_claim_as_unevidenced(tmp_path):
    root = _tree(tmp_path)
    ok = claims.measure(root)
    assert (ok["R3"], ok["R3_without_ledger"]) == (1, 2)
    assert ok["R3_in_ledger"] == ["README.md:5: " + _TEXT] and ok["R3_new"] == []
    (root / "delfin" / "calc.py").unlink()
    bad = claims.measure(root)
    assert (bad["R3"], bad["claims_failing_check"]) == (2, ["calc.backends"])


def test_the_website_regions_are_read_like_the_readme(tmp_path):
    page = ("<html><body><p><!-- claim:calc.backends -->" + _TEXT
            + "<!-- /claim --> The agent automatically repairs every failed job.</p>"
            "</body></html>\n")
    ledger = _LEDGER.format(text=_TEXT).replace("[README.md]", "[website/index.html]")
    root = _tree(tmp_path, readme="# T\n", ledger=ledger,
                 files={"website/index.html": page})
    assert _check(root) == []
    m = claims.measure(root)
    assert (m["W1"], m["W1_without_ledger"]) == (1, 2)


# ----------------------------------------------------- the real tree

def test_the_ledger_and_the_documents_agree_on_this_tree(tmp_path):
    """What CI runs, through the script's own entry point."""
    from conftest import child_env
    proc = subprocess.run([sys.executable, str(ROOT / "scripts" / "claims.py"), "--check"],
                          cwd=str(ROOT), capture_output=True, text=True, timeout=120,
                          env=child_env(tmp_path))
    assert proc.returncode == 0, (proc.stdout + proc.stderr)[-2000:]


def test_measure_explains_every_difference_on_this_tree():
    m = claims.measure(ROOT)
    assert m["claims_failing_check"] == []
    for metric in ("R3", "W1"):
        assert m[f"{metric}_new"] == []
        assert m[metric] + len(m[f"{metric}_in_ledger"]) == m[f"{metric}_without_ledger"]
