"""The documentation harness counts what it says it counts.

``scripts/docs_measure`` turns README, manual and website into numbers that
later documentation changes must improve (broken links, unevidenced claims,
duplicated statements, product coverage, answer keys). A counter that
silently counts nothing would let every later change "pass". So each check
is driven here on a small crafted input that holds exactly the defect it
must find (red input), and on a clean twin (green input); the link check is
also held at zero on the real tree.
"""
from __future__ import annotations

import json
import subprocess
from pathlib import Path

import pytest

from scripts.docs_measure import (claim_scan, coverage, dupes, keys, links, mdtext,
                                  product, quiz, r1, webtext)

ROOT = Path(__file__).resolve().parents[1]


def _tree(tmp_path: Path, files: dict[str, str]) -> Path:
    for rel, text in files.items():
        p = tmp_path / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(text, encoding="utf-8")
    (tmp_path / "docs").mkdir(exist_ok=True)
    (tmp_path / "website").mkdir(exist_ok=True)
    (tmp_path / "delfin").mkdir(exist_ok=True)
    return tmp_path


# --------------------------------------------------------------- Markdown

def test_a_heading_inside_a_fence_is_not_a_heading():
    text = "# Top\n\n```bash\n# a shell comment\n```\n\n## 🚀 Installation\n\n## Top\n"
    hs = mdtext.headings(text)
    assert [h.title for h in hs] == ["Top", "🚀 Installation", "Top"]
    assert [h.anchor for h in hs] == ["top", "-installation", "top-1"]


def test_a_claim_block_is_not_prose():
    text = "Before.\n<!-- claim:x.y -->\nInside 34 backends.\n<!-- /claim -->\nAfter.\n"
    assert [t for _, t in mdtext.prose(text)] == ["Before.", "After."]


# --------------------------------------------------------------- R5 links

def test_every_kind_of_broken_link_is_named(tmp_path):
    root = _tree(tmp_path, {
        "README.md": (
            "# Title\n\n## Usage\n\n"
            "[ok](docs/A.md#part) [ok2](#usage) [gone](docs/NOPE.md) "
            "[bad anchor](docs/A.md#nope) [self](#missing) "
            "[repo](https://github.com/ComPlat/DELFIN#absent) "
            "`[in code](docs/NOPE2.md)` [ext](https://example.org/x)\n"),
        "docs/A.md": "# A\n\n## Part\n",
    })
    bad = links.check_file(root, "README.md")
    joined = "\n".join(bad)
    assert len(bad) == 4, bad
    for target in ("docs/NOPE.md", "docs/A.md#nope", "#missing", "DELFIN#absent"):
        assert target in joined
    assert "NOPE2" not in joined
    assert links.pypi_dead(root) == ["README.md:5: docs/A.md#part", "README.md:5: docs/NOPE.md",
                                     "README.md:5: docs/A.md#nope"]


def test_a_clean_document_has_no_broken_link(tmp_path):
    root = _tree(tmp_path, {"README.md": "# T\n\n## Usage\n\n[a](#usage) [b](docs/A.md#a)\n",
                            "docs/A.md": "# A\n"})
    assert links.check_file(root, "README.md") == []


def test_no_link_or_anchor_in_the_docs_is_broken_today():
    """R5's mechanical half on the real tree: every repository-relative link
    and anchor of README, docs/ and the package READMEs resolves, and every
    website link into a README heading does."""
    res = links.measure(ROOT)
    assert res["broken_rows"] == []
    assert res["website_readme_anchor_rows"] == []


# --------------------------------------------------------------- R3 / W1 claims

@pytest.mark.parametrize("sentence, kind", [
    ("DELFIN offers 34 computational backends behind one interface.", "number"),
    ("Fourteen skills ship with DELFIN out of the box.", "number"),
    ("About 60 % of the added lines came from waves.", "number"),
    ("The agent automatically repairs every failed job.", "capability"),
    ("Run `delfin doctor` to see what is missing.", ""),
    ("Open the dashboard and paste a SMILES.", ""),
])
def test_a_claim_is_told_from_an_instruction(sentence, kind):
    assert claim_scan.classify(sentence).split(":")[0] == kind


def test_a_claim_in_a_ledger_block_or_marked_descriptive_does_not_count(tmp_path):
    root = _tree(tmp_path, {"README.md": (
        "# T\n\nDELFIN ships 34 backends for every engine.\n\n"
        "<!-- claim:counts.backends -->\nDELFIN ships 35 backends for every engine.\n<!-- /claim -->\n\n"
        "The agent automatically repairs every failed job.\n")})
    rows = claim_scan.scan_markdown(root, "README.md")
    assert [r["text"] for r in rows] == ["DELFIN ships 34 backends for every engine.",
                                         "The agent automatically repairs every failed job."]
    marked = {rows[1]["id"]: "describes, measured elsewhere"}
    assert len(claim_scan.scan_markdown(root, "README.md", marked)) == 1


def test_a_claim_hidden_in_alt_text_is_read(tmp_path):
    root = _tree(tmp_path, {
        "website/index.html": ('<html><body><img alt="The agent automatically solves every task.">'
                               '<svg><text>Runs 90 programs in total here.</text></svg>'
                               '<script>var x = "DELFIN ships 12 tools always";</script></body></html>'),
    })
    texts = [t for _, _, t in webtext.site_texts(root)]
    assert "The agent automatically solves every task." in texts
    assert any("90 programs" in t for t in texts)
    assert not any("12 tools" in t for t in texts)
    assert len(claim_scan.scan_site(root)) == 2


# --------------------------------------------------------------- M4 duplicates

_DUP = "The dashboard runs every workflow of the package from one browser window on a login node."


def test_a_sentence_repeated_in_two_documents_is_one_pair(tmp_path):
    root = _tree(tmp_path, {"README.md": f"# R\n\n{_DUP}\n", "docs/M.md": f"# M\n\n{_DUP}\n"})
    assert dupes.measure(root)["M4"] == 1


def test_short_sentences_and_one_document_are_not_pairs(tmp_path):
    root = _tree(tmp_path, {
        "README.md": f"# R\n\n{_DUP}\n\n{_DUP}\n\nRun the doctor now please.\n",
        "docs/M.md": "# M\n\nRun the doctor now please.\n",
        "website/index.html": f"<p>{_DUP}</p>",
        "website/content.js": "var c = {a: 'nothing that repeats the readme here at all'};",
    })
    rows = dupes.measure(root)["M4_rows"]
    assert len(rows) == 2 and all("README.md" in r and "website" in r for r in rows)


# --------------------------------------------------------------- M1 / R4 coverage

def test_a_name_counts_only_in_the_chapter_that_owns_it(tmp_path):
    root = _tree(tmp_path, {"docs/USER_MANUAL.md": (
        "# Manual\n\n## 5. CONTROL.txt Reference\n\n`IMAG_max_rounds=2` caps the rounds.\n\n"
        "## 6. CLI Reference\n\nUse `functional` here, `delfin doctor --json`.\n")})
    names = {"control": ["IMAG_max_rounds", "functional"], "cli": ["delfin doctor", "delfin doctor --json",
                                                                   "delfin stop"]}
    res = coverage.m1(root, names)
    assert res["control"]["missing"] == ["functional"]
    assert res["cli"]["missing"] == ["delfin stop"]
    assert res["cli"]["percent"] == pytest.approx(66.7)


def _git(repo: Path, *args: str) -> str:
    return subprocess.run(["git", "-C", str(repo), *args], check=True, capture_output=True,
                          text=True, env={"GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@t",
                                          "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@t",
                                          "HOME": str(repo), "PATH": "/usr/bin:/bin"}).stdout.strip()


def test_a_token_dropped_in_a_move_is_reported_lost(tmp_path):
    repo = _tree(tmp_path, {"README.md": "# R\n\nSet `DELFIN_FOO=1` and pass `--keep-going`.\n",
                            "docs/USER_MANUAL.md": "# M\n"})
    _git(repo, "init", "-q")
    _git(repo, "add", "README.md", "docs/USER_MANUAL.md")
    _git(repo, "commit", "-qm", "old")
    (repo / "README.md").write_text("# R\n\nSee the [manual](docs/USER_MANUAL.md).\n")
    (repo / "docs/USER_MANUAL.md").write_text("# M\n\nSet `DELFIN_FOO=1`.\n")
    _git(repo, "commit", "-qam", "new")
    res = coverage.r4(repo, "HEAD~1", "HEAD")
    assert res["lost"] == ["--keep-going"]
    assert coverage.r4(repo, "HEAD~1", "HEAD~1")["percent"] == 100.0


def test_the_product_names_come_from_the_code():
    assert "IMAG_max_rounds" in product.control_keys(ROOT)
    assert {"Settings", "Swarm"} <= set(product.tab_titles(ROOT))
    assert "doctor" in product._delfin_subcommands(ROOT)


def test_an_environment_read_is_found_in_every_spelling(tmp_path):
    root = _tree(tmp_path, {"delfin/m.py": (
        "import os\nfrom os import getenv\n"
        "a = os.environ.get('DELFIN_A')\nb = os.getenv('DELFIN_B')\nc = os.environ['DELFIN_C']\n"
        "d = getenv('DELFIN_D')\ne = 'DELFIN_E'\nf = os.environ.get('OTHER')\n")})
    assert product.env_vars(root) == ["DELFIN_A", "DELFIN_B", "DELFIN_C", "DELFIN_D"]


# --------------------------------------------------------------- answer keys

def _bank(items):
    return {"metric": "R2", "items": items}


def test_a_key_the_code_contradicts_is_refused():
    bank = _bank([
        {"id": "ok", "accept": [r"\b2\b"], "key_from": {"py": "ctl('IMAG_max_rounds')"}},
        {"id": "wrong", "accept": [r"\b3\b"], "key_from": {"py": "ctl('IMAG_max_rounds')"}},
        {"id": "from-doc", "accept": ["x"], "key_from": {"grep": "README.md", "pattern": "x"}},
        {"id": "none", "accept": ["x"]},
        {"id": "grep-wrong", "accept": ["9999"],
         "key_from": {"grep": "delfin/cli_voila.py", "pattern": r'"--port",\s*type=int,\s*default=(\d+)'}},
    ])
    problems = keys.verify(ROOT, bank)
    flagged = sorted(p.split(":", 1)[0] for p in problems)
    assert flagged == ["from-doc", "grep-wrong", "none", "wrong"], problems


def test_the_dev_banks_in_the_tree_hold_against_the_code():
    for path in sorted((ROOT / "scripts" / "docs_measure" / "dev_banks").glob("*.dev.json")):
        bank = json.loads(path.read_text(encoding="utf-8"))
        assert all(it["split"] == "dev" for it in bank["items"]), path.name
        if bank["reader"] != "container" and bank["metric"] != "W2":
            assert keys.verify(ROOT, bank) == [], path.name


# --------------------------------------------------------------- quiz judge

def test_the_judge_reads_answers_and_refuses_an_unstated_one():
    item = {"accept": [r"(?s)(?=.*\bIMAG_max_rounds\b)(?=.*(?<![\w.])2(?!\w))"], "reject": []}
    assert quiz.judge(item, "`IMAG_max_rounds`, default 2")
    assert not quiz.judge(item, "`IMAG_max_rounds`, default 3")
    assert not quiz.judge(item, "NOT STATED — IMAG_max_rounds is 2 elsewhere")
    fact = {"variants": {"terminal_only": "terminal only", "both": "dashboard"}}
    assert quiz.variant(fact, "Terminal only.") == "terminal_only"
    assert quiz.variant(fact, "NOT STATED - the dashboard is not described") == ""
    assert quiz.variant(fact, "In the window") == "?"
    got = quiz.parse_answers("A1: alpha | SOURCE: README.md\nA3: gamma\nmore", 3)
    assert got == [("alpha", "README.md"), ("", ""), ("gamma more", "")]
    # A reader that numbers or bolds its lines has still answered (measured:
    # one batch of six answers was scored empty on "1. A1: ...").
    numbered = quiz.parse_answers("1. A1: x | SOURCE: README.md\n- **A2:** y\n**A3**: z", 3)
    assert [a for a, _ in numbered] == ["x", "y", "z"]


# --------------------------------------------------------------- R1 acceptance

def test_the_r1_check_reads_the_formula_on_disk(tmp_path):
    (tmp_path / "w.xyz").write_text("3\nwater\nO 0 0 0\nH 0 0 1\nH 0 1 0\n")
    assert r1.check(tmp_path, {"kind": "xyz", "glob": "*.xyz", "formula": "H2O"})[0]
    assert not r1.check(tmp_path, {"kind": "xyz", "glob": "*.xyz", "formula": "H2O2"})[0]
    assert not r1.check(tmp_path, {"kind": "file", "glob": "missing.json"})[0]
