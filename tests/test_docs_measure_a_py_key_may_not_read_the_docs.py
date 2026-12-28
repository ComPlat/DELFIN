"""R2/M2/M3: an answer key may never come from the document under test.

``keys.verify`` refused a ``grep`` key into README/docs/website/ or any
``.md`` file, but a ``py`` key whose expression reads the same file passed:
``grep1('README.md', r'default is (\\w+)')`` was evaluated against the tree
under test and accepted, so a wrong README could define its own answer.

The refusal is enforced twice: a static scan of the expression (named
problem, same message as the grep branch) and a runtime audit hook inside
the child evaluator that refuses ANY open() of a document path — so a
runtime-built path or a subprocess spelling is refused too, never accepted.

Driven through the command-line verb ``python -m scripts.docs_measure keys``.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _tree(tmp_path: Path) -> Path:
    (tmp_path / "README.md").write_text("# R\n\ndefault is SEVEN\n", encoding="utf-8")
    (tmp_path / "CONTRIBUTING.md").write_text("# C\n\ndefault is SEVEN\n", encoding="utf-8")
    (tmp_path / "docs").mkdir()
    (tmp_path / "docs" / "USER_MANUAL.md").write_text(
        "# Manual\n\ndefault is SEVEN\n", encoding="utf-8")
    (tmp_path / "website").mkdir()
    (tmp_path / "website" / "index.html").write_text("<p>SEVEN</p>", encoding="utf-8")
    (tmp_path / "delfin").mkdir()
    (tmp_path / "delfin" / "__init__.py").write_text("", encoding="utf-8")
    (tmp_path / "delfin" / "cli.py").write_text(
        "PORT = 8080\n", encoding="utf-8")
    return tmp_path


def _keys_verb(root: Path, items: list[dict]) -> tuple[int, str]:
    bank = root / "bank.json"
    bank.write_text(json.dumps({"metric": "M2", "items": items}), encoding="utf-8")
    env = dict(os.environ, PYTHONPATH=str(ROOT))
    res = subprocess.run(
        [sys.executable, "-m", "scripts.docs_measure", "keys", str(bank)],
        cwd=root, env=env, capture_output=True, text=True, timeout=180)
    return res.returncode, res.stdout + res.stderr


def test_a_py_key_that_reads_a_document_is_refused(tmp_path):
    root = _tree(tmp_path)
    rc, out = _keys_verb(root, [{
        "id": "A1", "split": "dev", "accept": ["SEVEN"],
        "key_from": {"py": "grep1('README.md', r'default is (\\w+)')"}}])
    assert rc == 1, out
    assert "A1: key read from a document (README.md)" in out, out


def test_every_spelling_of_a_doc_read_is_refused(tmp_path):
    root = _tree(tmp_path)
    exprs = {
        "read-text": "text('docs/USER_MANUAL.md')",
        "builtin-open": "open('website/index.html').read()",
        "manual-path": "grep1('docs/USER_MANUAL.md', r'(SEVEN)')",
    }
    for iid, expr in exprs.items():
        rc, out = _keys_verb(root, [{
            "id": iid, "split": "dev", "accept": ["SEVEN"],
            "key_from": {"py": expr}}])
        assert rc == 1, (iid, out)
        assert f"{iid}: key read from a document" in out, (iid, out)


def test_a_runtime_built_path_is_refused_by_the_evaluator(tmp_path):
    # No literal path in the expression: only the runtime audit hook sees it.
    # Both a docs/ file and README.md are built at run time, so the hook's
    # prefix test and its .md test each have to fire on their own.
    root = _tree(tmp_path)
    cases = [
        ("built-docs",
         "grep1(''.join(chr(c) for c in "
         "[100,111,99,115,47,85,83,69,82,95,77,65,78,85,65,76,46,109,100]), "
         "r'default is (\\w+)')", "docs/USER_MANUAL.md"),
        ("built-readme",
         "grep1(''.join(chr(c) for c in "
         "[82,69,65,68,77,69,46,109,100]), r'default is (\\w+)')", "README.md"),
        ("built-md",
         "grep1(''.join(chr(c) for c in "
         "[67,79,78,84,82,73,66,85,84,73,78,71,46,109,100]), "
         "r'default is (\\w+)')", "CONTRIBUTING.md"),
        ("shell-system",
         "__import__('os').system('cat ' + sys.argv[1] + '/README.md') or 'SEVEN'",
         "README.md"),
        ("shell-popen",
         "__import__('os').popen('cat ' + sys.argv[1] + '/README.md').read()",
         "README.md"),
    ]
    for iid, expr, rel in cases:
        rc, out = _keys_verb(root, [{
            "id": iid, "split": "dev", "accept": ["SEVEN"],
            "key_from": {"py": expr}}])
        assert rc == 1, (iid, out)
        assert f"key read from a document ({rel})" in out, (iid, out)


def test_a_py_key_that_reads_code_still_holds(tmp_path):
    # Clean twin: the same read against code (not a document) is accepted.
    root = _tree(tmp_path)
    rc, out = _keys_verb(root, [{
        "id": "code", "split": "dev", "accept": ["8080"],
        "key_from": {"py": "grep1('delfin/cli.py', r'PORT = (\\d+)')"}}])
    assert rc == 0, out
    assert "all keys derive from the code and hold" in out, out
