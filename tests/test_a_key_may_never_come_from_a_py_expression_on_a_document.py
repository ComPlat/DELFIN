"""Answer keys: a ``py`` key may not read its value out of a document.

keys.py's rule ("a key may never come from the text under test") is
enforced for ``{"grep": ...}`` keys only: a ``{"py": ...}`` expression
calling the ``grep1``/``text`` helper on README is evaluated and only its
VALUE is compared to ``accept`` — so the text under test can grade itself.
Driven through the product's public path: the ``keys`` CLI verb
(``python -m scripts.docs_measure keys BANK.json``, exit 1 on a problem).
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

_RED = {"metric": "M2", "items": [
    {"id": "A1", "split": "dev", "accept": ["SEVEN"],
     "key_from": {"py": r"grep1('README.md', r'default is (\w+)')"}},
    {"id": "A3", "split": "dev", "accept": ["\\d+"],
     "key_from": {"py": r"text('docs/NOTES.md').count('flag')"}},
    {"id": "A4", "split": "dev", "accept": ["\\d+"],
     "key_from": {"py": r"text('CHANGELOG.md').count('flag')"}}]}
_GREEN = {"metric": "M2", "items": [{
    "id": "A2", "split": "dev", "accept": ["7"],
    "key_from": {"py": r"grep1('delfin/x.py', r'VAL = (\d+)')"}}]}


def _run(tmp_path: Path, bank: dict) -> subprocess.CompletedProcess:
    (tmp_path / "README.md").write_text("The timeout default is SEVEN here.\n",
                                        encoding="utf-8")
    d = tmp_path / "delfin"
    d.mkdir()
    (d / "x.py").write_text("VAL = 7\n", encoding="utf-8")
    (tmp_path / "bank.json").write_text(json.dumps(bank), encoding="utf-8")
    env = {**os.environ, "PYTHONPATH": str(ROOT)}
    return subprocess.run([sys.executable, "-m", "scripts.docs_measure", "keys", "bank.json"],
                          capture_output=True, text=True, cwd=tmp_path, env=env, timeout=300)


def test_a_py_key_reading_the_readme_is_refused(tmp_path):
    res = _run(tmp_path, _RED)
    assert res.returncode != 0, res.stdout + res.stderr
    assert "key read from a document (README.md)" in res.stdout
    # The .md suffix rule too: a doc under docs/ is refused by its ending,
    # and a root-level .md that matches no prefix is refused as well.
    assert "key read from a document (docs/NOTES.md)" in res.stdout
    assert "key read from a document (CHANGELOG.md)" in res.stdout


def test_a_py_key_reading_code_is_still_accepted(tmp_path):
    # Green control: the guard must not break the legitimate py-key path.
    # (The shipped dev banks are held by the existing pin
    # test_the_dev_banks_in_the_tree_hold_against_the_code, which runs
    # verify against the real tree root.)
    res = _run(tmp_path, _GREEN)
    assert res.returncode == 0, res.stdout + res.stderr
    assert "all keys derive" in res.stdout
