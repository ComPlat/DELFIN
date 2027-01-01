"""M1: an entry point that fails to import must not shrink the denominator.

product._WALK swallows every non-parser error (ImportError, its own SIGALRM
TimeoutError, any crash) as ``prog: []``, so the program's flags vanish
from the M1 family and coverage.m1 reports a higher percent over a smaller
total with no signal anywhere — the opposite of enumerating "every
[project.scripts] program, its subcommands and long flags". Driven through
product.cli_names, the function families()/coverage.m1 (the deterministic
verb) call.
"""
from __future__ import annotations

from pathlib import Path

import pytest

from scripts.docs_measure import product

_OK = {
    "pyproject.toml": ('[project]\nname = "t"\n[project.scripts]\n'
                       '"good-prog" = "good_pkg:main"\n'
                       '"delfin" = "delfin.cli:main"\n'),
    "good_pkg.py": ("import argparse\n"
                    "def main(argv=None):\n"
                    "    p = argparse.ArgumentParser(prog='good-prog')\n"
                    "    p.add_argument('--good-flag', action='store_true')\n"
                    "    p.parse_known_args()\n"),
    "delfin/__init__.py": "",
    "delfin/cli.py": ("import argparse\n"
                      "def main(argv=None):\n"
                      "    arg_list = argv or []\n"
                      "    if arg_list and arg_list[0] == 'doctor':\n"
                      "        s = argparse.ArgumentParser(prog='delfin doctor')\n"
                      "        s.add_argument('--json')\n"
                      "        s.parse_known_args()\n"
                      "    p = argparse.ArgumentParser(prog='delfin')\n"
                      "    p.add_argument('--pal')\n"
                      "    p.parse_known_args()\n"),
}
_BROKEN = dict(_OK, **{
    "pyproject.toml": ('[project]\nname = "t"\n[project.scripts]\n'
                       '"broken-prog" = "nonexistent_module_xyz:main"\n'
                       '"good-prog" = "good_pkg:main"\n'
                       '"delfin" = "delfin.cli:main"\n')})


def _root(tmp_path: Path, files: dict[str, str]) -> Path:
    for rel, text in files.items():
        p = tmp_path / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(text, encoding="utf-8")
    return tmp_path


def test_a_clean_root_still_enumerates_every_flag(tmp_path):
    # Green control, before and after the fix.
    names = product.cli_names(_root(tmp_path / "ok", _OK))
    assert names["good-prog"] == ["--good-flag"]
    assert names["delfin"] == ["--pal"]
    assert names["delfin doctor"] == ["--json"]


def test_a_program_that_fails_to_import_fails_the_walk(tmp_path):
    # Red: silently listing no flags for broken-prog inflated M1's percent.
    broken = _root(tmp_path / "broken", _BROKEN)
    with pytest.raises(RuntimeError, match="broken-prog"):
        product.cli_names(broken)
