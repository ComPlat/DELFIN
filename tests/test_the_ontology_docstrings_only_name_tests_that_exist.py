"""Every test file the ontology package names in prose exists.

A docstring is what a reader trusts instead of running the code. The package's
own ``__init__.py`` named ``tests/test_ontology_core_is_domain_neutral.py`` and
described the domain that file registers (Repository, Commit, TestRun) -- and no
such file has ever existed in this repository: the proof lives as
``test_core_is_domain_neutral`` in ``tests/test_ontology_core_and_chemistry_pack.py``,
which builds a registry under another domain name and seals it. A reader who
followed the docstring found nothing, and the claim it made about the code was
never what the code did.

What this pins: every ``tests/<name>.py`` path a module of ``delfin/ontology/``
names must exist, and every ``test_<name>`` it names must be defined in one of
the files that exist under ``tests/``. Both are read from the shipped tree, so
it answers for the files as committed, not as imported.

RED on the base: ``delfin/ontology/`` is not there, so collection fails with
``ModuleNotFoundError`` -- but this test does not import the package (it reads
the files), so it is written to fail on the base on its own terms: with no
package files found it reports the population as empty rather than passing over
nothing (the fail-closed rule, and the shape the ratchet in
tests/test_every_capability_has_a_caller.py learned).
"""

from __future__ import annotations

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PACKAGE = ROOT / "delfin" / "ontology"
TESTS = ROOT / "tests"

#: ``tests/<module>.py`` as it is written in prose (backticks or bare).
PATH_REF = re.compile(r"tests/([A-Za-z0-9_]+\.py)\b")
#: A test function named in prose, with or without its ``test_`` prefix.
NAME_REF = re.compile(r"\b(test_[a-z0-9_]+)\b")


def _package_sources() -> list[Path]:
    """Every ``.py`` file of the package, or an assertion that the package is
    there at all: a scan of nothing is not a pass."""
    assert PACKAGE.is_dir(), f"the package is not in this tree: {PACKAGE}"
    files = sorted(PACKAGE.rglob("*.py"))
    assert files, f"no sources under {PACKAGE}: the scan would answer over nothing"
    return files


def _test_modules() -> dict[str, Path]:
    return {p.name: p for p in sorted(TESTS.glob("test_*.py"))}


def test_every_test_file_the_package_names_exists():
    """A prose reference to a test file is a promise the tree can keep."""
    modules = _test_modules()
    assert modules, "no test modules found, so this scan measures nothing"
    missing: list[str] = []
    for src in _package_sources():
        for name in PATH_REF.findall(src.read_text(encoding="utf-8")):
            if name not in modules:
                missing.append(f"{src.relative_to(ROOT)} names tests/{name}")
    assert not missing, "docstring names a test file that does not exist: " + "; ".join(missing)


def test_every_test_function_the_package_names_is_defined():
    """A prose reference to a test by name is followed to the definition.

    A ``test_*`` token that names a MODULE (``test_ontology_core_and_chemistry_pack``)
    is a file reference, not a function one, and is skipped here -- the first
    version counted both and reported the file name as an undefined function.
    The file references are the other test's question.
    """
    modules = _test_modules()
    stems = {Path(name).stem for name in modules}
    defined: set[str] = set()
    for path in modules.values():
        defined |= set(re.findall(r"^def (test_[a-z0-9_]+)\s*\(",
                                  path.read_text(encoding="utf-8"), re.M))
    assert defined, "no test functions found, so this scan measures nothing"
    missing: list[str] = []
    for src in _package_sources():
        for name in NAME_REF.findall(src.read_text(encoding="utf-8")):
            if name in stems:
                continue
            if name not in defined:
                missing.append(f"{src.relative_to(ROOT)} names {name}")
    assert not missing, "docstring names a test that is not defined: " + "; ".join(missing)
