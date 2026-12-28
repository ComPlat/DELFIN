"""The curated rule files and fragment libraries travel with the package.

``delfin/chemdarwin/rules/*.txt`` are DATA: the loader reads them by name
(``rules.shipped_rules_dir()``), and the dashboard pre-fills its editor from
them. MANIFEST.in's ``recursive-include delfin *.py`` does not carry a .txt,
and setuptools ships no data file that is not declared, so without the two
declarations this file checks an installed wheel holds ``rules.py`` and no
``rules/`` directory at all -- the loader then raises on a path that exists
in every checkout and in no install.

The real build runs in packaging.yml; this suite stays fast by checking the
declarations the build reads, the way the rest of the packaging tests do.

What would make each test fail: removing either declaration, adding a fourth
rule file with an extension the patterns do not cover, or moving the rules out
of the package.
"""

from __future__ import annotations

import tomllib
from fnmatch import fnmatch
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
RULES = REPO / "delfin" / "chemdarwin" / "rules"
LIBRARIES = REPO / "delfin" / "chemdarwin" / "libraries"


def _shipped_rule_files() -> list[Path]:
    """Every data file that lives in the package's rules directory.

    A missing directory is reported as the reason, not as an OSError: on
    ``origin/main`` there are no curated rule sets at all, and a land check
    reads a named failure where it cannot read a traceback.
    """
    if not RULES.is_dir():
        raise AssertionError(
            f"{RULES} does not exist -- the curated rule sets are not in this "
            f"tree (they do not exist on origin/main), so there is nothing "
            f"for packaging to carry")
    found = sorted(p for p in RULES.iterdir() if p.is_file())
    assert found, f"{RULES} holds no rule files; this suite has nothing to check"
    return found


def _shipped_library_files() -> list[Path]:
    """Every data file in the package's fragment-library directory.

    The libraries are the same kind of thing as the rule sets -- .txt data a
    loader reads by name (``fragments.load_fragment_file``) -- so they need
    the same two declarations, and a missing directory is reported as the
    reason rather than as an OSError.
    """
    if not LIBRARIES.is_dir():
        raise AssertionError(
            f"{LIBRARIES} does not exist -- the fragment libraries are not in "
            f"this tree, so there is nothing for packaging to carry")
    found = sorted(p for p in LIBRARIES.iterdir() if p.is_file())
    assert found, f"{LIBRARIES} holds no libraries; this suite has nothing to check"
    return found


def test_every_shipped_rule_file_is_declared_as_package_data():
    """setuptools ships declared data only: each file must match a pattern."""
    data = tomllib.loads((REPO / "pyproject.toml").read_text(encoding="utf-8"))
    patterns = data["tool"]["setuptools"]["package-data"].get("delfin.chemdarwin")
    assert patterns, (
        "pyproject.toml declares no package-data for delfin.chemdarwin, so an "
        "installed wheel carries the rule loader without its rule files")
    for path in _shipped_rule_files():
        relative = path.relative_to(RULES.parent).as_posix()
        assert any(fnmatch(relative, pattern) for pattern in patterns), (
            f"{relative} matches none of {patterns}, so the wheel leaves it out")


def test_every_shipped_rule_file_reaches_the_sdist():
    """MANIFEST.in decides the sdist; a .txt needs its own line."""
    lines = [line.strip() for line
             in (REPO / "MANIFEST.in").read_text(encoding="utf-8").splitlines()
             if line.strip() and not line.strip().startswith("#")]
    includes = [line.split(None, 1)[1] for line in lines
                if line.split(None, 1)[0] == "include" and len(line.split(None, 1)) > 1]
    for path in _shipped_rule_files():
        relative = path.relative_to(REPO).as_posix()
        assert any(fnmatch(relative, pattern) for pattern in includes), (
            f"MANIFEST.in carries no include matching {relative}; the sdist "
            f"would hold the loader and not the rules")


def test_every_shipped_library_is_declared_as_package_data():
    """A library left out of package-data is absent from every install.

    The fragment sources name a library by path, so an installed wheel that
    carries ``fragments.py`` and no ``libraries/`` directory refuses every
    shipped library on a path that exists in each checkout and in no install.
    """
    data = tomllib.loads((REPO / "pyproject.toml").read_text(encoding="utf-8"))
    patterns = data["tool"]["setuptools"]["package-data"].get("delfin.chemdarwin")
    assert patterns, (
        "pyproject.toml declares no package-data for delfin.chemdarwin, so an "
        "installed wheel carries the fragment loader without its libraries")
    for path in _shipped_library_files():
        relative = path.relative_to(LIBRARIES.parent).as_posix()
        assert any(fnmatch(relative, pattern) for pattern in patterns), (
            f"{relative} matches none of {patterns}, so the wheel leaves it out")


def test_every_shipped_library_reaches_the_sdist():
    """MANIFEST.in decides the sdist; the libraries need their own line."""
    lines = [line.strip() for line
             in (REPO / "MANIFEST.in").read_text(encoding="utf-8").splitlines()
             if line.strip() and not line.strip().startswith("#")]
    includes = [line.split(None, 1)[1] for line in lines
                if line.split(None, 1)[0] == "include" and len(line.split(None, 1)) > 1]
    for path in _shipped_library_files():
        relative = path.relative_to(REPO).as_posix()
        assert any(fnmatch(relative, pattern) for pattern in includes), (
            f"MANIFEST.in carries no include matching {relative}; the sdist "
            f"would hold the loader and not the libraries")


def test_control_the_matcher_rejects_a_declaration_that_misses_the_rules():
    """CONTROL. The two tests above are not vacuous.

    A declaration list that covers only Python modules must NOT match a rule
    file -- otherwise the assertions would hold with the declarations removed.
    """
    relative = _shipped_rule_files()[0].relative_to(RULES.parent).as_posix()
    assert not any(fnmatch(relative, pattern) for pattern in ["*.py", "rules/*.py"])


def test_the_loader_reads_the_rules_from_inside_the_package():
    """The path the loader uses is the one packaging has to carry.

    Fails if the rules move out of the package (into a repository-root data
    directory, say), where no wheel would take them.
    """
    from delfin.chemdarwin import rules

    shipped = Path(rules.shipped_rules_dir()).resolve()
    package = (REPO / "delfin" / "chemdarwin").resolve()
    assert shipped == RULES.resolve(), shipped
    assert package in shipped.parents, (
        f"{shipped} is outside delfin/chemdarwin, so an installed package "
        f"cannot reach it")
    assert rules.load_rule_file(shipped / "organic.txt"), "no rules loaded"
