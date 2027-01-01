"""Every package of every extra is licence-checked by CI or declared as not.

Input: ``pyproject.toml``, the "dependency licences" job of
``.github/workflows/packaging.yml``, ``scripts/dependency_licences.toml`` and
``scripts/check_dependency_licences.py``; for the three reviewed EUPL/odfpy
entries, the installed metadata when the packages are installed. Output:
assertions.

The gap this closes: ``[agent]`` pulled in formulas, schedula and odfpy for
months while the licence job installed only core + ``[chem]``, and nothing
failed. Since 2026-12-27 the three are ``[office]`` (and ``[full]``) only,
and an allow-list entry's ``only_in_extras`` fails the job when another
extra requires them. Now an extra's package is either in what the job installs, or its
extra is declared ``[[unchecked_extra]]`` with a reason; the default extras
can never be declared away; and the job itself fails when a requirement of
the extras it names is missing from the licence report.
"""

from __future__ import annotations

import importlib.metadata
import importlib.util
import json
import re
import sys
from pathlib import Path

import pytest
import tomllib

REPO = Path(__file__).resolve().parents[1]

_spec = importlib.util.spec_from_file_location(
    "check_dependency_licences_extras", REPO / "scripts" / "check_dependency_licences.py")
CDL = importlib.util.module_from_spec(_spec)
sys.modules[_spec.name] = CDL
_spec.loader.exec_module(CDL)

#: Extras a plain agent or chemistry install selects; they must always be
#: inside the checked set, never declared unchecked.
DEFAULT_EXTRAS = {"chem", "agent", "office", "docs", "full"}


def _project() -> dict:
    return tomllib.loads((REPO / "pyproject.toml").read_text())["project"]


def _job() -> str:
    text = (REPO / ".github" / "workflows" / "packaging.yml").read_text()
    job = text[text.index("  dependency-licences:"):]
    return job[:job.index("\n  reuse:")]


def _checked_extras() -> list[str]:
    """The extras the job installs, read from its ``pip install ".[...]"``."""
    m = re.search(r'pip install "\.\[([^\]]+)\]"', _job())
    assert m, "the licence job must install DELFIN with its extras"
    return [e.strip() for e in m.group(1).split(",")]


def _declared() -> dict[str, str]:
    return CDL.load_unchecked_extras(CDL.DEFAULT_ALLOWLIST)


def test_the_job_checks_completeness_for_the_extras_it_installs():
    m = re.search(r"check_dependency_licences\.py deps\.json --extras (\S+)", _job())
    assert m, "the check must be told which extras were installed"
    assert m.group(1).split(",") == _checked_extras()


def test_no_package_of_any_extra_is_unchecked():
    findings = CDL.unchecked_packages(_project(), _checked_extras(), set(_declared()))
    assert findings == [], "\n".join(findings)


def test_the_default_extras_cannot_be_declared_unchecked():
    assert not DEFAULT_EXTRAS & set(_declared())
    covered = CDL.required_packages(_project(), _checked_extras())
    for extra in DEFAULT_EXTRAS:
        missing = set(CDL.required_packages(_project(), [extra])) - set(covered)
        assert not missing, f"[{extra}] has unchecked packages: {sorted(missing)}"


def test_every_declared_extra_exists_and_has_a_reason():
    extras = _project()["optional-dependencies"]
    for name, reason in _declared().items():
        assert name in extras, f"declared extra [{name}] is not in pyproject.toml"
        assert len(reason.split()) >= 10, name


def test_office_formulas_schedula_and_odfpy_are_checked():
    covered = CDL.required_packages(_project(), _checked_extras())
    assert {"formulas", "odfpy"} <= set(covered)
    # schedula is a dependency of formulas, not a requirement of DELFIN: the
    # job sees it because pip installs it, and its entry must exist.
    assert {"formulas", "schedula", "odfpy"} <= set(CDL.load_allowlist(CDL.DEFAULT_ALLOWLIST))


_SCOPED = {"formulas", "schedula", "odfpy"}


def test_the_agent_extra_resolves_without_eupl_or_odfpy():
    """`pip install .[agent]` brings no EUPL (formulas, schedula) and no odfpy.

    Read from pyproject, core included and self-references followed. schedula
    is never a direct requirement; it arrives only with formulas, so formulas
    being absent keeps it out too.
    """
    resolved = CDL.required_packages(_project(), ["agent"])
    assert "openai" in resolved  # the list is really the agent's
    assert not _SCOPED & set(resolved), sorted(_SCOPED & set(resolved))


def test_eupl_and_odfpy_are_allowed_only_in_office_and_full():
    allowlist = CDL.load_allowlist(CDL.DEFAULT_ALLOWLIST)
    for name in _SCOPED:
        assert allowlist[name]["only_in_extras"] == ["office", "full"], name
    assert CDL.out_of_scope(_project(), allowlist) == []


def test_a_scoped_package_in_another_extra_or_the_core_fails():
    allow = {"formulas": {"name": "formulas", "only_in_extras": ["full"]}}
    # _FAKE's [agent] lists formulas; [full] may.
    assert CDL.out_of_scope(_FAKE, allow) == [
        "formulas is allowed only in [full] but [agent] requires it"]
    via = {"dependencies": [], "optional-dependencies": {
        "office": ["formulas"], "agent": ["delfin-complat[office]"]}}
    assert CDL.out_of_scope(via, {"formulas": {
        "name": "formulas", "only_in_extras": ["office"]}}) == [
        "formulas is allowed only in [office] but [agent] requires it"]
    core = {"dependencies": ["formulas"], "optional-dependencies": {"x": ["y"]}}
    assert CDL.out_of_scope(core, allow) == [
        "formulas is allowed only in [full] but core requires it"]


def test_the_job_fails_when_a_scoped_package_leaves_its_extra(tmp_path, capsys):
    pyproject = tmp_path / "pyproject.toml"
    pyproject.write_text(
        '[project]\nname = "x"\ndependencies = []\n'
        '[project.optional-dependencies]\noffice = ["formulas"]\n'
        'agent = ["formulas"]\n')
    allow = tmp_path / "allow.toml"
    allow.write_text(
        '[[package]]\nname = "formulas"\nlicence = "EUPL"\nspdx = "EUPL-1.1+"\n'
        'reviewed = "x"\nreason = "r"\nonly_in_extras = ["office"]\n')
    report = tmp_path / "deps.json"
    report.write_text(json.dumps([{"Name": "formulas", "Version": "1", "License": "EUPL"}]))
    args = [str(report), "--pyproject", str(pyproject), "--allowlist", str(allow),
            "--extras", "office"]
    assert CDL.main(args) == 1
    assert "formulas is allowed only in [office] but [agent] requires it" in (
        capsys.readouterr().out)
    pyproject.write_text(pyproject.read_text().replace('agent = ["formulas"]', 'agent = []'))
    assert CDL.main(args) == 0


# ---------------------------------------------------------------------------
# The rule, driven with a pyproject that breaks it
# ---------------------------------------------------------------------------

_FAKE = {
    "dependencies": ["numpy>=1.26"],
    "optional-dependencies": {
        "chem": ["rdkit"],
        "agent": ["openai", "formulas>=1.2", "newthing>=1"],
        "full": ["delfin-complat[chem]", "openai", "formulas>=1.2"],
        "gpu": ["torch"],
    },
}


def test_a_package_added_to_an_extra_but_not_to_the_checked_set_fails():
    findings = CDL.unchecked_packages(_FAKE, ["full"], {"gpu"})
    assert findings == ["newthing of [agent] is not installed by the licence check (full)"]


def test_a_new_extra_must_be_declared():
    findings = CDL.unchecked_packages(_FAKE, ["full", "agent"], set())
    assert findings == ["torch of [gpu] is not installed by the licence check (full, agent)"]


def test_a_stale_declaration_fails():
    findings = CDL.unchecked_packages(_FAKE, ["full", "agent"], {"gpu", "chem"})
    assert findings == ["[chem] is declared unchecked but the check installs all of it; "
                        "remove the declaration"]


def test_self_referenced_extras_are_followed():
    names = CDL.required_packages(_FAKE, ["full"])
    assert set(names) == {"numpy", "rdkit", "openai", "formulas"}


def test_the_job_fails_when_a_required_package_is_missing_from_the_report(tmp_path, capsys):
    pyproject = tmp_path / "pyproject.toml"
    pyproject.write_text(
        '[project]\nname = "x"\ndependencies = ["numpy"]\n'
        '[project.optional-dependencies]\noffice = ["odfpy>=1.4"]\n')
    report = tmp_path / "deps.json"
    report.write_text(json.dumps([{"Name": "numpy", "Version": "2", "License": "BSD License"}]))
    args = [str(report), "--pyproject", str(pyproject)]
    assert CDL.main(args) == 0
    assert CDL.main(args + ["--extras", "office"]) == 1
    assert "odfpy ([office]): not in the licence report" in capsys.readouterr().out
    report.write_text(json.dumps([
        {"Name": "numpy", "Version": "2", "License": "BSD License"},
        {"Name": "odfpy", "Version": "1.4.1", "License": "Apache Software License; "
         "GNU General Public License (GPL); GNU Library or Lesser General Public License (LGPL)"},
    ]))
    assert CDL.main(args + ["--extras", "office"]) == 0


# ---------------------------------------------------------------------------
# The reviewed strings are what the installed packages declare
# ---------------------------------------------------------------------------

def _mixed_licence(dist: str) -> str:
    """What ``pip-licenses --from=mixed`` reports: classifiers, else License."""
    meta = importlib.metadata.distribution(dist).metadata
    classifiers = [c.split(" :: ")[-1] for c in meta.get_all("Classifier") or []
                   if c.startswith("License ::")]
    return "; ".join(classifiers) if classifiers else (meta.get("License") or "UNKNOWN")


@pytest.mark.parametrize("dist", ["formulas", "schedula", "odfpy"])
def test_the_reviewed_entry_matches_the_installed_metadata(dist):
    try:
        importlib.metadata.distribution(dist)
    except importlib.metadata.PackageNotFoundError:
        pytest.skip(f"{dist} is not installed (extra [office])")
    entry = CDL.load_allowlist(CDL.DEFAULT_ALLOWLIST)[dist]
    assert entry["licence"] == _mixed_licence(dist)
    assert CDL.check([{"Name": dist, "Version": "x", "License": _mixed_licence(dist)}],
                     {dist: entry})[0] == []


@pytest.mark.parametrize("dist", ["formulas", "schedula"])
def test_eupl_is_or_later_so_lgpl_3_is_compatible(dist):
    try:
        meta = importlib.metadata.distribution(dist).metadata
    except importlib.metadata.PackageNotFoundError:
        pytest.skip(f"{dist} is not installed")
    # "EUPL 1.1+": not expressly v1.1 only, so EUPL-1.2 (whose appendix lists
    # LGPL-3.0) may be used. A change of this field needs a new review.
    assert meta.get("License") == "EUPL 1.1+"
    assert CDL.load_allowlist(CDL.DEFAULT_ALLOWLIST)[dist]["spdx"] == "EUPL-1.1+"
