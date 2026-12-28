"""No extra may pull a published copy of this project into the build.

This project is on PyPI under its own name, so a self-referential extra
("delfin-complat[office]") does not resolve to the checkout — pip
resolves it against the index and installs the RELEASED wheel beside the
editable install. Imports then land partly in the wheel and a module of
the checkout resolves as an empty namespace, which surfaces as
"cannot import name ... (unknown location)" in a file nobody touched.

It cost a CI run and was invisible locally, because running pytest from
the repository root puts the checkout ahead of site-packages.
"""

from __future__ import annotations

import tomllib
from pathlib import Path

_PYPROJECT = Path(__file__).resolve().parents[1] / "pyproject.toml"


def _config() -> dict:
    return tomllib.loads(_PYPROJECT.read_text(encoding="utf-8"))


def test_no_extra_depends_on_this_project():
    config = _config()
    name = config["project"]["name"].lower()
    for extra, requirements in config["project"].get(
            "optional-dependencies", {}).items():
        for requirement in requirements:
            head = requirement.split("[")[0].split(">")[0].split("=")[0]
            assert head.strip().lower() != name, (
                f"extra {extra!r} requires the project itself "
                f"({requirement!r}); pip resolves that against the index")


def test_the_base_dependencies_do_not_either():
    config = _config()
    name = config["project"]["name"].lower()
    for requirement in config["project"].get("dependencies", []):
        head = requirement.split("[")[0].split(">")[0].split("=")[0]
        assert head.strip().lower() != name


#: The [office] packages the [agent] extra leaves out on purpose: formulas
#: (EUPL, with schedula) and odfpy (GPL in part) are installed by [office]
#: and [full] only; without them a cell shows its formula and an .ods/.odt
#: is refused, each naming [office] (tests/test_every_extra_is_licence_checked.py).
_OFFICE_ONLY = ("formulas", "odfpy")


def _name(requirement: str) -> str:
    return requirement.split(">")[0].split("=")[0].split("<")[0].strip().lower()


def test_the_agent_extra_carries_the_document_packages():
    """It used to get them through the self-reference. Losing them would
    ship an agent whose read_file refuses a spreadsheet while pointing at
    a tool that was never advertised. The licence-bound [office]-only
    packages are the one exception, and [full] still carries them."""
    extras = _config()["project"]["optional-dependencies"]
    missing = [r for r in extras["office"]
               if r not in extras["agent"] and _name(r) not in _OFFICE_ONLY]
    assert not missing, f"agent no longer installs: {missing}"
    in_agent = [r for r in extras["agent"] if _name(r) in _OFFICE_ONLY]
    assert not in_agent, f"agent installs office-only packages: {in_agent}"
    absent = [r for r in extras["office"]
              if _name(r) in _OFFICE_ONLY and r not in extras["full"]]
    assert not absent, f"full no longer installs: {absent}"
