"""The 1.5.0 split moved the chemistry requirements' PLACE, never their pins.

Owner condition (MANTA/WEDDELL/SMILES, 2026-12-17): rdkit, openbabel-wheel,
stk, numpy, scipy, networkx bounds and every other pin stay EXACTLY as they
were — only core -> extra moves. A total energy is reproducible only on the
same numerics, so a ceiling that drifts inside a "restructuring" commit is a
science bug wearing a packaging coat.

The oracle is a frozen copy of ``[project].dependencies`` from the last tree
before the split (``tests/fixtures/core_dependencies_pre_chem_split.txt``,
recorded at origin/main e4895e520). Comparing against the live main would
bind this test to whatever main holds the day it runs; the fixture says what
the promise was made against, and fails when the promise breaks.

RED on the base: on origin/main the [chem] and [full] extras do not exist,
so every test here that reads them fails there (KeyError -> assertion). The
control (``test_the_fixture_matches_the_recorded_tree``) passes on both: it
only pins the fixture against the recorded base commit, which the split
never touched.
"""

from __future__ import annotations

import tomllib
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
FIXTURE = REPO / "tests" / "fixtures" / "core_dependencies_pre_chem_split.txt"

# The base commit the fixture was recorded from. The land gate re-derives the
# fixture's claim against the base itself; a test may not read live repository
# state, so this is the recorded tree, checked with git only when present.
BASE_RECORD = "e4895e520"

#: The owner-named packages whose bounds must be byte-identical to 1.4.0.
OWNER_NAMED = ["rdkit", "openbabel-wheel", "stk", "numpy", "scipy", "networkx"]

_project = tomllib.loads(
    (REPO / "pyproject.toml").read_text(encoding="utf-8"))["project"]


def _fixture_lines() -> list[str]:
    return [line for line in FIXTURE.read_text(encoding="utf-8").splitlines()
            if line.strip() and not line.startswith("#")]


def _name(requirement: str) -> str:
    return requirement.split("<", 1)[0].split(">=", 1)[0].split("!", 1)[0].split("=", 1)[0] \
        .lower().replace("_", "-")


def _lines_by_name(lines: list[str]) -> dict[str, str]:
    out = {}
    for req in lines:
        out[_name(req)] = req
    return out


def test_the_fixture_matches_the_recorded_tree():
    """CONTROL (green on main and on the branch): the fixture is a true copy
    of the recorded base's core requirements, not an edited list.

    Re-derived from the base commit when the repository history is available
    (a full checkout); in a shallow or archive copy the check that always
    runs is that the fixture is well-formed and carries the owner-named
    packages at their 1.4.0 lines.
    """
    import subprocess

    try:
        out = subprocess.run(
            ["git", "show", f"{BASE_RECORD}:pyproject.toml"],
            cwd=str(REPO), capture_output=True, text=True, timeout=60)
    except (OSError, subprocess.TimeoutExpired):
        out = None
    if out and out.returncode == 0:
        base_core = tomllib.loads(out.stdout)["project"]["dependencies"]
        assert _fixture_lines() == list(base_core), (
            "the fixture drifted from the tree it records; re-record it from "
            f"{BASE_RECORD} or say in PR.md why the recorded set changed")
    recorded = _lines_by_name(_fixture_lines())
    for pkg in OWNER_NAMED:
        assert pkg in recorded, f"fixture lost {pkg}"
    # The 1.4.0 lines themselves, spelled out so an editing accident inside
    # the fixture (or the git path being unavailable) still fails.
    assert recorded["rdkit"] == "rdkit>=2023.3.1,!=2026.3.6,<2026.10"
    assert recorded["openbabel-wheel"] == "openbabel-wheel>=3.1.0,<4"
    assert recorded["stk"] == "stk>=2024.1,<2027"
    assert recorded["numpy"] == "numpy>=1.26,<2.3"
    assert recorded["scipy"] == "scipy>=1.6.0,<2"
    assert recorded["networkx"] == "networkx>=2.6,<4"


def test_every_pre_split_requirement_survives_verbatim_in_chem():
    """RED on main: the [chem] extra does not exist there, and the promise of
    the split is that EACH 1.4.0 core line reappears byte-identical in it."""
    extras = _project.get("optional-dependencies", {})
    assert "chem" in extras, (
        "no [chem] extra: the chemistry requirements never moved, or moved "
        "somewhere the owner condition does not name")
    chem = _lines_by_name(extras["chem"])
    drifted = []
    for req in _fixture_lines():
        name = _name(req)
        if name == "numpy":
            continue  # stays core on purpose until the geometry guard is done
        if chem.get(name) != req:
            drifted.append((name, req, chem.get(name)))
    assert not drifted, (
        "[chem] changed a pin; only its place was allowed to move: "
        + "; ".join(f"{n}: was {old!r}, now {new!r}" for n, old, new in drifted))


@pytest.mark.parametrize("pkg", OWNER_NAMED)
def test_the_owner_named_bound_is_byte_identical(pkg):
    """RED on main (no [chem]). The six owner-named bounds, checked singly:
    rdkit's dated exclusions and ceilings included."""
    if pkg == "numpy":
        where = _project["dependencies"]      # core on purpose, guard pending
        place = "core dependencies"
    else:
        where = _project.get("optional-dependencies", {}).get("chem", [])
        place = "the [chem] extra"
    want = _lines_by_name(_fixture_lines())[pkg]
    got = _lines_by_name(list(where)).get(pkg)
    assert got == want, (f"{pkg} moved out of core but its bound changed: "
                         f"1.4.0 had {want!r}, {place} now says {got!r}")


def test_full_restores_the_pre_split_core_exactly_plus_the_agent_extras():
    """RED on main (no [full]). ``pip install delfin-complat[full]`` must
    resolve the set main's plain install resolved — nothing lost, the agent
    and docs lines as [full] additionally promises them."""
    extras = _project.get("optional-dependencies", {})
    assert "full" in extras, "no [full] extra to restore the old install"
    full = _lines_by_name(extras["full"])
    lost = []
    for req in _fixture_lines():
        name = _name(req)
        # [full] restates the agent/docs lines at their agent-extra spelling;
        # the core lines it must carry verbatim are the chemistry ones.
        if name == "numpy":
            if _name(full.get(name, "")) != "numpy":
                lost.append(name)
            continue
        if full.get(name) != req:
            lost.append(name)
    assert not lost, f"[full] lost or changed these 1.4.0 core lines: {lost}"
