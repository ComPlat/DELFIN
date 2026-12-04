"""The server that publishes the dashboard cannot resolve to a release with a
known, fixed advisory.

Input: ``project.dependencies`` in pyproject.toml.

Output: a failure when the dependency on voila, jupyter-server or tornado
is missing, admits a release below the first one that fixes the advisories
listed here, or has no upper bound (the project's rule for every entry).

Semantics: voila brings jupyter-server and tornado in transitively, with
floors far below these (voila 0.5.13: jupyter-server>=1.18; jupyter-server
2.21.1: tornado>=6.2), so without a direct requirement a resolver that has
an old copy at hand keeps it. The floors, from the GitHub advisory
database, read 2026-10-16:

- jupyter-server 2.20.0: GHSA-fcw5-x6j4-ccmp (stored XSS in the nbconvert
  handlers, <= 2.19.0); 2.18.0 fixed GHSA-5789-5fc7-67v3 (path traversal
  out of the root directory), GHSA-24qx-w28j-9m6p (CORS origin check),
  GHSA-5mrq-x3x5-8v8f (cookies valid after a password change) and
  GHSA-qh7q-6qm3-653w (open redirect).
- tornado 6.5.9: GHSA-c2m8-h5v5-343r (StaticFileHandler follows symlinks
  out of the static root), GHSA-3hv7-mjh2-fv65 (query-string argument
  count), GHSA-chx6-46f5-w4vp (curl client response size), all <= 6.5.8;
  6.5.8 fixed GHSA-mpf4-983q-p7j4 and GHSA-8423-8fgw-73vq.
- voila 0.5.6: GHSA-2q59-h24c-w6fg (local file inclusion, 0.5.0a0 to
  0.5.5).

Raising a floor when a new advisory is fixed is an edit here and in
pyproject.toml; audit.yml reports the advisory nightly until then.
"""

from __future__ import annotations

import tomllib
from pathlib import Path

import pytest
from packaging.requirements import Requirement

ROOT = Path(__file__).resolve().parents[1]

#: name -> (last release with a known advisory, first patched release)
FLOORS = {
    "jupyter-server": ("2.19.0", "2.20.0"),
    "tornado": ("6.5.8", "6.5.9"),
    "voila": ("0.5.5", "0.5.6"),
}


def _requirements() -> dict[str, Requirement]:
    """The requirement as installed, from the extra that carries the server.

    voila, jupyter-server and tornado moved from ``dependencies`` to the
    ``[chem]`` extra at 1.5.0 (the core is the agent now). The floor is a
    statement about what a person who runs the dashboard gets, so it is read
    from the extra -- and ``test_the_full_extra_carries_the_same_requirement``
    below pins that ``[full]`` brings the same line, which is the install this
    test protected before the split.
    """
    data = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    out = {}
    for line in data["project"]["optional-dependencies"]["chem"]:
        req = Requirement(line)
        out[req.name.lower().replace("_", "-")] = req
    return out


@pytest.mark.parametrize("name", sorted(FLOORS))
def test_the_floor_is_the_patched_release(name):
    reqs = _requirements()
    assert name in reqs, f"{name} is not required directly; its floor is voila's"
    vulnerable, patched = FLOORS[name]
    spec = reqs[name].specifier
    assert not spec.contains(vulnerable, prereleases=True), (
        f"{name}{spec} admits {vulnerable}")
    assert spec.contains(patched), f"{name}{spec} refuses the patched {patched}"
    assert any(s.operator in ("<", "<=") for s in spec), f"{name}{spec} has no ceiling"


@pytest.mark.parametrize("name", sorted(FLOORS))
def test_the_full_extra_carries_the_same_requirement(name):
    """`pip install "delfin-complat[full]"` must bring the patched server.

    The floor lives in `[chem]` since 1.5.0; `[full]` is written out as
    chem + agent + docs rather than as a self-referencing extra
    (tests/test_packaging_selfreference.py), so the two lists can drift apart
    and this is what notices.
    """
    data = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    extras = data["project"]["optional-dependencies"]
    chem = [line for line in extras["chem"]
            if Requirement(line).name.lower().replace("_", "-") == name]
    full = [line for line in extras["full"]
            if Requirement(line).name.lower().replace("_", "-") == name]
    assert chem and full, (chem, full)
    assert chem == full, f"[chem] says {chem}, [full] says {full}"
