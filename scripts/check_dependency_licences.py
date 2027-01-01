#!/usr/bin/env python3
"""Check the licences of an installed dependency set against DELFIN's policy.

Input: the JSON that ``pip-licenses --from=mixed --format=json`` writes for an
environment, and the reviewed allow-list ``scripts/dependency_licences.toml``.
Output: one line per finding on stdout, exit status 1 when there is any, 0
otherwise, 2 on a usage error.

Policy, for the environment of a plain ``pip install delfin-complat`` (no
extras):

- a licence string that is permissive (MIT, BSD, Apache, ISC, PSF, MPL-2.0,
  Zlib, ...) or LGPL passes;
- anything else -- AGPL, SSPL, a GPL, a proprietary or non-commercial term,
  ``UNKNOWN`` or an empty string -- fails unless the package is in the
  allow-list with exactly that licence string. The string is compared, not
  only the name, so an upstream licence change reaches a person again;
- an allow-list entry for a package that is not installed is reported as a
  note, not a failure, because the same list serves environments with and
  without extras;
- with ``--extras``, every requirement of the core and of those extras (with
  the extras they name in turn, ``delfin-complat[x]``) must appear in the
  licence report. A package the report lacks was never judged, whatever its
  licence, so it is a finding;
- with ``--extras``, an allow-list entry with ``only_in_extras`` fails when
  the core or any extra outside that list requires the package (EUPL
  formulas and schedula, GPL odfpy: ``[office]`` and ``[full]`` only, never
  ``[agent]``).

Which extras the CI job does not install is declared in the allow-list as
``[[unchecked_extra]]`` with a reason; ``unchecked_packages`` lists every
package of an extra that is neither installed by the checked extras nor
declared, and the test suite fails on any.

The licence strings are what the packages declare; pip-licenses reports the
trove classifier when there is one and the License field otherwise
(``--from=mixed``). A declaration can be wrong or missing, which is why an
``UNKNOWN`` needs a reviewed entry naming the licence file that was read.

Rejected alternatives: GitHub's dependency-review deny list (the dependency
graph records no licence for pymupdf or openbabel-wheel, so it never fired
for either); ``pip-licenses --fail-on`` alone (it matches substrings with no
reviewed exceptions, and ``--allow-only`` cannot express "this one GPL
package, reviewed, for this reason").
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

import tomllib

DEFAULT_ALLOWLIST = Path(__file__).with_name("dependency_licences.toml")
DEFAULT_PYPROJECT = Path(__file__).resolve().parents[1] / "pyproject.toml"
#: The distribution name an extra uses to name another extra of this project.
PROJECT = "delfin-complat"

#: Licence strings that pass without review. Matched case-insensitively
#: against the whole declared string after the deny check below.
_PERMISSIVE = re.compile(
    r"\b(MIT|BSD|Apache|ISC|PSF|Python Software Foundation|MPL[- ]?2\.0|"
    r"Mozilla Public License 2\.0|Zlib|Unlicense|CC0|0BSD|HPND|BlueOak|"
    r"Historical Permission Notice|LGPL|Lesser General Public License|"
    r"Library General Public License)",
    re.IGNORECASE,
)

#: Terms that are never accepted without a reviewed entry, even when the
#: string also names a permissive licence ("MIT AND AGPL-3.0" is AGPL).
_NEEDS_REVIEW = re.compile(
    r"(AGPL|Affero|SSPL|Server Side Public|Commons Clause|BUSL|Business Source|"
    r"Elastic License|Proprietary|Commercial|Non[- ]?Commercial|\bNC\b|"
    r"(?<!Lesser )(?<!Library )General Public License|(?<![AL])GPL|UNKNOWN)",
    re.IGNORECASE,
)


def classify(licence: str) -> str:
    """``"pass"`` or ``"review"`` for one declared licence string."""
    text = (licence or "").strip()
    if not text:
        return "review"
    if _NEEDS_REVIEW.search(text):
        return "review"
    return "pass" if _PERMISSIVE.search(text) else "review"


def load_allowlist(path: Path) -> dict[str, dict]:
    data = tomllib.loads(path.read_text(encoding="utf-8"))
    out = {}
    for entry in data.get("package", []):
        name = _norm(entry["name"])
        for key in ("licence", "spdx", "reason", "reviewed"):
            if not str(entry.get(key, "")).strip():
                raise ValueError(f"{path}: entry {entry['name']!r} has no {key}")
        out[name] = entry
    return out


def _norm(name: str) -> str:
    return re.sub(r"[-_.]+", "-", name).lower()


def _req_name(requirement: str) -> str:
    return _norm(re.split(r"[<>=!~;\[ (]", requirement.strip(), maxsplit=1)[0])


def required_packages(project: dict, extras: list[str]) -> dict[str, str]:
    """``{normalised name: where it comes from}`` for the core and *extras*.

    *project* is the ``[project]`` table of pyproject.toml. An extra that
    names this project with extras of its own (``delfin-complat[chem]``)
    brings those in too; an unknown extra is a ``KeyError``.
    """
    optional = project.get("optional-dependencies", {})
    out = {_req_name(r): "core" for r in project.get("dependencies", [])}
    todo, done = list(extras), set()
    while todo:
        extra = todo.pop()
        if extra in done:
            continue
        done.add(extra)
        for req in optional[extra]:
            m = re.match(rf"{PROJECT}\[([^\]]+)\]", req.replace(" ", ""), re.I)
            if m:
                todo.extend(m.group(1).split(","))
            else:
                out.setdefault(_req_name(req), f"[{extra}]")
    return out


def unchecked_packages(project: dict, checked: list[str],
                       declared: set[str]) -> list[str]:
    """Packages of extras that the licence job never sees.

    One line per package of an extra outside *declared* (the extras listed
    as ``[[unchecked_extra]]``) that the core plus *checked* do not install,
    and one per declared extra that is in fact fully checked, so a stale
    declaration does not hide a later addition.
    """
    covered = required_packages(project, checked)
    out = []
    for extra in sorted(project.get("optional-dependencies", {})):
        missing = sorted(set(required_packages(project, [extra])) - set(covered))
        if extra in declared:
            if not missing:
                out.append(f"[{extra}] is declared unchecked but the check "
                           "installs all of it; remove the declaration")
            continue
        out += [f"{name} of [{extra}] is not installed by the licence check "
                f"({', '.join(checked)})" for name in missing]
    return out


def out_of_scope(project: dict, allowlist: dict[str, dict]) -> list[str]:
    """A finding for each scoped allow-list package required out of scope.

    An entry's ``only_in_extras`` names the extras that may require the
    package; the core, or any other extra (followed through the extras it
    names), requiring it is a finding.
    """
    optional = project.get("optional-dependencies", {})
    sources = {"core": required_packages(project, [])}
    sources.update((f"[{e}]", required_packages(project, [e])) for e in optional)
    out = []
    for key, entry in sorted(allowlist.items()):
        allowed = entry.get("only_in_extras")
        if not allowed:
            continue
        for where, packages in sorted(sources.items()):
            if where.strip("[]") in allowed or key not in packages:
                continue
            if where != "core" and packages[key] == "core":
                continue  # reported once, under core
            out.append(f"{entry['name']} is allowed only in "
                       f"{', '.join(f'[{e}]' for e in allowed)} but "
                       f"{where} requires it")
    return out


def load_unchecked_extras(path: Path) -> dict[str, str]:
    """``{extra: reason}`` of the ``[[unchecked_extra]]`` entries.

    One entry names a group of extras (``extras = [...]``) that share the
    reason the licence job does not install them.
    """
    data = tomllib.loads(path.read_text(encoding="utf-8"))
    out = {}
    for entry in data.get("unchecked_extra", []):
        extras = entry.get("extras") or []
        if not extras or not str(entry.get("reason", "")).strip():
            raise ValueError(f"{path}: an [[unchecked_extra]] entry needs "
                             f"extras and a reason ({extras!r})")
        for extra in extras:
            out[extra] = entry["reason"]
    return out


def check(packages: list[dict], allowlist: dict[str, dict]) -> tuple[list[str], list[str]]:
    """``(failures, notes)`` for the pip-licenses records *packages*."""
    failures, notes, seen = [], [], set()
    for pkg in packages:
        name, licence = pkg.get("Name", ""), str(pkg.get("License", ""))
        key = _norm(name)
        seen.add(key)
        if classify(licence) == "pass":
            continue
        entry = allowlist.get(key)
        if entry is None:
            failures.append(f"{name} {pkg.get('Version', '')}: licence "
                            f"{licence!r} needs review (not in the allow-list)")
        elif entry["licence"] != licence:
            failures.append(f"{name} {pkg.get('Version', '')}: declares "
                            f"{licence!r}, the reviewed entry says "
                            f"{entry['licence']!r}; review it again")
    for key, entry in sorted(allowlist.items()):
        if key not in seen:
            notes.append(f"note: allow-list entry {entry['name']} is not installed here")
    return failures, notes


def check_complete(packages: list[dict], required: dict[str, str]) -> list[str]:
    """A finding for each *required* package the licence report lacks."""
    seen = {_norm(pkg.get("Name", "")) for pkg in packages}
    return [f"{name} ({origin}): not in the licence report, so its licence "
            "was never judged" for name, origin in sorted(required.items())
            if name not in seen]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    parser.add_argument("licences_json", type=Path,
                        help="output of pip-licenses --from=mixed --format=json")
    parser.add_argument("--allowlist", type=Path, default=DEFAULT_ALLOWLIST)
    parser.add_argument("--extras", default="",
                        help="comma-separated extras that were installed; every "
                             "requirement of the core and of them must be in "
                             "the report")
    parser.add_argument("--pyproject", type=Path, default=DEFAULT_PYPROJECT)
    args = parser.parse_args(argv)
    try:
        packages = json.loads(args.licences_json.read_text(encoding="utf-8"))
        allowlist = load_allowlist(args.allowlist)
        required, scope = {}, []
        if args.extras:
            project = tomllib.loads(args.pyproject.read_text(encoding="utf-8"))["project"]
            required = required_packages(
                project, [e.strip() for e in args.extras.split(",") if e.strip()])
            scope = out_of_scope(project, allowlist)
    except (OSError, ValueError, KeyError) as exc:
        print(f"usage error: {exc}", file=sys.stderr)
        return 2
    failures, notes = check(packages, allowlist)
    failures += check_complete(packages, required) + scope
    for line in notes + failures:
        print(line)
    print(f"{len(packages)} packages, {len(failures)} findings")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
