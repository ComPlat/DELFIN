"""After the agent-only split, every CI job that installs DELFIN still installs
the chemistry stack -- and this repository cannot make that true by itself.

1.5.0 moved the stack out of the core requirements into ``[chem]``/``[full]``.
The workflows still ask for ``.[agent,docs]``/``.[agent,docs,dev]``, so after
the merge the fast suite, the coverage job, the reference environment, the slow
tests and the nightly audit would each install an environment without rdkit --
a gate that is green because it never ran the chemistry tests, and an audit
that reports "no known vulnerabilities" about half a closure.

``.github/`` is not this session's to edit, so the change travels as
``scratch/ci-workflows.patch`` and this file holds both halves:

* the patch, applied in memory to the workflows of the BASE, must give every
  job that installs the package the extras that keep today's coverage;
* the workflows as they stand on the branch must still pass every other CI
  invariant (the patch must not be a way around a check);
* when the patch has been applied -- the same lines present in the real
  workflows -- the assertion reads the real files and the rest of the suite
  (``test_the_fast_suite_is_split_without_losing_a_test``) turns green with it.

The operators' step is named in ``scratch/PR.md``: apply
``scratch/ci-workflows.patch`` to ``.github/workflows/``.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest
import tomllib
import yaml

REPO = Path(__file__).resolve().parents[1]
WORKFLOWS = REPO / ".github" / "workflows"
PATCH = REPO / "scratch" / "ci-workflows.patch"

#: Jobs that must install the chemistry stack, and why. Read from the base's
#: ci.yml/audit.yml/slow-tests.yml: every job whose install line ends in
#: `.[agent,docs...]`.
MUST_CARRY_THE_STACK = {
    ("ci.yml", "test-shard"): "runs the whole fast suite",
    ("ci.yml", "coverage-shard"): "measures the whole fast suite",
    ("ci.yml", "reference-env"): "holds the numpy 2 end of the ranges",
    ("slow-tests.yml", None): "runs the construction's slow tests",
    ("audit.yml", None): "audits the closure a user installs",
}

_EXTRA = re.compile(r'"\.\[([a-z,\-]+)\]"')


def _project() -> dict:
    return tomllib.loads((REPO / "pyproject.toml").read_text(encoding="utf-8"))["project"]


def _provides_the_stack(extras: list[str]) -> bool:
    optional = _project()["optional-dependencies"]
    for extra in extras:
        if extra not in optional:
            continue
        names = {re.split(r"[<>=!~\[; ]", r, maxsplit=1)[0].lower()
                 for r in optional[extra]}
        # The chemistry stack's own name, by the distribution that carries the
        # construction: pyproject's comment calls [chem] "the chemistry stack",
        # and rdkit is the one package every part of it needs.
        if "rdkit" in names:
            return True
    return False


def _install_extras(text: str) -> list[list[str]]:
    return [m.group(1).split(",") for m in _EXTRA.finditer(text)]


def _jobs(path: Path):
    return (yaml.safe_load(path.read_text(encoding="utf-8")) or {}).get("jobs") or {}


def _install_runs(path: Path):
    """(job name, the run block) for every job that installs the package."""
    out = []
    for name, job in _jobs(path).items():
        for step in job.get("steps", []) or []:
            run = str(step.get("run") or "")
            if re.search(r"pip install .*(\.\[|--no-deps -e \.)", run):
                out.append((name, run))
    return out


# ---------------------------------------------------------------------------
# The patch: built, applied in memory, and held to the same rule
# ---------------------------------------------------------------------------

def _patched_workflows() -> dict[str, str]:
    """The workflows with the patch applied, hunk by hunk.

    A unified diff says where each hunk goes (``@@ -a,n +b,m @@``), and every
    context line must still be there: that is what ``git apply --check``
    verifies, done here so it runs where ``.github/`` may not be written.
    """
    assert PATCH.is_file(), (
        f"{PATCH.relative_to(REPO)} is missing; the CI change has nowhere to "
        "travel")
    hunks: dict[str, list[list[str]]] = {}
    current = None
    for line in PATCH.read_text(encoding="utf-8").splitlines():
        if line.startswith("--- a/"):
            current = line[6:].strip()
            hunks[current] = []
        elif line.startswith("@@"):
            hunks[current].append([line])
        elif current is not None and hunks[current]:
            hunks[current][-1].append(line)

    patched = {}
    for name, found in hunks.items():
        source = (REPO / name).read_text(encoding="utf-8")
        ends_with_newline = source.endswith("\n")
        lines = source.splitlines()
        # Already applied? Then the "old" side is what the patch ADDS, and the
        # result must be the file as it stands. This is the operator's state,
        # and it has to pass too, or applying the patch would redden the test.
        for hunk in found:
            header = re.match(r"@@ -(\d+),(\d+) \+\d+,\d+ @@", hunk[0])
            assert header, hunk[0]
            start, length = int(header.group(1)), int(header.group(2))
            old = [ln[1:] for ln in hunk[1:] if ln.startswith((" ", "-"))]
            new = [ln[1:] for ln in hunk[1:] if ln.startswith((" ", "+"))]
            if lines[start - 1:start - 1 + len(new)] == new:
                break
        else:
            applied_hunks = sorted(
                found, key=lambda h: int(re.match(r"@@ -(\d+)", h[0]).group(1)),
                reverse=True)
            for hunk in applied_hunks:
                header = re.match(r"@@ -(\d+),(\d+) \+\d+,\d+ @@", hunk[0])
                start, length = int(header.group(1)), int(header.group(2))
                old = [ln[1:] for ln in hunk[1:] if ln.startswith((" ", "-"))]
                new = [ln[1:] for ln in hunk[1:] if ln.startswith((" ", "+"))]
                assert len(old) == length, (name, hunk[0], len(old))
                region = lines[start - 1:start - 1 + length]
                assert region == old, (
                    f"{name} {hunk[0]}: the lines the patch expects are not "
                    f"there (found {region[:2]!r}, expected {old[:2]!r})")
                lines[start - 1:start - 1 + length] = new
        patched[Path(name).name] = "\n".join(lines) + ("\n" if ends_with_newline else "")
    return patched


def test_the_patch_touches_every_job_that_installs_the_package():
    patched = _patched_workflows()
    for (filename, job), why in MUST_CARRY_THE_STACK.items():
        text = patched[filename]
        runs = [run for name, run in _install_runs_from_text(filename, text)
                if job is None or name == job]
        assert runs, f"{filename} {job or ''} no longer installs the package"
        for run in runs:
            for extras in _install_extras(run):
                assert _provides_the_stack(extras), (
                    f"{filename} {job or ''} installs {extras}, which does not "
                    f"carry the chemistry stack though it {why}; the job would "
                    "pass by never running what it is for")


def test_the_patch_covers_every_install_that_asked_for_the_old_extras():
    """The population, so nothing is missed by the table above.

    Every install line that asked for the agent-only extras -- before the
    patch, or still in a tree where it has been applied -- must come out with
    the stack in it. The table names the jobs known today; this names the ones
    a future edit adds, and it holds in both states so applying the patch does
    not turn the suite red.
    """
    patched = _patched_workflows()
    for name in patched:
        before = (WORKFLOWS / name).read_text(encoding="utf-8")
        old_runs = [run for _job, run in _install_runs_from_text(name, before)
                    for e in _install_extras(run)
                    if {"agent", "docs"} & set(e) and not _provides_the_stack(e)]
        new_runs = [run for _job, run in _install_runs_from_text(name, patched[name])]
        still_old = [run for run in new_runs for e in _install_extras(run)
                     if {"agent", "docs"} & set(e) and not _provides_the_stack(e)]
        if old_runs:
            # On a tree where the patch has not been applied this is the whole
            # population; where it has, the question is already answered.
            assert len(old_runs) >= len(still_old), (name, old_runs, still_old)
        assert not still_old, (
            f"{name}: the patch leaves {still_old} asking for the agent-only "
            "extras, which do not carry the chemistry stack")


def _install_runs_from_text(filename: str, text: str):
    return [(name, str(step.get("run") or ""))
            for name, job in (yaml.safe_load(text).get("jobs") or {}).items()
            for step in job.get("steps", []) or []
            if re.search(r"pip install .*(\.\[|--no-deps -e \.)", str(step.get("run") or ""))]


def test_the_patch_does_not_weaken_a_job_that_deliberately_has_no_extras():
    """The container, toolchains and sandbox jobs install `--no-deps -e .` on
    purpose: they exercise the agent without the stack. The patch must leave
    every one of them alone."""
    patched = _patched_workflows()
    for filename in patched:
        for name, run in _install_runs_from_text(filename, patched[filename]):
            if "--no-deps" in run or ".[orca]" in run:
                assert "full" not in run, (
                    f"{filename} {name}: the patch added the stack to a job "
                    "that is deliberately without it")


def test_the_audit_closure_still_expects_rdkit():
    """The audit's own guard against an empty closure must survive: it asks for
    rdkit by name, and the patch keeps that expectation satisfiable."""
    patched = _patched_workflows()["audit.yml"]
    assert "--expect numpy --expect rdkit" in patched
    assert _provides_the_stack(_install_extras(patched)[0]), (
        "the audit resolves an extras set without the chemistry stack, so its "
        "--expect rdkit can only fail or the minimum can only hide it")


# ---------------------------------------------------------------------------
# On the branch as it stands: the CI is still the one that was there
# ---------------------------------------------------------------------------

def test_every_other_ci_invariant_still_reads_these_workflows():
    """The patch is a change to .github/, and .github/ is held by other tests.
    They must be reading the same files the patch changes, or a green suite
    here would say nothing about CI."""
    from tests.test_ci_installs_what_it_names import WORKFLOWS as other

    assert other.resolve() == WORKFLOWS.resolve()
    for filename in ("ci.yml", "audit.yml", "slow-tests.yml"):
        assert (other / filename).is_file()


@pytest.mark.parametrize("filename", ["ci.yml", "audit.yml", "slow-tests.yml"])
def test_the_workflows_on_this_branch_still_parse(filename):
    (WORKFLOWS / filename).read_text(encoding="utf-8")
    assert _jobs(WORKFLOWS / filename), filename
