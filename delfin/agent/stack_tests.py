"""Which test runner a ``run_tests`` target belongs to, and what it said.

Input: the workspace and the ``target`` string of a run_tests call.
Output: ``plan(workspace, target)`` -> a list of ``Group``s, one per
(stack, project directory): ``framework`` (pytest | cargo | go | npm |
node, or ``unsupported:<stack>``), ``project`` (the directory holding the
stack's marker), ``targets`` (the parts of ``target`` inside it), the
shell ``command`` that runs them for the non-Python stacks, and for an
unsupported one ``stack`` with the ``marker`` it was recognised from;
``refusal_for(workspace, target)`` -> the ``unsupported`` answer to give
(``None`` when the target is a stack run_tests can run);
``summarise(framework, exit_code, output)`` -> the run_tests summary
(passed, failed, errors, skipped, xfailed) parsed from the runner's own
output.

Detection, per target, from the target itself and the markers between it
and the workspace root, nearest first: a ``.rs`` path or Cargo.toml ->
cargo; a ``.go`` path or go.mod -> go; a ``.ts/.js`` path or package.json
with ``scripts.test`` -> npm (node --test when package.json has no test
script); anything else -> pytest, as before, so an existing call does
not change framework.

A manifest DELFIN has no test verb for (``UNSUPPORTED_STACKS``: make,
cmake, maven, gradle, dotnet, plain C/C++) is NOT such a target. The
nearest such level stops the walk and the target becomes
``unsupported:<stack>``, because the old fallback ran pytest at the
workspace root and reported another project's suite as this target's
result (audit 2026-12-12, item 21). Supported markers at the SAME level
still win, so a Python package that also ships a Makefile stays pytest;
the file's own unsupported suffix beats a supported marker further up.

The commands are the stack's plain test verbs (``cargo test --offline``,
``go test -v ./...``, ``npm test``, ``node --test``). They are run through
the bash tool, i.e. through its gate: inside the process cage they are
admitted unasked (caged_test_runners), outside it they are asked or
refused exactly as the same command typed into bash would be.

Rejected: running them from here with subprocess, which would be a second
execution path beside the gated shell. Pure; never raises.
"""

from __future__ import annotations

import json
import re
import shlex
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

from delfin.common.paths import is_within

_SUFFIX_STACK = {".rs": "cargo", ".go": "go", ".ts": "npm", ".tsx": "npm",
                 ".js": "npm", ".mjs": "npm", ".cjs": "npm"}

# Stacks DELFIN cannot run a test for, and what announces them.
# Read by BOTH halves of detection -- the manifest scan here and the
# target's own suffix below -- so make/cmake/maven/gradle/dotnet are
# recognised, not silently answered with pytest (audit 2026-12-12 item 21).
# (stack, manifest names, source suffixes, the stack's own test verb offered
# to the caller, never run here).
UNSUPPORTED_STACKS = (
    ("cmake", ("CMakeLists.txt", "CMakeCache.txt"), (),
     "ctest --output-on-failure"),
    ("make", ("GNUmakefile", "Makefile", "makefile"), (),
     "make check"),
    ("maven", ("pom.xml",), (".java",), "mvn test"),
    ("gradle", ("build.gradle", "build.gradle.kts", "settings.gradle",
                "settings.gradle.kts"), (".kt", ".kts"), "./gradlew test"),
    ("dotnet", ("global.json",), (".cs", ".fs", ".vb", ".csproj",
                                  ".fsproj", ".vbproj", ".sln"),
     "dotnet test"),
    # Native C/C++ with no build system marker at all: the plainest form of
    # the audit's case -- a bare ``x.c`` target was answered with pytest.
    ("native", (), (".c", ".cc", ".cpp", ".cxx", ".h", ".hpp"),
     "ctest --output-on-failure"),
)
# Manifests that are recognised from their SUFFIX alone (a project file is
# itself the marker), and sources no manifest above explains.
_UNSUPPORTED_SUFFIX = {s: stack for stack, _m, sfx, _v in UNSUPPORTED_STACKS
                       for s in sfx}


def _unsupported_marker(d: Path) -> tuple[str, str]:
    """(stack, marker name) for the first unsupported manifest in ``d``.

    ``marker`` is the manifest's own file name, or -- for a stack announced
    only by source files -- the sorted suffix list, e.g. ``*.cs``. "" when
    the directory holds no unsupported manifest.
    """
    for stack, markers, suffixes, _verb in UNSUPPORTED_STACKS:
        for marker in markers:
            if (d / marker).is_file():
                return stack, marker
        for suffix in suffixes:
            if any(d.glob("*" + suffix)):
                return stack, "*" + suffix
    return "", ""


@dataclass
class Group:
    framework: str
    project: Path
    targets: list = field(default_factory=list)
    command: str = ""
    stack: str = ""      # set only when framework == "unsupported"
    marker: str = ""     # the file the stack was recognised from


def _inside(p: Path, ws: Path) -> bool:
    # One check, in one place (delfin.common.paths). Same reading, plus the
    # link-loop case this used to LEAK as a RuntimeError out of resolve().
    return is_within(p, ws)


def _package_test_script(d: Path) -> Optional[bool]:
    """True: package.json with scripts.test; False: without; None: none."""
    pj = d / "package.json"
    if not pj.is_file():
        return None
    try:
        data = json.loads(pj.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return False
    scripts = (data or {}).get("scripts") if isinstance(data, dict) else None
    return bool(isinstance(scripts, dict) and scripts.get("test"))


def _detect(start: Path, ws: Path, prefer: str = "") -> tuple[str, Path]:
    """(framework, project dir) for a path, walking up to the workspace.

    A manifest DELFIN cannot run a test for (``UNSUPPORTED_STACKS``) stops
    the walk at the level that holds it and is reported as
    ``unsupported:<stack>``: guessing pytest there ran a whole pytest suite
    at the workspace root for a Make/Cargo-less C project (item 21). The
    supported markers are still consulted first at the SAME level, so a
    Python package that also ships a Makefile for an extension stays
    pytest -- the marker the target belongs to is the nearer one.
    """
    cur = start if start.is_dir() else start.parent
    while _inside(cur, ws):
        found = []
        if (cur / "Cargo.toml").is_file():
            found.append("cargo")
        if (cur / "go.mod").is_file():
            found.append("go")
        pkg = _package_test_script(cur)
        if pkg is not None:
            found.append("npm" if pkg else "node")
        if any((cur / m).exists() for m in ("pyproject.toml", "pytest.ini",
                                            "setup.cfg", "conftest.py",
                                            "setup.py", "tox.ini")):
            found.append("pytest")
        if found:
            if prefer:
                for f in found:
                    if f == prefer or (prefer == "npm" and f == "node"):
                        return f, cur
            return found[0], cur
        stack, _marker = _unsupported_marker(cur)
        if stack:
            return "unsupported:" + stack, cur
        if cur.resolve() == ws.resolve():
            break
        cur = cur.parent
    return "pytest", ws


def _command(g: Group, ws: Path) -> str:
    rels = []
    for t in g.targets:
        p = (ws / t).resolve() if not Path(t).is_absolute() else Path(t)
        try:
            rels.append(str(p.relative_to(g.project.resolve())) or ".")
        except ValueError:
            rels.append(t)
    rels = [r for r in rels if r not in ("", ".")]
    if g.framework == "cargo":
        extra = ""
        for r in rels:
            if r.startswith("tests/") and r.endswith(".rs"):
                extra += f" --test {shlex.quote(Path(r).stem)}"
        return "cargo test --offline" + extra
    if g.framework == "go":
        pkgs = []
        for r in rels:
            d = r if not r.endswith(".go") else (str(Path(r).parent) or ".")
            pkgs.append("./" + d.strip("./") + "/..." if d.strip("./")
                        else "./...")
        return "go test -v " + " ".join(dict.fromkeys(pkgs or ["./..."]))
    if g.framework == "npm":
        return "npm test"
    if g.framework == "node":
        files = [r for r in rels if re.search(r"\.[cm]?[jt]sx?$", r)]
        return "node --test" + ("".join(f" {shlex.quote(f)}" for f in files)
                                if files else "")
    return ""


def plan(workspace, target: str) -> list[Group]:
    """The runs a target stands for (module docstring)."""
    ws = Path(str(workspace))
    text = str(target or "").strip()
    try:
        parts = shlex.split(text) if text else []
    except ValueError:
        parts = [text]
    groups: dict[tuple[str, str], Group] = {}
    if not parts:
        fw, proj = _detect(ws, ws)
        groups[(fw, str(proj))] = Group(fw, proj, [])
    for part in parts:
        head = part.split("::", 1)[0]
        p = Path(head) if Path(head).is_absolute() else ws / head
        if not p.exists():
            # Not a path (a pytest -k-like id, a typo): pytest decides.
            groups.setdefault(("pytest", str(ws)), Group("pytest", ws, []))
            groups[("pytest", str(ws))].targets.append(part)
            continue
        prefer = _SUFFIX_STACK.get(p.suffix.lower(), "")
        if p.suffix == ".py":
            prefer = "pytest"
        fw, proj = _detect(p, ws, prefer)
        if p.suffix == ".py":
            fw, proj = "pytest", ws
        # A target whose OWN suffix names a stack DELFIN cannot run: the walk
        # above may have climbed past it to a supported marker at the root (a
        # C file in a Makefile project inside a Python repo). The file's own
        # stack wins over the root's.
        own = _UNSUPPORTED_SUFFIX.get(p.suffix.lower(), "")
        if own and not fw.startswith("unsupported:"):
            fw, proj = "unsupported:" + own, p.parent
        g = groups.setdefault((fw, str(proj)), Group(fw, proj, []))
        g.targets.append(part)
    out = list(groups.values())
    for g in out:
        if g.framework.startswith("unsupported:"):
            g.stack = g.framework.split(":", 1)[1]
            g.marker = _unsupported_marker(g.project)[1]
        elif g.framework != "pytest":
            g.command = _command(g, ws)
    return out


_CARGO_RE = re.compile(r"test result: \w+\. (\d+) passed; (\d+) failed; (\d+) ignored")
_GO_LINE_RE = re.compile(r"^\s*--- (PASS|FAIL|SKIP): ", re.M)
_NODE_RE = {k: re.compile(rf"^\s*[ℹ#] {k} (\d+)", re.M)
            for k in ("tests", "pass", "fail", "skipped", "todo", "cancelled")}
_VITEST_RE = re.compile(r"^\s*Tests\s+(.*)$", re.M)
_JEST_RE = re.compile(r"^Tests:\s+(.*)$", re.M)
_MOCHA_RE = {k: re.compile(rf"^\s*(\d+) {k}\b", re.M)
             for k in ("passing", "failing", "pending")}


def summarise(framework: str, exit_code: Optional[int], output: str) -> dict:
    """passed / failed / errors / skipped / xfailed from a runner's output.

    A non-zero exit with nothing counted is one error (the build or the
    collection failed before a test ran)."""
    out = {"passed": 0, "failed": 0, "errors": 0, "skipped": 0, "xfailed": 0}
    text = str(output or "")
    if framework == "cargo":
        for p, f, i in _CARGO_RE.findall(text):
            out["passed"] += int(p)
            out["failed"] += int(f)
            out["skipped"] += int(i)
    elif framework == "go":
        for kind in _GO_LINE_RE.findall(text):
            out[{"PASS": "passed", "FAIL": "failed", "SKIP": "skipped"}[kind]] += 1
    else:
        node = {k: rx.findall(text) for k, rx in _NODE_RE.items()}
        if node["tests"]:
            out["passed"] = sum(int(x) for x in node["pass"])
            out["failed"] = sum(int(x) for x in node["fail"]) + sum(
                int(x) for x in node["cancelled"])
            out["skipped"] = sum(int(x) for x in node["skipped"]) + sum(
                int(x) for x in node["todo"])
        else:
            line = (_VITEST_RE.findall(text) or _JEST_RE.findall(text) or [""])[-1]
            if line:
                for n, word in re.findall(r"(\d+) (passed|failed|skipped|todo)",
                                          line):
                    key = {"passed": "passed", "failed": "failed"}.get(
                        word, "skipped")
                    out[key] += int(n)
            else:
                m = {k: rx.findall(text) for k, rx in _MOCHA_RE.items()}
                out["passed"] = sum(int(x) for x in m["passing"])
                out["failed"] = sum(int(x) for x in m["failing"])
                out["skipped"] = sum(int(x) for x in m["pending"])
    if exit_code not in (0, None) and not (out["passed"] or out["failed"]):
        out["errors"] = 1
    return out


def status_of(summary: dict, exit_code: Optional[int]) -> str:
    """ok / failed / nothing_ran / error, the run_tests vocabulary.
    0 passed with nothing failed is nothing_ran, never ok."""
    ran = summary.get("passed", 0) + summary.get("failed", 0) + \
        summary.get("errors", 0)
    if summary.get("failed") or (exit_code not in (0, None) and ran):
        return "failed"
    if summary.get("errors"):
        return "error"
    if not summary.get("passed"):
        return "nothing_ran"
    return "ok" if exit_code in (0, None) else "failed"


def refusal_for(workspace, target: str) -> Optional[dict]:
    """The refusal to answer a run_tests call with, or None to run it.

    The ``target``-taking form of ``refusal_for_groups``: plans the target
    and asks the same question of the groups.
    """
    return refusal_for_groups(workspace, plan(workspace, target))


def refusal_for_groups(workspace, groups: list) -> Optional[dict]:
    """The refusal for groups ALREADY planned, or None to run them.

    None when no group is a stack DELFIN cannot run. Otherwise a
    run_tests-shaped refusal that names the stacks but carries NO
    ``summary`` and NO ``exit_code``: nothing was executed, so no pass, no
    failure and no "0 passed" can be read out of it. ``note`` says that in
    words, because a model that reads a count reads a result.

    Split out from ``refusal_for`` because a caller that has already
    planned the targets (the tool dispatch) must ask about the groups it
    holds rather than plan them a second time.

    ONE unsupported group refuses the WHOLE call, deliberately. A target may
    name several groups (a pytest package beside a Make project), and
    running the ones that work would answer with counts for part of the
    target while saying nothing about the part that never ran -- a model
    reads that half-answer as the target's result. ``runs`` therefore names
    every unsupported group with the marker it was found by.

    Pure and fail-closed at the caller: it never runs a runner itself, and
    an unsupported target is never answered with pytest (item 21).
    """
    bad = [g for g in groups if g.framework.startswith("unsupported:")]
    if not bad:
        return None
    ws = Path(str(workspace))
    stacks = list(dict.fromkeys(g.stack for g in bad))
    runs, verbs = [], []
    for g in bad:
        try:
            where = str(g.project.resolve().relative_to(ws.resolve())) or "."
        except (ValueError, OSError):
            where = str(g.project)
        verb = next((v for s, _m, _sfx, v in UNSUPPORTED_STACKS
                     if s == g.stack), "")
        runs.append({"framework": "unsupported", "stack": g.stack,
                     "marker": g.marker, "ran_in": where,
                     "targets": list(g.targets), "suggested_command": verb})
        verbs.append(verb)
    named = ", ".join(s for s in stacks)
    return {
        "status": "unsupported",
        "framework": "unsupported",
        "stack": named if len(stacks) == 1 else "multi",
        "ran_in": runs[0]["ran_in"] if len(runs) == 1 else "multi",
        "runs": runs,
        "suggested_command": "; ".join(v for v in dict.fromkeys(verbs) if v),
        "note": (
            f"unsupported stack ({named}): DELFIN has no test verb for it and "
            "did NOT fall back to pytest, which would have run another "
            "project's suite and reported it as this target's result. "
            "Nothing ran: there is no pass, no failure and no count here. "
            "Recognised from "
            + ", ".join(f"{r['marker'] or r['stack']} in {r['ran_in']}"
                        for r in runs)
            + ". Run the stack's own test verb yourself (suggested_command), "
            "or raise it with the user."),
    }


__all__ = ["Group", "plan", "refusal_for", "refusal_for_groups",
           "summarise", "status_of",
           "UNSUPPORTED_STACKS"]
