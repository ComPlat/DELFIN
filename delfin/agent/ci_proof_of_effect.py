"""The proof-of-effect block every pull request description carries.

A change lands only with proof that it works, through the real entry path,
in a real run. This module reads the place where a pull request says so --
a ``## Proof of effect`` section of its description (``scratch/PR.md`` for a
swarm lander) -- and checks what can be checked without running anything:

    ## Proof of effect
    - Entry path: `delfin-dev dead-symbols` (delfin/dev_cli.py)
    - Real run: `python -m delfin.dev_cli dead-symbols delfin`
    - Evidence: tests/test_x.py::test_y red on the base, green here; 12 s -> 3 s
    - Artifact: scratch/realrun/summary.md

1. the section exists, and each of the four lines is there with content
   (``Real run`` may be spelled ``Replay``, ``Evidence`` ``Before/after``,
   ``Artifact`` ``Log``);
2. every test the section names (a path whose file name starts ``test_``
   or lies under a ``tests`` directory, with an optional ``::name``) exists
   in the head tree, the ``::name`` as a ``def`` or ``class`` of that file;
3. the section, or one of the tests it names, mentions the changed code:
   a changed file's path, its dotted module name or its stem.

A pull request that changes only documentation and tests (fixtures
included) is exempt by its file list (:func:`is_exempt_path`); so is an
empty range. A merge-train batch (``Batch: #a #b``) is not asked for a
section of its own: each member was checked on its own pull request and by
the train's local gate before the batch was built.

No model call, no test run: two git reads and a few ``git show``. The
section reader is ``ci_prior_art.heading_sections`` (the ``## Prior art``
reader), git goes through ``safe_git``.
"""
from __future__ import annotations

import re
from pathlib import Path
from typing import Callable

from . import safe_git
from .ci_prior_art import CheckError, batch_members, heading_sections

SECTION_TITLE = "proof of effect"
#: The four lines, each with the labels it may carry.
FIELDS = (
    ("entry path", ("entry path",)),
    ("real run", ("real run", "replay")),
    ("evidence", ("evidence", "before/after")),
    ("artifact", ("artifact", "log")),
)
#: Pull requests numbered below this were opened before the rule: the check
#: reports what it finds on them and does not fail. 0 enforces on every one.
ENFORCED_FROM_PR = 0
GIT_TIMEOUT_S = 120
_FIELD_LINE = re.compile(r"^\s*(?:[-*+]\s*)?\**\s*([A-Za-z/ ]+?)\s*\**\s*:\**\s*(.*)$")
_PLACEHOLDER = re.compile(r"^[\s`*_<>.\-]*(?:n/?a|none|todo|tbd|\.\.\.|<[^>]*>)?[\s`*_<>.\-]*$",
                          re.I)
_TEST_ID = re.compile(
    r"(?<![\w./-])((?:[\w.-]+/)*[\w.-]+\.(?:py|tsx?))((?:::[A-Za-z_]\w*(?:\[[^\]\s]*\])?)*)")
_DOC_SUFFIXES = (".md", ".rst")
_STEM_MIN = 4


def is_exempt_path(path: str) -> bool:
    """True for a file whose change needs no proof of effect: documentation
    (``docs/``, ``*.md``, ``*.rst``) and tests with their fixtures (a
    ``tests``/``test`` directory, ``test_*.py``, ``conftest.py``,
    ``*.test.ts``)."""
    return (path.endswith(_DOC_SUFFIXES) or path.startswith("docs/")
            or path.rsplit("/", 1)[-1] == "conftest.py" or _is_test_path(path))


def _is_test_path(path: str) -> bool:
    parts = path.split("/")
    return (parts[-1].startswith("test_") or ".test." in parts[-1]
            or bool({"tests", "test"} & set(parts[:-1])))


def section_text(body: str) -> str | None:
    """Every ``Proof of effect`` section of *body* as one text, None if none."""
    parts = heading_sections(body, SECTION_TITLE)
    if not parts:
        return None
    return "\n".join("\n".join(p) for p in parts)


def fields(section: str) -> dict[str, str]:
    """``{field: value}`` for the four lines the section carries with content.

    A value may continue on the following lines up to the next labelled
    line; a value that is only a placeholder (``n/a``, ``<...>``, ``todo``)
    is no content.
    """
    by_label = {label: key for key, labels in FIELDS for label in labels}
    found: dict[str, list[str]] = {}
    current = None
    for line in section.splitlines():
        m = _FIELD_LINE.match(line)
        key = by_label.get(m.group(1).strip().lower()) if m else None
        if key:
            current = found.setdefault(key, [])
            current.append(m.group(2))
        elif current is not None:
            current.append(line)
    return {key: text for key, lines in found.items()
            if not _PLACEHOLDER.match(text := "\n".join(lines).strip())}


def named_tests(section: str) -> list[tuple[str, list[str]]]:
    """``[(path, [name, ...])]`` for the tests the section names, in order."""
    out: list[tuple[str, list[str]]] = []
    for m in _TEST_ID.finditer(section):
        path = m.group(1)
        if not _is_test_path(path):
            continue
        names = [n.split("[", 1)[0] for n in m.group(2).split("::") if n]
        if (path, names) not in out:
            out.append((path, names))
    return out


def changed_files(root: Path, base: str, head: str) -> list[str]:
    """The files *base*...*head* changes (added, modified or deleted)."""
    r = safe_git.run(["diff", "--name-only", "--no-renames", "-z",
                      f"{base}...{head}"], root, text=False, timeout=GIT_TIMEOUT_S)
    if r.returncode != 0:
        raise CheckError(f"git diff {base}...{head} failed: "
                         f"{r.stderr.decode(errors='replace')[-200:]!r}")
    return sorted(filter(None, r.stdout.decode(errors="replace").split("\0")))


def _show(root: Path, head: str, path: str) -> str | None:
    r = safe_git.run(["show", f"{head}:{path}"], root, timeout=GIT_TIMEOUT_S)
    return r.stdout if r.returncode == 0 else None


def _mentions(text: str, path: str) -> bool:
    """True when *text* names the changed file *path*: its path, its dotted
    module name, or its stem as a whole word (stems of four letters up)."""
    stem = path.rsplit("/", 1)[-1].rsplit(".", 1)[0]
    if path in text:
        return True
    if path.endswith(".py") and path[:-3].replace("/", ".") in text:
        return True
    if stem == "__init__":
        stem = path.rsplit("/", 2)[-2] if "/" in path else stem
    return (len(stem) >= _STEM_MIN
            and re.search(rf"(?<![A-Za-z0-9_]){re.escape(stem)}(?![A-Za-z0-9_])",
                          text) is not None)


def findings(root: Path, base: str, head: str, body: str) -> tuple[list[str], list[str]]:
    """``(failures, info)`` of the description *body* for *base*..*head*."""
    changed = changed_files(root, base, head)
    charged = [p for p in changed if not is_exempt_path(p)]
    if not charged:
        return [], [f"exempt: the range changes only documentation and tests "
                    f"({len(changed)} file(s))"]
    section = section_text(body)
    example = ("'## Proof of effect' with four lines -- 'Entry path:' (the "
               "CLI command, tool, dashboard callback or swarm verb the change "
               "is reached by), 'Real run:' (the command that was run), "
               "'Evidence:' (a measurement before and after, a test id that "
               "was red and is green, or an attack that was blocked), "
               "'Artifact:' (where the log or output lies)")
    if section is None:
        return [f"the description has no {example}"], []
    have = fields(section)
    failures = [f"the Proof of effect section has no '{key.capitalize()}:' line "
                "with content" for key, _ in FIELDS if key not in have]
    haystack = [section]
    tests = named_tests(section)
    for path, names in tests:
        text = _show(root, head, path)
        if text is None:
            failures.append(f"the Proof of effect section names {path}, which "
                            "is not in the tree")
            continue
        haystack.append(text)
        for name in names:
            if not re.search(rf"^\s*(?:async\s+def|def|class)\s+{re.escape(name)}\b",
                             text, re.M):
                failures.append(f"the Proof of effect section names "
                                f"{path}::{name}, and {path} defines no {name}")
    joined = "\n".join(haystack)
    reached = [p for p in charged if _mentions(joined, p)]
    info = [f"proof of effect: {len(tests)} named test(s); the section and "
            f"they mention {len(reached)} of {len(charged)} changed file(s)"]
    if not reached:
        shown = ", ".join(charged[:5]) + (", ..." if len(charged) > 5 else "")
        failures.append("neither the Proof of effect section nor a test it "
                        f"names mentions the changed code ({shown}): name the "
                        "run or the test that reaches it")
    return failures, info


def refusal(root: Path, base: str, body: str, head: str = "HEAD") -> str:
    """Why *body* carries no proof of effect for *base*..*head*, or "".

    The land gate's form of :func:`findings`: one sentence, the first
    failure; a range that cannot be read is a refusal too.
    """
    try:
        failures, _info = findings(Path(root), base, head, body)
    except (CheckError, OSError) as exc:
        return f"the proof of effect could not be checked ({exc})"
    return failures[0] if failures else ""


def check(root: Path, rev_range: str, pr_body: str, pr_title: str = "",
          pr_number: int = 0) -> tuple[int, list[str]]:
    """One check of *rev_range* (``A..B``): ``(exit_code, lines)``, 0 clean,
    1 a finding, 2 could not run."""
    base, sep, head = rev_range.partition("..")
    if not base or not sep or not head or head.startswith("."):
        raise CheckError(f"--range must be A..B, got {rev_range!r}")
    members = batch_members(pr_title, pr_body)
    if members:
        return 0, ["proof-of-effect check: batch of "
                   + " ".join(f"#{n}" for n in members)
                   + "; each member carries its own section and was checked "
                   "on its own pull request"]
    try:
        failures, lines = findings(root, base, head, pr_body)
    except CheckError as exc:
        return 2, [f"proof-of-effect check: {exc}"]
    except OSError as exc:
        return 2, [f"proof-of-effect check: could not run: {type(exc).__name__}: {exc}"]
    if failures and 0 < pr_number < ENFORCED_FROM_PR:
        lines += [f"WARN: {line}" for line in failures]
        lines.append(f"proof-of-effect check: #{pr_number} was opened before "
                     f"the rule (#{ENFORCED_FROM_PR}); reported, not failed")
        return 0, lines
    lines += [f"FAIL: {line}" for line in failures]
    if failures:
        lines.append(f"proof-of-effect check: {len(failures)} finding(s)")
        return 1, lines
    lines.append("proof-of-effect check: the description proves its effect "
                 "or the change is exempt")
    return 0, lines


def run(root: Path, rev_range: str, pr_body: str,
        emit: Callable[[str], None] = print, pr_title: str = "",
        pr_number: int = 0) -> int:
    """``check`` plus printing: the CLI's whole body."""
    code, lines = check(root, rev_range, pr_body, pr_title, pr_number)
    for line in lines:
        emit(line)
    return code


__all__ = ["ENFORCED_FROM_PR", "FIELDS", "changed_files", "check", "fields",
           "findings", "is_exempt_path", "named_tests", "refusal", "run",
           "section_text"]
