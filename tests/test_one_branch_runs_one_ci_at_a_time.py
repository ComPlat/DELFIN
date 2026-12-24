"""A pull request and a dispatch on the same branch share one concurrency group.

GitHub gives a pull_request run the ref refs/pull/N/merge and a
workflow_dispatch run refs/heads/<branch>. Grouped by github.ref, the two
never superseded each other and ran side by side on the same commit, from a
runner pool the whole organisation shares. Each workflow that runs on both
events groups by head repository and branch instead; this evaluates those
group expressions for both events and checks they agree.
"""
from __future__ import annotations

import re
from pathlib import Path

import pytest
import yaml

WORKFLOWS = Path(__file__).resolve().parent.parent / ".github" / "workflows"
BOTH = ("ci.yml", "packaging.yml", "tui.yml", "audit.yml")


def _context(event: str, branch: str, head_repo: str = "ComPlat/DELFIN", pr: int = 7) -> dict:
    ref = f"refs/pull/{pr}/merge" if event == "pull_request" else f"refs/heads/{branch}"
    return {
        "github.workflow": "CI", "github.event_name": event, "github.sha": "abc",
        "github.ref": ref, "github.ref_name": f"{pr}/merge" if event == "pull_request" else branch,
        "github.head_ref": branch if event == "pull_request" else "",
        "github.repository": "ComPlat/DELFIN",
        "github.event.pull_request.head.repo.full_name": head_repo if event == "pull_request" else "",
    }


def _evaluate(expr: str, ctx: dict) -> str:
    """Evaluate the subset of the expression language these groups and the
    jobs' `if:` conditions use."""
    def value(tok: str):
        tok = tok.strip()
        while tok.startswith("(") and tok.endswith(")") and _balanced(tok[1:-1]):
            tok = tok[1:-1].strip()
        parts = _split(tok, "||")
        if len(parts) > 1:
            for part in parts:
                v = value(part)
                if v:
                    return v
            return v
        parts = _split(tok, "&&")
        if len(parts) > 1:
            v = None
            for part in parts:
                v = value(part)
                if not v:
                    return v
            return v
        m = re.fullmatch(r"(.+?)\s*(==|!=)\s*(.+)", tok)
        if m:
            a, b = value(m.group(1)), value(m.group(3))
            return (a == b) if m.group(2) == "==" else (a != b)
        m = re.fullmatch(r"startsWith\((.+)\)", tok)
        if m:
            a, b = (value(x) for x in _split(m.group(1), ","))
            return str(a).lower().startswith(str(b).lower())
        if tok.startswith("!"):
            return not value(tok[1:])
        m = re.fullmatch(r"format\('([^']*)',\s*(.+)\)", tok)
        if m:
            args = [value(a) for a in _split(m.group(2), ",")]
            return re.sub(r"\{(\d+)\}", lambda g: str(args[int(g.group(1))]), m.group(1))
        if tok.startswith("'") and tok.endswith("'"):
            return tok[1:-1]
        return ctx[tok]
    out = ""
    for lit, inner in re.findall(r"([^$]*)(?:\$\{\{(.*?)\}\})?", expr):
        out += lit + (str(value(inner)) if inner else "")
    return out


def _balanced(s: str) -> bool:
    depth = 0
    for ch in s:
        depth += {"(": 1, ")": -1}.get(ch, 0)
        if depth < 0:
            return False
    return depth == 0


def _split(s: str, sep: str) -> list[str]:
    parts, depth, quote, cur, i = [], 0, False, "", 0
    while i < len(s):
        ch = s[i]
        if ch == "'":
            quote = not quote
        if not quote:
            depth += {"(": 1, ")": -1}.get(ch, 0)
            if depth == 0 and s.startswith(sep, i):
                parts.append(cur)
                cur, i = "", i + len(sep)
                continue
        cur += ch
        i += 1
    return parts + [cur]


def _group(name: str) -> str:
    return yaml.safe_load((WORKFLOWS / name).read_text())["concurrency"]["group"]


@pytest.mark.parametrize("name", BOTH)
def test_a_pull_request_and_a_dispatch_on_one_branch_share_a_group(name):
    pr = _evaluate(_group(name), _context("pull_request", "feature/x"))
    dispatch = _evaluate(_group(name), _context("workflow_dispatch", "feature/x"))
    assert pr == dispatch, (name, pr, dispatch)


@pytest.mark.parametrize("name", BOTH)
def test_a_forks_branch_of_the_same_name_has_its_own_group(name):
    fork = _evaluate(_group(name), _context("pull_request", "main", head_repo="someone/DELFIN"))
    ours = _evaluate(_group(name), _context("workflow_dispatch", "main"))
    assert fork != ours, (name, fork)


@pytest.mark.parametrize("name", BOTH)
def test_two_branches_never_share_a_group(name):
    a = _evaluate(_group(name), _context("pull_request", "feature/a", pr=1))
    b = _evaluate(_group(name), _context("pull_request", "feature/b", pr=2))
    assert a != b, (name, a)
