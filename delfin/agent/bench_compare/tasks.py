"""The task set: repository tasks mined from landed fixes, and the chemistry slot.

A repository task is a pull request merge of this repository whose change
touches source and test files, and for which at least one test of the
changed test files fails on the merge's first parent (with the merge's test
files laid over it) and passes on the merge. :func:`candidates` lists such
merges from the history alone (cheap); :func:`verify` runs the tests on
both trees in the land gate's cage and keeps the candidates with a
fail-to-pass test (costly, one pytest run of the hidden files per side).

What a task holds, and where:

* the MANIFEST row (:func:`manifest_row`): id, parent and fix sha, hidden
  test files, fail-to-pass and pass-to-pass case ids, difficulty, the
  statement. The manifest sits in the store the operator names, outside the
  repository and outside every agent's cage;
* the HIDDEN files: the fix's version of every changed path under
  ``tests/`` (the test files and their fixtures), in
  ``<store>/hidden/<task id>/``, and the paths the fix deleted there;
* the statement is built from the pull request's title and summary with
  code and line references removed (paths kept), plus the test file the checker
  runs and the names the hidden tests import that the parent lacks
  (:func:`new_symbols`). It carries no code of the fix. ``statement_source``
  says it was written by this function, so a person can review it.

Chemistry tasks share the manifest; their fields are
:data:`CHEM_TASK_FIELDS`, checked by :func:`check_chem_task`. The content
comes later.
"""
from __future__ import annotations

import ast
import json
import re
import shutil
import subprocess
from pathlib import Path
from typing import Iterable, Optional

from . import snapshot
from .cage_paths import remove

#: A merge subject naming one pull request: a direct merge onto main or a
#: merge into a batch branch. ``batch/`` branches themselves are not tasks.
_SUBJECT = re.compile(r"^Merge (?:pull request )?#(\d+) (?:from [\w.-]+/|\()([\w./-]+?)[) ]")
#: Branch prefixes a fix lands from.
FIX_PREFIXES = ("fix/", "land/", "sec/")
#: The source-change size bounds a candidate must fit (lines added + deleted).
MAX_SOURCE_LINES = 400
MAX_SOURCE_FILES = 8
#: Difficulty by source lines changed: easy up to the first, medium to the second.
DIFFICULTY = ((15, "easy"), (60, "medium"))

#: The fields of a chemistry task, with what each holds. ``checker`` and
#: ``inputs`` are paths inside the task's hidden directory; ``expected``
#: maps a quantity to its value, ``tolerance`` the same keys to the allowed
#: absolute deviation; ``workspace`` is ``"empty"`` or ``"snapshot"``.
CHEM_TASK_FIELDS = {
    "id": "chem-<slug>",
    "kind": "chemistry",
    "statement": "the request, as a chemist would put it",
    "workspace": "empty | snapshot",
    "parent": "the repository sha when workspace is snapshot, else empty",
    "inputs": "files copied into the workspace (paths in the hidden directory)",
    "checker": "script in the hidden directory: reads the workspace, prints one JSON object",
    "expected": "quantity -> value",
    "tolerance": "quantity -> allowed absolute deviation",
    "difficulty": "easy | medium | hard",
}


def check_chem_task(row: dict) -> list[str]:
    """The problems of one chemistry manifest row (empty: it is well formed)."""
    out = [f"missing {k}" for k in CHEM_TASK_FIELDS if k not in row]
    if row.get("kind") != "chemistry":
        out.append("kind is not chemistry")
    if not re.fullmatch(r"chem-[a-z0-9-]{1,60}", str(row.get("id", ""))):
        out.append("id is not chem-<slug>")
    if row.get("workspace") not in ("empty", "snapshot"):
        out.append("workspace is neither empty nor snapshot")
    exp, tol = row.get("expected") or {}, row.get("tolerance") or {}
    if not isinstance(exp, dict) or not isinstance(tol, dict) or set(exp) != set(tol):
        out.append("expected and tolerance must name the same quantities")
    if row.get("difficulty") not in ("easy", "medium", "hard"):
        out.append("difficulty is not easy, medium or hard")
    return out


def _git(repo, *args, timeout=600) -> str:
    from delfin.agent import safe_git
    r = safe_git.run(list(args), str(repo), timeout=timeout)
    if r.returncode != 0:
        raise RuntimeError(f"git {args[0]} failed: {(r.stderr or '')[-300:]!r}")
    return r.stdout


def is_test_path(path: str) -> bool:
    """Whether *path* belongs to the test tree (hidden from the agent)."""
    return path.startswith("tests/")


def _is_test_file(path: str) -> bool:
    name = path.rsplit("/", 1)[-1]
    return is_test_path(path) and name.startswith("test_") and name.endswith(".py")


def candidates(repo, ref: str = "origin/main", *, since: str = "",
               limit: int = 0) -> list[dict]:
    """Fix merges of *ref* with a source and a test change within the size
    bounds, newest first; each ``{pr, branch, parent, fix, subject, tests,
    hidden, deleted, source_files, source_lines}``. No test is run here."""
    args = ["log", "--merges", "--format=%H %P%x09%s", ref]
    if since:
        args.insert(2, f"--since={since}")
    out: list[dict] = []
    seen_pr: set = set()
    for line in _git(repo, *args).splitlines():
        shas, _, subject = line.partition("\t")
        parts = shas.split()
        m = _SUBJECT.match(subject)
        if len(parts) < 3 or not m or not m.group(2).startswith(FIX_PREFIXES):
            continue
        pr = int(m.group(1))
        if pr in seen_pr:
            continue
        fix, parent = parts[0], parts[1]
        numstat = _git(repo, "diff", "--numstat", "--no-renames", parent, fix)
        status = _git(repo, "diff", "--name-status", "--no-renames", parent, fix)
        changed = {}
        for row in numstat.splitlines():
            a, d, path = row.split("\t", 2)
            changed[path] = 0 if a == "-" else int(a) + int(d)
        deleted = sorted(r.split("\t", 1)[1] for r in status.splitlines()
                         if r.startswith("D\t") and is_test_path(r.split("\t", 1)[1]))
        tests = sorted(p for p in changed if _is_test_file(p) and p not in deleted)
        source = {p: n for p, n in changed.items()
                  if p.startswith("delfin/") and p.endswith(".py")}
        if not tests or not source:
            continue
        lines = sum(source.values())
        if lines > MAX_SOURCE_LINES or len(source) > MAX_SOURCE_FILES:
            continue
        seen_pr.add(pr)
        out.append({"pr": pr, "branch": m.group(2), "parent": parent, "fix": fix,
                    "subject": subject, "tests": tests,
                    "hidden": sorted(p for p in changed if is_test_path(p) and p not in deleted),
                    "deleted": deleted, "source_files": sorted(source),
                    "source_lines": lines})
        if limit and len(out) >= limit:
            break
    return out


def difficulty(source_lines: int) -> str:
    for bound, name in DIFFICULTY:
        if source_lines <= bound:
            return name
    return "hard"


def _module_names(tree: Path, module: str) -> Optional[set]:
    """Top-level names *module* defines or imports in *tree*, or None when
    the module does not exist there."""
    base = tree / Path(*module.split("."))
    for f in (base.with_suffix(".py"), base / "__init__.py"):
        if f.is_file():
            try:
                mod = ast.parse(f.read_text(encoding="utf-8", errors="replace"))
            except SyntaxError:
                return set()
            names = set()
            for node in mod.body:
                if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
                    names.add(node.name)
                elif isinstance(node, (ast.Assign, ast.AnnAssign)):
                    for t in (node.targets if isinstance(node, ast.Assign) else [node.target]):
                        for n in ast.walk(t):
                            if isinstance(n, ast.Name):
                                names.add(n.id)
                elif isinstance(node, (ast.Import, ast.ImportFrom)):
                    names.update((a.asname or a.name).split(".")[0] for a in node.names)
            if base.is_dir():
                names.update(p.stem for p in base.glob("*.py"))
                names.update(p.name for p in base.iterdir() if (p / "__init__.py").is_file())
            return names
    return None


def new_symbols(test_sources: Iterable[str], parent_tree: Path) -> list[str]:
    """``module.name`` the hidden tests use from ``delfin`` that the parent
    tree does not have: a module that does not exist, or a name it lacks
    (``from M import name`` and ``alias.name`` of an imported module)."""
    missing: set = set()
    for src in test_sources:
        try:
            mod = ast.parse(src)
        except SyntaxError:
            continue
        alias: dict = {}
        for node in ast.walk(mod):
            if isinstance(node, ast.ImportFrom) and node.module and node.level == 0 \
                    and node.module.split(".")[0] == "delfin":
                names = _module_names(parent_tree, node.module)
                for a in node.names:
                    sub = _module_names(parent_tree, f"{node.module}.{a.name}")
                    if names is None:
                        missing.add(node.module)
                    elif a.name not in names and sub is None:
                        missing.add(f"{node.module}.{a.name}")
                    if sub is not None or (names is not None and a.name in names):
                        alias[a.asname or a.name] = f"{node.module}.{a.name}"
            elif isinstance(node, ast.Import):
                for a in node.names:
                    if a.name.split(".")[0] == "delfin":
                        if _module_names(parent_tree, a.name) is None:
                            missing.add(a.name)
                        if a.asname:
                            alias[a.asname] = a.name
        for node in ast.walk(mod):
            if isinstance(node, ast.Attribute) and isinstance(node.value, ast.Name) \
                    and node.value.id in alias:
                module = alias[node.value.id]
                names = _module_names(parent_tree, module)
                if names is not None and node.attr not in names \
                        and not node.attr.startswith("__") \
                        and _module_names(parent_tree, f"{module}.{node.attr}") is None:
                    missing.add(f"{module}.{node.attr}")
    return sorted(m for m in missing if not m.rsplit(".", 1)[-1].startswith("__"))


_CODE_BLOCK = re.compile(r"```.*?```", re.S)
_LINE_SUFFIX = re.compile(r"(?<=\.(?:py|md|sh|js|ts))(?::\d+(?:-\d+)?|#L\d+(?:-L?\d+)?)")
_SPAN = re.compile(r"`([^`]*)`")
_LINEREF = re.compile(r"\bL?\d+-\d+\b|\bline \d+\b")
_DROP_LINE = re.compile(r"^\s*(?:[+-]{3} |@@|diff --git|Co-Authored-By|Generated with|Signed-off-by)",
                        re.I)


def clean_summary(body: str, limit: int = 1200) -> str:
    """The summary of a pull request body with code and line references
    removed: its summary section (or the text up to the first test or
    verification section); fenced code and diff lines gone; a code span kept
    only when it is a bare name or path; a path kept without its line."""
    text = str(body or "")
    summary = re.search(r"^#+\s*summary\s*$(.*?)(?=^#+\s|\Z)", text, re.I | re.M | re.S)
    if summary:
        text = summary.group(1)
    cut = re.search(r"^#+\s*(test|verification|how (it was )?tested|proof|checks?)\b",
                    text, re.I | re.M)
    if cut:
        text = text[:cut.start()]
    text = _CODE_BLOCK.sub(" ", text)
    text = _SPAN.sub(lambda m: m.group(1) if re.fullmatch(r"[\w./:#-]{1,120}", m.group(1))
                     else "", text)
    lines = []
    for line in text.splitlines():
        if _DROP_LINE.match(line) or re.match(r"^\s*#+\s", line):
            continue
        line = _LINEREF.sub("", _LINE_SUFFIX.sub("", line)).rstrip()
        lines.append(line)
    out = re.sub(r"\n{3,}", "\n\n", "\n".join(lines)).strip()
    return out[:limit].rsplit(" ", 1)[0] if len(out) > limit else out


def statement(title: str, body: str, tests: list[str], symbols: list[str]) -> str:
    """The task statement every arm is given (see the module)."""
    title = re.sub(r"^\s*(fix|sec|land)(\([^)]*\))?:\s*", "", str(title or "")).strip()
    parts = [title or "Fix the defect described below.", ""]
    summary = clean_summary(body)
    if summary:
        parts += [summary, ""]
    parts.append("Hidden tests check the change. They will replace these files in the "
                 "workspace: " + ", ".join(tests) + ".")
    if symbols:
        parts.append("The hidden tests use these names, which do not exist yet: "
                     + ", ".join(symbols) + ".")
    parts.append("Change the source code so that the described behaviour holds. Changes to "
                 "files under tests/ and to test configuration are discarded before checking. "
                 "There is no network access besides the model.")
    return "\n".join(parts).strip() + "\n"


def pr_text(repo, pr: int, cache: Path) -> dict:
    """``{title, body}`` of pull request *pr*, read once through ``gh`` and
    kept in *cache*."""
    cache.mkdir(parents=True, exist_ok=True)
    f = cache / f"{int(pr)}.json"
    if f.is_file():
        return json.loads(f.read_text())
    r = subprocess.run(["gh", "pr", "view", str(int(pr)), "--json", "title,body"],
                       cwd=str(repo), capture_output=True, text=True, timeout=60)
    got = json.loads(r.stdout) if r.returncode == 0 and r.stdout.strip() else {
        "title": "", "body": ""}
    f.write_text(json.dumps(got))
    return got


def task_id(cand: dict) -> str:
    return f"pr{int(cand['pr'])}"


def verify(repo, cand: dict, store: Path, *, python: str, pack_dir: Optional[Path] = None,
           timeout: int = 900) -> Optional[dict]:
    """Run the candidate's hidden test files on its parent and its fix tree;
    return its manifest row when a fail-to-pass test exists, else None.
    Writes the hidden files under ``<store>/hidden/<id>/``."""
    from .grade import run_tests
    tid = task_id(cand)
    work = store / "work" / tid
    remove(work)
    work.mkdir(parents=True)
    hidden = store / "hidden" / tid
    try:
        fix_tree, parent_tree = work / "fix", work / "parent"
        snapshot.tree_of(repo, cand["fix"], fix_tree)
        snapshot.tree_of(repo, cand["parent"], parent_tree)
        remove(hidden)
        (hidden / "files").mkdir(parents=True)
        for rel in cand["hidden"]:
            dst = hidden / "files" / rel
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(fix_tree / rel, dst)
        (hidden / "deleted.json").write_text(json.dumps(cand["deleted"]))
        overlay(parent_tree, hidden)
        red, red_line = run_tests(parent_tree, cand["tests"], python=python, timeout=timeout)
        green, green_line = run_tests(fix_tree, cand["tests"], python=python, timeout=timeout)
        f2p = sorted(k for k, v in green.items() if v == "ok" and red.get(k) in ("fail", None))
        p2p = sorted(k for k, v in green.items() if v == "ok" and red.get(k) == "ok")
        if not f2p:
            return None
        symbols = new_symbols([(fix_tree / t).read_text(errors="replace") for t in cand["tests"]],
                              work / "parent")
        text = pr_text(repo, cand["pr"], store / "prs")
        mentions = bool(pack_dir) and any(_pack_mentions(pack_dir, s.rsplit(".", 1)[-1])
                                          for s in symbols)
        return manifest_row(cand, statement(text.get("title") or cand["branch"],
                                            text.get("body") or "", cand["tests"], symbols),
                            f2p, p2p, symbols, mentions,
                            {"parent": red_line, "fix": green_line})
    finally:
        remove(work)


def _pack_mentions(pack_dir: Path, name: str) -> bool:
    if len(name) < 6:
        return False
    r = subprocess.run(["grep", "-rlF", "--", name, str(pack_dir)], capture_output=True,
                       text=True, timeout=120)
    return bool(r.stdout.strip())


def manifest_row(cand: dict, text: str, f2p: list, p2p: list, symbols: list,
                 pack_mentions: bool, verified: dict) -> dict:
    return {"id": task_id(cand), "kind": "repo", "pr": cand["pr"], "branch": cand["branch"],
            "parent": cand["parent"], "fix": cand["fix"], "statement": text,
            "statement_source": "auto", "hidden_tests": cand["tests"],
            "hidden_files": cand["hidden"], "deleted": cand["deleted"],
            "fail_to_pass": f2p, "pass_to_pass": p2p,
            "difficulty": difficulty(cand["source_lines"]),
            "source_lines": cand["source_lines"], "source_files": cand["source_files"],
            "new_symbols": symbols, "pack_mentions_fix": pack_mentions, "verified": verified}


def overlay(tree: Path, hidden: Path) -> None:
    """Lay the hidden files of a task over *tree* and remove what it deleted."""
    files = hidden / "files"
    for src in sorted(files.rglob("*")):
        if src.is_file() and not src.is_symlink():
            dst = tree / src.relative_to(files)
            if dst.is_dir() and not dst.is_symlink():
                remove(dst)
            elif dst.is_symlink() or dst.exists():
                dst.unlink()
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(src, dst)
    deleted = hidden / "deleted.json"
    for rel in (json.loads(deleted.read_text()) if deleted.is_file() else []):
        p = tree / rel
        if p.is_symlink() or p.is_file():
            p.unlink()


def freeze(rows: list[dict], store: Path, pack_dir: Optional[Path] = None,
           repo=".") -> list[dict]:
    """The manifest as it is fixed before the first trial: every repository
    row's statement rebuilt from its cached pull request text with the
    current statement rules (no test is run again), dunder names dropped
    from its new symbols, and every chemistry row checked."""
    out = []
    for r in rows:
        r = dict(r)
        if r.get("kind") == "chemistry":
            bad = check_chem_task(r)
            if bad:
                raise ValueError(f"{r.get('id')}: " + "; ".join(bad))
            out.append(r)
            continue
        symbols = [s for s in r.get("new_symbols") or []
                   if not s.rsplit(".", 1)[-1].startswith("__")]
        text = pr_text(repo, r["pr"], store / "prs")
        r["new_symbols"] = symbols
        r["statement"] = statement(text.get("title") or r["branch"], text.get("body") or "",
                                   r["hidden_tests"], symbols)
        if pack_dir is not None:
            r["pack_mentions_fix"] = any(_pack_mentions(pack_dir, s.rsplit(".", 1)[-1])
                                         for s in symbols)
        out.append(r)
    return out


#: The three parts of a task set and the share of tasks each gets.
#: ``compare`` is for the parity measurement alone; ``selection`` is where a
#: harness-improvement loop may choose among candidates; ``vault`` confirms a
#: winner and is read by no agent (see :func:`split`).
SPLIT_SHARES = (("compare", 0.5), ("selection", 0.3), ("vault", 0.2))


_CHAINS: dict = {}


def landing_merge(repo, fix: str, ref: str = "origin/main") -> str:
    """The first-parent commit of *ref* that brought *fix* in: tasks that
    landed in the same merge (one batch) are neighbours. Found by bisection
    on *ref*'s first-parent chain (holding *fix* is monotone along it)."""
    from delfin.agent import safe_git
    key = (str(repo), ref)
    if key not in _CHAINS:
        _CHAINS[key] = _git(repo, "rev-list", "--first-parent", "--reverse", ref).split()
    chain = _CHAINS[key]

    def holds(sha: str) -> bool:
        return safe_git.run(["merge-base", "--is-ancestor", fix, sha], str(repo)).returncode == 0

    lo, hi = 0, len(chain) - 1
    if not chain or not holds(chain[hi]):
        return fix
    while lo < hi:
        mid = (lo + hi) // 2
        if holds(chain[mid]):
            hi = mid
        else:
            lo = mid + 1
    return chain[lo]


def split_groups(rows: list[dict], landing: dict) -> list[list[dict]]:
    """Tasks joined into groups that must stay in one part: the same landing
    merge (one batch onto main) or the same fix commit. A shared source file
    does not join two groups: transitively, the few hub modules most fixes
    touch put nearly every task into one group (measured on the first set:
    5 groups for 50 tasks). :func:`file_overlap` reports it instead."""
    parent = list(range(len(rows)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    seen: dict = {}
    for i, r in enumerate(rows):
        keys = [("land", landing.get(r["id"], r.get("fix", ""))), ("fix", r.get("fix", ""))]
        for k in keys:
            if k in seen:
                parent[find(i)] = find(seen[k])
            else:
                seen[k] = i
    groups: dict = {}
    for i, r in enumerate(rows):
        groups.setdefault(find(i), []).append(r)
    return list(groups.values())


def split(rows: list[dict], landing: dict, *, salt: str, exposed=()) -> dict[str, list[dict]]:
    """The task set cut into :data:`SPLIT_SHARES`, group by group
    (:func:`split_groups`), so no landing merge, fix commit or source file
    has tasks in two parts. Groups are placed in the order of
    ``sha256(salt + smallest id)``, each into the part furthest below its
    share. A group holding an *exposed* task (one an arm has already been
    run on) goes to ``compare``: its outcome has been seen."""
    import hashlib
    exposed = set(exposed)
    total = len(rows)
    parts: dict = {name: [] for name, _ in SPLIT_SHARES}
    share = dict(SPLIT_SHARES)
    groups = split_groups(rows, landing)
    groups.sort(key=lambda g: hashlib.sha256((salt + min(r["id"] for r in g)).encode())
                .hexdigest())
    for g in groups:
        if exposed & {r["id"] for r in g}:
            name = "compare"
        else:
            name = min(parts, key=lambda n: (len(parts[n]) - share[n] * total) / share[n])
        parts[name].extend(g)
    for name in parts:
        parts[name].sort(key=lambda r: r["id"])
    return parts


def file_overlap(parts: dict) -> dict:
    """Per pair of parts, the source files tasks of both change."""
    files = {n: {f for r in rows for f in r.get("source_files") or []}
             for n, rows in parts.items()}
    names = list(parts)
    return {f"{a}/{b}": sorted(files[a] & files[b])
            for i, a in enumerate(names) for b in names[i + 1:]}


def list_digest(rows: list[dict]) -> str:
    """sha256 of a part's task ids, one per line, sorted."""
    import hashlib
    return hashlib.sha256("".join(f"{r['id']}\n" for r in sorted(rows, key=lambda r: r["id"]))
                          .encode()).hexdigest()


def load_manifest(path) -> list[dict]:
    return [json.loads(line) for line in Path(path).read_text().splitlines() if line.strip()]


def select(rows: list[dict], n: int) -> list[dict]:
    """*n* tasks spread over the difficulties, round robin, in manifest order."""
    by: dict = {}
    for r in rows:
        by.setdefault(r.get("difficulty", "hard"), []).append(r)
    order = [d for d in ("easy", "medium", "hard") if d in by]
    out: list = []
    while len(out) < n and any(by[d] for d in order):
        for d in order:
            if by[d] and len(out) < n:
                out.append(by[d].pop(0))
    return out
