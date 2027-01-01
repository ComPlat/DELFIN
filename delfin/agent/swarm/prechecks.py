"""Pre-checks: review defect classes answered from the diff and the AST
plus the regex breadth measure (``delfin/agent/swarm/precheck_regex.py``:
``regex-broader`` -- a changed pattern hits more text over a deterministic
negative corpus and ``PR.md`` claims no hits; ``regex-superlinear`` -- the
matching time grows super-linearly, or the timing subprocess times out).

The final review of swarm pull requests kept refusing the same few shapes, each
of which a reader of the diff can decide without running anything. Answered
here, in the land check, before the cage and before any test run, a builder
gets them back in seconds instead of from a final reviewer:

``stale-pin``
    A test reads a product module's SOURCE text (``read_text`` on a
    ``delfin/**.py`` path, or ``inspect.getsource``) and asserts that a string
    is in it (``"x" in src``, ``src.index("x")``); the bundle removed that
    string from that file. The finding names where the string lives now, when
    another module has it (it moved). Only files the bundle changes can make a
    pin stale, so only pins on those files are read.
``git-identity``
    A test the bundle adds or changes runs ``git commit`` in a scratch
    repository -- a ``["git", ..., "commit"]`` argv, or a helper DEFINED in the
    same file that runs git, called with ``"commit"`` -- and the file names no
    git identity anywhere (``-c user.name=``, ``GIT_AUTHOR_NAME`` and the like,
    a ``[user]`` config). It passes where the host has one and fails on a CI
    runner, which has none. Helpers imported from another file are not read:
    the identity is that file's to set.
``base-import`` (a note, see :data:`BLOCKING`)
    A test file the bundle CREATES imports, at module level and unguarded, a
    ``delfin`` module (or a name of one) that the base does not have. On the
    base the file cannot be collected, so its tests never run there and
    "red on the base" is not measured. The hint is the guarded import the
    repository already uses.

``path-compare`` is a NOTE, not a finding (it never blocks): an added line in
``delfin/agent`` that compares a path-named value with a guard-named
collection in a function that calls no normaliser (``resolve``,
``expanduser``, ``normpath``, ...). Text on one side and a resolved path on
the other compare unequal for the same file; but whether the two sides are
already normalised upstream is not decidable from one function, so it stays a
note the reviewer reads.

Every reader is fail-closed through the caller: an exception reaches
``landcheck.run``, which records the class NOT MEASURED.
"""
from __future__ import annotations

import ast
import re

#: Which classes block a landing. A class downgraded to a note is still
#: reported in ``result["prechecks"]`` with ``blocking`` False, never dropped.
#: ``base-import`` is a note: the land check itself decides such a file --
#: a collection error for a module or name the bundle adds is recorded red on
#: the base (``land_base.absent_on_base``), and before that it was reported
#: NOT MEASURED -- so the early hint must not refuse the landing a second time.
BLOCKING = {"stale-pin": True, "git-identity": True, "base-import": False,
            "path-compare": False, "regex-broader": True,
            "regex-superlinear": True}

#: Spellings that give a scratch repository an identity.
_IDENTITY = re.compile(r"user\.name|user\.email|GIT_(?:AUTHOR|COMMITTER)_(?:NAME|EMAIL)"
                       r"|\[user\]|['\"]EMAIL['\"]")
_SUBPROCESS = {"run", "call", "check_call", "check_output", "Popen"}
_PIN_CALLS = {"index", "rindex"}
_NORMALISERS = {"resolve", "realpath", "abspath", "normpath", "expanduser",
                "expandvars", "normcase", "relative_to", "relpath", "samefile",
                "is_relative_to"}
_PATHISH = re.compile(r"(?:^|_)(?:path|paths|rel|file|target|dest|dst)(?:$|_)", re.I)
_GUARDISH = re.compile(r"protect|guard|deny|denied|allow|forbid|block|measure"
                       r"|frozen|readonly|read_only", re.I)


def run(wt, base: str, rev: str = "HEAD") -> list[dict]:
    """Every pre-check finding and note on ``base...rev``, sorted.

    Output: ``[{cls, file, line, text, blocking}]``; ``text`` is the sentence a
    builder acts on.
    """
    from . import landcheck as lc
    changed = lc.changed_paths(wt, base, rev)
    from . import precheck_regex
    out = (stale_pins(wt, base, rev, changed)
           + missing_identity(wt, base, rev, changed)
           + base_imports(wt, base, rev)
           + unnormalised_compares(wt, base, rev, changed)
           + precheck_regex.regex_breadth(wt, base, rev, changed))
    for f in out:
        f["blocking"] = BLOCKING[f["cls"]]
    return sorted(out, key=lambda f: (f["file"], f["line"], f["cls"]))


def lines(result: dict) -> list[str]:
    """The blocking sentences of ``result["prechecks"]``, for the lander."""
    return [f"{f['file']}:{f['line']} {f['text']}"
            for f in result.get("prechecks") or [] if f.get("blocking")]


# -- shared readers -----------------------------------------------------------


def _text(wt, rev: str, path: str) -> str | None:
    """``path`` at ``rev``, or None when ``rev`` has no such file."""
    from . import landcheck as lc
    r = lc._git(["cat-file", "-e", f"{rev}:{path}"], wt)
    if r.returncode != 0:
        return None
    return lc._show(wt, rev, path)


def _texts(wt, rev: str, paths) -> dict[str, str]:
    """``{path: text}`` of ``paths`` at ``rev``, in one batch read."""
    from delfin.agent.quality import rev_blobs
    want = set(paths)
    if not want:
        return {}
    return {p: data.decode("utf-8", "replace")
            for p, data in rev_blobs(wt, rev, lambda p: p in want)}


def _grep(wt, rev: str, needles, paths: str, *, fixed=True) -> set[str]:
    """Files under ``paths`` at ``rev`` containing any of ``needles``."""
    from . import landcheck as lc
    needles = [n for n in needles if n]
    if not needles:
        return set()
    args = ["grep", "-l", "-F" if fixed else "-E"]
    for n in needles:
        args += ["-e", n]
    r = lc._git([*args, rev, "--", paths], wt)
    if r.returncode not in (0, 1):
        raise RuntimeError(f"git grep at {rev} failed: {(r.stderr or '')[-200:]!r}")
    return {line.split(":", 1)[1] for line in (r.stdout or "").splitlines() if ":" in line}


def _tree_paths(wt, rev: str, prefix: str = "delfin/") -> frozenset[str]:
    from . import landcheck as lc
    r = lc._git(["ls-tree", "-r", "--name-only", rev, "--", prefix], wt)
    if r.returncode != 0:
        raise RuntimeError(f"git ls-tree {rev} failed: {(r.stderr or '')[-200:]!r}")
    return frozenset((r.stdout or "").splitlines())


def _module_file(dotted: str, paths) -> str:
    """The repository file of module ``dotted``, or "" when ``paths`` has none."""
    rel = dotted.replace(".", "/")
    for cand in (rel + ".py", rel + "/__init__.py"):
        if cand in paths:
            return cand
    return ""


def _parse(src: str):
    try:
        return ast.parse(src)
    except (SyntaxError, ValueError):
        return None


# -- 1. a source pin the bundle made stale --------------------------------------


def stale_pins(wt, base: str, rev: str, changed: list[str]) -> list[dict]:
    product = [p for p in changed if p.startswith("delfin/") and p.endswith(".py")]
    if not product:
        return []
    names = sorted({p.rsplit("/", 1)[-1] for p in product})
    readers = _grep(wt, rev, ["read_text", "read_bytes", "open(", "getsource"], "tests")
    files = (_grep(wt, rev, names, "tests") & readers) | _grep(wt, rev, ["getsource"], "tests")
    sources = _texts(wt, rev, {f for f in files if f.endswith(".py")})
    out: list[dict] = []
    texts: dict[tuple[str, str], str | None] = {}

    def text(r: str, p: str) -> str | None:
        if (r, p) not in texts:
            texts[(r, p)] = _text(wt, r, p)
        return texts[(r, p)]

    rev_paths = _tree_paths(wt, rev)
    for test, src in sorted(sources.items()):
        tree = _parse(src)
        if tree is None:
            continue
        for line, read, pins in _pins(tree, product, rev_paths):
            now = [text(rev, p) or "" for p in read]
            was = [text(base, p) or "" for p in read]
            gone = [s for s in pins
                    if not any(s in t for t in now) and any(s in t for t in was)]
            if not gone:
                continue
            moved = sorted(_grep(wt, rev, gone[:1], "delfin") - set(read))
            where = (f"it now lives in {', '.join(moved[:3])}" if moved else
                     "no module has it any more")
            out.append({"cls": "stale-pin", "file": test, "line": line,
                        "text": (f"pins the source text of {', '.join(read)}, which no "
                                 f"longer contains {gone[0]!r} on this branch; {where}. "
                                 f"Point the read at the module that has it, or pin "
                                 f"the behaviour instead of the text")})
    return out


def _pins(tree, product: list[str], rev_paths) -> list[tuple[int, list[str], list[str]]]:
    """``(line, files read, pinned strings)`` per test function that pins
    a string in the source text of a changed product file."""
    imports = _imported(tree)
    module_taint = _taint(tree.body, {}, imports, product, rev_paths)
    out = []
    scopes = [n for n in ast.walk(tree)
              if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef))]
    for fn in scopes:
        taint = _taint(fn.body, dict(module_taint), imports, product, rev_paths)
        if not taint:
            continue
        found: dict[tuple[str, ...], list[str]] = {}
        for node in ast.walk(fn):
            got = _pinned(node, taint)
            if got:
                read, s = got
                found.setdefault(read, []).append(s)
        for read, pins in found.items():
            out.append((fn.lineno, list(read), pins))
    return out


def _pinned(node, taint) -> tuple[tuple[str, ...], str] | None:
    """``(files, string)`` when ``node`` asserts a string is in tainted text."""
    if (isinstance(node, ast.Compare) and len(node.ops) == 1
            and isinstance(node.ops[0], ast.In)
            and isinstance(node.left, ast.Constant) and isinstance(node.left.value, str)):
        read = _tainted(node.comparators[0], taint)
        if read and len(node.left.value.strip()) >= 3:
            return read, node.left.value
    if (isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute)
            and node.func.attr in _PIN_CALLS and node.args
            and isinstance(node.args[0], ast.Constant)
            and isinstance(node.args[0].value, str)):
        read = _tainted(node.func.value, taint)
        if read and len(node.args[0].value.strip()) >= 3:
            return read, node.args[0].value
    return None


def _tainted(expr, taint) -> tuple[str, ...]:
    """The files whose text ``expr`` is: a tainted name or a slice of one."""
    while isinstance(expr, ast.Subscript):
        expr = expr.value
    if isinstance(expr, ast.Name):
        return tuple(taint.get(expr.id, ()))
    return ()


def _taint(body, taint: dict, imports: dict, product, rev_paths) -> dict:
    """Names bound, in statement order, to source text of a changed file."""
    for stmt in body:
        for node in ast.walk(stmt) if not isinstance(
                stmt, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)) else ():
            if not isinstance(node, (ast.Assign, ast.AnnAssign)) or node.value is None:
                continue
            read = set(_reads(node.value, imports, product, rev_paths))
            for name in ast.walk(node.value):
                if isinstance(name, ast.Name) and name.id in taint:
                    read |= set(taint[name.id])
            if not read:
                continue
            targets = node.targets if isinstance(node, ast.Assign) else [node.target]
            for t in targets:
                if isinstance(t, ast.Name):
                    taint[t.id] = tuple(sorted(read))
    return taint


def _reads(expr, imports: dict, product, rev_paths) -> list[str]:
    """The changed product files whose source text ``expr`` reads."""
    out: list[str] = []
    for node in ast.walk(expr):
        if not isinstance(node, ast.Call):
            continue
        f = node.func
        name = f.attr if isinstance(f, ast.Attribute) else getattr(f, "id", "")
        if name in ("read_text", "read_bytes", "open"):
            tail = _path_tail(node)
            out += [p for p in product if tail and (p == tail or p.endswith("/" + tail))]
        elif name == "getsource" and node.args:
            out += [p for p in [_source_of(node.args[0], imports, rev_paths)]
                    if p in product]
    return out


def _path_tail(call) -> str:
    """The ``dir/file.py`` a read names: its string parts joined by ``/``."""
    consts = sorted((n.lineno, n.col_offset, n.value.strip("/")) for n in ast.walk(call)
                    if isinstance(n, ast.Constant) and isinstance(n.value, str))
    parts = [c[2] for c in consts]
    for i, part in enumerate(parts):
        if not part.endswith(".py"):
            continue
        # The ``.py`` part and the directory parts written just before it
        # (``ROOT / "delfin" / "agent" / "cli.py"`` or one ``"a/b.py"``).
        j = i
        while j > 0 and re.fullmatch(r"[A-Za-z_][\w/]*", parts[j - 1]):
            j -= 1
        joined = "/".join(parts[j:i + 1])
        if "/" in joined:
            return joined
    return ""


def _imported(tree) -> dict[str, str]:
    """``{local name: dotted target}`` of every ``delfin`` import in the file."""
    out: dict[str, str] = {}
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for a in node.names:
                if a.name.startswith("delfin"):
                    out[a.asname or a.name] = a.name
        elif isinstance(node, ast.ImportFrom) and (node.module or "").startswith("delfin"):
            for a in node.names:
                out[a.asname or a.name] = f"{node.module}.{a.name}"
    return out


def _source_of(arg, imports: dict, rev_paths) -> str:
    """The file ``inspect.getsource(arg)`` reads, when it is decidable."""
    chain: list[str] = []
    while isinstance(arg, ast.Attribute):
        chain.insert(0, arg.attr)
        arg = arg.value
    if not isinstance(arg, ast.Name) or arg.id not in imports:
        return ""
    dotted = ".".join([imports[arg.id], *chain])
    # The longest prefix that is a module; the rest is a name defined in it.
    parts = dotted.split(".")
    for i in range(len(parts), 0, -1):
        path = _module_file(".".join(parts[:i]), rev_paths)
        if path:
            return path if i >= len(parts) - 1 else ""
    return ""


# -- 2. a scratch repository without a git identity ---------------------------


def missing_identity(wt, base: str, rev: str, changed: list[str]) -> list[dict]:
    from . import landcheck as lc
    tests = [p for p in changed if p.startswith("tests/") and p.endswith(".py")]
    if not tests:
        return []
    conftest = _text(wt, rev, "tests/conftest.py") or ""
    if _IDENTITY.search(conftest):
        return []
    added = lc.added_lines(wt, base, rev)
    new = lc._new_paths(wt, base, rev)
    out = []
    for path, src in sorted(_texts(wt, rev, tests).items()):
        tree = _parse(src)
        if tree is None or _IDENTITY.search(src) or _helper_import(tree):
            continue
        hits = [n for n in _commits(tree) if path in new or n in (added.get(path) or ())]
        if hits:
            out.append({"cls": "git-identity", "file": path, "line": hits[0],
                        "text": ("runs `git commit` in a scratch repository and names "
                                 "no git identity: it passes where the host has one and "
                                 "fails on a CI runner, which has none. Pass "
                                 "`-c user.name=... -c user.email=...` to git, or set "
                                 "GIT_AUTHOR_NAME/EMAIL and GIT_COMMITTER_NAME/EMAIL "
                                 "in the test's environment")})
    return out


def _commits(tree) -> list[int]:
    """Lines that RUN ``git commit``: a subprocess call whose argv is a
    ``["git", ..., "commit", ...]`` literal or a ``"git ... commit"`` string,
    or a call of a git-running helper defined in this file with ``"commit"``.
    A command string a test hands to a gate or a classifier is not run, and
    is not counted."""
    runners = {fn.name for fn in ast.walk(tree)
               if isinstance(fn, (ast.FunctionDef, ast.AsyncFunctionDef))
               and any(_runs_git(c) for c in ast.walk(fn) if isinstance(c, ast.Call))}
    if any(_runs_git(c) and _env_given(c) for c in ast.walk(tree)
           if isinstance(c, ast.Call)):
        return []                 # an environment is handed in: it may name one
    out = []
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        if _runs_git(node) and not _env_given(node):
            first = node.args[0]
            if isinstance(first, ast.Constant):
                if re.match(r"git\b[^\n|;&]*\scommit\b", first.value):
                    out.append(node.lineno)
            elif _argv_commits(first.elts):
                out.append(node.lineno)
        elif (isinstance(node.func, ast.Name) and node.func.id in runners
              and any(isinstance(a, ast.Constant) and a.value == "commit"
                      for a in node.args)):
            out.append(node.lineno)
    return sorted(set(out))


def _env_given(call) -> bool:
    """``env=`` that is not the host's own environment passed through."""
    for kw in call.keywords:
        if kw.arg == "env":
            return ast.unparse(kw.value) not in ("os.environ", "None")
    return False


def _helper_import(tree) -> bool:
    """The file imports from another test module, whose fixtures or helpers
    may set the identity (read there, not here)."""
    for node in tree.body:
        root = (node.module or "").split(".")[0] if isinstance(node, ast.ImportFrom) else ""
        if isinstance(node, ast.ImportFrom) and (
                node.level or root.startswith(("test", "conftest"))
                or (root.startswith("_") and root != "__future__")):
            return True
    return False


def _argv_commits(elts) -> bool:
    vals = [e.value if isinstance(e, ast.Constant) else None for e in elts]
    return bool(vals) and vals[0] == "git" and "commit" in vals


def _runs_git(call) -> bool:
    """A subprocess call whose argv starts with ``"git"``."""
    f = call.func
    name = f.attr if isinstance(f, ast.Attribute) else getattr(f, "id", "")
    if name not in _SUBPROCESS or not call.args:
        return False
    first = call.args[0]
    if isinstance(first, (ast.List, ast.Tuple)) and first.elts:
        head = first.elts[0]
        return isinstance(head, ast.Constant) and head.value == "git"
    return (isinstance(first, ast.Constant) and isinstance(first.value, str)
            and first.value.startswith("git "))


# -- 5. a new test file the base cannot import --------------------------------


def base_imports(wt, base: str, rev: str) -> list[dict]:
    from . import landcheck as lc
    new = [p for p in lc._new_paths(wt, base, rev)
           if p.startswith("tests/") and p.endswith(".py")
           and p.rsplit("/", 1)[-1].startswith("test_")]
    if not new:
        return []
    at_base = _tree_paths(wt, base)
    out = []
    for path in sorted(new):
        tree = _parse(_text(wt, rev, path) or "")
        if tree is None:
            continue
        for node in tree.body:            # module level, outside try/if
            missing = _missing(node, wt, base, at_base)
            if missing:
                out.append({"cls": "base-import", "file": path, "line": node.lineno,
                            "text": (f"imports {missing} at module level, which the base "
                                     f"does not have: on the base this file cannot be "
                                     f"collected (pytest exits before any test runs), so "
                                     f"'red on the base' is never measured. Guard it: "
                                     f"`try: from ... import ...` / `except ImportError:` "
                                     f"bind a stand-in, so each test fails on the base "
                                     f"for its own reason")})
                break
    return out


def _missing(node, wt, base: str, at_base) -> str:
    """The ``delfin`` module or name ``node`` imports that ``base`` lacks."""
    if isinstance(node, ast.Import):
        for a in node.names:
            if a.name.startswith("delfin.") and not _module_file(a.name, at_base):
                return a.name
        return ""
    if not isinstance(node, ast.ImportFrom) or node.level or not (
            node.module or "").startswith("delfin"):
        return ""
    mod = _module_file(node.module, at_base)
    if not mod:
        return node.module
    if mod.endswith("__init__.py") or any(a.name == "*" for a in node.names):
        # A package: a submodule it lacks is decidable; a name its
        # ``__init__`` may build at import time is not, so it is left alone.
        for a in node.names:
            sub = f"{node.module}.{a.name}"
            if (not _module_file(sub, at_base) and mod.endswith("__init__.py")
                    and not _defines(_text(wt, base, mod) or "", a.name)
                    and a.name != "*"):
                return sub
        return ""
    src = _text(wt, base, mod) or ""
    for a in node.names:
        if not _defines(src, a.name):
            return f"{node.module}.{a.name}"
    return ""


def _defines(src: str, name: str) -> bool:
    """True unless ``src`` decidably binds no module-level ``name``."""
    tree = _parse(src)
    if tree is None:
        return True
    for node in ast.walk(tree):
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)) and node.name == "__getattr__":
            return True
        if isinstance(node, ast.ImportFrom) and any(a.name == "*" for a in node.names):
            return True
    if name in {n.id for n in ast.walk(tree) if isinstance(n, ast.Name)
                and isinstance(n.ctx, ast.Store)}:
        return True
    for node in ast.walk(tree):
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            if node.name == name:
                return True
        elif isinstance(node, (ast.Import, ast.ImportFrom)):
            if any((a.asname or a.name.split(".")[0]) == name for a in node.names):
                return True
    return False


# -- 3. a guarded path compared as text (note) --------------------------------


def unnormalised_compares(wt, base: str, rev: str, changed: list[str]) -> list[dict]:
    from . import landcheck as lc
    files = [p for p in changed if p.startswith("delfin/agent/") and p.endswith(".py")]
    if not files:
        return []
    added = lc.added_lines(wt, base, rev)
    out = []
    for path in files:
        mine = added.get(path) or set()
        tree = _parse(_text(wt, rev, path) or "") if mine else None
        if tree is None:
            continue
        for fn in ast.walk(tree):
            if not isinstance(fn, (ast.FunctionDef, ast.AsyncFunctionDef)):
                continue
            if any(_attr_or_name(c.func) in _NORMALISERS or
                   _attr_or_name(c.func).startswith(("_norm", "norm", "_resolve", "_canon"))
                   for c in ast.walk(fn) if isinstance(c, ast.Call)):
                continue
            for node in ast.walk(fn):
                if (isinstance(node, ast.Compare) and node.lineno in mine
                        and len(node.ops) == 1
                        and isinstance(node.ops[0], (ast.In, ast.NotIn))
                        and _PATHISH.search(_attr_or_name(node.left))
                        and _GUARDISH.search(_attr_or_name(node.comparators[0]))):
                    out.append({"cls": "path-compare", "file": path, "line": node.lineno,
                                "text": (f"compares {_attr_or_name(node.left)!r} with "
                                         f"{_attr_or_name(node.comparators[0])!r} as text, "
                                         f"and {fn.name}() normalises neither side "
                                         f"(resolve/expanduser/normpath): another spelling "
                                         f"of the same file would pass the guard")})
    return out


def _attr_or_name(node) -> str:
    if isinstance(node, ast.Attribute):
        return node.attr
    if isinstance(node, ast.Name):
        return node.id
    if isinstance(node, ast.Call):
        return _attr_or_name(node.func)
    return ""
