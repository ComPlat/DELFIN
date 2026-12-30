"""Every answer key is re-derived from the code before a bank is used.

An item names where its truth lives (``key_from``):

* ``{"py": "<expression>"}`` -- evaluated in a child interpreter with the
  tree under test first on ``sys.path`` and the helpers of :data:`_EVAL`
  (``text``, ``grep1``, ``toml``, ``ctl``, ``spec``, ``D``); its ``str()``
  must match one of the item's ``accept`` patterns (M3: the ``truth``
  variant's pattern);
* ``{"grep": "<path>", "pattern": "<regex>"}`` -- the pattern must match
  the file; its first group, when it has one, must match ``accept`` too.

A key may never come from the text under test: a ``grep`` into README,
``docs/`` or ``website/`` is refused, and so is a ``py`` expression that reads
one (statically by :func:`_py_doc_read`, and at run time by the audit hook in
:data:`_EVAL` that refuses any open of a document path). A doc that is wrong
then loses points instead of defining the truth (MEASURE rule 3).
"""
from __future__ import annotations

import ast
import json
import re
import subprocess
import sys
import tempfile
from pathlib import Path

_DOC_PREFIXES = ("README", "docs/", "website/")

_EVAL = r'''
import ast, json, os, re, sys, tomllib
from pathlib import Path
ROOT = Path(sys.argv[1])
sys.path.insert(0, str(ROOT))
_DOC_PREFIXES = ("README", "docs/", "website/")

def _doc_rel(path):
    """The document-relative path when ``path`` is a file under test-of-truth
    docs (README*, docs/, website/, any .md), else None."""
    try:
        real = os.path.realpath(os.fspath(path))
        root = os.path.realpath(str(ROOT))
    except (TypeError, ValueError, OSError):
        return None
    if not (real == root or real.startswith(root + os.sep)):
        return None
    rel = os.path.relpath(real, root).replace(os.sep, "/")
    return rel if (rel.startswith(_DOC_PREFIXES) or rel.endswith(".md")) else None

def _doc_in_command(text):
    """The document path a command string names, else None.

    Tokens are checked as real paths first (the root-relative document is
    reported), then by their doc prefix / .md suffix for a path that does
    not exist yet or came through a shell expansion.
    """
    for piece in re.findall(r"[^\s'\"]+", text):
        rel = _doc_rel(piece)
        if rel:
            return rel
    for p in _DOC_PREFIXES:
        for m in re.finditer(r"(?:^|[\s'\"=])([^\s'\"]*?" + re.escape(p) + r"[^\s'\"]*)", text):
            cand = m.group(1).lstrip("./")
            if cand.startswith(p) or cand.endswith(".md"):
                return cand
    m = re.search(r"[^\s'\"]*\.md\b", text)
    return m.group(0).lstrip("./") if m else None

def _refuse_doc_read(event, args):
    if event == "open" and args:
        p = args[0]
        if isinstance(p, (str, bytes, os.PathLike)):
            if isinstance(p, bytes):
                p = p.decode("utf-8", "replace")
            rel = _doc_rel(p)
            if rel:
                raise PermissionError("key read from a document (" + rel + ")")
    elif event in ("subprocess.Popen", "os.posix_spawn", "os.exec", "os.system"):
        if event == "os.system":
            toks = [args[0] if args else ""]
        elif event == "subprocess.Popen":
            a = args[1]
            toks = [a] if isinstance(a, str) else list(a or [])
        elif event == "os.posix_spawn":
            toks = list(args[1] or [])
        else:
            toks = list(args)
        for tok in toks:
            if isinstance(tok, bytes):
                tok = tok.decode("utf-8", "replace")
            if isinstance(tok, list):
                tok = " ".join(str(x) for x in tok)
            if isinstance(tok, str):
                doc = _doc_in_command(tok)
                if doc:
                    raise PermissionError("key read from a document (" + doc + ")")

sys.addaudithook(_refuse_doc_read)

def text(rel):
    return (ROOT / rel).read_text(encoding="utf-8", errors="replace")

def grep1(rel, pattern):
    m = re.search(pattern, text(rel), re.M | re.S)
    return m.group(1) if m and m.groups() else (m.group(0) if m else "")

def toml(*path):
    d = tomllib.loads(text("pyproject.toml"))
    for p in path:
        d = d[p]
    return d

def ctl(key):
    """The value a new CONTROL.txt (``delfin --define``) means for ``key``.

    The line of the shipped head when it writes one; otherwise the old head's
    line, which stays the default every file reads for a key it does not write
    (delfin.config.CONTROL_TEMPLATE = define.OLD_TEMPLATE).
    """
    tree = ast.parse(text("delfin/define.py"))
    consts = {t.id: n.value.value for n in tree.body if isinstance(n, ast.Assign)
              for t in n.targets if isinstance(t, ast.Name)
              and isinstance(n.value, ast.Constant)}
    heads = ([consts["NEW_TEMPLATE"], consts["TEMPLATE"]] if consts.get("NEW_TEMPLATE_READY")
             else [consts["TEMPLATE"]])
    for tmpl in heads:
        m = re.search(r"^" + re.escape(key) + r"\s*=(.*)$", tmpl, re.M)
        if m:
            return m.group(1).strip()
    return None

def spec(key):
    """The default the CONTROL validator applies when ``key`` is absent."""
    from delfin.common.control_validator import CONTROL_FIELD_SPECS
    return next(s.default for s in CONTROL_FIELD_SPECS if s.name == key)

def D():
    from delfin.user_settings import DEFAULT_SETTINGS
    return DEFAULT_SETTINGS

out = {}
for iid, expr in json.loads(sys.stdin.read()).items():
    try:
        out[iid] = ["ok", str(eval(expr))]
    except BaseException as exc:
        out[iid] = ["error", type(exc).__name__ + ": " + str(exc)[:200]]
print("@@KEYS@@" + json.dumps(out))
'''


def _patterns(item: dict) -> list[str]:
    if "variants" in item:
        return [item["variants"][item["truth"]]]
    return item["accept"]


def _is_doc_path(rel: str) -> bool:
    return rel.startswith(_DOC_PREFIXES) or rel.endswith(".md")


def _py_doc_read(expr: str) -> str:
    """The document a ``py`` expression names when it reads one, else ``""``.

    Static half of the guard: looks at the path argument of a read call
    (``text``, ``grep1``, ``open``, ``read_text``, ``Path``, ``subprocess``)
    and returns it when it names a document path. The runtime audit hook in
    :data:`_EVAL` is the authoritative layer and also catches spellings this
    scan cannot see (runtime-built strings, imports, shell reads).
    """
    try:
        tree = ast.parse(expr, mode="eval")
    except SyntaxError:
        return ""
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        fname = getattr(node.func, "id", "") or getattr(node.func, "attr", "")
        if fname not in ("text", "grep1", "open", "read_text", "read_bytes",
                         "read", "Path", "run", "Popen", "check_output", "system"):
            continue
        arg = node.args[0] if node.args else next(
            (kw.value for kw in node.keywords if kw.arg in ("file", "path")), None)
        if arg is None:
            continue
        # the path itself, or a command list's tokens (["cat", "docs/x.md"])
        cands = [arg] + (list(arg.elts) if isinstance(arg, (ast.List, ast.Tuple)) else [])
        for sub in cands:
            if isinstance(sub, ast.Constant) and isinstance(sub.value, str) \
                    and _is_doc_path(sub.value):
                return sub.value
    return ""


def verify(root: Path, bank: dict) -> list[str]:
    """Problems with the bank's keys; empty when every key is derived and holds."""
    problems: list[str] = []
    exprs: dict[str, str] = {}
    for item in bank["items"]:
        src = item.get("key_from") or {}
        iid = item["id"]
        if "py" in src:
            doc = _py_doc_read(src["py"])
            if doc:
                problems.append(f"{iid}: key read from a document ({doc})")
                continue
            exprs[iid] = src["py"]
        elif "grep" in src:
            rel = src["grep"]
            if rel.startswith(_DOC_PREFIXES) or rel.endswith(".md"):
                problems.append(f"{iid}: key read from a document ({rel})")
                continue
            path = root / rel
            if not path.is_file():
                problems.append(f"{iid}: {rel} does not exist")
                continue
            m = re.search(src["pattern"], path.read_text(encoding="utf-8", errors="replace"), re.M | re.S)
            if not m:
                problems.append(f"{iid}: pattern not found in {rel}")
            elif m.groups() and not any(re.search(p, m.group(1) or "", re.I) for p in _patterns(item)):
                problems.append(f"{iid}: code says {m.group(1)!r}, key does not accept it")
        elif "positioning" in src:
            # W2 only: its key is the positioning text by definition (MEASURE W2).
            ref = bank.get("positioning_file", "")
            if bank.get("metric") != "W2":
                problems.append(f"{iid}: a positioning key is allowed for W2 only")
            elif not ref or not Path(ref).is_file() or \
                    src["positioning"] not in Path(ref).read_text(encoding="utf-8"):
                problems.append(f"{iid}: positioning text {src['positioning']!r} not found")
        else:
            problems.append(f"{iid}: no key_from")
    if exprs:
        with tempfile.TemporaryDirectory() as tmp:
            res = subprocess.run([sys.executable, "-c", _EVAL, str(root.resolve())],
                                 input=json.dumps(exprs), capture_output=True, text=True,
                                 timeout=600, cwd=tmp)
        line = next((ln for ln in res.stdout.splitlines() if ln.startswith("@@KEYS@@")), None)
        if line is None:
            return problems + ["key evaluation failed: " + res.stderr[-500:]]
        values = json.loads(line[len("@@KEYS@@"):])
        items = {it["id"]: it for it in bank["items"]}
        for iid, (status, value) in values.items():
            if status != "ok":
                problems.append(f"{iid}: {value}")
            elif not any(re.search(p, value, re.I) for p in _patterns(items[iid])):
                problems.append(f"{iid}: code says {value[:120]!r}, key does not accept it")
    return problems
