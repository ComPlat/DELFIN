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
``docs/`` or ``website/`` is refused. A doc that is wrong then loses points
instead of defining the truth (MEASURE rule 3).
"""
from __future__ import annotations

import json
import re
import subprocess
import sys
import tempfile
from pathlib import Path

_DOC_PREFIXES = ("README", "docs/", "website/")

_EVAL = r'''
import ast, json, re, sys, tomllib
from pathlib import Path
ROOT = Path(sys.argv[1])
sys.path.insert(0, str(ROOT))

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


def verify(root: Path, bank: dict) -> list[str]:
    """Problems with the bank's keys; empty when every key is derived and holds."""
    problems: list[str] = []
    exprs: dict[str, str] = {}
    for item in bank["items"]:
        src = item.get("key_from") or {}
        iid = item["id"]
        if "py" in src:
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
