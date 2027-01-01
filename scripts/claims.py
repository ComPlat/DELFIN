#!/usr/bin/env python3
"""The claims ledger: one place for what README, manual and website claim.

    python3 scripts/claims.py render     # write the ledger text into the regions
    python3 scripts/claims.py --check    # fail if a region or the ledger is wrong
    python3 scripts/claims.py measure    # count the claim sentences without evidence

``docs/claims/claims.yaml`` is the only hand-edited place for a claim that
carries a marker. In the documents a claim is a region::

    <!-- claim:ID -->the text<!-- /claim -->

``render`` writes each claim's ``text`` between its markers; nothing outside
a region is touched. ``--check`` is what CI runs, after the pattern of
``scripts/specialist_acceptance.py --check``: it exits 1 when

* a region differs from its ledger text (an edit by hand, or a ledger edit
  that was not rendered),
* a region names an id the ledger does not have, a marker is unclosed,
  nested or closes nothing,
* a ledger claim has no region in a file of its ``used_in``, or a region sits
  in a file its claim does not list,
* a claim has no evidence, or an evidence item does not resolve:
  ``file`` + ``match`` (the file exists in the repository and contains the
  text; the line is resolved and printed, so it cannot drift unseen),
  ``test`` (``tests/x.py::test_name``: the file defines that test) or
  ``artifact`` (a measured record in the repository, not empty) or
  ``count`` + ``value`` (a number the text states, derived from the code:
  ``glob`` counts the files a pattern matches, ``file`` + ``literal``
  counts the entries of a dict, list, tuple or set literal assigned to that
  name at the top of a Python file; the derived number must equal
  ``value``, and ``value`` must appear in the claim text as a numeral or
  a number word, so a change to the code that makes the text false fails),
* ``status`` is not ``measured``, ``built`` or ``planned``; a ``measured``
  claim names no artifact; a ``planned`` claim is not worded as a goal.

``measure`` reuses the D0 claim scanner (``scripts/docs_measure/claim_scan``)
and prints the unevidenced claim sentences of README (R3) and website (W1)
twice: with the ledger regions honoured, and with every marker removed (the
text a reader sees, which is the text the baseline counted). The difference
is listed sentence by sentence. A region whose claim fails ``--check`` does
not count as evidence there.
"""
from __future__ import annotations

import argparse
import ast
import json
import re
import shutil
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
# The tree this script sits in, first on the path (the reason is written out
# in scripts/specialist_acceptance.py): the scanner it reuses is this tree's.
while str(ROOT) in sys.path:
    sys.path.remove(str(ROOT))
sys.path.insert(0, str(ROOT))

from scripts.docs_measure import claim_scan, mdtext  # noqa: E402

LEDGER = "docs/claims/claims.yaml"
#: The documents that may carry claim regions.
TARGETS = ("README.md", "docs/USER_MANUAL.md", "website/index.html",
           "website/framework.html")
STATUSES = ("measured", "built", "planned")
_KEYS = {"id", "text", "status", "evidence", "used_in"}
_EVIDENCE_KINDS = ("file", "test", "artifact", "count")
_ID_RE = re.compile(r"[\w.\-]+")
_GOAL_RE = re.compile(r"\b(being built|planned|aims? to|goal|not yet)\b", re.I)
#: The files the D0 scanner reads for R3 and W1.
_SCANNED = ("README.md", "website/index.html", "website/framework.html",
            "website/content.js")


def load(root: Path) -> list[dict]:
    import yaml
    data = yaml.safe_load((root / LEDGER).read_text(encoding="utf-8"))
    return data if isinstance(data, list) else []


def _inside(root: Path, rel: str) -> "Path | None":
    """``root/rel`` when it stays inside the repository, else None."""
    if not isinstance(rel, str) or not rel or Path(rel).is_absolute():
        return None
    p = (root / rel).resolve()
    try:
        p.relative_to(root.resolve())
    except ValueError:
        return None
    return p


def _test_defined(path: Path, name: str) -> bool:
    tree = ast.parse(path.read_text(encoding="utf-8"))
    parts = name.split("[", 1)[0].split("::")
    body = tree.body
    for i, part in enumerate(parts):
        hit = next((n for n in body if isinstance(
            n, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef))
            and n.name == part), None)
        if hit is None:
            return False
        if i < len(parts) - 1:
            if not isinstance(hit, ast.ClassDef):
                return False
            body = hit.body
    return isinstance(hit, (ast.FunctionDef, ast.AsyncFunctionDef))


_NUMBER_WORDS = ("zero", "one", "two", "three", "four", "five", "six", "seven",
                 "eight", "nine", "ten", "eleven", "twelve", "thirteen",
                 "fourteen", "fifteen", "sixteen", "seventeen", "eighteen",
                 "nineteen", "twenty")


def _literal_len(path: Path, name: str) -> "int | None":
    """Entries of the dict/list/tuple/set literal bound to ``name`` at the
    top level of ``path``; None when there is no such literal. Read with
    ``ast``, so the check needs no import of the package (CI runs it with
    pyyaml alone)."""
    tree = ast.parse(path.read_text(encoding="utf-8"))
    for node in tree.body:
        if isinstance(node, ast.Assign):
            targets, value = node.targets, node.value
        elif isinstance(node, ast.AnnAssign) and node.value is not None:
            targets, value = [node.target], node.value
        else:
            continue
        if not any(isinstance(t, ast.Name) and t.id == name for t in targets):
            continue
        if isinstance(value, ast.Dict):
            return len(value.keys)
        if isinstance(value, (ast.List, ast.Tuple, ast.Set)):
            return len(value.elts)
    return None


def count_of(root: Path, spec: object) -> "tuple[int | None, str]":
    """``(number, problem)`` for a ``count`` evidence item's spec."""
    if not isinstance(spec, dict):
        return None, "count names glob, or file + literal"
    if set(spec) == {"glob"}:
        pattern = str(spec["glob"])
        if not pattern or Path(pattern).is_absolute() or ".." in Path(pattern).parts:
            return None, "count glob must stay inside the repository"
        return sum(1 for p in root.glob(pattern) if p.is_file()), ""
    if set(spec) == {"file", "literal"}:
        p = _inside(root, spec["file"])
        if p is None or not p.is_file() or p.suffix != ".py":
            return None, f"count file {spec['file']!r} not found"
        n = _literal_len(p, str(spec["literal"]))
        if n is None:
            return None, f"{spec['file']} binds no literal {spec['literal']!r}"
        return n, ""
    return None, "count names glob, or file + literal"


def _states(text: str, value: int) -> bool:
    words = [rf"(?<![\w.,]){value}(?![\w]|[.,]\d)"]
    if 0 <= value < len(_NUMBER_WORDS):
        words.append(rf"\b{_NUMBER_WORDS[value]}\b")
    return any(re.search(w, text, re.I) for w in words)


def resolve(root: Path, ev: object, text: str = "") -> "tuple[str, str]":
    """``(where, problem)`` of one evidence item; ``problem`` is "" when it holds.

    ``text`` is the claim's text, which a ``count`` item must state."""
    if not isinstance(ev, dict) or len(set(ev) & set(_EVIDENCE_KINDS)) != 1:
        return repr(ev), "an evidence item names exactly one of file, test, artifact, count"
    if "count" in ev:
        spec = ev["count"]
        where = (f"count {spec.get('glob') or spec.get('file', '?') + ':' + str(spec.get('literal', '?'))}"
                 if isinstance(spec, dict) else f"count {spec!r}")
        value = ev.get("value")
        if not isinstance(value, int) or isinstance(value, bool):
            return where, "a count evidence names the number the text states (value)"
        n, problem = count_of(root, spec)
        if problem:
            return where, problem
        if n != value:
            return where, f"the code counts {n}, the text states {value}"
        if not _states(text, value):
            return where, f"the claim text does not state {value}"
        return where, ""
    if "test" in ev:
        rel, _, name = str(ev["test"]).partition("::")
        p = _inside(root, rel)
        if not rel.startswith("tests/") or p is None or not p.is_file():
            return str(ev["test"]), "test file not found"
        if not name or not _test_defined(p, name):
            return str(ev["test"]), "the file defines no such test"
        return str(ev["test"]), ""
    kind = "file" if "file" in ev else "artifact"
    rel = ev[kind]
    p = _inside(root, rel)
    if p is None or not p.is_file():
        return str(rel), f"{kind} not found in the repository"
    text = p.read_text(encoding="utf-8", errors="replace")
    match = ev.get("match")
    if kind == "file" and not match:
        return str(rel), "a file evidence names the text it points at (match)"
    if match:
        at = text.find(str(match))
        if at < 0:
            return str(rel), f"does not contain {match!r}"
        return f"{rel}:{text.count(chr(10), 0, at) + 1}", ""
    if not text.strip():
        return str(rel), "artifact is empty"
    return str(rel), ""


def ledger_problems(root: Path, claims: list) -> list[str]:
    out: list[str] = []
    seen: set[str] = set()
    for c in claims:
        if not isinstance(c, dict):
            out.append(f"ledger: not a claim: {c!r}")
            continue
        cid = str(c.get("id", ""))
        tag = f"claim {cid or '?'}"
        if not _ID_RE.fullmatch(cid):
            out.append(f"{tag}: id must match {_ID_RE.pattern}")
        if cid in seen:
            out.append(f"{tag}: id used twice")
        seen.add(cid)
        if set(c) - _KEYS:
            out.append(f"{tag}: unknown keys {sorted(set(c) - _KEYS)}")
        if not isinstance(c.get("text"), str) or not c["text"].strip():
            out.append(f"{tag}: no text")
        status = c.get("status")
        if status not in STATUSES:
            out.append(f"{tag}: status {status!r} is not one of {', '.join(STATUSES)}")
        used = c.get("used_in")
        if not isinstance(used, list) or not used or set(used) - set(TARGETS):
            out.append(f"{tag}: used_in must list files of {', '.join(TARGETS)}")
        evidence = c.get("evidence")
        if not isinstance(evidence, list) or not evidence:
            out.append(f"{tag}: no evidence")
            continue
        for ev in evidence:
            where, problem = resolve(root, ev, str(c.get("text", "")))
            if problem:
                out.append(f"{tag}: evidence {where}: {problem}")
        if status == "measured" and not any(
                isinstance(e, dict) and "artifact" in e for e in evidence):
            out.append(f"{tag}: a measured claim names the artifact that measured it")
        if status == "planned" and not _GOAL_RE.search(str(c.get("text", ""))):
            out.append(f"{tag}: a planned claim is worded as a goal "
                       f"({_GOAL_RE.pattern})")
    return out


def render_text(text: str, claims: dict) -> "tuple[str, list[mdtext.ClaimRegion]]":
    """``text`` with every known region's body replaced by its ledger text."""
    regions, _ = mdtext.claim_regions(text)
    out, pos = [], 0
    for r in regions:
        if r.id in claims and isinstance(claims[r.id].get("text"), str):
            out += [text[pos:r.body], claims[r.id]["text"]]
            pos = r.end
    out.append(text[pos:])
    return "".join(out), regions


def check(root: Path) -> list[str]:
    claims_list = load(root)
    out = ledger_problems(root, claims_list)
    claims = {str(c.get("id")): c for c in claims_list if isinstance(c, dict)}
    placed: dict[str, set[str]] = {cid: set() for cid in claims}
    for rel in TARGETS:
        p = root / rel
        if not p.is_file():
            continue
        text = p.read_text(encoding="utf-8")
        _, problems = mdtext.claim_regions(text)
        out += [f"{rel}: {m}" for m in problems]
        rendered, regions = render_text(text, claims)
        for r in regions:
            if r.id not in claims:
                out.append(f"{rel}:{r.line}: claim:{r.id} is not in {LEDGER}")
                continue
            placed[r.id].add(rel)
            if rel not in (claims[r.id].get("used_in") or []):
                out.append(f"{rel}:{r.line}: claim:{r.id} does not list {rel} in used_in")
            if text[r.body:r.end] != claims[r.id].get("text"):
                out.append(f"{rel}:{r.line}: claim:{r.id} differs from the ledger "
                           "(edited by hand, or not rendered)")
    for cid, c in claims.items():
        for rel in c.get("used_in") or []:
            if rel in TARGETS and rel not in placed[cid]:
                out.append(f"claim {cid}: no <!-- claim:{cid} --> region in {rel}")
    return out


def render(root: Path) -> list[str]:
    claims = {str(c.get("id")): c for c in load(root) if isinstance(c, dict)}
    written = []
    for rel in TARGETS:
        p = root / rel
        if not p.is_file():
            continue
        text = p.read_text(encoding="utf-8")
        new, _ = render_text(text, claims)
        if new != text:
            p.write_text(new, encoding="utf-8")
            written.append(rel)
    return written


def _strip(text: str, keep: "set[str] | None") -> str:
    """Remove the markers of every region whose id is not in ``keep`` (all,
    when ``keep`` is None): the text stays, so the scanner reads it."""
    regions, _ = mdtext.claim_regions(text)
    out, pos = [], 0
    for r in regions:
        if keep is not None and r.id in keep:
            continue
        out += [text[pos:r.start], text[r.body:r.end]]
        pos = r.stop
    out.append(text[pos:])
    return "".join(out)


def _scan(root: Path, keep: "set[str] | None") -> dict:
    with tempfile.TemporaryDirectory() as tmp:
        for rel in _SCANNED:
            src = root / rel
            if not src.is_file():
                continue
            dst = Path(tmp) / rel
            dst.parent.mkdir(parents=True, exist_ok=True)
            if rel.endswith(".js"):
                shutil.copyfile(src, dst)
            else:
                dst.write_text(_strip(src.read_text(encoding="utf-8"), keep),
                               encoding="utf-8")
        return claim_scan.measure(Path(tmp))


def measure(root: Path) -> dict:
    claims_list = load(root)
    bad = {m.group(1) for line in check(root)
           for m in [re.search(r"claim[: ]([\w.\-]+)", line)] if m}
    keep = {str(c.get("id")) for c in claims_list if isinstance(c, dict)} - bad
    now, plain = _scan(root, keep), _scan(root, None)
    res: dict = {}
    for metric in ("R3", "W1"):
        ids_now = {r["id"] for r in now[f"{metric}_rows"]}
        ids_plain = {r["id"] for r in plain[f"{metric}_rows"]}
        res[metric] = now[metric]
        res[f"{metric}_without_ledger"] = plain[metric]
        res[f"{metric}_in_ledger"] = [f"{r['where']}: {r['text']}"
                                      for r in plain[f"{metric}_rows"]
                                      if r["id"] not in ids_now]
        res[f"{metric}_new"] = [f"{r['where']}: {r['text']}"
                                for r in now[f"{metric}_rows"]
                                if r["id"] not in ids_plain]
    res["claims"] = len(claims_list)
    res["claims_failing_check"] = sorted(bad & {str(c.get("id")) for c in claims_list
                                                if isinstance(c, dict)})
    return res


def main(argv: "list[str] | None" = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("mode", nargs="?", choices=("render", "measure"))
    ap.add_argument("--check", action="store_true",
                    help="exit 1 if a region or the ledger is wrong; write nothing")
    ap.add_argument("--root", default=str(ROOT),
                    help="repository to work on (a test passes a copy)")
    a = ap.parse_args(argv)
    root = Path(a.root)
    if a.check or a.mode is None:
        problems = check(root)
        for line in problems:
            print(line)
        if problems:
            print(f"{len(problems)} problem(s); fix the ledger or run "
                  "`python3 scripts/claims.py render`", file=sys.stderr)
            return 1
        print(f"claims ledger ok: {len(load(root))} claims, every region "
              "equals the ledger and every evidence item resolves")
        return 0
    if a.mode == "render":
        for rel in render(root):
            print(f"wrote {rel}")
        return 0
    print(json.dumps(measure(root), indent=1, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
