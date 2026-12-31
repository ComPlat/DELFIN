"""Prior art: what a bundle builds that main may already have.

The most frequent reason a swarm pull request went back for rework was a
second, weaker copy of a mechanism main already had (a cleanup that re-built
``dashboard/branch_cleanup.py`` without its undo log, a reachability ratchet
that repeated a stricter test). A brief that says "search first" was not
enough, so the land stage measures it: every function or class the bundle
ADDS to ``delfin/`` is compared with every one main already has, and a close
match must be named in ``scratch/PR.md`` under ``## Prior art`` with the
reason it is not reused. The search is mechanical (names and the literals a
body uses), never a model's judgement, so two runs on one branch agree.

Signals, any one suffices, counting only RARE name parts and literals
(:func:`rarity`; a part or literal most definitions use names no mechanism):

* the NAME: two or more rare name parts shared and a Jaccard index of at
  least 0.5;
* the BODY: three or more rare string literals shared, at least a third of
  the smaller set -- the git verbs, flags and file names a body hands on are what
  two implementations of one mechanism have in common;
* the same public name in another module whose body shares a rare literal.

A definition the bundle deletes from main is not prior art for the one it
adds: that is a move (the scrub split moved ``_redact_tool_result`` out of
``api_client``) or a rename, not a copy.

Prior art of this module: ``delfin.agent.exists_first`` asks the same
question while a session writes, over the workspace's top-level functions
(``git grep``); this one asks it at the land stage over two git revisions,
methods included, and adds the body-literal signal. Its name splitter is
``exists_first.words``; its revision reader is ``quality.rev_blobs``.
"""

from __future__ import annotations

import ast
import re

from delfin.agent.exists_first import words

#: Name parts that say nothing about what a function is for.
_STOP = frozenset({
    "a", "an", "the", "of", "to", "in", "on", "for", "by", "and", "or", "is",
    "get", "set", "make", "do", "run", "one", "all", "new", "from", "with",
    "as", "at", "it", "its", "be", "no", "not", "if", "test", "py", "self",
})

#: Names too generic for "the same name" to mean the same mechanism.
_GENERIC = frozenset({
    "main", "run", "load", "save", "read", "write", "parse", "build", "check",
    "render", "apply", "report", "start", "stop", "close", "open", "reset",
    "update", "result", "handle", "call", "configure_parser", "to_dict",
    "from_dict", "as_dict", "available", "describe", "summary", "status",
    # measured as noise on merged bundles (review of #1094): same name, one
    # shared literal, different jobs
    "build_parser", "format_report", "load_record",
})

_MIN_BODY_LINES = 4


def name_parts(name: str) -> frozenset[str]:
    """The meaningful parts of a name: ``exists_first.words`` (the one
    identifier splitter), without the words that name no purpose."""
    return frozenset(w for w in words(name) if w not in _STOP and len(w) > 1)


def _literals(node: ast.AST) -> frozenset[str]:
    """The short string constants a body uses, its docstring excluded."""
    body = getattr(node, "body", [])
    skip = None
    if body and isinstance(body[0], ast.Expr) and isinstance(
            getattr(body[0], "value", None), ast.Constant):
        skip = body[0].value
    return frozenset(
        n.value for n in ast.walk(node)
        if isinstance(n, ast.Constant) and isinstance(n.value, str)
        and n is not skip and 2 <= len(n.value) <= 40 and "\n" not in n.value)


def definitions(path: str, source: str) -> dict[str, dict]:
    """Every module-level function/class and method in ``source``, by qualname.

    Output: ``{qualname: {"path", "line", "name", "parts", "literals", "lines"}}``.
    A file that does not parse has no definitions (its own suites report it).
    """
    try:
        tree = ast.parse(source)
    except (SyntaxError, ValueError):
        return {}
    return definitions_tree(path, tree)


def definitions_tree(path: str, tree: ast.AST) -> dict[str, dict]:
    """The records of :func:`definitions` for an ALREADY-PARSED ``tree``.

    The parse is the caller's: a check that needs both the definitions and
    something else from the same file (the CI check also reads its environment
    flags) parses once and asks both, instead of twice. Same records, same
    fields, same order.
    """
    out: dict[str, dict] = {}

    def add(node, prefix: str) -> None:
        qual = f"{prefix}{node.name}"
        out[qual] = {"path": path, "line": node.lineno, "name": node.name,
                     "qualname": qual, "parts": name_parts(node.name),
                     "kind": "class" if isinstance(node, ast.ClassDef) else "def",
                     "literals": _literals(node),
                     "lines": (node.end_lineno or node.lineno) - node.lineno + 1}

    defs = (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)
    for node in getattr(tree, "body", []):
        if isinstance(node, defs):
            add(node, "")
            if isinstance(node, ast.ClassDef):
                for inner in node.body:
                    if isinstance(inner, (ast.FunctionDef, ast.AsyncFunctionDef)):
                        add(inner, f"{node.name}.")
    return out


def _jaccard(a: frozenset, b: frozenset) -> float:
    return len(a & b) / len(a | b) if a | b else 0.0


#: A name part or literal used by more definitions than this says nothing
#: about which mechanism a definition is (``utf-8``, ``result``, ``off``):
#: measured on main 2026-12-07, these made 27-60 candidates per merged bundle.
RARE_PARTS = 25
RARE_LITERALS = 12


def rarity(existing: dict[str, dict]) -> tuple[dict, dict]:
    """How many existing definitions use each name part and each literal."""
    parts: dict[str, int] = {}
    lits: dict[str, int] = {}
    for d in existing.values():
        for p in d["parts"]:
            parts[p] = parts.get(p, 0) + 1
        for x in d["literals"]:
            lits[x] = lits.get(x, 0) + 1
    return parts, lits


def _telling(literal: str) -> bool:
    """A literal that can name a mechanism: one with a letter or a digit.

    ``'<='``, ``'=='``, ``'": '`` are operators and punctuation every
    comparison table or emitter spells the same way; measured 2026-12-31 on
    the last 40 merged pull requests, a version ``compare`` "resembled" an
    integer and an expression comparator through them alone.
    """
    return any(ch.isalnum() for ch in literal)


def _role_free(new: dict, old: dict) -> tuple[frozenset, frozenset]:
    """The name parts of two CLASSES without the role word they share last.

    ``RandomSampleStrategy`` and ``RandomMutationStrategy`` are two members
    of one strategy family, not one mechanism: the shared final part names
    the interface both implement. Functions keep every part
    (``standard_state_correction_kcal`` / ``standard_state_shift_kcal`` is
    one computation). Two names whose other parts are the SAME keep the
    role word: ``CacheStrategy`` in two modules is one class twice, not two
    members of a family.
    """
    a, b = new["parts"], old["parts"]
    if new.get("kind") == old.get("kind") == "class":
        wa, wb = words(new["name"]), words(old["name"])
        if wa and wb and wa[-1] == wb[-1] and a - {wa[-1]} != b - {wb[-1]}:
            a, b = a - {wa[-1]}, b - {wb[-1]}
    return a, b


def resemblance(new: dict, old: dict, df: tuple[dict, dict] = ({}, {})) -> str:
    """Why ``new`` resembles ``old``, as a short clause, or ``""``.

    Only RARE name parts and literals count (``df`` from :func:`rarity`): two
    bodies that both decode ``utf-8`` are not one mechanism. Only like kinds
    are compared: a class record carries every literal of every method, so a
    small function "resembled" a large class whose attribute names it reads
    (``AgentEngine``); the class's methods are records of their own and are
    compared with functions there.
    """
    if new["name"].startswith("__") or old["name"].startswith("__"):
        return ""
    if new.get("kind", "def") != old.get("kind", "def"):
        return ""
    parts_df, lits_df = df
    rare_p = lambda s: frozenset(x for x in s if parts_df.get(x, 0) <= RARE_PARTS)
    rare_l = lambda s: frozenset(x for x in s if lits_df.get(x, 0) <= RARE_LITERALS
                                 and _telling(x))
    a, b = (rare_p(x) for x in _role_free(new, old))
    shared = a & b
    if len(shared) >= 2 and _jaccard(a, b) >= 0.5:
        return "name shares " + ", ".join(sorted(shared))
    la, lb = rare_l(new["literals"]), rare_l(old["literals"])
    lits = la & lb
    # Overlap with the SMALLER set, not Jaccard: a new function that does what
    # an existing one does plus its own reporting has many literals of its own
    # (sprawl.apply_plan against branch_cleanup.delete: 4 rare shared, Jaccard
    # 0.1, overlap 0.4 -- the case this check exists for, #1090).
    if len(lits) >= 3 and len(lits) / max(1, min(len(la), len(lb))) >= 0.34:
        return "body uses " + ", ".join(repr(x) for x in sorted(lits)[:5])
    # The same public name in another module, with a body that shares at
    # least one rare literal: one mechanism under two addresses.
    if new["name"] == old["name"] and not new["name"].startswith("_") \
            and new["name"] not in _GENERIC and lits:
        return "same name, body uses " + ", ".join(repr(x) for x in sorted(lits)[:3])
    return ""


def candidates(added: dict[str, dict], existing: dict[str, dict],
               moved: frozenset[str] = frozenset(), *, per_def: int = 3) -> list[dict]:
    """The existing definitions each added one resembles, closest first.

    ``added`` and ``existing`` map ``"path::qualname"`` to :func:`definitions`
    records; ``moved`` holds the keys of existing definitions the bundle
    deletes (a move is not prior art). A definition shorter than
    ``_MIN_BODY_LINES`` is too small to be a mechanism and is not compared.

    The pair set is filtered through an inverted index of the RARE name parts
    and literals of the existing side (an exact filter: :func:`resemblance`
    returns "" unless it shares a rare part or >= 3 rare literals, and every
    such shared token is an index entry, so no pair that could match is ever
    skipped -- measured identical to the full scan on the 20-commit range of
    2026-12-28: 259 pairs both ways, 0.5 s against 190 s). The verdict on
    every pair is still :func:`resemblance`'s; the index only decides which
    pairs it is asked about.
    """
    out: list[dict] = []
    df = rarity(existing)
    parts_df, lits_df = df
    rare_part = lambda s: parts_df.get(s, 0) <= RARE_PARTS
    rare_lit = lambda s: lits_df.get(s, 0) <= RARE_LITERALS
    part_ix: dict[str, list[str]] = {}
    lit_ix: dict[str, list[str]] = {}
    for okey, old in existing.items():
        if old["lines"] < _MIN_BODY_LINES:
            continue
        for p in old["parts"]:
            if rare_part(p):
                part_ix.setdefault(p, []).append(okey)
        for x in old["literals"]:
            if rare_lit(x):
                lit_ix.setdefault(x, []).append(okey)
    for key, new in sorted(added.items()):
        if new["lines"] < _MIN_BODY_LINES:
            continue
        candidates_pairs: set[str] = set()
        for p in new["parts"]:
            if rare_part(p):
                candidates_pairs.update(part_ix.get(p, ()))
        for x in new["literals"]:
            if rare_lit(x):
                candidates_pairs.update(lit_ix.get(x, ()))
        hits = []
        for okey in candidates_pairs:
            old = existing[okey]
            if okey in moved or old["path"] == new["path"] and old["qualname"] == new["qualname"]:
                continue
            if old["lines"] < _MIN_BODY_LINES:
                continue
            why = resemblance(new, old, df)
            if why:
                score = (len(new["parts"] & old["parts"])
                         + len(new["literals"] & old["literals"]))
                hits.append((-score, okey, why, old))
        for _, okey, why, old in sorted(hits)[:per_def]:
            out.append({"new": f"{new['path']}::{new['qualname']}",
                        "existing": f"{old['path']}:{old['line']} {old['qualname']}",
                        "existing_name": old["name"], "why": why})
    return out


_HEADING = re.compile(r"^(#{1,6})\s*(.*?)\s*$")
_FENCE = re.compile(r"^\s*(```|~~~)")


def prior_art_section(pr_text: str) -> str:
    """The text under the ``## Prior art`` heading, up to the next heading of
    the same or a higher level; ``""`` when there is none.

    A heading inside a code fence is not a heading. A mention of a name
    under ``## Tests`` answers nothing about prior art (review of #1094).
    """
    level, body, fenced = 0, [], False
    for line in (pr_text or "").splitlines():
        if _FENCE.match(line):
            fenced = not fenced
        head = None if fenced else _HEADING.match(line)
        if level:
            if head and len(head.group(1)) <= level:
                break
            body.append(line)
        elif head and head.group(2).lower().startswith("prior art"):
            level = len(head.group(1))
    return "\n".join(body)


def unexplained(found: list[dict], pr_text: str) -> list[dict]:
    """The candidates ``scratch/PR.md`` does not name under ``## Prior art``.

    A candidate counts as answered when its section names the existing
    definition as a whole word (``delete``, not ``deleted``); the reason next
    to it is the reviewer's to judge.
    """
    section = prior_art_section(pr_text)
    return [c for c in found
            if not re.search(rf"(?<!\w){re.escape(c['existing_name'])}(?!\w)", section)]
