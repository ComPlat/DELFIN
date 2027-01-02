"""Pre-check ``regex-breadth``: what a bundle's regex changes cost, measured.

Three review findings kept arriving by hand (each was caught by a person
reading a pattern, never by a check):

* #1702 -- a password rule widened so that it matched letters-only strings
  in THIRD-PARTY code: the diff looked like a tightening, the match
  surface grew.
* #1708 -- a URL-password pattern took 42 s on 100 KB (5-17 s measured in
  review), a role marker 385 s: a pattern that was fine on the suite's
  short strings grew super-linearly on long repetitive input.
* the py/redos alerts behind ``tests/test_gate_patterns_finish_in_linear_time.py``
  and ``delfin/agent/api_client.py``'s sed blanking (#1677).

Answered here, from the diff and the AST, before any test run -- the same
contract as :mod:`delfin.agent.swarm.prechecks`, which calls this module's
:func:`regex_breadth` and stamps the findings ``blocking``.

``regex-broader``
    A pattern the bundle changes hits more than twice the places the one
    it replaces hit -- or a new pattern hits more than a stated small
    number of places -- over a deterministic negative corpus (the head
    tree's ``delfin/**`` and ``docs/**`` text plus the running
    interpreter's own standard library sources: licence-clean, no network,
    nothing committed), and ``scratch/PR.md`` names no ``## Regex
    breadth`` row saying why the hits are intended.
``regex-superlinear``
    A pattern's matching time grows more than :data:`TIME_RATIO` between a
    10 KB and a 100 KB input built from the pattern's own characters, or
    the 100 KB input alone costs more than :data:`TIME_LARGE_S` seconds;
    a timing that cannot run (a subprocess timeout) is the finding, never
    a pass -- a guard that cannot run must refuse, not answer "clean".

Fail-closed through the caller: an exception reaches ``prechecks.run``,
which records ``classes_not_measured`` in ``landcheck``.
"""

from __future__ import annotations

import ast
import re

#: A changed pattern that hits more than this factor of the base pattern's
#: hits over the negative corpus is ``regex-broader`` -- 2x is the review
#: threshold ("matches much more than before").
BREADTH_FACTOR = 2.0

#: A NEW pattern may hit a few places by design; more than this is
#: ``regex-broader`` unless ``PR.md`` claims the hits.
NEW_PATTERN_HITS = 5

#: The input sizes of the timing measure, and the growth ratio above which
#: a pattern is ``regex-superlinear`` (linear growth between these sizes
#: gives 10; #1708's 42 s on 100 KB gave far more and was refused).
TIME_SMALL = 10_000
TIME_LARGE = 100_000
TIME_RATIO = 20.0
TIME_LARGE_S = 1.0

#: Best of repeats inside the timing probe: a scheduler hiccup must not
#: read as super-linear growth (rule: scale the input, take the best of
#: repeats -- never assert on a sub-millisecond timing).
TIME_REPEATS = 3

#: Wall-clock cap for one timing subprocess. A timeout IS the finding.
TIME_LIMIT_S = 10.0

#: The negative corpus is capped: the head tree's own text is read until
#: this many characters, sorted paths first, so the measure is
#: deterministic.
CORPUS_CAP = 8_000_000

#: Module-level collections of regex strings this check reads. A bundle
#: that moves its patterns into one table keeps them visible to the
#: breadth measure -- the suffixes are the review's own convention.
_PATTERN_NAMES = re.compile(r"(?:_RE|_PATTERNS|_RULES|_REGEXES)$", re.I)

_REGEX_CALLS = {"compile", "search", "match", "fullmatch", "sub", "findall",
                "split"}

#: The timing probe one subprocess runs: compile, search once, print the
#: seconds -- ``min`` over repeats so the best of runs is what the ratio
#: compares. No delfin import: the probe runs on any interpreter.
_PROBE = """import re, time
rx = re.compile({pattern})
text = {text}
def _timed():
    t0 = time.perf_counter()
    rx.search(text)
    return time.perf_counter() - t0
print(min(_timed() for _ in range({repeats})))
"""


def regex_breadth(wt, base: str, rev: str, changed: list[str]) -> list[dict]:
    """Every regex finding on ``base...rev``, in ``prechecks.run``'s shape.

    Output: ``[{cls, file, line, text}]`` -- ``regex-broader`` and
    ``regex-superlinear`` on the ``delfin/**.py`` files the bundle changes;
    ``prechecks.run`` stamps ``blocking`` from its ``BLOCKING`` table.
    """
    product = [p for p in changed if p.startswith("delfin/") and p.endswith(".py")]
    if not product:
        return []
    pairs = _paired_patterns(wt, base, rev, product)
    if not pairs:
        return []
    corpus = _corpus(wt, rev)
    claim = _breadth_claim(wt, rev)
    out: list[dict] = []
    for path, line, old, new in pairs:
        old_hits = _hits(old, corpus)
        new_hits = _hits(new, corpus)
        broader = (old is not None and new_hits > BREADTH_FACTOR * old_hits
                   or old is None and new_hits > NEW_PATTERN_HITS)
        if broader and not claim(path, new):
            out.append({"cls": "regex-broader", "file": path, "line": line,
                        "text": _breadth_text(old, old_hits, new_hits)})
        slow = _timing_finding(path, line, new)
        if slow:
            out.append(slow)
    return out


def _breadth_text(old: str | None, old_hits: int, new_hits: int) -> str:
    was = ("the base pattern hits %d places, the head pattern %d"
           % (old_hits, new_hits)) if old is not None \
        else "a new pattern that hits %d places" % new_hits
    return ("matches more text the repository does not hold the pattern "
            "for: %s over the negative corpus, and scratch/PR.md names no "
            "`## Regex breadth` row for this pattern. Narrow it, or say "
            "why the extra hits are intended" % was)


def _paired_patterns(wt, base: str, rev: str,
                     product: list[str]) -> list[tuple]:
    """``(path, line, base pattern, head pattern)`` per regex literal the
    bundle changes or adds, paired by owner name, then by position.

    Named collections pair by their name (``*_RE``, ``*_PATTERNS`` ...);
    anonymous call literals pair by order of appearance in the file. A
    pattern with no base side is a NEW pattern (``base`` None)."""
    from . import prechecks
    out = []
    for path in sorted(product):
        head_src = prechecks._text(wt, rev, path) or ""
        base_src = prechecks._text(wt, base, path) or ""
        if not head_src:
            continue
        head_tree = _parse(head_src)
        if head_tree is None:
            continue
        head = _regex_literals(head_tree)
        base = _regex_literals(_parse(base_src)) if base_src else []
        base_named = {name: (line, pat) for name, line, pat in base if name}
        base_anon = [pat for name, _line, pat in base if not name]
        anon_seen = 0
        for name, line, pattern in head:
            if name:
                old = base_named.get(name)
                if old is None:
                    out.append((path, line, None, pattern))
                elif old[1] != pattern:
                    out.append((path, line, old[1], pattern))
            else:
                old = base_anon[anon_seen] if anon_seen < len(base_anon) else None
                anon_seen += 1
                if old is None:
                    out.append((path, line, None, pattern))
                elif old != pattern:
                    out.append((path, line, old, pattern))
    return out


def _regex_literals(tree) -> list[tuple[str, int, str]]:
    """``(owner name, line, pattern)`` per regex string literal in ``tree``.

    A literal counts when it is the first argument of ``re.compile/search/
    match/fullmatch/sub/findall/split`` -- or a module-level assignment to a
    name the review's convention spells ``*_RE``, ``*_PATTERNS``, ``*_RULES``
    or ``*_REGEXES`` (one string, or a tuple/list of strings)."""
    out = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign) and _pattern_target(node):
            for literal in _string_items(node.value):
                out.append((node.targets[0].id, node.lineno, literal))
        elif not isinstance(node, ast.Call):
            continue
        else:
            got = _call_pattern(node)
            if got:
                out.append(("", got, _first_string(node)))
    return out


def _call_pattern(node: ast.Call) -> int | None:
    """The line ``node`` passes a regex literal, or None.

    ``re.compile(...)`` and its siblings are attribute calls on ``re``; a
    module that imports ``compile`` directly calls it by name."""
    f = node.func
    if isinstance(f, ast.Attribute) and f.attr in _REGEX_CALLS \
            and isinstance(f.value, ast.Name) and f.value.id == "re":
        return node.args[0].lineno if _first_string(node) else None
    if isinstance(f, ast.Name) and f.id in _REGEX_CALLS and _first_string(node):
        return node.args[0].lineno
    return None


def _first_string(node: ast.Call) -> str | None:
    """``node``'s first positional argument, when it is a string literal."""
    if node.args and isinstance(node.args[0], ast.Constant) \
            and isinstance(node.args[0].value, str):
        return node.args[0].value
    return None


def _pattern_target(node: ast.Assign) -> bool:
    """The assignment writes ``*_RE``/``*_PATTERNS``/``*_RULES``/``*_REGEXES``."""
    t = node.targets[0] if node.targets else None
    return isinstance(t, ast.Name) and bool(_PATTERN_NAMES.search(t.id))


def _string_items(value) -> list[str]:
    """The string literals of ``value``: one string, or a tuple/list of them."""
    if isinstance(value, ast.Constant) and isinstance(value.value, str):
        return [value.value]
    if isinstance(value, (ast.Tuple, ast.List)):
        return [e.value for e in value.elts
                if isinstance(e, ast.Constant) and isinstance(e.value, str)]
    return []


def _corpus(wt, rev: str) -> str:
    """The deterministic negative corpus of ``rev``: the tree's own
    ``delfin/**`` and ``docs/**`` text (capped, sorted paths, fixed order)
    plus the running interpreter's standard-library sources -- third-party-
    like code a widened pattern should not match, licence-clean, no
    network. Nothing is committed: built at run time, in memory."""
    from . import prechecks
    paths = _tree_paths_under(wt, rev, ("delfin/", "docs/"))
    texts = [prechecks._text(wt, rev, p) or "" for p in sorted(paths)]
    corpus = "\n".join(texts)[:CORPUS_CAP]
    return corpus + _stdlib_text()[:CORPUS_CAP]


def _tree_paths_under(wt, rev: str, prefixes) -> list[str]:
    from . import landcheck as lc
    r = lc._git(["ls-tree", "-r", "--name-only", rev, "--", *prefixes], wt)
    if r.returncode != 0:
        raise RuntimeError(f"git ls-tree {rev} failed: {(r.stderr or '')[-200:]!r}")
    return [p for p in (r.stdout or "").splitlines() if p.endswith((".py", ".md"))]


def _stdlib_text() -> str:
    """The running interpreter's standard-library ``*.py`` sources, capped.

    Same rule as the tree's own text: code a widened pattern must not hit,
    licence-clean and offline."""
    import os
    import sysconfig
    root = sysconfig.get_paths().get("stdlib", "")
    if not root or not os.path.isdir(root):
        return ""
    chunks: list[str] = []
    total = 0
    for entry in sorted(os.listdir(root)):
        if not entry.endswith(".py"):
            continue
        try:
            with open(os.path.join(root, entry), encoding="utf-8",
                      errors="replace") as fh:
                text = fh.read()
        except OSError:
            continue
        chunks.append(text)
        total += len(text)
        if total >= CORPUS_CAP:
            break
    return "\n".join(chunks)


def _hits(pattern: str | None, corpus: str) -> int:
    """How many places ``pattern`` matches the corpus -- 0 for a pattern
    that will not compile (an invalid regex is the timing finder's
    finding, not the breadth measure's)."""
    if not pattern:
        return 0
    try:
        rx = re.compile(pattern)
    except re.error:
        return 0
    return len(list(rx.finditer(corpus)))


def _breadth_claim(wt, rev: str):
    """``(path, pattern) -> bool``: does ``PR.md`` claim this pattern's hits?

    A ``## Regex breadth`` section that NAMES the pattern (a literal
    substring of it) and why the hits are intended keeps the finding
    silent -- the review wants the claim written down, not the hits
    counted. A section that names no pattern claims nothing."""
    from . import prechecks
    text = prechecks._text(wt, rev, "scratch/PR.md") or ""

    def claim(path: str, pattern: str) -> bool:
        section = _breadth_section(text)
        if not section:
            return False
        return bool(pattern) and pattern in section or path in section

    return claim


def _breadth_section(text: str) -> str:
    """The ``## Regex breadth`` section of ``PR.md``, or ""."""
    if "## Regex breadth" not in text:
        return ""
    after = text.split("## Regex breadth", 1)[1]
    stop = after.find("\n## ")
    return after if stop < 0 else after[:stop]


def _timing_finding(path: str, line: int, pattern: str) -> dict | None:
    """``regex-superlinear`` when the pattern's matching time grows
    super-linearly between the two input sizes -- or its timing could not
    run, which is the same finding (fail closed: a guard that cannot run
    never answers "clean")."""
    from delfin.agent import read_around
    if read_around._NESTED_QUANTIFIER.search(pattern):
        return {"cls": "regex-superlinear", "file": path, "line": line,
                "text": ("a nested quantifier (a quantified group whose "
                         "body is itself quantified) -- the classic "
                         "catastrophic-backtracking shape read_around "
                         "refuses; flatten it, or split the pattern")}
    small = _one_timing(pattern, TIME_SMALL)
    large = _one_timing(pattern, TIME_LARGE)
    if small is None or large is None:
        return {"cls": "regex-superlinear", "file": path, "line": line,
                "text": ("the timing subprocess did not finish inside "
                         "%ds -- the same refusal a 42 s pattern earned in "
                         "review (#1708). Simplify the pattern"
                         % TIME_LIMIT_S)}
    ratio = large / small if small > 0 else float("inf")
    if ratio > TIME_RATIO or large > TIME_LARGE_S:
        return {"cls": "regex-superlinear", "file": path, "line": line,
                "text": ("matching time grows %.1fx from a %d to a %d "
                         "character input (%.2fs at the large size) -- "
                         "super-linear, the shape #1708 refused. Rewrite "
                         "the pattern to finish in linear time"
                         % (ratio, TIME_SMALL, TIME_LARGE, large))}
    return None


def _one_timing(pattern: str, size: int) -> float | None:
    """The best of ``TIME_REPEATS`` timings of ``pattern`` over a ``size``
    character input, one subprocess, ``TIME_LIMIT_S`` hard timeout.

    ``None`` is a timeout -- the finding, never a pass: a pattern that
    cannot finish is not measured as fast."""
    import subprocess
    import sys
    probe = _PROBE.format(pattern=repr(pattern),
                          text=repr(_input(pattern, size)),
                          repeats=TIME_REPEATS)
    try:
        r = subprocess.run([sys.executable, "-c", probe],
                           capture_output=True, text=True,
                           timeout=TIME_LIMIT_S)
    except subprocess.TimeoutExpired:
        return None
    try:
        return float(r.stdout.strip())
    except ValueError:
        return None


def _input(pattern: str, size: int) -> str:
    """A ``size`` character input built from the pattern's own characters,
    in the shape a backtracking pattern is slow ON: one character the
    pattern's own subject matches, repeated, ended by one it cannot
    match -- so the scan fails at the end and the backtracking happens
    (the generator shape of ``test_gate_patterns_finish_in_linear_time``,
    scaled to the measure's sizes instead of exhaustive). ``(a+)+b`` against
    ``aaaa...a`` + a non-matching byte is #1708's shape."""
    chars = [c for c in dict.fromkeys(pattern) if c.isalnum()]
    if not chars:
        chars = ["a"]
    return chars[0] * (size - 1) + "\x00"


def _parse(src: str):
    """``ast.parse``, or None (the same lenient read ``prechecks`` uses)."""
    try:
        return ast.parse(src)
    except (SyntaxError, ValueError):
        return None
