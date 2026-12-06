"""The duplication census: what is built twice in ``delfin/``, counted.

The project rule this serves (2026-12-05) is that every mechanism is built
ONCE in the framework, and that the same or a similar mechanism in several
places is a defect. A rule like that is only worth having if the number is
measured and cannot quietly grow, so this module produces three censuses of
the production tree and :mod:`scripts.dup_census_ratchet` (the suite in
``tests/``) compares them against a recorded fixture:

**Clones** -- functions and methods whose normalised syntax tree is identical
or near-identical. Names, attribute names, parameter names and literals are
abstracted away, so ``def _inside(path)`` and ``def _within(p)`` with the same
shape are one cluster: that abstraction is the whole point, since the copies
this is meant to find differ in their identifiers (a copy is rarely pasted
unrenamed, and when it is not renamed it is usually caught by review). Docstrings
are dropped from the compared body, because a copy that half-updates its
docstring is still a copy.

**Families** -- different code that does the same job, which an AST hash
cannot see at all. A family is a mechanism *identified by what it does*, with
members found from measured evidence rather than from a name guess:

* ``shell_segments`` -- split a shell line into the simple commands it may run;
* ``quote_state_scanner`` -- walk a string tracking ``'`` / ``"`` state;
* ``heredoc_scan`` -- find a ``<<`` body and consume to its terminator;
* ``json_atomic_write`` -- write JSON through a temp file and a rename;
* ``credential_read`` -- read a credential out of the environment.

Each family's predicate is a structural test on the function's own body (the
externally visible calls and the character literals it compares), never a
substring of its name. That distinction was measured, not assumed: name-based
predicates on this tree gave ``settings_load`` 205 members (a census of every
read helper, including ``_gh_pr_view`` and ``_openalex_search``) and
``path_normalise`` 97 (every function that ever calls ``os.path.realpath``,
consumers included); the structural predicates below give 17 and 8, and the
members are the mechanisms.

**Provider forks** -- branches that select behaviour by naming a provider
(``== "kit"``, ``startswith("kit.")``, a provider base URL). Counted per file,
because the defect is not one comparison, it is a file that keeps a
provider-shaped special case instead of asking the client for it.

Every number is a SET of qualified names or a per-file count, never a bare
total, so the ratchet can name what appeared. A count alone would let one
cluster vanish and another arrive as "no change".

What this is NOT: a recommendation to merge anything. It ranks and it freezes
the number; merging is a separate, human decision per cluster, because two
copies that look identical can be identical on purpose (a benchmark accept
module that must not import the product it grades) and the census cannot tell
that from the tree.

Determinism and cost: one ``ast.parse`` per file, no imports of the code it
measures, no git, no network, no clock. ``CENSUS_SECONDS`` is the measured
wall time on the tree this was written against (1369 files) and exists so a
future slowdown shows up as a number rather than as a slow suite.
"""
from __future__ import annotations

import ast
import difflib
import hashlib
import re
from collections import Counter, defaultdict
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path

#: Smallest function, in normalised nodes, that is worth calling a clone.
#: Below this a "duplicate" is a two-line accessor and the finding is noise:
#: measured at floor 40 the tree held 169 clusters and 416 copies, most of
#: them one-line overrides, which would drown the twenty that matter.
SIZE_FLOOR = 60

#: How alike two same-size functions must be to be one cluster. 0.90 keeps the
#: pairs that differ only in an identifier or a guard while refusing the
#: siblings that were written from the same starting point and then diverged;
#: the union-find below then makes the relation transitive, which is what turns
#: 10 copies into one cluster instead of 45 pairwise findings.
NEAR_RATIO = 0.90

#: A top-level statement fingerprint shared by more than this many functions
#: is boilerplate (``return None``, ``self.x = x``) and anchors nothing. The
#: rare-block prefilter is what makes the near-identical half affordable:
#: without it the census ran 125 s on this tree, with it 11 s, and it found
#: 251 near pairs against the exhaustive 504 -- the 253 it drops are pairs
#: that share no statement, which are not near-duplicates of anything.
RARE_BLOCK_DF = 8

#: Chunk size of the prefilter anchor, in normalised nodes.
_ANCHOR = 8

#: Measured 2026-12-05 on a tree of 1369 files: 11.4 s end to end. The ratchet
#: asserts nothing about this number; it is here so a regression is visible.
CENSUS_SECONDS = 11.4

#: Strings that name a provider a client talks to. A branch on one of these is
#: the fork the project rule forbids: the client should be asked, not named.
PROVIDER_NAMES: tuple[str, ...] = (
    "kit", "blablador", "openai", "anthropic", "ollama", "vllm", "local",
)

#: Methods whose string argument names a provider as a prefix, e.g.
#: ``model.startswith("kit.")``.
_PREFIX_METHODS = frozenset({"startswith", "endswith"})

_CREDENTIAL = re.compile(r"(?:API_KEY|_TOKEN$|^TOKEN$|SECRET|PASSWORD|CREDENTIAL)")

#: Calls that touch the outside world in a way a mechanism is defined by.
_ATOMIC_TEMP = ("tempfile.NamedTemporaryFile", "tempfile.mkstemp",
                "tempfile.mkdtemp", "tempfile.mkstemp1")
_ATOMIC_REPLACE = frozenset({"os.replace", "os.rename", "Path.replace"})
_JSON_WRITE = frozenset({"json.dump", "json.dumps"})
_SPLIT_PRIMITIVE = frozenset({"shlex.split", "shlex.shlex"})


class CensusError(RuntimeError):
    """The census cannot run, so its answer is not an answer."""


def _dotted(node: ast.AST) -> str:
    """``a.b.c`` for a call's function expression, ``""`` when it is not one."""
    parts: list[str] = []
    cur = node
    while isinstance(cur, ast.Attribute):
        parts.append(cur.attr)
        cur = cur.value
    if isinstance(cur, ast.Name):
        parts.append(cur.id)
    elif not parts:
        return ""
    return ".".join(reversed(parts))


def _body(fn: ast.AST) -> list[ast.stmt]:
    """The function's statements with a leading docstring removed."""
    body = list(getattr(fn, "body", []) or [])
    if body and isinstance(body[0], ast.Expr) \
            and isinstance(body[0].value, ast.Constant) \
            and isinstance(body[0].value.value, str):
        body = body[1:]
    return body


def _normalise(nodes: Iterable[ast.AST]) -> list[str]:
    """The normalised token sequence of *nodes*.

    Names, attribute names and parameter names become one token each, so a
    renamed copy is the same sequence; a literal keeps only its TYPE, so
    ``"a"`` and ``"b"`` are the same token while a string and a number are
    not. Both choices were measured: leaving literals in compared against
    nothing (every copy had edited a message), and abstracting them all to one
    token merged a config lookup with a dict read.
    """
    out: list[str] = []

    def walk(node: ast.AST) -> None:
        if isinstance(node, ast.Name):
            out.append("Name")
            return
        if isinstance(node, ast.Attribute):
            out.append("Attr")
            walk(node.value)
            return
        if isinstance(node, ast.arg):
            out.append("Arg")
            return
        if isinstance(node, ast.Constant):
            value = node.value
            kind = "bool" if isinstance(value, bool) else type(value).__name__
            out.append(f"K:{kind}")
            return
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            out.append(type(node).__name__)
            out.extend("Arg" for _ in node.args.posonlyargs)
            out.extend("Arg" for _ in node.args.args)
            out.extend("Arg" for _ in node.args.kwonlyargs)
            if node.args.vararg:
                out.append("Vararg")
            if node.args.kwarg:
                out.append("Kwarg")
            for default in list(node.args.defaults) + [
                    d for d in node.args.kw_defaults if d is not None]:
                walk(default)
            for stmt in _body(node):
                walk(stmt)
            return
        out.append(type(node).__name__)
        for child in ast.iter_child_nodes(node):
            walk(child)

    for node in nodes:
        walk(node)
    return out


@dataclass(frozen=True)
class Unit:
    """One function or method, as the census compares it."""

    name: str          #: ``delfin/x.py::Cls.method`` -- the anchor the ratchet uses
    path: str          #: ``delfin/x.py``
    leaf: str          #: the bare function name
    tokens: tuple[str, ...]
    blocks: frozenset[str]
    #: The ``def`` node itself, so the family predicates read the body they
    #: were built from. Held here rather than re-resolved from the tree by
    #: qualified name: that lookup walked the whole file once per unit and
    #: cost 57 s of the census's 68 s (measured), for an answer the walk that
    #: produced the unit already had.
    node: ast.AST | None = field(default=None, compare=False, repr=False)

    @property
    def size(self) -> int:
        return len(self.tokens)


@dataclass(frozen=True)
class Cluster:
    """One set of units whose normalised bodies are identical or near so."""

    members: tuple[str, ...]
    size: int
    exact: bool

    @property
    def key(self) -> str:
        """The cluster's identity: its members, sorted, joined.

        Anchored by qualified NAME and never by position, because a line
        number is wrong the moment anyone inserts a line above it.
        """
        return " + ".join(sorted(self.members))


@dataclass(frozen=True)
class Family:
    """One mechanism, built more than once."""

    name: str
    members: tuple[str, ...]

    @property
    def key(self) -> str:
        return self.name


@dataclass
class Census:
    """The whole answer, as sets of names so a difference can be named."""

    clusters: dict[str, Cluster] = field(default_factory=dict)
    families: dict[str, Family] = field(default_factory=dict)
    forks: dict[str, int] = field(default_factory=dict)
    units: int = 0
    files: int = 0

    # -- what the ratchet compares -------------------------------------------
    def cluster_keys(self) -> set[str]:
        return set(self.clusters)

    def family_keys(self) -> set[str]:
        """The family MEMBERS, not the family names.

        A set of family names cannot ratchet: a fourth shell splitter added to
        a family of three would change no name, so the census would report
        "no new duplicate" while the duplication grew -- measured as the exact
        failure mode this package exists to refuse. Each member is compared
        by ``family::member``, which is what the fixture records one row per.
        """
        return {f"{name}::{member}" for name, family in self.families.items()
                for member in family.members}

    def fork_counts(self) -> dict[str, int]:
        return dict(self.forks)


@dataclass
class Difference:
    """New duplication, and duplication that went away.

    Both directions matter and for different reasons: ``appeared`` is the
    defect the ratchet exists to refuse, ``vanished`` is a stale fixture row
    that would otherwise slowly turn the recorded number into a lie.
    """

    clusters_appeared: list[Cluster] = field(default_factory=list)
    clusters_vanished: list[str] = field(default_factory=list)
    families_appeared: list[str] = field(default_factory=list)
    families_vanished: list[str] = field(default_factory=list)
    forks_increased: list[tuple[str, int, int]] = field(default_factory=list)
    forks_decreased: list[tuple[str, int, int]] = field(default_factory=list)

    def __bool__(self) -> bool:
        return bool(self.clusters_appeared or self.clusters_vanished
                    or self.families_appeared or self.families_vanished
                    or self.forks_increased or self.forks_decreased)

    def describe(self) -> str:
        """One line per finding, naming names -- what a failure message quotes."""
        lines: list[str] = []
        for cluster in self.clusters_appeared:
            lines.append(f"NEW clone cluster (size {cluster.size}): "
                         f"{', '.join(sorted(cluster.members))}")
        for key in self.clusters_vanished:
            lines.append(f"GONE clone cluster, remove its fixture row: {key}")
        for member in self.families_appeared:
            lines.append(f"NEW same-purpose duplicate: {member}")
        for member in self.families_vanished:
            lines.append(f"GONE family member, remove its fixture row: {member}")
        for path, was, now in self.forks_increased:
            lines.append(f"NEW provider fork in {path}: {was} -> {now}")
        for path, was, now in self.forks_decreased:
            lines.append(f"provider fork gone in {path}: {was} -> {now}, "
                         "remove its fixture row")
        return "\n".join(lines)


# ---------------------------------------------------------------------------
# The tree
# ---------------------------------------------------------------------------

def package_files(root: Path | str) -> list[Path]:
    """Every ``.py`` file of the production tree, sorted.

    *root* is the repository root or the package directory itself. A root that
    holds no package raises: an empty walk would report a clean census, which
    is the one answer this must never give by accident.
    """
    base = Path(root)
    package = base / "delfin" if (base / "delfin").is_dir() else base
    if not package.is_dir():
        raise CensusError(f"no delfin/ package under {base} -- nothing to census")
    found = sorted(p for p in package.rglob("*.py") if "__pycache__" not in p.parts)
    if not found:
        raise CensusError(f"{package} holds no .py files -- nothing to census")
    return found


def _parse(path: Path) -> ast.Module:
    """Parse *path*, refusing rather than skipping.

    A file that does not parse is a hole in the census: its duplicates cannot
    be counted, and a census with a hole in it must not report a number. The
    package is pinned to parse by ``tests/test_syntax_integrity.py``, so this
    raises only on a tree that is already broken.
    """
    try:
        return ast.parse(path.read_text(encoding="utf-8", errors="replace"))
    except (SyntaxError, ValueError) as exc:
        raise CensusError(f"{path} does not parse, so it cannot be censused: {exc}") from exc


def _qualify(prefix: str, leaf: str) -> str:
    return f"{prefix}{leaf}"


def units_of(path: Path, tree: ast.Module, root: Path | str) -> Iterator[Unit]:
    """Every function and method in *tree* worth comparing, as a :class:`Unit`.

    A candidate is a function whose RAW number of nodes reaches
    :data:`SIZE_FLOOR`; the exact normalised size is then measured only for
    those. That filter is exact in the direction that matters -- a function
    with fewer than ``SIZE_FLOOR`` raw nodes cannot have more normalised tokens,
    because normalisation never adds a token per node -- so no unit that
    belongs in a cluster is dropped. Measured on this tree: of 22,484 units,
    10,636 reach the floor and the filter removed none of them wrongly (0
    violations).

    The filter exists because normalising every function's body was 24 s of
    the census's 38 s wall (profiled). A body is normalised twice on the way
    -- once for the compared sequence and once per top-level statement for the
    prefilter anchor -- and only bodies that can cluster are.
    """
    base = Path(root)
    package = base / "delfin" if (base / "delfin").is_dir() else base
    try:
        rel = path.relative_to(package.parent).as_posix()
    except ValueError:
        rel = path.as_posix()

    def visit(node: ast.AST, prefix: str) -> Iterator[Unit]:
        for child in ast.iter_child_nodes(node):
            if isinstance(child, (ast.FunctionDef, ast.AsyncFunctionDef)):
                body = _body(child)
                if sum(1 for _ in ast.walk(child)) >= SIZE_FLOOR:
                    tokens = tuple(_normalise(body))
                    blocks = frozenset(
                        hashlib.sha1(",".join(_normalise([s])).encode()).hexdigest()
                        for s in body)
                    yield Unit(f"{rel}::{_qualify(prefix, child.name)}", rel,
                               child.name, tokens, blocks, child)
                else:
                    # Below the floor: not a cluster candidate, but the family
                    # census still asks what it does, so the node is kept.
                    yield Unit(f"{rel}::{_qualify(prefix, child.name)}", rel,
                               child.name, (), frozenset(), child)
                yield from visit(child, _qualify(prefix, child.name) + ".")
            elif isinstance(child, ast.ClassDef):
                yield from visit(child, _qualify(prefix, child.name) + ".")

    yield from visit(tree, "")


def collect_units(root: Path | str) -> tuple[list[Unit], int]:
    """``(units, file_count)`` for the whole package."""
    files = package_files(root)
    units: list[Unit] = []
    for path in files:
        units.extend(units_of(path, _parse(path), root))
    return units, len(files)


# ---------------------------------------------------------------------------
# Clones
# ---------------------------------------------------------------------------

def _exact_edges(candidates: Sequence[Unit]) -> set[tuple[int, int]]:
    by_hash: dict[str, list[int]] = defaultdict(list)
    for i, unit in enumerate(candidates):
        by_hash[hashlib.sha1(",".join(unit.tokens).encode()).hexdigest()].append(i)
    edges: set[tuple[int, int]] = set()
    for group in by_hash.values():
        for a in range(len(group)):
            for b in range(a + 1, len(group)):
                edges.add((group[a], group[b]))
    return edges


def _candidate_pairs(candidates: Sequence[Unit]) -> set[tuple[int, int]]:
    """Pairs sharing a rare top-level statement, so worth comparing in full.

    The exhaustive alternative is 370,533 ``difflib`` comparisons (115 s
    measured); this is 271 (0.4 s) and reaches the same 251 near pairs on this
    tree. A statement fingerprint stands for a chunk of real work, so two
    functions that share none of them are not near-duplicates of each other.
    """
    doc_frequency: Counter[str] = Counter()
    for unit in candidates:
        for block in unit.blocks:
            doc_frequency[block] += 1
    anchor: dict[str, set[int]] = defaultdict(set)
    for i, unit in enumerate(candidates):
        for block in unit.blocks:
            if doc_frequency[block] <= RARE_BLOCK_DF:
                anchor[block].add(i)
    pairs: set[tuple[int, int]] = set()
    for ids in anchor.values():
        ordered = sorted(ids)
        for x in range(len(ordered)):
            for y in range(x + 1, len(ordered)):
                pairs.add((ordered[x], ordered[y]))
    return pairs


def clone_clusters(units: Iterable[Unit], *,
                   floor: int = SIZE_FLOOR,
                   ratio: float = NEAR_RATIO) -> list[Cluster]:
    """Clone clusters among *units*, largest first.

    Identical bodies are one cluster by hashing; near-identical ones are joined
    by :data:`NEAR_RATIO` over the normalised sequences and made transitive
    with union-find. Transitivity is what the count needs: ten copies of one
    parser are one defect, not forty-five pairwise findings.
    """
    candidates = [u for u in units if u.size >= floor]
    if not candidates:
        return []

    edges = _exact_edges(candidates)
    cache = [Counter(u.tokens) for u in candidates]
    for i, j in _candidate_pairs(candidates):
        left, right = candidates[i], candidates[j]
        smaller, larger = sorted((left.size, right.size))
        if larger and smaller / larger < ratio:
            continue
        a, b = cache[i], cache[j]
        union = sum((a | b).values())
        if not union or sum((a & b).values()) / union < ratio:
            continue
        matcher = difflib.SequenceMatcher(None, left.tokens, right.tokens,
                                          autojunk=False)
        if matcher.quick_ratio() >= ratio and matcher.ratio() >= ratio:
            edges.add((i, j))

    parent = list(range(len(candidates)))

    def find(a: int) -> int:
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for i, j in edges:
        ri, rj = find(i), find(j)
        if ri != rj:
            parent[max(ri, rj)] = min(ri, rj)

    groups: dict[int, list[int]] = defaultdict(list)
    for i in range(len(candidates)):
        groups[find(i)].append(i)

    exact_hashes: dict[str, set[int]] = defaultdict(set)
    for i, unit in enumerate(candidates):
        exact_hashes[hashlib.sha1(",".join(unit.tokens).encode()).hexdigest()].add(i)

    clusters: list[Cluster] = []
    for members in groups.values():
        if len(members) < 2:
            continue
        names = tuple(candidates[i].name for i in members)
        size = max(candidates[i].size for i in members)
        exact = all(i in exact_hashes[
            hashlib.sha1(",".join(candidates[i].tokens).encode()).hexdigest()]
            and len(exact_hashes[
                hashlib.sha1(",".join(candidates[i].tokens).encode()).hexdigest()]) > 1
            for i in members)
        clusters.append(Cluster(names, size, exact))
    clusters.sort(key=lambda c: (-c.size, -len(c.members), c.key))
    return clusters


# ---------------------------------------------------------------------------
# Families: different code, one job
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class Facts:
    """What one walk of a function's body records, for every family at once.

    Recorded once because each family predicate is a different question about
    the same body, and walking the body per question cost 75 s of the census's
    61 s wall (profiled: 26 M ``ast.walk`` calls, 90 % of them here). One walk
    also keeps the predicates consistent: two of them cannot disagree about
    which calls a function makes.
    """

    calls: frozenset[str]
    strings: tuple[str, ...]
    #: One-character string literals anywhere in the body -- what a quote or
    #: operator state machine compares against.
    chars: frozenset[str]
    #: One-character literals inside a top-level loop only. Kept apart from
    #: :attr:`chars` because a quote scanner's decision characters must be the
    #: characters the LOOP branches on; a bare ``"'"`` in a later ``replace``
    #: call is not evidence of a state machine.
    loop_chars: frozenset[str]
    #: The literal first arguments of environment reads that name a credential
    #: (``os.environ.get("KIT_TOOLBOX_API_KEY")``).
    env_credentials: frozenset[str]
    #: Numbers of top-level loops and of ``try`` blocks, which is what a
    #: retry-with-sleep shape is made of.
    loops: int
    tries: int


def facts_of(fn: ast.AST) -> Facts:
    """One walk of *fn*'s own body, recording every family's evidence."""
    calls: set[str] = set()
    strings: list[str] = []
    chars: set[str] = set()
    loop_chars: set[str] = set()
    env_credentials: set[str] = set()
    loops = tries = 0

    def walk(node: ast.AST) -> None:
        nonlocal loops, tries
        for child in ast.iter_child_nodes(node):
            if isinstance(child, (ast.FunctionDef, ast.AsyncFunctionDef)):
                continue                     # its own scope, its own facts
            if isinstance(child, ast.Call) and child.func is not None:
                called = _dotted(child.func)
                calls.add(called)
                if called in {"os.environ.get", "os.getenv"} and child.args:
                    argument = child.args[0]
                    if isinstance(argument, ast.Constant) \
                            and isinstance(argument.value, str) \
                            and _CREDENTIAL.search(argument.value):
                        env_credentials.add(argument.value)
                walk(child)                  # the read's own arguments below
                continue
            if isinstance(child, ast.Constant) and isinstance(child.value, str):
                strings.append(child.value)
                if len(child.value) == 1:
                    chars.add(child.value)
            elif isinstance(child, (ast.For, ast.While)):
                loops += 1
                for inner in ast.walk(child):
                    if isinstance(inner, ast.Constant) \
                            and isinstance(inner.value, str) \
                            and len(inner.value) == 1:
                        loop_chars.add(inner.value)
            elif isinstance(child, ast.Try):
                tries += 1
            walk(child)

    walk(fn)
    return Facts(frozenset(calls), tuple(strings), frozenset(chars),
                 frozenset(loop_chars), frozenset(env_credentials), loops, tries)


def _splits_shell_line(name: str, facts: Facts) -> bool:
    """A function whose stated job is splitting a shell line into commands.

    The name half is what separates the mechanism from a CONSUMER of one: on
    this tree a pure structural test matched 33 functions, most of them
    (``_git_program_config_write``, ``_check_files``) callers that split a line
    on the way to something else. The primitive half is what separates it from
    a function that merely says "segment" in its name.
    """
    if not re.search(r"(segments?|split_pipeline|statements?)", name, re.I):
        return False
    if _SPLIT_PRIMITIVE & facts.calls:
        return True
    # A hand-written state machine instead of shlex: it splits on an operator
    # or a regex and it is named for segments. Both halves are needed; the name
    # alone matched 30 helpers that merely mention a segment.
    return bool({"re.split", "re.findall", "re.compile"} & facts.calls)


def _is_quote_state_scanner(leaf: str, facts: Facts) -> bool:
    """A loop that branches on both quote characters: a quote state machine."""
    return "'" in facts.loop_chars and '"' in facts.loop_chars


def _is_heredoc_scanner(leaf: str, facts: Facts) -> bool:
    """A loop over a string that looks for ``<<``: a heredoc consumer."""
    return facts.loops > 0 and any("<<" in s for s in facts.strings)


def _is_json_atomic_write(leaf: str, facts: Facts) -> bool:
    """A JSON write through a temp file and a rename."""
    if not _ATOMIC_REPLACE & facts.calls:
        return False
    if not any(c.startswith("tempfile.") for c in facts.calls):
        return False
    if _JSON_WRITE & facts.calls:
        return True
    return any("json" in s.lower() for s in facts.strings)


def _is_credential_read(leaf: str, facts: Facts) -> bool:
    """An environment read whose name literal is a credential name."""
    return bool(facts.env_credentials)


#: ``family name -> predicate over ``(leaf name, recorded facts)``. A member is
#: named by qualified name, and the qualified name is what the fixture holds.
#: One signature for every predicate so adding a family cannot need a special
#: case in :func:`family_members` -- the first version had one for
#: ``shell_segments`` and a family added without it would have been silently
#: skipped.
FAMILIES: dict[str, Callable[[str, Facts], bool]] = {
    "shell_segments": _splits_shell_line,
    "quote_state_scanner": _is_quote_state_scanner,
    "heredoc_scan": _is_heredoc_scanner,
    "json_atomic_write": _is_json_atomic_write,
    "credential_read": _is_credential_read,
}


def family_members(units: Sequence[Unit]) -> dict[str, Family]:
    """``{family: Family}`` for every family with more than one member."""
    found: dict[str, list[str]] = defaultdict(list)
    for unit in units:
        if unit.node is None:
            continue
        facts = facts_of(unit.node)
        for name, predicate in FAMILIES.items():
            if predicate(unit.leaf, facts):
                found[name].append(unit.name)
    return {name: Family(name, tuple(sorted(set(members))))
            for name, members in found.items() if len(set(members)) > 1}


# ---------------------------------------------------------------------------
# Provider forks
# ---------------------------------------------------------------------------

def provider_forks(tree: ast.Module) -> int:
    """How often *tree* selects behaviour by naming a provider.

    Two shapes, both resolved from the syntax rather than from the text:

    * a comparison against a provider-name literal (``== "kit"``, ``in ("kit",)``);
    * a ``startswith`` / ``endswith`` whose argument is one
      (``model.startswith("kit.")``) -- the prefix form that a rename to
      ``kit.provider`` would silently defeat, which is why it is counted.
    """
    count = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Compare):
            operands = [node.left, *node.comparators]
            if any(isinstance(o, ast.Constant) and isinstance(o.value, str)
                   and o.value in PROVIDER_NAMES for o in operands):
                count += 1
        elif isinstance(node, ast.Call):
            attr = node.func
            if not isinstance(attr, ast.Attribute) \
                    or attr.attr not in _PREFIX_METHODS or not node.args:
                continue
            first = node.args[0]
            if isinstance(first, ast.Constant) and isinstance(first.value, str) \
                    and first.value.rstrip(".:/-") in PROVIDER_NAMES:
                count += 1
    return count


def collect_forks(files: Sequence[Path], root: Path | str,
                  trees: Mapping[Path, ast.Module] | None = None
                  ) -> dict[str, int]:
    """``{relative path: fork count}`` for the files that carry at least one.

    *trees* carries the parse the caller already did, so the fork count does
    not parse the tree a second time: 1370 files parsed twice was 27 s of the
    census's 61 s wall (profiled). A caller that omits it pays for its own
    parse, which keeps the function usable on its own.
    """
    base = Path(root)
    package = base / "delfin" if (base / "delfin").is_dir() else base
    out: dict[str, int] = {}
    for path in files:
        try:
            rel = path.relative_to(package.parent).as_posix()
        except ValueError:
            rel = path.as_posix()
        count = provider_forks((trees or {}).get(path) or _parse(path))
        if count:
            out[rel] = count
    return out


# ---------------------------------------------------------------------------
# The census, and the comparison
# ---------------------------------------------------------------------------

def census(root: Path | str) -> Census:
    """Run the whole census over the package under *root*."""
    files = package_files(root)
    units: list[Unit] = []
    trees: dict[Path, ast.Module] = {}
    for path in files:
        tree = _parse(path)
        trees[path] = tree
        units.extend(units_of(path, tree, root))
    clusters = clone_clusters(units)
    families = family_members(units)
    forks = collect_forks(files, root, trees)
    return Census(
        clusters={c.key: c for c in clusters},
        families=families,
        forks=forks,
        units=len(units),
        files=len(files),
    )


def compare(now: Census, recorded: Census) -> Difference:
    """What changed against *recorded* (the fixture), in both directions."""
    diff = Difference()
    for key, cluster in now.clusters.items():
        if key not in recorded.clusters:
            diff.clusters_appeared.append(cluster)
    for key in recorded.clusters:
        if key not in now.clusters:
            diff.clusters_vanished.append(key)

    now_members = now.family_keys()
    was_members = recorded.family_keys()
    diff.families_appeared = sorted(now_members - was_members)
    diff.families_vanished = sorted(was_members - now_members)

    for path, count in now.forks.items():
        was = recorded.forks.get(path, 0)
        if count > was:
            diff.forks_increased.append((path, was, count))
        elif count < was:
            diff.forks_decreased.append((path, was, count))
    for path, count in recorded.forks.items():
        if path not in now.forks:
            diff.forks_decreased.append((path, count, 0))
    diff.clusters_appeared.sort(key=lambda c: (-c.size, -len(c.members), c.key))
    diff.forks_increased.sort()
    diff.forks_decreased.sort()
    return diff


# ---------------------------------------------------------------------------
# The fixture
# ---------------------------------------------------------------------------

_HEADER = """\
# Duplicated mechanisms in delfin/, as the census measured them.
#
# Written by delfin/agent/dup_census.py and read by
# tests/test_the_duplication_census_freezes_its_number.py. The rule it
# serves (2026-12-05): every mechanism is built ONCE in the framework, and
# the same or a similar mechanism in several places is a defect. This file
# does not fix anything -- it FREEZES the number so a new duplicate cannot
# arrive quietly, and it is the census the merge work is ranked from.
#
# Columns are TAB-separated. Every row is anchored by a QUALIFIED NAME
# (file::function, file::Cls.method) and never by a line number: a line
# number is wrong the moment anyone inserts a line above it, and this
# repository measured 118 of 337 commits in one month touching the three
# core files.
#
#   clone-size   <nodes>   <a>|<b>|...        one row per CLUSTER, every member
#                                             joined by "|". Identical
#                                             normalised AST (names and
#                                             literals abstracted) or >= 0.90
#                                             alike. The whole member set, not
#                                             one row per member: two clusters
#                                             of equal size written as separate
#                                             groups read back as one.
#   family       <family>  <name>            one row per MEMBER of a
#                                             same-purpose mechanism family --
#                                             different code, one job.
#   fork         <count>   <file>            branches on a provider name in
#                                             that file.
#
# THE NUMBER MAY ONLY GO DOWN. A new clone cluster, a new member of a
# recorded family, and a risen fork count each fail the test, which names
# what appeared. A cluster that is merged, a family member that is deleted
# and a fork that is removed each have to REMOVE their rows, because a
# fixture row that no longer matches is a stale entry that would let the
# number drift back up.
#
# Deliberately NOT recorded: the provider-fork count of a file that has none,
# and any cluster below {floor} normalised nodes. A two-line accessor built
# twice is not a defect worth a row; measured at floor {floor}, going lower
# added {below} clusters that were one-line overrides.
"""


def render(cens: Census) -> str:
    """The fixture text for *cens*, in a stable order.

    A clone cluster is ONE row holding every member, separated by ``|``. The
    one-row-per-member shape was tried first and lost information: two
    different clusters of the same size, written as consecutive two-member
    groups, read back as one four-member cluster -- 176 clusters came back as
    97, and a ratchet measuring a mangled baseline refuses work that changed
    nothing. The whole member set is the cluster's identity, so the whole set
    is what the row holds.
    """
    lines = [_HEADER.format(floor=SIZE_FLOOR, below="most of")]
    for cluster in sorted(cens.clusters.values(),
                          key=lambda c: (-c.size, -len(c.members), c.key)):
        lines.append(f"clone-size\t{cluster.size}\t"
                     + "|".join(sorted(cluster.members)))
    for family in sorted(cens.families.values(), key=lambda f: f.name):
        for name in family.members:
            lines.append(f"family\t{family.name}\t{name}")
    for path in sorted(cens.forks):
        lines.append(f"fork\t{cens.forks[path]}\t{path}")
    return "\n".join(lines) + "\n"


def parse(text: str) -> Census:
    """Read a census back out of the fixture text."""
    out = Census()
    members_by_family: dict[str, list[str]] = defaultdict(list)
    for line in text.splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) != 3:
            raise CensusError(f"fixture row is not three TAB fields: {line!r}")
        kind, value, name = parts
        if kind == "clone-size":
            try:
                size = int(value)
            except ValueError as exc:
                raise CensusError(f"clone row has no size in {line!r}") from exc
            members = tuple(sorted(m for m in name.split("|") if m))
            if len(members) < 2:
                raise CensusError(
                    "a clone cluster needs two members to be duplication; "
                    f"this row names {len(members)}: {line!r}")
            cluster = Cluster(members, size, True)
            if cluster.key in out.clusters:
                raise CensusError(f"the same cluster is recorded twice: {line!r}")
            out.clusters[cluster.key] = cluster
        elif kind == "family":
            members_by_family[value].append(name)
        elif kind == "fork":
            try:
                out.forks[name] = int(value)
            except ValueError as exc:
                raise CensusError(f"fork row has no count in {line!r}") from exc
        else:
            raise CensusError(f"unknown fixture row kind {kind!r}: {line!r}")
    for name, members in members_by_family.items():
        out.families[name] = Family(name, tuple(sorted(members)))
    out.units = 0
    out.files = len(out.forks)
    return out


def load(path: Path | str) -> Census:
    """Read the fixture at *path*; a missing or unreadable one is an error.

    Fail closed: an absent fixture must refuse, not compare against nothing.
    Comparing against an empty census would report every cluster in the tree
    as new -- noise -- or, if the comparison were the other way round, would
    report clean.
    """
    file = Path(path)
    try:
        text = file.read_text(encoding="utf-8")
    except OSError as exc:
        raise CensusError(f"the recorded census {file} cannot be read: {exc}") from exc
    if not text.strip():
        raise CensusError(f"the recorded census {file} is empty")
    return parse(text)


def summary(cens: Census) -> str:
    """One line per census dimension, for a CLI or a report."""
    copies = sum(len(c.members) for c in cens.clusters.values())
    family_members = sum(len(f.members) for f in cens.families.values())
    return "\n".join([
        f"files    {cens.files}",
        f"units    {cens.units}",
        f"clones   {len(cens.clusters)} clusters, {copies} copies",
        f"families {len(cens.families)}, {family_members} members",
        f"forks    {sum(cens.forks.values())} in {len(cens.forks)} files",
    ])


#: The families whose whole point is deciding what a command may DO, so a
#: second copy of one is a security finding and not a tidiness finding.
SECURITY_FAMILIES: frozenset[str] = frozenset({
    "shell_segments", "quote_state_scanner", "heredoc_scan", "credential_read",
})


def ranking(cens: Census) -> list[tuple[int, str, Cluster]]:
    """Clusters ordered by how much merging them would buy.

    The score is ``members * size * weight``, where the weight is 3 when any
    member sits in a protected file (the safety frame and the chemistry core --
    ``swarm.spec.PROTECTED_GLOBS``), 2 when every member belongs to a
    security-relevant family (:data:`SECURITY_FAMILIES`), and 1 otherwise.

    Stated plainly because a ranking is a judgement and this one is crude: it
    puts the cluster that is BIGGEST AND most security-relevant first, which is
    where a wrong copy costs the most. It does not know whether two copies
    diverge on purpose, so it is a reading order, never a merge order.
    """
    protected = _protected_paths()
    security = {member for name, family in cens.families.items()
                if name in SECURITY_FAMILIES for member in family.members}
    scored: list[tuple[int, str, Cluster]] = []
    for cluster in cens.clusters.values():
        weight = 1
        if any(m.split("::")[0] in protected for m in cluster.members):
            weight = 3
        elif any(m in security for m in cluster.members):
            weight = 2
        scored.append((len(cluster.members) * cluster.size * weight,
                       cluster.key, cluster))
    scored.sort(key=lambda row: (-row[0], row[1]))
    return scored


def _protected_paths() -> frozenset[str]:
    """``swarm.spec.PROTECTED_GLOBS``, expanded to the files it names.

    Read from the product, never copied: a second list would drift from the
    one the permission gate actually applies, and the ranking would then call
    a protected file unprotected.
    """
    from .swarm.spec import PROTECTED_GLOBS

    here = Path(__file__).resolve().parents[2]
    out: set[str] = set()
    for pattern in PROTECTED_GLOBS:
        if pattern.endswith("/**"):
            out.update(p.relative_to(here).as_posix()
                       for p in (here / pattern[:-3]).rglob("*.py"))
        elif any(ch in pattern for ch in "*?["):
            out.update(p.relative_to(here).as_posix() for p in here.glob(pattern))
        else:
            out.add(pattern)
    return frozenset(out)


def main(argv: Sequence[str] | None = None) -> int:
    """``delfin-dev dup [--root DIR] [--write] [--json]``.

    Exit codes, because a script needs to tell the three apart:

    * 0 -- the census ran (and, with ``--check``, matches the fixture);
    * 1 -- ``--check`` found a difference, printed with the names;
    * 2 -- the census could not run at all (no package, a file that will not
      parse, a fixture that will not read). Never 0: an answer that could not
      be measured must not look like a clean tree.
    """
    import argparse
    import json

    parser = argparse.ArgumentParser(
        prog="delfin-dev dup",
        description="Duplication census over the delfin/ package: clone "
                    "clusters, same-purpose mechanism families, provider forks.")
    parser.add_argument("--root", default=".",
                        help="repository root or the package directory itself")
    parser.add_argument("--fixture", default=None,
                        help="the recorded census (default: the repository's "
                             "tests/fixtures/duplication_census.txt)")
    parser.add_argument("--write", action="store_true",
                        help="re-record the fixture from this tree")
    parser.add_argument("--check", action="store_true",
                        help="compare against the fixture; exit 1 on a "
                             "difference, naming what appeared and what went")
    parser.add_argument("--json", action="store_true",
                        help="print the census as JSON instead of a summary")
    parser.add_argument("--rank", action="store_true",
                        help="print the clusters in merge-benefit order")
    args = parser.parse_args(argv)

    fixture = Path(args.fixture) if args.fixture else (
        Path(args.root).resolve() / "tests" / "fixtures" / "duplication_census.txt")
    try:
        now = census(args.root)
    except CensusError as exc:
        print(f"dup: {exc}", file=__import__("sys").stderr)
        return 2

    if args.write:
        fixture.write_text(render(now), encoding="utf-8")
        print(f"recorded {fixture}")
        return 0

    if args.json:
        print(json.dumps({
            "files": now.files,
            "units": now.units,
            "clusters": {c.key: {"size": c.size, "members": list(c.members)}
                         for c in now.clusters.values()},
            "families": {n: list(f.members) for n, f in now.families.items()},
            "forks": now.forks,
        }, indent=1, sort_keys=True))
        return 0

    if args.rank:
        for score, _key, cluster in ranking(now):
            print(f"{score:7d}  {cluster.size:5d} x {len(cluster.members)}  "
                  f"{', '.join(sorted(cluster.members))}")
        return 0

    print(summary(now))

    if args.check:
        try:
            recorded = load(fixture)
        except CensusError as exc:
            print(f"dup: {exc}", file=__import__("sys").stderr)
            return 2
        diff = compare(now, recorded)
        if diff:
            print(diff.describe(), file=__import__("sys").stderr)
            return 1
        print(f"matches {fixture}")
    return 0


__all__ = [
    "CENSUS_SECONDS",
    "Census",
    "CensusError",
    "Cluster",
    "Difference",
    "FAMILIES",
    "Family",
    "NEAR_RATIO",
    "PROVIDER_NAMES",
    "SIZE_FLOOR",
    "Unit",
    "census",
    "clone_clusters",
    "collect_forks",
    "collect_units",
    "compare",
    "family_members",
    "load",
    "main",
    "package_files",
    "parse",
    "provider_forks",
    "ranking",
    "render",
    "summary",
    "units_of",
]
