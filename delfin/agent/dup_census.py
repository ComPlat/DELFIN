"""The duplication census: what is built twice in ``delfin/``, counted.

The project rule this serves (2026-12-05) is that every mechanism is built
ONCE in the framework, and that the same or a similar mechanism in several
places is a defect. A rule like that is only worth having if the number is
measured and cannot quietly grow, so this module produces three censuses of
the production tree and ``tests/test_the_duplication_census_freezes_its_number.py``
compares them against a recorded fixture:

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
externally visible calls and the character literals it compares). The one
place a name is read is ``shell_segments``, where it is a required SECOND
half: the structural test alone matched 33 functions, most of them consumers.
No predicate is decided by a name on its own. Docstrings are removed from the
body before the walk, so prose can neither admit nor exclude a member -- with
them in, 8 of the 29 ``heredoc_scan`` members were in that family only because
their docstring mentioned ``<<EOF``. That distinction was measured, not
assumed: name-based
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
measures, no git, no network, no clock. Measured on this tree (982 files,
20001 units, after the frozen subtrees were excluded): 82 s end to end, of
which the clone scan is the large part, because it decides the documented test
itself (multiset share AND the symmetric sequence ratio) with no prefilter; a
cheaper prefilter was measured dropping 175 pairs the test accepts. That is
stated here rather than as a module constant because nothing read the constant,
and a number with no reader is a number that goes stale unobserved.
"""
from __future__ import annotations

import ast
import copy as copy_module
import difflib
import hashlib
from collections import Counter, defaultdict
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path

#: Imported, not restated: this module used to carry its own copy of both the
#: credential-name pattern and the dotted-name walker, and the pattern had
#: already drifted from credflow's. A census of duplication that duplicates the
#: thing it measures is the defect it reports.
from delfin.agent import credflow

#: Identifier splitting, imported not restated. The shell-segment name test used
#: to match a regex against the whole name -- ``re.search("segments?|...")`` --
#: which is a second, weaker splitter than the product's own: it cannot tell a
#: word from a substring. Measured over all 18380 distinct function names in
#: ``delfin/``, the token form accepts and rejects exactly the same 33 names as
#: the regex did, so this is one implementation where there were two.
from delfin.agent.exists_first import words

#: The identifier words that name the job of splitting a shell line into
#: commands. A word, not a substring: ``_segment_distance_sq`` is geometry and
#: is excluded by the structural half, but the NAME test should not have to
#: rely on that.
_SEGMENT_WORDS = frozenset({"segment", "segments", "statement", "statements"})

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

#: Directory prefixes the census does not scan, and therefore cannot gate.
#: Two different reasons are here, and each entry says which:
#:
#: * ``delfin/agent/pack/benchmark/`` -- the copies are templated ON PURPOSE.
#:   The benchmark accept modules must not import the product they grade, so
#:   the scaffolding they share with each other cannot be merged away; 13 of
#:   the 221 clusters were exactly that.
#: * ``delfin/manta/`` and ``delfin/weddell/`` -- frozen prototype code owned
#:   by a different effort, whose merges this package's maintainers do not
#:   decide. 53 of the 182 recorded clusters sat wholly inside ``delfin/manta/``
#:   (measured), so a gate over them asked this package to schedule work on
#:   another owner's paper code. ``delfin/weddell/`` is listed whether or not it
#:   exists in a given tree: it is the same kind of tree, and a prefix that
#:   matches nothing costs nothing.
#:
#: Named as a prefix rather than allowlisted cluster by cluster, because a
#: generated script or a frozen module would each need a new row.
EXCLUDED_PREFIXES: tuple[str, ...] = (
    "delfin/agent/pack/benchmark/",
    "delfin/manta/",
    "delfin/weddell/",
)

#: Strings that name a provider a client talks to. A branch on one of these is
#: the fork the project rule forbids: the client should be asked, not named.
#:
#: Deliberately minimal. ``local`` was here and made 7 of 16 recorded files a
#: false positive, because ``kind == "local"`` (a git checkout) and
#: ``backend == "local"`` (an execution mode) are not providers at all -- the
#: word is the configuration's, not a client's. A word that is also a mode, a
#: kind or a colour cannot be told apart here, so it is not listed. The provider
#: table is being built once elsewhere in the product; when it lands, this tuple
#: should be read from it instead of restated (see ``tests/`` for the pin).
PROVIDER_NAMES: tuple[str, ...] = (
    "kit", "blablador", "openai", "anthropic", "claude", "ollama", "vllm",
)

#: The files whose JOB is the provider table: the one place a provider is
#: allowed to be named. A fork anywhere else is a separate track for one
#: provider, which the project rule (2026-12-11: one path for every provider)
#: forbids, so its count is GATED there -- it may only go down. Inside these
#: files the count is still recorded and printed, never gated.
PROVIDER_TABLE_FILES: tuple[str, ...] = (
    "delfin/agent/model_capabilities.py",
    "delfin/agent/model_setup.py",
    "delfin/agent/pricing.py",
    "delfin/agent/credentials.py",
)
PROVIDER_TABLE_PREFIXES: tuple[str, ...] = ("delfin/agent/providers/",)


def is_provider_table(path: str) -> bool:
    """Whether *path* may name a provider without its fork count gating."""
    return path in PROVIDER_TABLE_FILES or path.startswith(PROVIDER_TABLE_PREFIXES)


#: Methods whose string argument names a provider as a prefix, e.g.
#: ``model.startswith("kit.")``.
_PREFIX_METHODS = frozenset({"startswith", "endswith"})

#: The separator inside a cluster's identity, in ONE place.
#:
#: A cluster's identity is its member set, and three things have to name that
#: set the same way: ``Cluster.key`` (which the fixture and the allowlist
#: record), the fixture row's text (``render``/``parse``) and anything that
#: reads a key's members back (``_members``, used by ``_nearly_the_same``).
#: They used three different separators -- ``" + "``, ``"|"`` and ``"|"`` --
#: and the consequences were measured, not theorised: ``_members(key)``
#: returned the whole key as one member, so a cluster that lost a copy was
#: reported as NEW plus GONE instead of CHANGED, and an allowlist row written
#: in the documented ``<a>|<b>`` shape matched nothing and made ``compare``
#: raise "stale" for every row.
#:
#: ``"|"`` is the choice because it is what the fixture and the allowlist
#: syntax already document and what every recorded row holds; changing the key
#: to ``" + "`` would have rewritten 182 recorded rows for no gain.
KEY_SEPARATOR = "|"

#: The credential-name pattern is credflow's, not a second copy of it: the
#: duplicate that used to live here matched anywhere in the name, so
#: ``MY_SECRETS_DIR`` was a credential and ``DELFIN_RUN_TOKEN`` was one for the
#: wrong reason. ``credflow.SECRET_NAME`` anchors the name and is the pattern
#: the rest of the product scans with.
_CREDENTIAL = credflow.SECRET_NAME

#: The atomic-replace half of a temp-file write. ``Path.replace`` is absent on
#: purpose: ``_dotted`` renders a method call as ``Attr.attr``, so a
#: ``path.replace(target)`` call is recorded as ``Attr.replace`` and never as
#: ``Path.replace`` -- the name that was listed could not match anything.
_ATOMIC_REPLACE = frozenset({"os.replace", "os.rename", "Attr.replace"})
_JSON_WRITE = frozenset({"json.dump", "json.dumps", "Attr.write_text",
                         "Attr.open", "Attr.write"})
_SPLIT_PRIMITIVE = frozenset({"shlex.split", "shlex.shlex"})

#: Call shapes that mark a temporary file without naming ``tempfile``:
#: ``Path.with_suffix('.tmp')`` and friends, plus the ``tempfile`` module itself.
_TEMP_MARK = frozenset({"Attr.with_suffix", "tempfile.NamedTemporaryFile",
                        "tempfile.mkstemp", "tempfile.mkdtemp"})

#: Calls that only a state machine makes while walking a string.
_STATE_CALLS = frozenset({"Attr.setdefault", "Attr.append", "Attr.update"})


class CensusError(RuntimeError):
    """The census cannot run, so its answer is not an answer."""


def _dotted(node: ast.AST) -> str:
    """``a.b.c`` for a call's function expression, ``""`` when it is not one."""
    return credflow._dotted(node)


def _body(fn: ast.AST) -> list[ast.stmt]:
    """The function's statements, with every docstring removed.

    The leading docstring is what a reader means by "the docstring", but a
    bare string expression anywhere else in the body is prose too, and the
    family predicates read calls and character literals out of this body.
    Removing only the first one left an inner docstring free to admit a
    member: 8 of the 29 ``heredoc_scan`` members were in that family because
    a docstring inside them said ``<<EOF``.

    NESTED docstrings are stripped too (:func:`_strip_docstrings`). This walk
    used to remove the leading one only, which left an inner def's prose free
    to satisfy a predicate asked of the OUTER function: 9 of the 30
    ``heredoc_scan`` members were in the family on a docstring alone.
    """
    out: list[ast.stmt] = []
    for stmt in list(getattr(fn, "body", []) or []):
        if isinstance(stmt, ast.Expr) and isinstance(stmt.value, ast.Constant) \
                and isinstance(stmt.value.value, str):
            continue
        out.append(stmt)
    return out


def _strip_docstrings(node: ast.AST) -> ast.AST:
    """*node* with every bare-string statement removed, however deep.

    A docstring is an ``Expr`` holding a string constant, and it is prose
    wherever it sits: at the top of a function, at the top of a nested def, in
    an ``if`` branch. The family predicates ask what a function DOES, so prose
    must not be able to answer. Applied to a COPY for :func:`facts_of`; the
    compared token sequence (:func:`_normalise`) already skips docstrings
    through :func:`_body` and is deliberately not changed here, because the
    recorded clone census was measured with that rule.

    One predicate exception: a bare string that is the WHOLE body of a
    function is still that function's docstring by Python's own rule, and is
    removed like any other.
    """
    # Built as a new tree rather than a deepcopy that is then pruned: the
    # result is the same, but deepcopy's memo bookkeeping took 100 of the
    # census's 410 s. The original tree is never changed.
    def pruned(holder: ast.AST) -> ast.AST:
        fresh = copy_module.copy(holder)
        for field_name, value in ast.iter_fields(holder):
            if isinstance(value, list):
                setattr(fresh, field_name, [
                    pruned(item) if isinstance(item, ast.AST) else item
                    for item in value
                    if not (isinstance(item, ast.Expr)
                            and isinstance(item.value, ast.Constant)
                            and isinstance(item.value.value, str))])
            elif isinstance(value, ast.AST):
                setattr(fresh, field_name, pruned(value))
        return fresh

    return pruned(node)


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
    #: The ``def`` node itself, so the family predicates read the body they
    #: were built from. Held here rather than re-resolved from the tree by
    #: qualified name: that lookup walked the whole file once per unit and
    #: cost 57 s of the census's 68 s (measured), for an answer the walk that
    #: produced the unit already had. Keyword-only in practice -- see the
    #: ``node=`` call in :func:`units_of`.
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
        return KEY_SEPARATOR.join(sorted(self.members))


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
    """What changed against the fixture, and which of it GATES.

    Only the clone clusters are findings. They are the one column the census
    can prove from the tree itself: an identical normalised body, or two bodies
    at or above ``NEAR_RATIO``, over a relation made transitive by union-find.

    ``families_*`` are REPORTED and not gated. A family is a guess from a
    predicate that was measured to be weaker than the question it is asked:
    the recorded ``credential_read`` family held ``_ensure_orca_scratch_dir``
    and ``dashboard.create_dashboard``, and ``quote_state_scanner`` held
    ``skills._parse_frontmatter``, none of which are the mechanism the family
    names; ``delfin/agent/swarm/prior_art.py``'s ``resemblance`` answers "is
    this the same mechanism" from the body instead.

    ``forks_*`` GATE outside the provider table (:attr:`forks_gated`) and are
    reported inside it. A fork does not ask "is this the same mechanism"; it
    asks "does this file branch on a provider's name", and the predicate
    answers exactly that from the syntax. The rule it enforces (2026-12-11):
    one path for every provider, the provider named only in its table.

    Keeping a guess INSIDE the gate is worse than not gating: a finding a
    reviewer cannot defend is a finding they silence by adding a fixture row,
    and each row weakens every real one beside it.
    """

    clusters_appeared: list[Cluster] = field(default_factory=list)
    clusters_vanished: list[str] = field(default_factory=list)
    #: Reported, never gated -- see the class docstring.
    families_appeared: list[str] = field(default_factory=list)
    families_vanished: list[str] = field(default_factory=list)
    forks_increased: list[tuple[str, int, int]] = field(default_factory=list)
    forks_decreased: list[tuple[str, int, int]] = field(default_factory=list)
    #: Accepted clusters the reviewer allowed, as ``(key, reason)``. Printed
    #: so the allowance is visible in the CI log rather than silently swallowed.
    allowed: list[tuple[str, str]] = field(default_factory=list)

    @property
    def forks_gated(self) -> list[tuple[str, int, int]]:
        """The fork changes that FAIL: every rise or fall outside the provider
        table (:func:`is_provider_table`).

        A rise is a new branch on a provider's NAME in a file whose job is not
        the provider table -- the separate track the rule forbids, and unlike
        a family the predicate is exact here: a comparison against, or a
        prefix test on, a provider-name literal (:func:`provider_forks`). A
        fall must lower its row in the same change, or the number could drift
        back up unseen; that is the ratchet's other direction.
        """
        return [row for row in self.forks_increased + self.forks_decreased
                if not is_provider_table(row[0])]

    def __bool__(self) -> bool:
        """Whether the ratchet FAILS: a clone cluster, or a provider fork that
        changed outside the provider table.

        Deliberately not ``any(describe())``: families and table-file forks
        are still printed, and printing is not failing.
        """
        return bool(self.clusters_appeared or self.clusters_vanished
                    or self.forks_gated)

    def describe(self) -> str:
        """One line per finding, naming names -- what a failure message quotes."""
        lines: list[str] = []
        # A cluster whose member SET moved is not a new duplicate: it was
        # renamed, or one of its copies was removed. Saying "NEW" for those
        # made a merge look like a regression and a regression look like a
        # merge, which is the distinction a reviewer has to spend attention on.
        vanished = set(self.clusters_vanished)
        for cluster in self.clusters_appeared:
            moved = _nearly_the_same(cluster.key, vanished)
            if moved is not None:
                lines.append(f"CHANGED clone cluster: was {moved}, now "
                             f"{cluster.key}")
            else:
                lines.append(f"NEW clone cluster (size {cluster.size}): "
                             f"{', '.join(sorted(cluster.members))}")
        for key in self.clusters_vanished:
            if any(_nearly_the_same(c.key, {key}) for c in self.clusters_appeared):
                continue                     # already reported as CHANGED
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
        for key, reason in self.allowed:
            lines.append(f"ALLOWED clone cluster {key}: {reason}")
        return "\n".join(lines)


# ---------------------------------------------------------------------------
# The tree
# ---------------------------------------------------------------------------

def _members(key: str) -> frozenset[str]:
    """The member names of a rendered cluster key."""
    return frozenset(m for m in key.split(KEY_SEPARATOR) if m)


def _nearly_the_same(key: str, others: Iterable[str]) -> str | None:
    """The cluster in *others* that *key* is a rename/shrink of, if any.

    A reviewer's question about a changed cluster is "is this the same defect
    or a new one?", and the answer is visible in the member sets: a cluster
    that lost one member, or gained one, or had one renamed, shares almost all
    of its members with the old row. A shared member plus a member count within
    one of the old cluster is the definition used here; anything else is NEW.
    """
    mine = _members(key)
    for other in others:
        theirs = _members(other)
        if not mine or not theirs:
            continue
        if mine & theirs and abs(len(mine) - len(theirs)) <= 1:
            return other
    return None


def package_files(root: Path | str) -> list[Path]:
    """Every ``.py`` file of the production tree, sorted.

    *root* is the repository root or the package directory itself. A root that
    holds no package raises: an empty walk would report a clean census, which
    is the one answer this must never give by accident.

    Files under :data:`EXCLUDED_PREFIXES` are skipped. They are templated
    scaffolding that is identical on purpose -- the benchmark accept modules
    may not import the product they grade, so their shared shape cannot be
    merged away, and 13 of the recorded clusters were exactly that.
    """
    base = Path(root)
    package = base / "delfin" if (base / "delfin").is_dir() else base
    if not package.is_dir():
        raise CensusError(f"no delfin/ package under {base} -- nothing to census")
    top = package.parent
    found = sorted(
        p for p in package.rglob("*.py")
        if "__pycache__" not in p.parts
        and not p.relative_to(top).as_posix().startswith(EXCLUDED_PREFIXES))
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

    The filter exists because normalising a function's body to compare it is
    the expensive half of the census, and only bodies that can cluster need it.
    A body used to be normalised twice -- once for the compared sequence and
    once per top-level statement for a rare-statement prefilter -- and that
    prefilter is gone (it dropped 175 pairs the test accepts), so a body is now
    normalised once.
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
                    # ``node=`` by keyword, never positionally: a field was
                    # once inserted before ``node`` and a positional call put
                    # the AST into the wrong field, which left the family
                    # census with no body to read and made every family
                    # disappear.
                    yield Unit(f"{rel}::{_qualify(prefix, child.name)}", rel,
                               child.name, tokens, node=child)
                else:
                    # Below the floor: not a cluster candidate, but the family
                    # census still asks what it does, so the node is kept.
                    yield Unit(f"{rel}::{_qualify(prefix, child.name)}", rel,
                               child.name, (), node=child)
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


def _near_pairs(candidates: Sequence[Unit], ratio: float = NEAR_RATIO
                ) -> set[tuple[int, int]]:
    """Every pair whose token multisets are near-identical, exactly.

    This scan decides the documented test itself -- multiset share over the
    union AND the (symmetric) sequence ratio -- so there is no prefilter left
    to drop a pair. That matters because an earlier attempt kept the cheap
    multiset check as a prefilter and let only the survivors reach the sequence
    ratio; measured against a brute-force run of the same documented test, that
    dropped 175 pairs the test accepts, including five independent
    ``_atomic_write`` copies, ``process_budget._children ~ subreaper._children``
    and ``bash_jobs._atomic_write_json ~ scheduler._write_json``. The sequence
    ratio is not implied by the multiset share: a reordered copy scores low on
    one measure and high on the other.

    What this replaces: a rare-statement anchor (a top-level statement
    fingerprint in at most 8 functions) made the near-identical half
    affordable. Measured against an exhaustive run it found 177 clusters where
    221 existed, missing 44 real ones and fragmenting the large ones an
    11-member ``_format_xyz`` read back as 5 + 4 because the pairs that would
    have joined the fragments were anchored on a block too common to index. It
    also made the answer depend on the rest of the tree: one unrelated file
    full of ``def f(): return None`` pushed a recorded pair over the frequency
    cap and the ratchet then reported that cluster GONE.

    Affordable without any prefilter, by walking sizes instead of pairs::

    * the size window, found by binary search on the sorted sizes rather than
      by comparing every pair -- a pair further apart than *ratio* in size
      cannot reach *ratio* over its union, so it is never visited;
    * the multiset share is computed as the intersection over the union of two
      ``Counter`` objects, which is 30,000x cheaper per pair than a sequence
      alignment. On this tree it rejects five of every six in-window pairs, and
      only the survivors reach ``difflib``.

    Measured on 10,633 candidates and 5,506,000 in-window pairs: 4.6 s for the
    whole scan, against 79 s for the same scan with the full intersection
    computed for every pair and 115 s for the naive all-pairs form.

    ``ratio`` is turned into an exact fraction for the SIZE window only. The
    window is a hard cut and must be safe: ``as_integer_ratio`` on 0.9 gives
    the exact binary value, a hair above 0.9, so the window as written can
    exclude a pair whose sizes are exactly 1/ratio apart. That was measured --
    it dropped an 111-vs-117-token pair that the float test accepts -- so the
    bound is relaxed by one token, which can only ever look at one extra pair.
    The decision itself is always the float comparison, exactly as documented.
    """
    sizes = [u.size for u in candidates]
    counters = [Counter(u.tokens) for u in candidates]
    order = sorted(range(len(candidates)), key=lambda i: (sizes[i], i))

    # ratio as an exact fraction, so the size window is decided in integers.
    num, den = ratio.as_integer_ratio()          # not exactly 9/10: see above

    pairs: set[tuple[int, int]] = set()
    for pos, i in enumerate(order):
        si = sizes[i]
        if not si:
            continue
        # |L| <= |S| / ratio, relaxed by the one token the fraction's rounding
        # can cost. Safe as a hard cut: with inter <= |S|, a pair whose sizes
        # are further apart than 1/ratio cannot reach the ratio.
        upper = (si + 1) * den // num + 1
        for q in range(pos + 1, len(order)):
            j = order[q]
            if sizes[j] > upper:
                break
            # The multiset intersection, counted over the smaller counter;
            # the union follows as |A| + |B| - intersection. The same
            # integers as ``sum((a & b).values())`` and ``sum((a | b)
            # .values())`` without building two Counters per pair.
            a, b = counters[i], counters[j]
            if len(a) > len(b):
                a, b = b, a
            inter = 0
            for key, count in a.items():
                other = b.get(key)
                if other:
                    inter += count if count < other else other
            union = si + sizes[j] - inter
            if not union or inter / union < ratio:
                continue
            left, right = candidates[i].tokens, candidates[j].tokens
            first = difflib.SequenceMatcher(None, left, right,
                                            autojunk=False).ratio()
            swapped = difflib.SequenceMatcher(None, right, left,
                                              autojunk=False).ratio()
            if min(first, swapped) >= ratio:
                # Normalised to (smaller index, larger index): the walk visits
                # units in SIZE order, so an unnormalised pair would name the
                # same two units differently from one run to the next and a
                # set comparison against another scan would not line up.
                pairs.add((i, j) if i < j else (j, i))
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

    # A function that CONTAINS another one is not a copy of it. The normalised
    # body of an outer def includes its nested defs, so `_gfn_follow_step` and
    # the `_work` defined inside it are alike by construction, and the share
    # can only grow with the child's size. This was the largest "cluster" the
    # corrected scan reported (size 2549), which is how it was noticed: the
    # pair is containment, and no merge can remove it.
    #
    # Keyed by qualified name, not an all-pairs scan: the pair form was
    # 10,600 x 10,600 string comparisons and cost 14 s of a 19 s census.
    def _contained(i: int, j: int) -> bool:
        a, b = candidates[i].name, candidates[j].name
        short, long = (a, b) if len(a) <= len(b) else (b, a)
        return long.startswith(short + ".")

    edges = _exact_edges(candidates)
    # _near_pairs has ALREADY decided this pair by the same test: the multiset
    # share over the union AND the symmetric sequence ratio at *ratio*. This
    # loop used to recompute both SequenceMatcher ratios to ask the question a
    # second time, which doubled the most expensive part of the census for an
    # answer it had been handed.
    for i, j in _near_pairs(candidates, ratio):
        if _contained(i, j):
            continue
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
    #: Numbers of top-level loops, which is what a retry-with-sleep shape and a
    #: heredoc scan are made of.
    loops: int
    #: Assignments written INSIDE a top-level loop. A quote state machine keeps
    #: its state in a variable it reassigns each character; a stripper that
    #: merely replaces both quote characters never does.
    assigns_in_loop: int


def facts_of(fn: ast.AST) -> Facts:
    """One walk of *fn*'s own body, recording every family's evidence.

    The walk starts in :func:`_body`, so the function's own docstrings are
    prose and not evidence. It used to start at *fn* itself, which made every
    string constant in the ``def`` -- the docstring included -- count as
    evidence, and put 9 of 30 ``heredoc_scan`` members in that family on a
    docstring alone.
    """
    calls: set[str] = set()
    strings: list[str] = []
    chars: set[str] = set()
    loop_chars: set[str] = set()
    env_credentials: set[str] = set()
    loops = 0
    assigns_in_loop = 0

    def walk(node: ast.AST) -> None:
        nonlocal loops
        nonlocal assigns_in_loop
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
                    if isinstance(inner, (ast.Assign, ast.AugAssign)):
                        assigns_in_loop += 1
                    if isinstance(inner, ast.Constant) \
                            and isinstance(inner.value, str) \
                            and len(inner.value) == 1:
                        loop_chars.add(inner.value)
            walk(child)

    # The stripped node, not ``fn`` itself: same walk as before, over a copy
    # whose docstrings are gone. Walking the body STATEMENTS instead would
    # start below the top-level ``for``/``while`` and stop counting it
    # (measured: ``loops`` read 0 for a function whose only statement was a
    # loop), which is a different question than the one asked here.
    walk(_strip_docstrings(fn))
    return Facts(frozenset(calls), tuple(strings), frozenset(chars),
                 frozenset(loop_chars), frozenset(env_credentials), loops,
                 assigns_in_loop)


def _splits_shell_line(name: str, facts: Facts) -> bool:
    """A function whose stated job is splitting a shell line into commands.

    The name half is what separates the mechanism from a CONSUMER of one: on
    this tree a pure structural test matched 33 functions, most of them
    (``_git_program_config_write``, ``_check_files``) callers that split a line
    on the way to something else. The primitive half is what separates it from
    a function that merely says "segment" in its name.

    ``re.compile`` is NOT evidence on its own. It was, and it matched every
    function that builds a regex for any reason -- ``_parse_frontmatter``,
    ``_extract_base_label`` and the other strippers that have nothing to do
    with shell syntax. A hand-written segmenter compiles a pattern and then
    splits with it, so the pattern has to be USED to split.
    """
    parts = set(words(name))
    if not (_SEGMENT_WORDS & parts
            or {"split", "pipeline"} <= parts):
        return False
    if _SPLIT_PRIMITIVE & facts.calls:
        return True
    return bool({"re.split", "re.findall"} & facts.calls)


def _is_quote_state_scanner(leaf: str, facts: Facts) -> bool:
    """A loop that branches on both quote characters AND is a state machine.

    Branching on ``'`` and ``"`` is not enough: a stripper that walks a line
    removing both quote characters does that, and it has no state. The state
    is what the family is about, so one of the assignment/flag shapes has to be
    present too.
    """
    if not ("'" in facts.loop_chars and '"' in facts.loop_chars):
        return False
    return bool(_STATE_CALLS & facts.calls) or facts.assigns_in_loop > 0


def _is_heredoc_scanner(leaf: str, facts: Facts) -> bool:
    """A loop over a string that looks for ``<<``: a heredoc consumer."""
    return facts.loops > 0 and any("<<" in s for s in facts.strings)


def _is_json_atomic_write(leaf: str, facts: Facts) -> bool:
    """A write through a temp file and a rename -- JSON specifically.

    The old version required ``tempfile.*``, and missed at least forty writers
    that build the temporary name differently (``path.with_suffix('.tmp')``,
    a ``.tmp`` sibling, ``NamedTemporaryFile`` assigned to a name first). The
    shape that actually defines the mechanism is: write somewhere temporary,
    then move it into place. JSON is then told apart by the serialisation, not
    by ``tempfile``.
    """
    if not _ATOMIC_REPLACE & facts.calls:
        return False
    if not (_TEMP_MARK & facts.calls or any(".tmp" in s for s in facts.strings)):
        return False
    if _JSON_WRITE & facts.calls:
        return True
    return any("json" in s.lower() for s in facts.strings)


def _is_credential_read(leaf: str, facts: Facts) -> bool:
    """A read whose name literal is a credential name.

    Both halves of how the product reads a credential are here: out of the
    environment, and through ``credflow``'s loaders (which is where
    ``load_credential`` and its one-line wrappers live). The environment read
    used to accept ANY name matching the credential pattern, which admitted
    ``DELFIN_RUN_TOKEN`` (a run identifier, not a secret) and
    ``_ensure_orca_scratch_dir``; the pattern is now credflow's anchored one
    AND the value has to be read out of the environment.
    """
    if facts.env_credentials:
        return True
    return bool(credflow.LOADERS & {c.rsplit(".", 1)[-1] for c in facts.calls})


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

def _names_a_provider(node: ast.AST) -> bool:
    """True when *node* is, or contains, a provider-name literal.

    A comparison against a tuple or set literal (``p in ("kit", "openai")``)
    is the same branch as ``p == "kit"``, and was NOT counted before: the
    docstring promised it and the code looked only at ``Constant`` operands,
    so every such comparison in the tree was invisible.
    """
    if isinstance(node, ast.Constant):
        return isinstance(node.value, str) and node.value in PROVIDER_NAMES
    if isinstance(node, (ast.Tuple, ast.Set, ast.List)):
        return any(_names_a_provider(e) for e in node.elts)
    if isinstance(node, ast.Dict):
        return any(_names_a_provider(k) for k in node.keys if k is not None)
    return False


def provider_forks(tree: ast.Module) -> int:
    """How often *tree* selects behaviour by naming a provider.

    Two shapes, both resolved from the syntax rather than from the text:

    * a comparison against a provider-name literal (``== "kit"``,
      ``in ("kit", "openai")`` -- the container spelling is counted too, and
      was not before);
    * a ``startswith`` / ``endswith`` whose argument is one
      (``model.startswith("kit.")``) -- the prefix form that a rename to
      ``kit.provider`` would silently defeat, which is why it is counted.
    """
    count = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Compare):
            if any(_names_a_provider(o) for o in [node.left, *node.comparators]):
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


def load_accepted_clusters(path: Path | str) -> dict[str, str]:
    """``{cluster key: reason}`` from the reviewed allowlist file.

    Not ``scripts/check_dependency_licences.load_allowlist``: that reads a
    TOML table of package licences, and this reads one TAB-separated cluster
    key per row. Same job name, different file format, so the name says which
    finding it accepts.

    The old way to make the ratchet green was ``--write``, which re-records
    EVERYTHING: a legitimate merge and a newly pasted duplicate disappeared in
    the same act, and a reviewer reading the diff saw one regenerated fixture.
    This file is the narrow door instead -- one row per accepted cluster, with
    the sentence that says why it is accepted, so the acceptance is reviewed as
    its own diff. A row without a reason is refused, and a row for a cluster
    that is not in the census is refused too: an allowlist that outlives its
    finding is how an exemption turns into a permanent blind spot.

    Format, TAB-separated, ``#`` for comments::

        <a>|<b>   <why this duplication is not a defect>

    An absent file is an empty allowlist, which is the normal state.
    """
    p = Path(path)
    if not p.exists():
        return {}
    out: dict[str, str] = {}
    try:
        text = p.read_text(encoding="utf-8")
    except OSError as exc:
        raise CensusError(f"allowlist {p} cannot be read: {exc}") from exc
    for number, line in enumerate(text.splitlines(), 1):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t", 1)
        if len(parts) != 2 or not parts[1].strip():
            raise CensusError(
                f"{p}:{number}: an allowlist row needs a cluster key, a TAB and "
                f"the reason it is accepted -- got {line!r}")
        key, reason = parts[0].strip(), parts[1].strip()
        if key in out:
            raise CensusError(f"{p}:{number}: {key} is allowed twice")
        out[key] = reason
    return out


def compare(now: Census, recorded: Census,
            allow: Mapping[str, str] | None = None) -> Difference:
    """What changed against *recorded* (the fixture), in both directions.

    *allow* is :func:`load_accepted_clusters`'s answer. A cluster it accepts is
    reported in :attr:`Difference.allowed` -- printed, so the exemption is in
    the log -- and is not counted as new. A key in *allow* that matches
    nothing in either census is an error: an exemption whose finding has gone
    must be deleted, or it would silently cover a future duplicate.
    """
    allow = dict(allow or {})
    used: set[str] = set()
    diff = Difference()
    for key, cluster in now.clusters.items():
        if key not in recorded.clusters:
            if key in allow:
                diff.allowed.append((key, allow[key]))
                used.add(key)
            else:
                diff.clusters_appeared.append(cluster)
    for key in recorded.clusters:
        if key not in now.clusters:
            if key in allow:
                diff.allowed.append((key, allow[key]))
                used.add(key)
            elif key not in allow:
                diff.clusters_vanished.append(key)
    stale = sorted(set(allow) - used)
    if stale:
        raise CensusError(
            "allowlist rows that match no cluster in the census (delete them, "
            "or the exemption would cover a future duplicate): "
            + "; ".join(stale))

    now_members = now.family_keys()
    was_members = recorded.family_keys()
    diff.families_appeared = sorted(now_members - was_members)
    # Every vanished row is reported, whether or not this tree holds its file.
    # An earlier version excused the ones whose file is missing, on the theory
    # that a landing branch measured against a bigger tree's fixture should not
    # be told to delete rows. From a tree on disk the two cases are the same
    # observation -- the file is absent -- so the census could not honestly say
    # which it had, and the exemption hid a real deletion as readily as it
    # spared a branch. With families no longer gating, nothing needs saving and
    # nothing is excused: the row is printed, and printing is not failing.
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
#                                             different code, one job. REPORTED
#                                             ONLY: a family is a guess from a
#                                             predicate and does not fail CI.
#   fork         <count>   <file>            branches on a provider name in
#                                             that file. GATED outside the
#                                             provider table (model_capabilities,
#                                             model_setup, pricing, credentials,
#                                             providers/): may only go down.
#
# THE GATED NUMBERS MAY ONLY GO DOWN: the clone clusters, and the provider
# forks outside the provider table (one path for every provider, 2026-12-11).
# A fork that rose fails; a fork that fell must lower its row. A new
# clone cluster fails the test, which names every member; a cluster that was
# merged away has to remove its row, because a fixture row that no longer
# matches is a stale entry that would let the number drift back up.
#
# Family members, and fork counts inside the provider table, are RECORDED AND
# PRINTED, and never fail the test. The family predicates were measured to
# admit functions that are not the mechanism they name, and swarm/prior_art.py already answers "is this the same
# mechanism" from the body's rare literals, mechanically and across revisions.
# A row a reviewer cannot defend is a row they silence, and every silenced row
# weakens the real findings beside it.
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
                     + KEY_SEPARATOR.join(sorted(cluster.members)))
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
            members = tuple(sorted(m for m in name.split(KEY_SEPARATOR) if m))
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
    parser.add_argument("--accepts", default=None,
                        help="reviewed allowlist of accepted clusters (default: "
                             "tests/fixtures/duplication_census_accepted.txt, "
                             "or none when absent)")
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
    accepts = Path(args.accepts) if args.accepts else fixture.with_name(
        "duplication_census_accepted.txt")
    try:
        now = census(args.root)
    except CensusError as exc:
        print(f"dup: {exc}", file=__import__("sys").stderr)
        return 2

    if args.write:
        # The number may only go DOWN, and this is the door it could go UP
        # through. Measured before this guard: record a clean tree (0
        # clusters), add a copied function, run `--write`, and it exited 0
        # with the cluster recorded -- the ratchet was then green on a
        # brand-new duplicate, and the person who adds a copy is the person
        # who runs this command.
        #
        # So compare against the fixture and refuse to raise the GATED number
        # (clusters and copies). Lowering it is what this command is FOR: a
        # merge removes copies, and the frozen subtrees were excluded, so the
        # number has to be recordable downwards. An absent fixture has nothing
        # to compare with and records, which is how a tree gets its first one.
        refused = ""
        if fixture.exists():
            try:
                was = load(fixture)
            except CensusError as exc:
                print(f"dup: {exc}", file=__import__("sys").stderr)
                return 2
            grew = compare(now, was)
            if grew.clusters_appeared:
                refused = (
                    "refusing to record: the clone census ROSE against "
                    f"{fixture} -- the number may only go down.\n"
                    + "\n".join(
                        f"  cluster {c.size} nodes: "
                        + ", ".join(sorted(c.members))
                        for c in grew.clusters_appeared)
                    + "\nA new duplicate is a defect to remove, not a row to "
                      "add. If every cluster above IS a merge artefact, say so "
                      "under '## Prior art' in the pull request instead of "
                      "silencing the ratchet.")
        if refused:
            print(f"dup: {refused}", file=__import__("sys").stderr)
            return 1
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
            allowed = load_accepted_clusters(accepts)
        except CensusError as exc:
            print(f"dup: {exc}", file=__import__("sys").stderr)
            return 2
        diff = compare(now, recorded, allowed)
        if diff:
            print(diff.describe(), file=__import__("sys").stderr)
            return 1
        print(f"matches {fixture}")
        return 0
    return 0


__all__ = [
    "Census",
    "CensusError",
    "Cluster",
    "Difference",
    "EXCLUDED_PREFIXES",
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
    "load_accepted_clusters",
    "main",
    "package_files",
    "parse",
    "provider_forks",
    "ranking",
    "render",
    "summary",
    "units_of",
]
