"""The covalent-radii tables and their loader live in exactly one place.

``delfin.xyz_io`` owns the names: the static Pyykko-2009 table
``_COVALENT_RADII_PYYKKO_2009`` and the resolver ``_covalent_radii_table``
the bond cut-offs of the topology gate and the complex builder read, the
built-in ``_COVALENT_RADII_FALLBACK`` of the first-sphere writers and the
OCCUPIER, and the ``_load_covalent_radii`` loader that reads mendeleev.
Everything else must resolve through them. A second copy elsewhere
drifts (the old copy said Fe 1.25 where mendeleev says 1.16) and a second
loader cache makes the answer depend on which copy a call happened to
reach.

The scan walks ``delfin/**/*.py`` with ``ast`` and fails when a module
outside the owner (or the allow-list below)

* defines a dict binding named ``*COVALENT_RADII*FALLBACK*`` — the table,
* defines a function whose body reads a ``covalent_radius_pyykko`` attribute
  AND binds a name matching ``*RADII*CACHE*`` or ``*COVALENT_RADII*`` — a
  private loader with its own cache.

Different radius CONVENTIONS are deliberately not this mechanism and are
allow-listed with their reason: MANTA's Cordero table (its own session),
van der Waals tables, DELFIN-tuned display radii, JS viewer tables, and
per-element one-off mendeleev lookups for double/triple-bond radii (no
whole-table copy, no bond cut-off).
"""
from __future__ import annotations

import ast
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
DELFIN = REPO / "delfin"

# The owner of the mechanism.
OWNER = "delfin/xyz_io.py"

# Files the scan flags today that are NOT this mechanism, each with its
# reason. The list holds ONLY the KEEP-SEPARATE conventions named in the
# package brief — different radius conventions with their own owners. It
# deliberately does NOT contain the consumers (occupier, topology_hard_gate,
# build_up_complex, ...): they resolve through the owner's names (imports
# and calls are not copies), so they pass the scan without an entry — and
# keeping them out means a future re-copy there fails instead of being
# masked by a name on the list. KEEP sites whose tables carry other names
# (MANTA COV_R/_COVALENT_RADII imports, the JS viewer table, results_overview's
# _XYZ_COVALENT, per-element pyykko double/triple lookups) are not matched
# by the scan's name rules at all and need no entry.
ALLOW_LIST = {
    # MANTA session (KEEP SEPARATE — frozen derived tables, its own owner):
    "delfin/manta/ml_tables.py": "MANTA feature table (frozen ML input)",
    "delfin/manta/_topology_hash.py": "MANTA hash table (frozen)",
    "delfin/manta/_xtb_refiner.py": "MANTA refiner table (frozen)",
    # WEDDELL session (KEEP SEPARATE — its own detectors):
    "delfin/weddell/detectors/find_topology_diagnostic.py":
        "WEDDELL detector table (Cordero)",
    "delfin/weddell/detectors/find_topology_diagnostic_v2.py":
        "WEDDELL detector table (own convention)",
    # DELFIN-tuned display convention (KEEP SEPARATE):
    "delfin/ts_goat.py": "DELFIN-tuned reactive-centre radii (pinned set)",
}


def _rel(path: Path) -> str:
    return path.relative_to(REPO).as_posix()


def _reads_pyykko_attr(fn: ast.AST) -> bool:
    """True if the subtree reads an attribute named covalent_radius_pyykko."""
    return any(isinstance(n, ast.Attribute)
               and n.attr == "covalent_radius_pyykko"
               for n in ast.walk(fn))


# Files the read sandbox hides by name (the repo's secret deny-list); the
# scan never reads them anywhere, on any tree, so the skip is a rule, not
# a reaction to a PermissionError. None of them can hold a radii table
# legitimately, and if one ever does, the value tests fail on it anyway.
import fnmatch
_SECRET_NAMES = ("credentials*", ".env*", "*.key", "*.pem", "*.p12",
                 "*_history", "id_rsa*")


def _is_secret_name(path: Path) -> bool:
    return any(fnmatch.fnmatch(path.name, pat) for pat in _SECRET_NAMES)


def _findings(path: Path) -> list[str]:
    if _is_secret_name(path):
        return []
    src = path.read_text(encoding="utf-8")
    try:
        tree = ast.parse(src)
    except SyntaxError:  # pragma: no cover - a broken file fails other tests
        return []
    out: list[str] = []

    # 1) A covalent-radii table bound as a non-empty dict literal outside
    #    the owner. Import aliases and empty stubs are not copies.
    for node in ast.walk(tree):
        targets: list[ast.expr] = []
        value = None
        if isinstance(node, ast.Assign):
            targets, value = node.targets, node.value
        elif isinstance(node, ast.AnnAssign):
            targets, value = [node.target], node.value
        for t in targets:
            if (isinstance(t, ast.Name) and "COVALENT_RADII" in t.id
                    and isinstance(value, ast.Dict) and value.keys):
                out.append(f"{t.id} bound with a dict literal at line {node.lineno}")

    # 2) A private loader: reads the pyykko attribute AND binds a radii cache.
    for fn in [n for n in ast.walk(tree)
               if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef))]:
        if not _reads_pyykko_attr(fn):
            continue
        cache_bound = False
        for n in ast.walk(fn):
            names: list[ast.expr] = []
            if isinstance(n, ast.Assign):
                names = n.targets
            elif isinstance(n, ast.AnnAssign):
                names = [n.target]
            elif isinstance(n, ast.AugAssign):
                names = [n.target]
            for t in names:
                base = t
                while isinstance(base, (ast.Subscript, ast.Attribute)):
                    base = base.value
                if isinstance(base, ast.Name) and "RADII" in base.id \
                        and "CACHE" in base.id.upper():
                    cache_bound = True
        if cache_bound:
            out.append(f"loader-like function {fn.name} at line {fn.lineno} "
                       "binds its own radii cache")

    # 3) The fallback DECISION spelled out outside the owner: an `or`
    #    whose right side names the whole-table fallback
    #    (`loader(...) or _COVALENT_RADII_FALLBACK`). This is the shape
    #    that made bond cut-offs depend on which source answered; the
    #    owner's _covalent_radii_table is the only place allowed to
    #    resolve it.
    for node in ast.walk(tree):
        if isinstance(node, ast.BoolOp) and isinstance(node.op, ast.Or):
            for val in node.values[1:]:
                for sub in ast.walk(val):
                    if (isinstance(sub, ast.Name)
                            and "COVALENT_RADII" in sub.id
                            and ("FALLBACK" in sub.id.upper()
                                 or "PYYKKO" in sub.id.upper())):
                        out.append(
                            "fallback decision spelled out at line "
                            f"{node.lineno}: call delfin.xyz_io."
                            "_covalent_radii_table() instead")
                        break
    return out


def test_radii_mechanism_lives_in_the_owner_only():
    offenders: list[str] = []
    for path in sorted(DELFIN.rglob("*.py")):
        rel = _rel(path)
        if rel == OWNER:
            continue
        hits = _findings(path)
        if not hits:
            continue
        if rel in ALLOW_LIST:
            continue
        offenders.extend(f"{rel}: {h}" for h in hits)

    assert not offenders, (
        "covalent-radii mechanism copied outside delfin/xyz_io.py "
        "(the owner). One table, one loader, one cache:\n  "
        + "\n  ".join(offenders))


def test_owner_actually_holds_the_mechanism():
    """The scan is not vacuously green: the owner defines the table, the
    loader AND the one resolver that decides between them — the base has
    no resolver, every consumer spelled the choice out itself."""
    tree = ast.parse((REPO / OWNER).read_text(encoding="utf-8"))
    defined = set()
    for node in tree.body:
        if isinstance(node, ast.Assign):
            defined |= {t.id for t in node.targets if isinstance(t, ast.Name)}
        elif isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
            defined.add(node.target.id)
        elif isinstance(node, ast.FunctionDef):
            defined.add(node.name)
    assert {"_COVALENT_RADII_FALLBACK", "_COVALENT_RADII_PYYKKO_2009",
            "_load_covalent_radii", "_covalent_radii_table"} <= defined, (
        "the owner must hold table, loader and resolver "
        "_covalent_radii_table — the single decision point every bond "
        "cut-off resolves through")
    # The resolver must actually consult BOTH sources, in this order:
    # loader first, static table as the answer when the loader has none.
    resolver = next((n for n in tree.body
                     if isinstance(n, ast.FunctionDef)
                     and n.name == "_covalent_radii_table"), None)
    assert resolver is not None
    src = ast.unparse(resolver)
    assert "_load_covalent_radii" in src, "resolver ignores the loader"
    assert "_COVALENT_RADII_PYYKKO_2009" in src, "resolver ignores the table"
    # And the consumers must NOT hold a spelled-out decision any more:
    # their bond paths resolve through the owner's resolver.
    for rel in ("delfin/topology_hard_gate.py", "delfin/build_up_complex.py"):
        consumer = (REPO / rel).read_text(encoding="utf-8")
        assert "_covalent_radii_table" in consumer, (
            f"{rel} must take its radii from the owner's resolver")
        assert "or _COVALENT_RADII" not in consumer, (
            f"{rel} still spells the loader-or-table choice out itself")


def test_allow_list_holds_exactly_the_files_the_scan_flags():
    """The allow-list and the scan agree both ways: every entry is a file
    the scan flags today (a stale entry would mask a future copy), and
    every file the scan flags is on the list with a stated reason."""
    flagged = set()
    for path in sorted(DELFIN.rglob("*.py")):
        rel = _rel(path)
        if rel != OWNER and _findings(path):
            flagged.add(rel)
    stale = sorted(set(ALLOW_LIST) - flagged)
    assert not stale, (
        "allow-list entries no file flags any more (stale mask):\n  "
        + "\n  ".join(stale))
    unexplained = sorted(flagged - set(ALLOW_LIST))
    assert not unexplained, (
        "files carry a covalent-radii table outside the owner without an "
        "allow-list reason:\n  " + "\n  ".join(unexplained))
    for rel, reason in ALLOW_LIST.items():
        assert reason.strip(), f"{rel}: allow-list entry without a reason"
        assert (REPO / rel).exists(), f"allow-list names a missing file: {rel}"
