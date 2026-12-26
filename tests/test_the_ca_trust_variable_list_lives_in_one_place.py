"""The CA-trust environment-variable list lives in one place.

``delfin/agent/mcp_credentials.py`` holds ``_TRUST_VARS``, the variables a
process reads to trust the injecting forwarder's CA. The branch cage used to
spell out its own three-name tuple (``delfin/agent/swarm/branch_cage.py``,
``run``), which drifted from the owner and omitted ``NODE_EXTRA_CA_CERTS``.

These tests state the rule with ``ast``:

* the owner defines the list and names the four client spellings;
* no module outside the owner and the recorded keep-sites spells a trust
  variable name as a string literal, nor spells its own CA-trust list;
* the cage reads the owner's list rather than a literal;
* the two keep-sites that legitimately build a TLS context (the forwarder's
  strict upstream context and the dashboard's loopback CERT_NONE context)
  stay where they are and do not become a trust-variable list.

The allow-list holds only the owner and the KEEP sites, each with its reason.
"""
from __future__ import annotations

import ast
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parent.parent

OWNER = "delfin/agent/mcp_credentials.py"

#: Modules allowed to spell a CA-trust variable name, each with its reason.
ALLOWED_TRUST_LITERAL = {
    OWNER: "owner of the list; defines _TRUST_VARS",
    "delfin/agent/scrub.py":
        "KEEP: pass-through allow-list of child environment names, different "
        "mechanism (scrub.scrubbed_child_env)",
}

#: Modules allowed to build a TLS context of their own, each with its reason.
ALLOWED_TLS_CONTEXT = {
    "delfin/agent/swarm/branch_cage.py":
        "KEEP: _upstream_context, the forwarder's strict upstream TLS "
        "(TLS >= 1.2); a context, not the trust-variable list",
    "delfin/dashboard/server_record.py":
        "KEEP: CERT_NONE loopback context for the dashboard record request "
        "only; a context, not the trust-variable list",
}

#: The four names the owner list must carry (client spellings of a CA file).
TRUST_NAMES = {"SSL_CERT_FILE", "REQUESTS_CA_BUNDLE", "CURL_CA_BUNDLE",
               "NODE_EXTRA_CA_CERTS"}


def _parse(path: Path) -> ast.Module:
    return ast.parse(path.read_text(encoding="utf-8"), filename=str(path))


def _owner_trust_vars(path: Path) -> set[str]:
    """The string elements of the owner's ``_TRUST_VARS`` assignment."""
    out: set[str] = set()
    for node in ast.walk(_parse(path)):
        targets = []
        if isinstance(node, ast.Assign):
            targets = node.targets
        elif isinstance(node, ast.AnnAssign):
            targets = [node.target]
        else:
            continue
        if not any(isinstance(t, ast.Name) and t.id == "_TRUST_VARS"
                   for t in targets):
            continue
        for elt in ast.walk(node.value):
            if isinstance(elt, ast.Constant) and isinstance(elt.value, str):
                out.add(elt.value)
    return out


def _trust_literal_hits(path: Path, names: set[str]) -> list[tuple[int, str]]:
    """``(line, name)`` for every string constant in *path* naming a trust var."""
    hits: list[tuple[int, str]] = []
    for node in ast.walk(_parse(path)):
        if isinstance(node, ast.Constant) and isinstance(node.value, str):
            if node.value in names:
                hits.append((node.lineno, node.value))
    return sorted(hits)


def _literal_trust_list(path: Path, names: set[str]) -> list[int]:
    """Lines of tuple/list/set literals holding two or more trust variable
    names -- a second copy of the list."""
    out: list[int] = []
    for node in ast.walk(_parse(path)):
        if isinstance(node, (ast.Tuple, ast.List, ast.Set)):
            consts = [e.value for e in node.elts
                      if isinstance(e, ast.Constant)
                      and isinstance(e.value, str)]
            if len([c for c in consts if c in names]) >= 2:
                out.append(node.lineno)
    return sorted(out)


def _tls_context_sites(path: Path) -> list[int]:
    """Lines where *path* builds a TLS context or disables verification."""
    out: list[int] = []
    for node in ast.walk(_parse(path)):
        if isinstance(node, ast.Call):
            fn = node.func
            name = (fn.attr if isinstance(fn, ast.Attribute)
                    else getattr(fn, "id", ""))
            if name in ("create_default_context", "SSLContext"):
                out.append(node.lineno)
        elif isinstance(node, ast.Attribute) and node.attr == "CERT_NONE":
            out.append(node.lineno)
    return sorted(set(out))


def _owner_defines_the_list():
    owner = REPO / OWNER
    assert owner.is_file(), f"{OWNER} is missing"
    return _owner_trust_vars(owner)


def test_no_module_outside_the_owner_spells_a_trust_variable():
    """Every module but the owner and the recorded keep-site reaches the list
    through the owner, never with its own literal.

    The owner anchor (the list exists and names all four client spellings)
    is folded in here so no added test is green on the base.
    """
    names = _owner_defines_the_list()
    assert names == TRUST_NAMES, sorted(names)
    bad: list[str] = []
    for path in sorted((REPO / "delfin").rglob("*.py")):
        rel = path.relative_to(REPO).as_posix()
        if rel in ALLOWED_TRUST_LITERAL:
            continue
        for line, name in _trust_literal_hits(path, names):
            bad.append(f"{rel}:{line}: literal {name!r}")
        for line in _literal_trust_list(path, names):
            bad.append(f"{rel}:{line}: a literal list of trust variables")
    assert not bad, "\n".join(bad)


def test_the_cage_reads_the_owner_list_not_a_literal():
    """``branch_cage.run`` hands the forwarder CA to the owner's names.

    Red on the base: the loop iterated over an inline tuple.
    """
    src = (REPO / "delfin" / "agent" / "swarm" / "branch_cage.py").read_text(
        encoding="utf-8")
    tree = ast.parse(src)
    # The module imports the owner by name (no second definition).
    imported = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom):
            mod = (node.module or "")
            for alias in node.names:
                if mod.endswith("mcp_credentials") or alias.name == "mcp_credentials":
                    imported.add(alias.asname or alias.name)
        elif isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name.endswith("mcp_credentials"):
                    imported.add(alias.asname or alias.name.split(".")[-1])
    assert imported, "branch_cage does not import mcp_credentials"
    # The CA-trust loop iterates over the owner's list.
    found = False
    for node in ast.walk(tree):
        if (isinstance(node, ast.For)
                and isinstance(node.iter, ast.Attribute)
                and node.iter.attr == "_TRUST_VARS"
                and isinstance(node.iter.value, ast.Name)
                and node.iter.value.id in imported):
            found = True
            break
    assert found, ("branch_cage.run no longer loops over "
                   "mcp_credentials._TRUST_VARS")
    # The scan is not blind: a planted second copy is reported. Folded in so
    # no added test is green on the base.
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        ph = Path(td) / "copy.py"
        ph.write_text(
            'TRUST = ("SSL_CERT_FILE", "REQUESTS_CA_BUNDLE", "CURL_CA_BUNDLE",'
            ' "NODE_EXTRA_CA_CERTS")\n', encoding="utf-8")
        hits = _trust_literal_hits(ph, TRUST_NAMES)
        assert len(hits) == 4, hits
        assert _literal_trust_list(ph, TRUST_NAMES) == [1]


def test_the_keep_sites_still_build_their_own_tls_context():
    """The KEEP sites stay TLS contexts, not copies of the trust list.

    Both sites are checked in one function (no parametrised case is green on
    the base): ``server_record.py`` alone was green there.
    """
    names = _owner_defines_the_list()
    for where in sorted(ALLOWED_TLS_CONTEXT):
        path = REPO / where
        sites = _tls_context_sites(path)
        assert sites, (f"{where} no longer builds a TLS context; "
                       "update the KEEP note")
        assert not _trust_literal_hits(path, names), (
            f"{where} spells a trust variable; the trust list is the owner's")
