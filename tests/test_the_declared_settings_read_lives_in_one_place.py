"""One mechanism, one place: reading the settings as the DECLARED files
have them belongs to ``delfin/user_settings.load_declared_settings`` (and
the per-layer readers built on ``settings_layers``).

A function in ``delfin/`` that takes the personal settings path from
``get_settings_path`` AND parses JSON itself AND never consults a layer
helper re-creates the single-layer bug this mechanism exists to prevent:
in the launcher's people mode (``DELFIN_SETTINGS_DEFAULTS`` set by
``remote_bootstrap.sh`` / ``messenger.people``) the account layer is
silently ignored. ``hpc_guard._read_user_settings``,
``calc_policy._declared_host_kind`` and ``scholarly_sources.contact_email``
did exactly that until they were routed through the owner; this scan keeps
a fourth copy from arriving quietly.

The scan is deliberately narrow (own function body, nested defs excluded):
path-only helpers (``cli_jobs._settings_path``,
``permission_rules.user_settings_path``) and the KIT-file readers
(``notify``, ``hooks``, ``kit_settings`` -- a different file and owner)
never trip it. FAIL CLOSED: a ``delfin/`` module that cannot be parsed
or read is itself a finding -- a guard that skips what it cannot see is
no guard.
"""
from __future__ import annotations

import ast
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent

#: Names that mean "this reader consults the layers".
LAYER_HELPERS = frozenset({
    "load_declared_settings",   # the owner (user_settings.py)
    "settings_layers",          # per-layer paths, for readers that report
                                # the file a value came from
    "load_settings",            # the defaults-filled loader (writes; the
                                # dashboard Settings tab's reader)
    "_load_layered", "_read_defaults_layer",
})

#: Call/attribute names that mean "this function parses a file itself".
PARSER_NAMES = frozenset({"loads", "load", "read_text"})

#: Files the rule names as KEEP SEPARATE, with the reason. A hit here is
#: allowed and shown with its reason; a hit anywhere else fails.
ALLOW_LIST: dict[str, str] = {
    "delfin/user_settings.py":
        "the owner: the merge itself lives here",
    "delfin/agent/cli.py":
        "_persisted_default_mode iterates settings_layers() on purpose: "
        "the banner names the file a mode came from",
    "delfin/agent/permission_rules.py":
        "_load_local merges per-layer RULE LISTS with per-file error "
        "reporting; deep-merging the dict first would drop the account's "
        "deny rules (rejected in its comment)",
    "delfin/agent/notify.py":
        "reads ~/.delfin/settings.json -- the KIT file, another owner",
    "delfin/agent/hooks.py":
        "reads ~/.delfin/settings.json -- the KIT file, another owner",
    "delfin/agent/kit_settings.py":
        "the KIT settings loader for ~/.delfin/settings.json",
    "delfin/agent/model_profiles.py":
        "already correct: reads through the owner (load_declared_settings)",
}


def _own_body_names(fn) -> set[str]:
    """Names used by this function's own body; nested defs are their own
    readers and are scanned separately."""
    names: set[str] = set()
    stack = list(ast.iter_child_nodes(fn))
    while stack:
        node = stack.pop()
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef,
                             ast.Lambda, ast.ClassDef)):
            continue
        if isinstance(node, ast.Name):
            names.add(node.id)
        elif isinstance(node, ast.Attribute):
            names.add(node.attr)
        stack.extend(ast.iter_child_nodes(node))
    return names


def _copying_readers(path: Path, unreadable: list[str]) -> list[str]:
    try:
        tree = ast.parse(path.read_text(encoding="utf-8"))
    except (SyntaxError, UnicodeDecodeError, OSError):
        unreadable.append(str(path.relative_to(REPO)))
        return []
    out = []
    for fn in (n for n in ast.walk(tree)
               if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef))):
        names = _own_body_names(fn)
        if "get_settings_path" in names and names & PARSER_NAMES \
                and not names & LAYER_HELPERS:
            out.append("%s:%d %s" % (path.relative_to(REPO), fn.lineno,
                                     fn.name))
    return out


def test_no_second_copy_of_the_declared_settings_read_exists():
    offenders: list[str] = []
    unreadable: list[str] = []
    for py in sorted((REPO / "delfin").rglob("*.py")):
        rel = str(py.relative_to(REPO))
        hits = _copying_readers(py, unreadable)
        if hits and rel not in ALLOW_LIST:
            offenders.extend(hits)
    assert not unreadable, (
        "delfin/ modules the scan could not read (fail closed): "
        + ", ".join(unreadable))
    assert not offenders, (
        "raw personal-settings readers outside the owner; route them "
        "through user_settings.load_declared_settings:\n  "
        + "\n  ".join(offenders))


def test_the_allow_list_documents_files_that_still_exist():
    """An allow-list entry whose file was renamed or split is dead weight:
    it stops covering anything, and the next copy in the *new* file passes
    unnoticed. Every exemption must name a real module (the owner
    included) and carry a reason."""
    for rel, reason in ALLOW_LIST.items():
        assert (REPO / rel).is_file(), ("allow-list names a file that is "
                                        "gone: " + rel)
        assert reason.strip(), ("allow-list entry without a reason: " + rel)


def test_the_three_merged_sites_now_read_through_the_owner():
    """The merged copies call the owner, they were not just emptied."""
    import inspect

    from delfin import hpc_guard
    from delfin.agent import calc_policy, scholarly_sources as ss
    for func in (hpc_guard._read_user_settings,
                 calc_policy._declared_host_kind,
                 ss.contact_email):
        assert "load_declared_settings" in inspect.getsource(func), \
            "%s no longer reads through the owner" % func.__name__
