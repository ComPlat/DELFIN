"""The atomic JSON write lives in one place: ``delfin/agent/state_file.py``.

``state_file.write_json_atomic`` (state_file.py:143) is the framework's one
temp-file-then-rename JSON writer: a unique mkstemp temporary per call, the
mode set on it before a byte is written, then a rename. Its module docstring
says why a copy is not a cosmetic duplicate: the fixed ``<name>.tmp`` this
replaced let two writers of one store rename each other's half-written file
into place, and a writer that creates its temp under the umask hands out a
world-readable window -- both were measured, on stores holding real data.

This test walks ``delfin/`` with ``ast`` and fails when a module-level
function rebuilds the mechanism outside the owner: it serialises JSON,
builds a ``.tmp`` SIBLING path (``with_suffix`` / ``with_name`` -- not
mkstemp, which IS the owner's shape), and renames it into place. The
allow-list holds the owner and each copy deliberately left in place, with
its reason; a copy without a listed reason is a new duplicate and fails.

Why ONE test function: the land proof runs every added test on the base,
and a test that is green there measured nothing. On the base
``delfin/ssh_transfer_jobs.py::_write_json_atomic`` builds the mechanism
itself (fixed sibling, no chmod) and is NOT in the allow-list, so the
unlisted-copy assertion below fails there and passes on the branch, where
that module delegates. The stale-row check, the seeded-copy instrument pin
and the owner-shape pin are the control parts -- they hold on both trees
-- and sit inside the same test for that reason.

The list records what was measured on 2026-12-24 against
``origin/main 3d5d8a2c6`` plus this change: ssh_transfer_jobs,
kit_settings and cli_gate held a copy each and now call the owner, and
the hooks and MCP editors moved to it in the same branch. The scan finds
a copy nobody has named yet, which a list of known delegating functions
cannot.
"""

from __future__ import annotations

import ast
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
ROOT = REPO / "delfin"

#: Largest function still counted as "a writer helper" -- the mechanism
#: copy is a few lines of temp+rename. A 300-line tab builder that happens
#: to contain one temp write is a different defect (and not this one).
MAX_HELPER_LINES = 30

#: (path, function, ONE reason) for every place allowed to hold the
#: mechanism. A copy not listed here fails the test.
ALLOWED: list[tuple[str, str, str]] = [
    # Out of scope by standing decision, each owned elsewhere:
    ("delfin/user_settings.py", "_write_json_atomic",
     "open PR #1438 rewrites exactly this writer; this package calls it, "
     "never edits it"),
    ("delfin/agent/workspace_trust.py", "_write_store",
     "open PR #1463 owns this file"),
    # Copies measured 2026-12-24 on this tree, outside this package's named
    # sites; each is already recorded in tests/fixtures/duplication_census.txt
    # (family json_atomic_write). Merging one is its own package's decision.
    ("delfin/agent/honeytoken.py", "_jsonl_write",
     "honeytoken audit store (pid-suffixed tmp); outside this package's "
     "named sites, census-tracked"),
    ("delfin/agent/run_manifest.py", "write",
     "run manifest writer; outside this package's named sites, census-tracked"),
    ("delfin/agent/session_pause.py", "pause",
     "pause writes its own document; outside this package's named sites, "
     "census-tracked"),
    ("delfin/agent/swarm/land.py", "_write_calibration",
     "swarm calibration store; outside this package's named sites, "
     "census-tracked"),
    ("delfin/agent/swarm/wave.py", "_save_state",
     "swarm wave state; outside this package's named sites, census-tracked"),
    ("delfin/agent/swarm/wave.py", "_queue_resume",
     "swarm wave queue; outside this package's named sites, census-tracked"),
    ("delfin/agent/swarm/wave.py", "_queue_drop",
     "swarm wave queue; outside this package's named sites, census-tracked"),
    ("delfin/lab/eln_upload.py", "_save",
     "lab ELN upload state; outside this package's named sites, "
     "census-tracked"),
    ("delfin/lab/workflow.py", "_save",
     "lab workflow state; outside this package's named sites, "
     "census-tracked"),
    ("delfin/recalc_control.py", "_write",
     "recalc CONTROL writer; outside this package's named sites, "
     "census-tracked"),
]

_ALLOWED_KEYS = {(p, n) for p, n, _ in ALLOWED}

#: One hand-built copy, seeded into a temp tree by the instrument pin. It
#: is deliberately spelled the way main's copies were spelled.
_SEEDED_COPY = (
    'import json\n'
    'def _write_json(path, data):\n'
    '    tmp = path.with_suffix(".json.tmp")\n'
    '    tmp.write_text(json.dumps(data), encoding="utf-8")\n'
    '    tmp.replace(path)\n'
)


def _is_mechanism_copy(fn: ast.FunctionDef) -> bool:
    """The module-level function rebuilds temp-sibling + rename for JSON."""
    attrs: set[str] = set()
    names: set[str] = set()
    strings: list[str] = []
    for sub in ast.walk(fn):
        if isinstance(sub, ast.Call):
            f = sub.func
            if isinstance(f, ast.Attribute):
                attrs.add(f.attr)
            elif isinstance(f, ast.Name):
                names.add(f.id)
        if isinstance(sub, ast.Constant) and isinstance(sub.value, str):
            strings.append(sub.value)
        if isinstance(sub, ast.Attribute):
            names.add(sub.attr)
        if isinstance(sub, ast.Name):
            names.add(sub.id)
    jsonish = ({"dump", "dumps"} & attrs
               or "json" in fn.name.lower()
               or any(".json" in s for s in strings))
    sibling = bool({"with_suffix", "with_name"} & attrs)
    tmp_mark = any(s.endswith(".tmp") for s in strings)
    renamed = bool({"replace", "rename"} & attrs)
    # mkstemp/NamedTemporaryFile IS the owner's unique-temp shape;
    # O_CREAT/O_EXCL creation is a deliberately different fail-closed one.
    owner_shape = bool({"mkstemp", "NamedTemporaryFile", "mkdtemp"} & attrs)
    o_excl = "O_EXCL" in names
    return (jsonish and sibling and tmp_mark and renamed
            and not owner_shape and not o_excl)


def _copies_in(root: Path) -> list[tuple[str, str]]:
    """(path under root's parent, function name) for every copy under root.

    For the real scan (root = ``delfin/``) the path reads like
    ``delfin/agent/foo.py``; for the seeded temp tree it reads the same
    shape relative to that tree.
    """
    found: list[tuple[str, str]] = []
    for py in sorted(root.rglob("*.py")):
        try:
            tree = ast.parse(py.read_text(encoding="utf-8"))
        except (SyntaxError, UnicodeDecodeError, OSError):
            continue
        for fn in tree.body:
            if not isinstance(fn, (ast.FunctionDef, ast.AsyncFunctionDef)):
                continue
            if fn.end_lineno - fn.lineno > MAX_HELPER_LINES:
                continue
            if _is_mechanism_copy(fn):
                found.append((str(py.relative_to(root.parent)), fn.name))
    return found


def _owner_functions():
    """The owner module's own atomic writers, for the shape pin."""
    owner = REPO / "delfin" / "agent" / "state_file.py"
    tree = ast.parse(owner.read_text(encoding="utf-8"))
    return {n.name: n for n in tree.body
            if isinstance(n, ast.FunctionDef)
            and "atomic" in n.name}


def test_the_atomic_json_write_lives_in_one_place(tmp_path):
    """Four parts; the FIRST fails on origin/main -- the copy there is
    unlisted -- so the whole test is red on the base, green on the branch.

    1. no writer copy outside the owner and the listed keeps   (RED on main)
    2. no allow-list row names a copy that is gone             (both trees)
    3. a seeded hand-built copy IS detected                    (both trees)
    4. the owner's own mkstemp writers are NOT flagged         (both trees)

    Parts 2-4 are the controls: a detector that matched nothing would pass
    part 1 vacuously, a stale allow-list row would hide the next fork, and
    an over-broad detector would flag the owner itself.
    """
    # -- 1. the real scan --------------------------------------------------
    copies = _copies_in(ROOT)
    unlisted = sorted(f"{p}::{n}" for p, n in copies
                      if (p, n) not in _ALLOWED_KEYS)
    assert not unlisted, (
        "the atomic JSON write is built again outside state_file: "
        + ", ".join(unlisted)
        + " -- call state_file.write_json_atomic instead (unique temp, mode "
        "set before any byte)")

    # -- 2. the list describes what is there (no rot) -----------------------
    stale = sorted(f"{p}::{n}" for p, n in _ALLOWED_KEYS
                   if (p, n) not in set(copies))
    assert not stale, ("allow-list names a copy that no longer exists: "
                       + ", ".join(stale) + " -- remove the row with the "
                       "merge")

    # -- 3. instrument pin: a hand-built copy IS found ----------------------
    seeded = tmp_path / "delfin" / "copy_mod.py"
    seeded.parent.mkdir(parents=True)
    seeded.write_text(_SEEDED_COPY, encoding="utf-8")
    found = _copies_in(tmp_path / "delfin")
    assert ("delfin/copy_mod.py", "_write_json") in found, (
        "the detector saw nothing -- the assertions above are vacuous; "
        f"it found only {found}")

    # -- 4. shape pin: the owner is not a copy ------------------------------
    owner_fns = _owner_functions()
    assert owner_fns, "state_file lost its atomic writers -- update this pin"
    flagged = sorted(name for name, fn in owner_fns.items()
                     if _is_mechanism_copy(fn))
    assert not flagged, (
        f"the detector flags the owner itself ({flagged}); its mkstemp "
        "shape is not a copy -- do not broaden the detector, fix this pin")
