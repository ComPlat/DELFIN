"""Render a dashboard section from a git ref and from a working tree, and
compare the two byte for byte.

WHY. A pure move -- a section of a dashboard module lifted into a module of its
own, called from where it was inlined -- cannot be shown safe by a test that
only checks the new names exist: the page could render differently and every
test would still pass. The proof is that the widget tree BUILT BY THE PAGE is
the same on both sides.

HOW. One side is a git ref exported with ``delfin.agent.quality.export_rev``
(the repository's own extractor: the commit's blobs, never the working tree's
uncommitted files); the other is a tree on disk. Each renders in its OWN
interpreter, with ``PYTHONPATH`` cleared and ``sys.path[0] = <that tree>``, so
neither can import the other's modules and no stale ``.pyc`` can answer for the
tree. A side that fails to render raises; it is never "identical".

WHAT IS NORMALISED, AND WHY ONLY THAT. A fresh ``ipywidgets`` widget carries a
random ``model_id``, and its state holds those ids in ``children``/``layout``/
``style``. Left in, two renders of the SAME code differ and the comparison
would be worthless; dropped outright, a re-parented widget would look
identical. So an id becomes the PATH of the widget it names
(``/2:VBox/0:HTML``), and a widget outside the tree is compared by its own
state. Everything else -- every string, number, class, tooltip, disabled flag,
padding -- is compared unmodified, including the ``layout``/``style`` trait
objects, which are held by id and so are walked too (comparing only
``children`` compared a REFERENCE to them, and a changed padding read as
identical: measured, this helper's first silent pass). ``section`` narrows all
this to one branch of the tree. Ids a page generates with ``uuid.uuid4`` are
drawn from a seeded source in the probe, and each side renders under a
freshly emptied HOME at one path, so two renders of the same tree are equal.
"""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

__all__ = ["RenderMismatch", "assert_renders_identical", "render", "renders_identical"]

#: The probe runs in the rendered side's OWN interpreter. Source, not an
#: imported module: the side must see only its own tree.
_PROBE = r'''
import json, re, sys
tree, module, factory, section, ctx_json, out = sys.argv[1:7]
sys.path.insert(0, tree)
# Ids a page draws at random (the agent tab's chat id) come from a seeded
# source, before any module of the tree is imported: both sides then draw
# the same ids in the same order, and every string is still compared as is.
import random, uuid
_IDS = random.Random(0)
uuid.uuid4 = lambda: uuid.UUID(int=_IDS.getrandbits(128), version=4)
from pathlib import Path
REF = re.compile(r"^IPY_MODEL_([0-9a-f]{32})$")
TRAITS = ("layout", "style")

def walk(root, path="", seen=None):
    """Every widget AND every trait object it points at, once, with its path."""
    seen = set() if seen is None else seen
    if id(root) in seen:
        return []
    seen.add(id(root))
    rows = [(root, path)]
    for i, child in enumerate(getattr(root, "children", ()) or ()):
        rows += walk(child, path + "/%d:%s" % (i, type(child).__name__), seen)
    for name in TRAITS:
        trait = getattr(root, name, None)
        if hasattr(trait, "get_state"):
            rows += walk(trait, path + "." + name, seen)
    return rows

def canon(value, known, depth=0):
    """A trait value, with volatile model ids turned into stable references."""
    if hasattr(value, "get_state") and getattr(value, "model_id", None):
        at = known.get(value.model_id)
        if at is not None:
            return {"$at": at}
        if depth >= 3:
            return {"$outside": type(value).__name__}
        return {"$outside": type(value).__name__,
                "state": canon({k: v for k, v in value.get_state().items()
                                if k != "model_id"}, known, depth + 1)}
    if isinstance(value, str):
        hit = REF.match(value)
        return {"$at": known.get(hit.group(1), "<unreachable>")} if hit else value
    if isinstance(value, (list, tuple)):
        return [canon(v, known, depth) for v in value]
    if isinstance(value, dict):
        return {k: canon(v, known, depth) for k, v in value.items()}
    return value

def widget():
    import importlib
    from delfin.dashboard.context import DashboardContext
    built = getattr(importlib.import_module(module), factory)(
        DashboardContext(**{k: Path(v) for k, v in json.loads(ctx_json).items()}))
    return built[0] if isinstance(built, tuple) else built

root = widget()
known = {getattr(w, "model_id", None): path for w, path in walk(root)}
node = root
for step in [s for s in section.split("/") if s]:
    node = node.children[int(step)]
Path(out).write_text(json.dumps(
    [{"path": path, "type": type(w).__module__ + "." + type(w).__name__,
      "state": {k: canon(v, known) for k, v in sorted(w.get_state().items())
                if k not in ("model_id", "_view_count")}}
     for w, path in walk(node)], sort_keys=True, default=str))
'''


class RenderMismatch(AssertionError):
    """Two renders of a section differ; ``str()`` names the differences."""

# The calculations browser's Calc NMR panel. It gained Charge and Mult
# fields after the browser's move tests were written, so a full-page
# comparison with a ref before that change leaves this subtree out.
CALC_NMR_PANEL = "/2:HBox/2:VBox/19:VBox"


def without_subtree(raw: str, prefix: str) -> list:
    """The rendered rows of *raw* (``render``'s JSON) outside the widget at
    *prefix* and its descendants; everything else is compared as it is."""
    rows = json.loads(raw)
    kept = [r for r in rows
            if r["path"] != prefix and not r["path"].startswith(prefix + "/")]
    if len(kept) == len(rows):
        raise AssertionError(f"{prefix} is not in the render: the excluded "
                             "subtree moved, so the exclusion is stale")
    return kept


def _repo(repo=None) -> Path:
    """The repository the ref is read from: ``repo`` or the checkout above us."""
    return Path(repo or Path(__file__).resolve().parents[2])


def _context(tmp: Path) -> dict:
    """One set of dashboard directories, shared: the page prints them."""
    box = {"calc_dir": "calc", "archive_dir": "archive",
           "office_dir": "office", "agent_dir": "workspace"}
    for name in box.values():
        (tmp / name).mkdir(parents=True, exist_ok=True)
    return {k: str(tmp / v) for k, v in box.items()}


def render(tree, *, module="delfin.dashboard.tab_settings", factory="create_tab",
           section="", ctx=None, cwd=None, home=None, timeout: int = 900) -> str:
    """The normalised tree ``module:factory`` builds from *tree* (a delfin root).
    Both sides of a comparison need the SAME ``cwd``: the page prints it.
    Given a *home*, the render runs with that directory as its HOME and
    DELFIN state root instead of the caller's."""
    tree = str(Path(tree).resolve())
    if not (Path(tree) / "delfin" / "__init__.py").is_file():
        raise RenderMismatch(f"{tree} holds no delfin package to render")
    with tempfile.TemporaryDirectory(prefix="delfin-render-") as work:
        ctx = ctx or _context(Path(work))
        probe, out = Path(work) / "_render_probe.py", Path(work) / "out.json"
        probe.write_text(_PROBE)
        env = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"}
        env["PYTHONPATH"] = ""
        if home is not None:
            env["HOME"] = str(home)
            env["DELFIN_STATE"] = str(Path(home) / ".delfin")
        done = subprocess.run([sys.executable, str(probe), tree, module,
                               factory, section, json.dumps(ctx), str(out)],
                              cwd=cwd or work, capture_output=True, text=True,
                              env=env, timeout=timeout)
        if done.returncode != 0 or not out.is_file():
            # Fail closed: a side that did not render is not "identical".
            raise RenderMismatch(f"{module}:{factory} did not render from "
                                 f"{tree}: " + (done.stderr or "")[-1500:])
        return out.read_text()


def _differences(left: str, right: str, limit: int = 4) -> list[str]:
    """The first rows that differ, as a failure a person can read."""
    a, b = json.loads(left), json.loads(right)
    out: list[str] = []
    for row, other in zip(a, b):
        if row != other:
            out.append(f"  at {row['path'] or '/'} ({row['type']}):")
            for key in sorted(set(row["state"]) | set(other["state"])):
                mine, theirs = row["state"].get(key), other["state"].get(key)
                if mine != theirs:
                    out.append(f"    {key}: {json.dumps(mine)[:300]}")
                    out.append(f"    {' ' * len(key)}  -> {json.dumps(theirs)[:300]}")
        if len(out) >= limit:
            break
    if len(a) != len(b):
        out.append(f"  the trees hold {len(a)} and {len(b)} rows")
    return out


def renders_identical(*, ref, tree, module="delfin.dashboard.tab_settings",
                      factory="create_tab", section="", repo=None,
                      digest: dict | None = None) -> tuple[bool, str]:
    """``(same, why)``: whether *ref* and *tree* render *section* identically."""
    from delfin.agent import quality
    with tempfile.TemporaryDirectory(prefix="delfin-render-pair-") as tmp:
        # The ref side is EXPORTED, never the working tree: uncommitted files
        # must not read as the before-side of a move.
        base = quality.export_rev(_repo(repo), ref, Path(tmp) / "from-ref")
        ctx = _context(Path(tmp))
        shared = Path(tmp) / "cwd"
        shared.mkdir()
        # A fresh throwaway home for EACH side: the page shows live user
        # state (the security panel verifies ~/.delfin/audit.log and prints
        # its record count; the agent tab lists saved sessions), so neither
        # the real home, where other sessions write between the two renders,
        # nor what the first render wrote may reach the second. The SAME
        # path, emptied between the sides: the page prints its home.
        home = Path(tmp) / "home"

        def _fresh_home() -> Path:
            shutil.rmtree(home, ignore_errors=True)
            (home / ".delfin").mkdir(parents=True)
            return home
        sides = {n: render(t, module=module, factory=factory, section=section,
                           ctx=ctx, cwd=str(shared), home=_fresh_home())
                 for n, t in ((ref, base), ("worktree", tree))}
        left, right = sides[ref], sides["worktree"]
        if digest is not None:
            digest.update({k: hashlib.sha256(v.encode()).hexdigest()
                           for k, v in sides.items()})
        if left == right:
            return True, ""
        return False, (f"{module}:{factory} renders differently at "
                       f"{section or 'the root'} between {ref} and {tree}:\n"
                       + "\n".join(_differences(left, right)))


def assert_renders_identical(**kwargs) -> None:
    """Assert a move changed nothing a person sees; raises :class:`RenderMismatch`."""
    digest: dict = {}
    same, why = renders_identical(digest=digest, **kwargs)
    if not same:
        raise RenderMismatch(why + f"\n  (sha256: {digest})")
