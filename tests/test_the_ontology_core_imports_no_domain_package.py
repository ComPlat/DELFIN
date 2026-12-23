"""The neutral core must not import a domain package -- enforced, not allow-listed.

The base tree's core reached ``delfin.lab.units`` for one shared exception
class and two shared arithmetic helpers, and the neutrality test
(tests/test_the_ontology_core_names_no_domain_vocabulary.py) had to name
``delfin.lab.units`` in its import allow-list to stay green. An allow-list
entry is a door left open by decision: the next core module may import the
LAB as easily as the exception. This file pins the state the lab-domain-pack
package established: the shared helpers live in the neutral leaf
``delfin.common.units``, and NOTHING under ``delfin/ontology/core/`` imports
a domain package or the lab kernel -- with no domain exception in the scan.

Two independent measurements, because a static scan sees only what is written:

* the AST scan (the real tree): no import under ``delfin/ontology/core``
  resolves to a domain package (``delfin.ontology.domains.*``) or to the lab
  (``delfin.lab``); the only DELFIN module outside the core's own package a
  core file may import is the named leaf ``delfin.common.units``.
* the subprocess import (the real interpreter): importing
  ``delfin.ontology.core.units`` in a child process whose ``sys.meta_path``
  raises on any import of ``delfin.lab`` must still succeed. A comment
  saying "lazy" is not a dependency; a real ImportError from a blocked
  import is the proof that no code path in the import closure reaches it.
  (Rule 7: an import is not a caller -- and a removed import is only
  really removed when the import machinery agrees.)

RED on the base, on its own terms: ``delfin/ontology/core/units.py`` does
``from delfin.lab.units import UnitError, affine, ratio``, so the scan names
it and the subprocess dies with ModuleNotFoundError from the guard. Copy
this file into a ``git archive origin/main`` extraction and run it there;
on the branch it is green. The two controls in here (a planted import the
scan must see; a guard that must kill a forbidden import when there is one)
are green on BOTH trees -- they measure the instruments, not the change.
"""

from __future__ import annotations

import ast
import subprocess
import sys
from pathlib import Path

from conftest import child_env

ROOT = Path(__file__).resolve().parents[1]
CORE = ROOT / "delfin" / "ontology" / "core"

#: What a core module may import from DELFIN: its own package, and the leaf
#: that holds the refusal class and conversion arithmetic shared with the
#: lab kernel's table. NOTE what is NOT here, and was on the base:
#: ``delfin.lab.units``. The leaf is named as a MODULE, not as the
#: ``delfin.common`` package -- importing banners, paths or anything else
#: from there is as much a dependency as importing the lab was.
_MAY_IMPORT = ("delfin.ontology.core", "delfin.common.units")


def _core_sources() -> list[Path]:
    assert CORE.is_dir(), f"the core is not in this tree: {CORE}"
    files = sorted(CORE.rglob("*.py"))
    assert files, f"no sources under {CORE}: a scan of nothing is not a pass"
    return files


def _delfin_imports(path: Path) -> list[str]:
    """Every DELFIN module ``path`` imports, absolute, including relative ones."""
    tree = ast.parse(path.read_text(encoding="utf-8"))
    package = "delfin.ontology.core"
    out: list[str] = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            out += [a.name for a in node.names]
        elif isinstance(node, ast.ImportFrom):
            if node.level:
                out.append(package + (f".{node.module}" if node.module else ""))
            elif node.module:
                out.append(node.module)
    return [name for name in out if name.split(".")[0] == "delfin"]


def test_the_scan_reaches_a_real_population():
    """Control on the instrument: an empty scan would report no violation for
    the wrong reason. The population is asserted before anything is excused."""
    sources = _core_sources()
    assert len(sources) >= 5, [str(p) for p in sources]
    assert {"units.py", "quantity.py", "registry.py"} <= {p.name for p in sources}


def test_the_scan_sees_a_planted_domain_and_lab_import(tmp_path):
    """Control on the instrument (input that would fail the real test if the
    scan were blind): a planted file importing a domain pack AND the lab must
    come back naming both. This one is green on the base too -- it measures
    the scan."""
    planted = tmp_path / "planted.py"
    planted.write_text(
        "from delfin.ontology.domains.chemistry import units\n"
        "from delfin.lab import safety\n"
        "import delfin.common.units\n"
        "from .quantity import Quantity\n", encoding="utf-8")
    names = _delfin_imports(planted)
    assert "delfin.ontology.domains.chemistry" in names
    assert "delfin.lab" in names
    assert "delfin.ontology.core.quantity" in names      # relative, resolved
    bad = [n for n in names if not n.startswith(_MAY_IMPORT)]
    assert bad == ["delfin.ontology.domains.chemistry", "delfin.lab"], bad


def test_no_core_module_imports_a_domain_package_or_the_lab():
    """The claim, measured on the shipped tree: the only DELFIN imports under
    the core are its own package and the named leaf.

    Named input that makes it fail (and what the base tree ships): the line
    ``from delfin.lab.units import UnitError, affine, ratio`` in
    ``units.py`` -- on the base this test fails naming exactly it."""
    found = {}
    for path in _core_sources():
        bad = [name for name in _delfin_imports(path)
               if not name.startswith(_MAY_IMPORT)]
        if bad:
            found[str(path.relative_to(ROOT))] = bad
    assert not found, (
        "the neutral core imports a domain, so a second domain inherits it: "
        + "; ".join(f"{p}: {', '.join(n)}" for p, n in found.items())
        + ". The shared refusal class and arithmetic live in "
          "delfin/common/units.py; import them from there.")


#: The child program: block delfin.lab AND every domain pack at the import
#: machinery, then import the core's unit table and report the dimensions it
#: really registers. If any path in the core's import closure reaches a
#: blocked module, this exits non-zero with the guard's ImportError.
_GUARD_PROGRAM = """
import sys

BLOCKED = ("delfin.lab", "delfin.ontology.domains")


class Blocker:
    def find_module(self, name, path=None):   # legacy hook, never returns one
        return None

    def find_spec(self, name, path=None, target=None):
        if name == "delfin.lab" or name.startswith("delfin.lab.") \\
                or name.startswith(BLOCKED):
            raise ModuleNotFoundError(
                f"blocked by the neutrality guard: {name}")
        return None


sys.meta_path.insert(0, Blocker())
from delfin.ontology.core import units
print("OK", units.dimension("J"), units.dimension("K"), len(units.known()))
"""


def test_the_core_imports_cleanly_with_delfin_lab_blocked(tmp_path):
    """The import closure, measured in a real interpreter: importing the
    core's unit table while every import of ``delfin.lab`` raises must
    succeed.

    On the base this fails -- ``core/units.py`` imports the lab at module
    top, so the guard's ModuleNotFoundError kills the import; the output
    names ``delfin.lab``, which is the point. The same program proves the
    guard is not decorative: see the control below.
    """
    proc = subprocess.run(
        [sys.executable, "-c", _GUARD_PROGRAM],
        cwd=str(ROOT), env=child_env(tmp_path),
        capture_output=True, text=True, timeout=120)
    assert proc.returncode == 0, (
        "importing delfin.ontology.core.units reaches a blocked module:\n"
        + proc.stderr[-1200:])
    assert proc.stdout.startswith("OK energy temperature"), proc.stdout


def test_the_guard_really_blocks_a_forbidden_import(tmp_path):
    """Control on the instrument: the SAME guard program, with one forbidden
    import asked for, must die naming it. Green on both trees -- it measures
    the guard, so the test above cannot pass by the guard doing nothing."""
    proc = subprocess.run(
        [sys.executable, "-c",
         _GUARD_PROGRAM.replace("from delfin.ontology.core import units",
                                "import delfin.lab.units")],
        cwd=str(ROOT), env=child_env(tmp_path),
        capture_output=True, text=True, timeout=120)
    assert proc.returncode != 0
    # The guard fires on the parent name first ("delfin.lab" is asked for
    # before "delfin.lab.units"), so that is the name it reports.
    assert "blocked by the neutrality guard: delfin.lab" in proc.stderr
