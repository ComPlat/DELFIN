"""The lab pack's ``property_kinds`` module imports without prior registration.

``PropertyKind`` validates its unit when constructed, so a module-scope tuple
of kinds named ``degC`` and ``mL/min`` raised ``UnitError: unknown unit code
'degC'`` when this module was imported on its own -- before
:func:`delfin.ontology.domains.lab.units.register` had run.
``tests/test_no_regression_undefined_names.py::test_every_delfin_module_imports_cleanly``
found it. The kinds are now built by :func:`property_kinds` inside
``registry()``, after the units register.

This pins both halves in a fresh interpreter, because inside this test process
other modules may already have registered the lab codes:

* the module imports cleanly on its own;
* importing it registers nothing: the core's table still does not know
  ``degC`` until ``registry()`` is called (the pack registers nothing at
  import, so listing the domain imports no kernel).

RED on the base (the module does not exist there); RED on the unfixed pack
(the import raises the core's ``UnitError`` naming ``degC``).
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

from conftest import child_env

ROOT = Path(__file__).resolve().parents[1]

_PROGRAM = """
import sys
from delfin.ontology.core import units as core_units
import delfin.ontology.domains.lab.property_kinds as pk
before = sorted(core_units.known())
print("IMPORT_OK", callable(pk.property_kinds))
print("DEGC_KNOWN", "degC" in before)
print("KERNEL_IMPORTED", "delfin.lab.units" in sys.modules)
"""


def test_the_lab_property_kinds_module_imports_without_registering_units(
        tmp_path):
    proc = subprocess.run(
        [sys.executable, "-c", _PROGRAM],
        cwd=str(ROOT), env=child_env(tmp_path),
        capture_output=True, text=True, timeout=120)
    assert proc.returncode == 0, (
        "importing delfin.ontology.domains.lab.property_kinds failed:\n"
        + proc.stderr[-1200:])
    lines = proc.stdout.splitlines()
    assert "IMPORT_OK True" in lines, proc.stdout
    assert "DEGC_KNOWN False" in lines, (
        "importing the lab property_kinds module registered lab units into "
        "the core's table; the pack must register only inside registry(): "
        + proc.stdout)
    assert "KERNEL_IMPORTED False" in lines, (
        "importing the lab property_kinds module imported the lab kernel: "
        + proc.stdout)
