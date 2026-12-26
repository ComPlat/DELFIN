"""Regression: the SMILES-mapping import keeps its _smap alias.

F0 (review cr4r-angles): commit 2a83eb35a dropped the ``as _smap`` alias on
the ``_structure_mapping`` import inside ``check_vs_smiles``' hybrid-build
branch, so the call on the next line raised NameError, the adjacent
``except Exception`` swallowed it, and the detector silently returned None
for the shipped "best" judge config (``DELFIN_EYE_HYB_BUILD_MAP=1``). No
committed test exercised that branch, so the battery stayed green while
SMILES-anomaly findings disappeared from verdicts.

This test pins the alias itself (lint is the real gate; this makes the
failure readable in pytest too).
"""

import ast
import textwrap

from pathlib import Path

DETECTOR = Path(__file__).parent.parent / "delfin/weddell/detectors/smiles_geometry_check.py"


def test_structure_mapping_import_is_aliased_for_the_call_site():
    src = DETECTOR.read_text(encoding="utf-8")
    tree = ast.parse(src)
    bad = []
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and node.module.endswith("find_ml_bond_length"):
            for alias in node.names:
                if alias.name == "_structure_mapping" and not alias.asname:
                    bad.append((node.lineno, "import without 'as _smap'"))
    assert not bad, (
        "the hybrid-build branch calls _smap(...) but the import lost the "
        f"alias (silently swallowed by 'except Exception'): {bad}"
    )


def test_call_site_name_is_defined_by_the_import():
    src = DETECTOR.read_text(encoding="utf-8")
    assert "import _structure_mapping as _smap" in src, (
        "smiles_geometry_check.py must bind _structure_mapping as _smap; "
        "see review F0 — the bare import made the detector return None"
    )
