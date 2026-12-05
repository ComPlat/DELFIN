"""The core map does not call runtime state a constant.

Second review of #1015 (2026-12-05): 21 api_client globals that functions
rebind through ``global`` (``_LANDLOCK_FUNCTIONAL``, ``_LOCKED_ROOTS_CACHE``,
``_BG_SUBAGENT_SEM``, ...) were classified "constant-table" -- the kind the
document defines as never written, i.e. costing a move nothing.
"""
from __future__ import annotations

import ast

from delfin.agent import dev_map


def _value(src: str):
    return ast.parse(src).body[0].value


def test_a_flag_the_module_rebinds_is_a_rebound_global():
    kind = dev_map._classify("_FLAG", _value("_FLAG = None"),
                             ["delfin/agent/m.py:10", "delfin/agent/m.py:42"],
                             10, "delfin/agent/m.py")
    assert kind == "rebound-global", kind


def test_a_tuple_the_module_rebinds_is_a_rebound_global():
    kind = dev_map._classify("_T", _value("_T = (1, 2)"),
                             ["delfin/agent/m.py:5", "delfin/agent/m.py:90"],
                             5, "delfin/agent/m.py")
    assert kind == "rebound-global", kind


def test_a_name_never_written_again_stays_a_constant():
    assert dev_map._classify("_C", _value("_C = (1, 2)"),
                             ["delfin/agent/m.py:5"], 5,
                             "delfin/agent/m.py") == "constant-table"
    assert dev_map._classify("_X", _value("_X = None"),
                             ["delfin/agent/m.py:5"], 5,
                             "delfin/agent/m.py") == "constant"


def test_every_table_of_the_document_renders():
    """A header and its separator row have the same number of columns (the
    state table had 8 headers over 7 separators and did not render)."""
    from pathlib import Path
    doc = (Path(__file__).resolve().parents[1] / "docs" / "ARCHITECTURE_CORE.md")
    lines = doc.read_text(encoding="utf-8").splitlines()
    for i, line in enumerate(lines[:-1]):
        nxt = lines[i + 1]
        if line.startswith("|") and nxt.startswith("|---"):
            assert line.count("|") == nxt.count("|"), (i + 1, line, nxt)


def test_the_document_cites_no_symbol_the_mapper_did_not_find():
    from pathlib import Path
    doc = (Path(__file__).resolve().parents[1] / "docs" / "ARCHITECTURE_CORE.md")
    assert "**not found**" not in doc.read_text(encoding="utf-8")
