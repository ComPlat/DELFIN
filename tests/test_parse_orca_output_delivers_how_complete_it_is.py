"""``parse_orca_output`` delivers the completeness fields its docstring names.

Input: an eight-line stub output with one energy line (no optimization), via
the MCP tool ``parse_orca_output`` (the same function the ops server
registers) and the ``api.parse_orca_output`` result it wraps.
Output: the tool's JSON carries ``output_lines`` (an int) and
``blocks_present`` (a list naming ``final_energy``), so an agent reading
the tool can tell a stub from a full run before trusting a number.

What was wrong: the docstring (server.py:450-454) says "output_lines and
blocks_present say how complete the output is ... so a stub with one
energy line is told apart from a full run", and ``OrcaParseResult`` carries
both, but ``_orca_parse_to_dict`` dropped them -- the tool never delivered
what its own description instructed the agent to check.
"""

from __future__ import annotations

import json

from delfin import api
from delfin.ops_server import server as ops

_STUB = """
                  * O   R   C   A *

FINAL SINGLE POINT ENERGY       -113.302030000000

****ORCA TERMINATED NORMALLY****
"""

_OPT = """
*    Geometry Optimization Run   *
GEOMETRY OPTIMIZATION CYCLE   1
FINAL SINGLE POINT ENERGY       -113.300000000000
THE OPTIMIZATION HAS CONVERGED
VIBRATIONAL FREQUENCIES
   0:      0.00 cm**-1
THERMOCHEMISTRY AT 298.15K
Final Gibbs free energy         -113.290000000000 Eh
****ORCA TERMINATED NORMALLY****
"""


def _folder(tmp_path, name, text):
    d = tmp_path / name
    d.mkdir()
    (d / "run.out").write_text(text, encoding="utf-8")
    return d


def test_the_tool_json_carries_output_lines_and_blocks_present(tmp_path):
    folder = _folder(tmp_path, "stub", _STUB)
    out = json.loads(ops.tool_parse_orca_output(str(folder)))

    assert out["output_lines"] == 6
    assert "final_energy" in out["blocks_present"]
    assert "geometry_optimization" not in out["blocks_present"]


def test_a_stub_and_a_full_run_are_told_apart_through_the_tool(tmp_path):
    stub = json.loads(ops.tool_parse_orca_output(str(_folder(tmp_path, "s", _STUB))))
    full = json.loads(ops.tool_parse_orca_output(str(_folder(tmp_path, "f", _OPT))))

    assert len(full["blocks_present"]) > len(stub["blocks_present"])
    assert "geometry_optimization" in full["blocks_present"]
    assert "thermochemistry" in full["blocks_present"]


def test_the_tool_matches_the_api_parse_result(tmp_path):
    """Control: the two fields agree with the parse result the tool wraps."""
    folder = _folder(tmp_path, "stub", _STUB)
    parsed = api.parse_orca_output(str(folder))
    out = json.loads(ops.tool_parse_orca_output(str(folder)))
    assert out["output_lines"] == parsed.output_lines
    assert out["blocks_present"] == list(parsed.blocks_present)
    assert out["final_single_point"] == parsed.final_single_point
