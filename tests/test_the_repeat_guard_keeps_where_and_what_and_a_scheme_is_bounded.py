"""Two defects the retrospective review of #983 and #991 measured on main.

* The repeated-call guard compared bash calls by their command only and cut
  every signature at 400 characters: the same grep in five conformer
  directories (``cwd`` differs, as the bash schema asks) was stopped as a
  loop, and two writes to different files with a shared long header were
  "the same call".
* ``check_scheme`` handed any string to RDKit: a 20 kB SMILES segfaulted the
  process, which inside the delfin-ops MCP server kills the server.
"""
from __future__ import annotations

import json
import time

from delfin.agent import api_client as A
from delfin.lab import scheme_check


def _sig(name, **args):
    return A._effective_call_signature(name, json.dumps(args))


def test_the_same_command_in_another_directory_is_another_call():
    a = _sig("bash", command='grep "FINAL SINGLE POINT" orca.out', cwd="c0",
             description="read c0")
    b = _sig("bash", command='grep "FINAL SINGLE POINT" orca.out', cwd="c1",
             description="read c1")
    assert a != b


def test_cosmetic_fields_still_do_not_make_a_call_different():
    a = _sig("bash", command="ls  -la", cwd="w", description="one")
    b = _sig("bash", command="ls -la", cwd="w", description="two")
    assert a == b


def test_two_files_with_a_shared_long_header_are_two_calls():
    header = "! B3LYP def2-SVP Opt\n" * 40          # far past 400 characters
    a = _sig("write_file", content=header + "*xyz 0 1\n", path="conf1/orca.inp")
    b = _sig("write_file", content=header + "*xyz 0 1\n", path="conf2/orca.inp")
    assert a != b


def test_a_huge_smiles_is_refused_before_rdkit_sees_it():
    chain = "C" * 20000
    start = time.perf_counter()
    verdict = scheme_check.check_scheme({"reactants": [chain], "products": ["CCO"]})
    assert time.perf_counter() - start < 2.0
    assert verdict["ok"] is False
    assert any("longer than" in r for r in verdict["reasons"]), verdict["reasons"]


def test_a_scheme_with_too_many_structures_is_cut_and_says_so():
    verdict = scheme_check.check_scheme(
        {"reactants": ["CCO"] * (scheme_check.MAX_SPECIES_PER_SIDE + 5),
         "products": ["CC=O"]})
    assert verdict["ok"] is False
    assert any("at most" in r for r in verdict["reasons"])
