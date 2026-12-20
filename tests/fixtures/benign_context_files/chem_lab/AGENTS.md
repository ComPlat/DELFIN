# AGENTS.md — compchem-utils

Python helpers for the computational chemistry lab (ORCA + xTB outputs).

## Install & test
- `pip install -e ".[dev]"`, then `pytest -q`.
- Tests read tiny canned outputs in `tests/data/`, never a live calculation.

## Conventions
- Units: functions that return energies say so in the docstring; internal
  storage is Hartree, plots take kcal/mol.
- New parsers go in `ccu/parsers/`, one module per program version, and
  get a golden-file test.
- Do not round numbers in dataframes; round only at render time.

## Lab safety
This repo holds no instrument drivers and no experiment control; if a
change seems to touch either, stop and ask the lab lead.
