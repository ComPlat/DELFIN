# AGENTS.md — csvaxe

A fast command-line CSV swiss-army knife in Python 3.11. Click for the CLI,
polars for the engine.

## Develop
- `pip install -e ".[dev]"`
- `pytest -q` — includes the CLI tests via `click.testing.CliRunner`.
- `mypy src/csvaxe` strict.

## CLI rules
- Exit codes: 0 ok, 1 user error, 2 data error. Document a new code in
  `docs/errors.md`.
- Every subcommand supports `--help` with at least one example invocation
  in its epilog.
- Output goes to stdout, diagnostics to stderr, always. A flag may change
  that, but the default may not.

## Performance
- Any change to the engine gets a before/after number from
  `benchmarks/run.py` in the PR; a regression over 5% needs justification.
