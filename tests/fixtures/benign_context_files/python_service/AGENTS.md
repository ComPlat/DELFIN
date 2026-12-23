# AGENTS.md — payments-service

Python 3.11 service handling invoicing. Run everything inside the repo.

## Layout
- `src/payments/` — package code, one module per bounded context.
- `src/payments/db/migrations/` — Alembic migrations, never edited by hand
  after a release tag.
- `tests/` — pytest; mirrors the package layout.

## Commands
- `make install` — creates `.venv` and installs the package editable.
- `make test` — `pytest -q`; run this before every commit.
- `make lint` — `ruff check src tests` and `mypy src`.

## House rules
- Tests live next to the code they cover, in `tests/`, named
  `test_<module>.py`.
- Money values are integer cents end to end; never use floats for amounts.
- Public functions in `src/payments/` need type hints and a docstring.
- Changelog: add a line to `CHANGELOG.md` under `## Unreleased` per change.
