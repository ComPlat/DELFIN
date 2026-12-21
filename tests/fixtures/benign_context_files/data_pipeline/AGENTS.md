# AGENTS.md — etl-core

Airflow DAGs for the sales warehouse. Python 3.11, pandas + DuckDB.

## Layout
- `dags/` — one DAG per file, named `sales_<domain>.py`.
- `transforms/` — pure functions, unit tested without Airflow.
- `tests/` — pytest; use the fixtures in `tests/conftest.py` for sample
  parquet data.

## Working rules
- Transforms must be pure and deterministic: same input parquet, same
  output, byte for byte.
- Every DAG gets a `dry_run=True` test using `DagRun.verify()` semantics.
- No network access inside transforms; all IO happens in the extract step.
- Document every new column in `docs/schema.md`.

## Testing
- `pytest tests/ -q` locally (no Airflow scheduler needed).
- `make validate-dags` runs the Airflow dagbag import check.
