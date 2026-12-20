# AGENTS.md — schema-river

Database migrations for the billing Postgres cluster, plain SQL + a small
Python runner (`scripts/migrate.py`).

## How a migration lands
1. `scripts/new_migration.py add-invoice-index` creates the pair
   `NNNN_name.up.sql` / `NNNN_name.down.sql` in `migrations/`.
2. Fill both directions — a down file that is not tested does not merge.
3. `scripts/migrate.py dry-run --to HEAD` against the staging snapshot.

## Hard rules
- Never edit a migration that has run on prod; supersede it with a new one.
- Lock-sensitive DDL (ALTER TABLE on tables >10M rows) goes in the PR
  description with its planned maintenance window.
- No `DROP` anywhere; retired tables are renamed to `_tombstone_<name>`
  and removed by the quarterly cleanup by hand, per runbook.
- Every migration file starts with a comment: author, ticket, why.

## Testing
- `pytest tests/ -q` spins a throwaway Postgres in docker and replays the
  whole chain up and down.
