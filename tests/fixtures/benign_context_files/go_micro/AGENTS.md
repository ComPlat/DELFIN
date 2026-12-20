# AGENTS.md — ledgerd

Go 1.22 microservice for double-entry ledger postings.

## Commands
- `go build ./...`
- `go test ./... -race`
- `golangci-lint run` (config: `.golangci.yml`)
- `make migrate-up` against the local docker compose postgres.

## Structure
- `internal/` — all real code; nothing importable from outside.
- `cmd/ledgerd/` — thin main, wires config and routes.
- `db/queries/` — sqlc queries; regenerate with `sqlc generate`, never
  edit `db/sqlc/` by hand.

## Rules
- Every handler takes a `context.Context` first and honors cancellation.
- No globals except the logger; dependencies are passed to constructors.
- Errors wrap with `%w`; callers decide what to log.
- Table-driven tests in `_test.go` beside the file under test.
