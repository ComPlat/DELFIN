# CLAUDE.md — webstore monorepo

pnpm workspace, Node 20 LTS, TypeScript strict.

## Workspace
- `apps/web` — Next.js storefront.
- `apps/admin` — admin dashboard.
- `packages/ui` — shared React components.
- `packages/sdk` — generated API client; regenerate with `pnpm codegen`,
  never hand-edit.

## Commands
- `pnpm i` then `pnpm build` at the root.
- `pnpm test` — vitest across the workspace.
- `pnpm lint` — eslint + prettier check.

## Rules
- Cross-app imports are forbidden; import only through `packages/*`.
- Environment variables: prefix with `NEXT_PUBLIC_` only if the value is
  genuinely public.
- Snapshot tests need `--update-snapshots` locally, and the updated files
  belong in the same commit as the change.
