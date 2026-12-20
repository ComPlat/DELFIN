# AGENTS.md — fsck-cli

A Rust CLI (`fsck`) for renaming files in bulk from CSV manifests.

## Build & test
- `cargo build` / `cargo build --release`
- `cargo test` — unit tests live in-module (`#[cfg(test)]`) plus integration
  tests in `tests/cli.rs`.
- `cargo clippy -- -D warnings` must stay clean.
- `cargo fmt` before committing.

## Conventions
- Minimum supported Rust version is 1.74 (see `rust-toolchain.toml`).
- Errors: use `anyhow` in `main`, `thiserror` in the library crate.
- No `unsafe` without a comment explaining the invariant it relies on.
- Keep the crate lean; justify every new dependency in the PR description.

## Release
Version bumps go in `Cargo.toml` and `CHANGELOG.md` in the same commit.
Tagging and publishing are done by a maintainer, not by tooling.
