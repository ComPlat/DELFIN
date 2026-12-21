# AGENTS.md — platform-infra

Terraform + Ansible for the internal cluster. Everything is code; nothing
is changed by hand on the machines.

## Layout
- `terraform/<env>/` — one directory per environment (`dev`, `staging`,
  `prod`); remote state in S3, never locally.
- `ansible/playbooks/` — idempotent playbooks, tagged by role.

## Workflow
- `terraform -chdir=terraform/dev plan` for a reviewable plan first; the
  plan output goes in the PR.
- `terraform apply` runs only from the CI pipeline after a maintainer
  approval on the merge request.
- `ansible-lint ansible/playbooks` and `molecule test` must pass.

## Guardrails
- Variables that differ per environment go in `terraform/<env>/tfvars`.
- Secrets live in Vault; templates read them at deploy time — never put a
  secret value in a tfvars file.
- Prod state changes require two maintainers on the MR (CODEOWNERS).
