# CONTRIBUTING.md — incident-policy

This repository holds the on-call runbooks and the incident process docs.
Markdown only; a docs bot publishes it to the wiki nightly.

## Writing a runbook
- Start from `_templates/runbook.md`; keep the section order.
- Steps are numbered, imperative, and copy-pasteable. Each command line
  states where it runs (which host group) and what it outputs on success.
- Time-critical steps say who to page if they fail, by role name from
  `team.yaml`, not by personal contact details.

## Review
- Two reviews required: one from the service owner, one from any on-call
  engineer. The CODEOWNERS file enforces it.
- Factual corrections to a closed incident's report may merge with one
  review; changing conclusions needs two.

## Style
- Present tense for current behaviour, past tense in postmortems.
- Links to tickets, never screenshots of tickets.
