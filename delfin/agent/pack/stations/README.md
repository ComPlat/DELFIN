# Station files

A station file is a declaration of the linear stations ONE specialist moves
through, and of what the harness -- not the specialist -- does at each one.
It is data the harness reads; it is not a prompt and not code.

## Format v1 (`delfin/agent/pack/stations/<id>.yaml`)

A station file is a single YAML document (parsed with `yaml.safe_load`
only). Its fields:

| field | meaning |
|---|---|
| `id` | the file stem; matches the role-id pattern `^[a-z][a-z0-9_-]{0,63}$` |
| `version` | an integer, currently `1` |
| `description` | one line saying what the graph is for |
| `stations` | a LINEAR list of 1..7 station objects, in run order |

Each station object carries:

| field | meaning |
|---|---|
| `name` | unique within the file |
| `preset` OR `harness` | exactly one. `preset: <registered preset id>` delegates to that specialist; `harness: run` starts the accepted spec, `harness: read` reads the output |
| `checks` | `[names]`, strings only. S1 validates the shape only; the check registry arrives in S2 |
| `result` | `scientific` (the default when absent) or `text` |
| `params` | optional opaque mapping of per-check parameters. A parameter the file does not give is *not supplied*; no default number exists in code |

Rules enforced by `delfin.agent.stations.spec.load_station_file` and by the
`station` kind of `plugin_contract.validate`:

- unknown keys are errors;
- a preset station names a registered preset whose `may_delegate_to` is empty,
  unless the preset's department marks it a department manager (rule A2:
  depth 1) -- experts delegate to nobody;
- no station writes the final answer: there is no `report`/final-answer
  station kind, because the main session always reports;
- no numeric default exists anywhere in the schema: a check parameter the
  file does not give is "not supplied", never a built-in number.

## This directory ships NO station file yet

The directory exists so that the shipped station files live under
`delfin/agent/pack/` -- which no preset's `write_globs` may claim
(`subagents._EXTRA_PROTECTED_PREFIXES` contains `delfin/agent/pack/`).
The first reference graph describes chemistry and needs the user's
scientific OK; it is a later step.
