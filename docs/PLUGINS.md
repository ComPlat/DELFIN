# Plugins: the contract, and `delfin-agent plugins`

A **plugin** is a directory DELFIN can load: skills, slash commands, role
specs, hook settings, MCP servers, or a whole agent pack. Each of these
kinds has a loader in `delfin/agent/` that decides what it accepts. This
document pins WHAT each loader reads, and gives you `delfin-agent plugins
validate` so you can check your plugin directory before DELFIN — or
another person — ever loads it.

The contract lives in `delfin/agent/plugin_contract.py` as six JSON-Schema
snapshots (`SCHEMAS`) plus the loader definitions behind them, derived from
the loaders' own source rather than copied. The goldens under
`delfin/agent/pack/contract/*.schema.json` pin both halves: CI compares the
derived contract with the committed golden, so a loader change that moves
the contract turns red until the snapshot is re-committed and
`CONTRACT_VERSION` is bumped.

That comparison is the pin, so nothing in the product writes those files.
`delfin-agent plugins snapshot` re-derives them to a temporary directory
(or `--out DIR`) for you to diff and commit by hand, with the bump. A
command that could overwrite the goldens would make a loader change go red
once and green again with the version unchanged — a pin nobody decided to
move.

Validation uses `structured_output.validate_json_schema`, the same
dependency-free subset validator DELFIN uses for model structured output.
No new dependency; if a keyword is unsupported the schema validates less,
never raises.

## The contract, per kind

One minimal example each. Where the loader would refuse, the schema
refuses too — the loaders are the product, this is their description.

### 1. Hooks — `hooks.json` (`hooks`)

Hook settings file whose `hooks` key maps each event (from
`hooks._VALID_EVENTS`, `hooks.py:91`) to a LIST of matcher entries, each
carrying a list of hook records — the exact shape `hooks._merge_hooks`
registers:

```json
{
  "hooks": {
    "PreToolUse": [
      {"matcher": "bash",
       "hooks": [{"command": "ruff check .", "timeout_s": 30}]}
    ]
  }
}
```

A flat `{"hooks": {"PreToolUse": {...}}}` object per event looks right but
registers ZERO commands in `_merge_hooks` (it iterates the event value as a
list), and an event name outside the enum would never fire — the schema
refuses both, because a hook that never runs looks exactly like a hook that
had nothing to say.

### 2. Skills — `skills/*.md` (`skill_frontmatter`)

Frontmatter carrying a name matching `skills._SKILL_NAME_RE`
(`[A-Za-z][A-Za-z0-9_-]{0,63}`) and a description — the skill is retrieved
by its description, so an empty one makes it reachable by nothing but its
exact name:

```markdown
---
name: tidy
description: Keeps the working tree tidy; use when cleaning a checkout.
---
```

### 3. Slash commands — `commands/*.md` (`slash_command_frontmatter`)

Frontmatter whose `name` matches `action_protocol._SLASH_SHAPE_RE` without
the leading slash, plus a description:

```markdown
---
name: greet
description: Prints a greeting (use with an optional name argument).
---
```

### 4. Role specs — `roles/*.md` (`role_spec_frontmatter`)

Frontmatter with `id` (lowercase, `role_specs._ID_RE`), optional
`scope_lock`, `tools`, `tool_group`, `memory_domain`:

```markdown
---
id: reviewer
scope_lock: true
tools: [read_file, ls]
---
```

### 5. MCP servers — `mcp_servers.json` (`mcp_servers`)

A `servers` map in the documented shape (`mcp_client.py:21`), stdio or
HTTP:

```json
{
  "servers": {
    "fs": {
      "command": "npx",
      "args": ["-y", "@modelcontextprotocol/server-filesystem@1.0.0", "/tmp"],
      "enabled": true,
      "roots": ["/data/project"]
    }
  }
}
```

A stdio entry needs `command`; an HTTP entry needs `url` and a `type` from
`http` / `sse` / `streamable-http`.

### 6. Pack manifest — `manifest.yaml` (`pack_manifest`)

Top-level keys `pack_name` and (integer) `version`, with the optional
`purpose`, `shared_context`, `routing`, `agents` lists:

```yaml
pack_name: MY_PLUGIN
version: 1
purpose: >
  A small pack that adds one agent and one skill.
agents:
  - id: builder_agent
    prompt_file: agents/builder.md
    writes_production_code: false
```

## Compatibility promise

`CONTRACT_VERSION` (currently **1**) is what the snapshots a release ships
promise: the loaders of THIS release read exactly what THESE snapshots
describe.

- **Patch releases**: no change to any schema.
- **A loader change that moves the contract**: the golden comparison goes
  red until the snapshot is re-derived, committed AND `CONTRACT_VERSION`
  is bumped in the same commit. Bumping the version says "the meaning
  changed"; not bumping it says "the meaning is what v1 said".
  `plugins snapshot --out DIR` writes the re-derived files; copy the ones
  you mean to change into `delfin/agent/pack/contract/` yourself, so the
  commit that moves the pin is a deliberate one.
- A plugin validated against v1 keeps loading on v1. A version bump means
  a plugin may need a check before it still loads — run `plugins validate`
  again in your CI after upgrading.

## Trust rules — what `validate` deliberately does NOT say

`plugins validate` checks the contract: shape, required fields, the enum
pins. It does NOT and cannot check trust, which is a different question:

- **Workspace skills need trust.** A skill a workspace ships is read only
  when the user has trusted that directory —
  `skills.trust_this_workspace(workspace)` writes the trust, and
  `skills.skill_files_in` reads exactly what was trusted, so the trust
  digest and the loader agree on the file set.
- **Hooks a fixture ships are not trusted.** See
  `tests/test_a_fixture_can_ship_hooks_nobody_trusted.py`: hooks from a
  fixture are recorded, listed, and NOT loaded — a hook runs a shell
  command, so a repository the user merely checked out must never have its
  hooks run by a checkout. Trust is the user's act (`workspace_trust.gate`,
  kind `hooks`), not a property of the file.
- **MCP server configs are the most powerful thing a folder can ship.**
  A workspace's `mcp_servers.json` is read only for a trusted workspace;
  servers fail closed, and `roots`/`read_roots` containment is declared
  separately. `plugins validate` says the file is WELL-FORMED, never that
  it is SAFE to load.

`plugins validate` never runs hooks, never starts servers, never executes
anything it reads — it validates shape only.

## `delfin-agent plugins validate <dir>` in a plugin repo's CI

One line per file, exit 1 on any error, so CI fails the commit that breaks
the contract:

```bash
delfin-agent plugins validate ./my-plugin
# hooks.json: ok
# skills/tidy.md: ok
# commands/greet.md: ok
# roles/helper.md: ok
# mcp_servers.json: ok
# manifest.yaml: ok
# contract version 1; 0 invalid file(s)
```

With an invalid file, the line names the file and the failing field, so
the fix is a read of one line, not a hunt:

```
skills/badname.md: name 'bad name!!' does not match ^[A-Za-z][A-Za-z0-9_-]{0,63}$
contract version 1; 1 invalid file(s)
# exit 1
```

Recommended CI for a plugin repository (GitHub Actions):

```yaml
- run: pip install -e .
  working-directory: delfin   # or your pinned version
- run: delfin-agent plugins validate ./my-plugin
```

…plus, in the plugin repo's own CI, the golden comparison for plugins that
ship their own contract snapshots: regenerate the derived schemas and diff
against yours — a mismatch says the plugin must be re-checked before the
version bump, per the compatibility promise above.

`delfin-agent plugins list` prints the skill dirs (pack, user-global,
project) the loaders actually discover for this workspace, read-only, the
same file set a session would pick up.

The proof test is
`tests/test_a_plugin_directory_is_validated_against_the_pinned_contract.py`
— red on `origin/main` (the subcommand does not exist there), green here,
running through `cli.main` with every store under `tmp_path`.
