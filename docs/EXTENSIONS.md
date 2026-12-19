# The versioned extension surfaces

DELFIN lets other programs and people build on it in four places. Each has
its own version number and its own bump rule, so a caller can pin one
surface without inheriting the churn of the others. This page is the map:
where each version lives, what it covers, and what its rule means in one
line. The details belong to the guide for each surface —
[docs/SDK.md](SDK.md), [docs/PLUGINS.md](PLUGINS.md),
[docs/TUI_PROTOCOL.md](TUI_PROTOCOL.md) — not to this page.

| surface | version lives in | current | covers | bump rule |
|---|---|---|---|---|
| Python SDK | `SDK_VERSION` in `delfin/agent/sdk/__init__.py` | `0.1` | every public name in `delfin.agent.sdk.__all__`, the `Result` and `Event` fields, the event vocabulary | **additive within a minor; a removal or change needs the next major** |
| Plugin contract | `CONTRACT_VERSION` in `delfin/agent/plugin_contract.py` | `1` | what a plugin directory may contain and how it is read: hooks, skill frontmatter, slash-command frontmatter, role specs, `mcp_servers.json` — schemas and loader patterns alike | the whole number: any change a validator would reject, or a loader constant a plugin could notice, moves it |
| Wire protocol | `PROTOCOL_VERSION` in `delfin/agent/service/protocol.py` | `1` | every worker message: requests, results, events, their fields and the JSON-RPC error codes | the whole number: additive drift (an optional field, a new event type) is allowed without a bump and recorded under the version in `protocol_releases.json`; anything a pinned client cannot ignore needs a bump and a new frozen `protocol_v{N}.schema.json` |
| Service capabilities | `SERVICE_VERSION` in `delfin/agent/service/supervisor.py` | `8` | what the agent *service* answers beyond the protocol — advertised as `hello.serviceVersion`; a launcher checks it before sending a newer request (e.g. `DRY_RUN_SERVICE_VERSION = 2`) | raised with each capability a client must be able to test for; older services keep answering older clients |

## What the rules promise

- **A pinned caller never loses something.** Within a minor version, every
  name, field and message a caller could already use keeps working. A
  removal is not a bug fix you can slip into a patch; it is the next major.
- **A version change is never silent.** Each number is guarded by a test
  that compares the live surface against a committed record —
  `tests/fixtures/sdk_surface.json` (with its `releases` history) for the
  SDK, `delfin/agent/pack/contract/` for plugins,
  `tests/fixtures/protocol_v1.schema.json` (frozen; its hash and the
  additions since are in `protocol_releases.json`) for the wire protocol. Editing
  the record without a version change fails; changing the version without
  updating the record fails; a breaking change under a minor fails because
  the record remembers what the old release promised.
- **A surface that cannot be read fails closed.** A malformed version
  string, a missing golden, an empty contract snapshot — each raises with
  the command that regenerates it, rather than passing unchecked.

## Who enforces what

| surface | the test that refuses a silent change |
|---|---|
| SDK | `tests/test_sdk_surface_is_frozen.py` (+ the rule cases in `tests/test_the_sdk_version_rule_allows_additions_and_refuses_removals.py`) |
| Plugin contract | `tests/test_a_plugin_directory_is_validated_against_the_pinned_contract.py`, `delfin-agent plugins validate` |
| Wire protocol | `tests/test_the_protocol_schema_is_pinned_and_a_breaking_change_bumps_the_version.py` |
| Service capabilities | the launcher's own gate (`DRY_RUN_SERVICE_VERSION` check in `delfin/agent/service/launcher.py`) plus the service tests that refuse a version regression |

The SDK's worked example of the minor/major rule is
`docs/SDK.md` — that guide stays the place a program author reads; this
page only says which numbers exist and why they move.
