# Provider and model knowledge: the census

Every `file:line` below was checked against this tree by parsing the file and
matching the name at the head of a module-level assignment — not by grep, which
also matches a mention in a comment.  To re-check one row: read that line and
confirm the name on the left of the `:`.  A row whose line no longer holds the
name is stale; the rule from the census this document records is that a row
whose file is not in the tree at all is not a stale row but a wrong one.

## The question this answers

Adding a provider used to mean editing a handful of unrelated modules, and
missing one did not fail: the client built, the turn ran, and the one surface
nobody updated simply never offered the new provider.  The package's goal is
that a provider is **one record in one table**, and a model is per-model data
in the module that measures it.

## The lists, and the property each one encodes

Every file:line below is a module-level assignment that answered a
provider-level question privately.  "Derived" means the name still exists and
still has the value its callers import, but is now the table's answer.

| # | list | file:line | property it encodes | now |
|---|---|---|---|---|
| 1 | `GATED_PROVIDERS` | `delfin/agent/boundaries.py:70` | whether DELFIN's executor gate covers the provider | derived |
| 2 | `_USAGE_REPORTING_PROVIDERS` | `delfin/agent/cli.py:463` | whether the endpoint reports token usage on every real answer (so a 0-token reply means no model ran) | derived |
| 3 | `KEYED_PROVIDERS` | `delfin/agent/model_setup.py:45` | env var, provider id and menu label, in the order setup offers them | derived |
| 4 | `LITELLM_PROVIDERS` | `delfin/agent/response_cache.py:59` | whether the endpoint is a LiteLLM gateway that honours the cache-off field (measured 2026-12-01) | derived |
| 5 | `NON_BILLING_PROVIDERS` | `delfin/agent/pricing.py:135` | whether the provider bills USD per call (a fact, not a fallback) | derived |
| 6 | `MODEL_PREFERENCE_BY_PROVIDER` | `delfin/agent/model_capabilities.py:181` | **per-model**: the ranked fallback roster per provider | kept per-model, see below |
| 7 | `_LIVE_PROVIDERS` | `delfin/doctor.py:71` | endpoint and key name the live check probes | derived |
| 8 | `provider_endpoint()` / `_FIXED_ENDPOINTS` | `delfin/agent/swarm/realrun.py:349`, `:103` | the URL a caged run must reach | endpoint from the table; argv key map from the table |

### Lists the brief did not name, found by the census

Five more copies of the same provider→key-name map, and three more provider
facts, all in the same class:

| list | file:line | property | now |
|---|---|---|---|
| `PROVIDER_KEY_NAMES` | `delfin/agent/bench_ab.py:880` | env var per provider for a benchmark side's worker | derived (`run_key_names`) |
| `_PROVIDER_KEY_NAMES` | `delfin/agent/job_monitor.py:1085` | env var for the job monitor's own client | derived (`key_names`) |
| `PROVIDER_KEYS` | `delfin/agent/process_guard.py:222` | which provider keys are exported in this shell (hygiene check) | derived (`provider_key_names`) |
| `_PROVIDER_KEYS` | `delfin/agent/doctor.py:47` | report label → credential name | derived (`provider_labels`) |
| `_PROVIDER_ALIASES` | `delfin/agent/provider_profile.py:73` | spelling → provider id, for the profile store | derived (`provider_aliases`) |
| `_PROVIDER_TIERS` | `delfin/agent/model_routing.py:41` | per-model: strong/cheap tier inside a provider | derived (`provider_tiers`) |
| `_PROVIDER_HEADER` | `delfin/agent/swarm/realrun.py:114` | header the forwarder spends a key with | field (`header`) |
| `PROVIDER_KEYS` | `delfin/agent/swarm/realrun.py:101` | env var per provider for a caged run | field (`key_env`) |

**The drift these copies had accumulated** — this is why the copies were the
defect and not merely untidy:

1. One provider is spelt three ways: `claude` (profile store, CLI default),
   `anthropic` (client, engine, distiller, forwarder), `api` (agent tab menu).
   The agent tab's key map answered for `api` **only**, so a caller passing
   `anthropic` — which four modules do — was told no key was needed.
2. `job_monitor._PROVIDER_KEY_NAMES` had no `blablador` at all.
3. One provider had two labels: "API" in the setup text, "Anthropic" in the
   credential report, recorded in two modules.
4. `bench_ab` and `realrun` needed the *argv* spellings (`kit`, `blablador`,
   `openai`, `claude`, `anthropic`) and not the menu word `api`; the agent tab
   needed `api` and not `anthropic`.  One record now answers both, and which
   spellings a caller may receive is stated rather than implied.

### Deliberately not in the table

| list | why |
|---|---|
| `model_capabilities._STATIC` (line 270) | per-model facts: context window, vision, reasoning effort.  Measured per model, large, and the roster/static table is the thing that would go stale if duplicated.  The record says only which providers *have* a roster (`roster` field). |
| `_KIT_PREFERENCE`, `_BLABLADOR_PREFERENCE` (78, 166) | per-model ranked rosters, each carrying its measurement history in comments. |
| `model_capabilities._PROVIDER_PREFIXES` (482) | model-*id* namespacing: the KIT gateway serves `azure.*` and `google.*` ids, so they are stripped before family matching.  Not a provider fact. |
| `pricing._NON_BILLING_MODEL_IDS`, `_BLABLADOR_ALIASES` | model ids and server-side model aliases, not providers. |
| `output_guard._PROVIDER_API_KEY` (78) | a regex over *key shapes* (`sk-ant-…`, `AIza…`).  Different mechanism: it redacts any vendor's key, including vendors DELFIN does not drive. |
| `mlp_*/_BACKEND_ALIASES`, `quota._PROVIDERS`, `mcp_client._DELFIN_PROVIDER_KEYS` | MLP backends, cluster quota providers, and MCP server credentials: three different notions of "provider" in this product.  Migrating them into one table would be wrong, not tidy. |

## Branch sites (provider-name comparisons)

Counted by AST: a string literal that names a provider, compared with `==`,
`!=`, `in` or `not in` against a name that says provider.  Compared
attribute strings (a key name, a model field) are not counted: those ask a
fact the record already declares and are not the branches a new provider
fails to reach.

| tree | comparison sites | candidate tables |
|---|---|---|
| base `df3153409` | **37** | 45 |
| this branch | **36** | 45 |

By module, after the migration:

| sites | module | status |
|---|---|---|
| 15 | `delfin/dashboard/tab_agent.py` | **not migrated**: self-modification guard, patch route |
| 6 | `delfin/agent/api_client.py` | **not migrated**: self-modification guard, patch route |
| 5 | `delfin/agent/model_setup.py` | a per-provider *setup hint* (`_connection_problem`), not a provider fact: it names the missing key or program in a sentence |
| 4 | `delfin/agent/model_capabilities.py` | live-discovery branches: `ollama`'s `/api/show`, `kit`'s listing.  Endpoint behaviour, not provider identity |
| 2 | `delfin/agent/engine.py` | **not migrated**: self-modification guard, patch route |
| 1 | `delfin/agent/boundaries.py` | picks the KIT sandbox constructor; the set membership is already the table's |
| 1 | `delfin/agent/cli.py` | `provider in ('', 'claude', 'anthropic')`, a CLI default |
| 1 | `delfin/agent/pricing.py` | KIT's server-side model aliases |
| 1 | `delfin/dashboard/agent_sessions.py` | a persisted-value guard |

The ratchet test enforces 36 and prints every site.  The sixteen sites in the
two guard-protected dashboard/client modules plus four in the engine are the
next wave's work; they are listed in `scratch/PR.md`, not done here.

## The table

`delfin/agent/provider_table.py` — one `ProviderRecord` per provider, fields:
id, setup label, report label, aliases, endpoint, key env var, CLI program,
setup order, gated, LiteLLM, free, strong/cheap tiers, key header, API route
shape, live check, roster, usage reporting.

It sits beside `model_capabilities` because that module is the import graph's
leaf (it imports only `delfin.user_settings`, lazily) and owns the endpoint
constants; putting the table inside any of the four provider modules would
make that module the dependency of the other three.

## Adding a provider

1. Add one `ProviderRecord` to `PROVIDERS`.
2. Run `tests/test_every_provider_list_comes_from_one_table.py`.  The
   conformance test adds a fake record and asserts it reaches every derived
   list, so a list that was not migrated fails there instead of silently
   omitting the new provider.
3. If the provider has per-model facts, add them to `model_capabilities`
   (`_STATIC`, and a roster if it has one) — that is per-model data and stays
   there.
