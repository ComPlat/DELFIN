# lookup — the registry behind the header search

One place for everything the header search can find. Providers are
generated FROM THE CODE (`CONTROL_FIELD_SPECS`, `TABS_HELP`), so the
answers cannot drift from what DELFIN actually has. Curated text lives
in `data/`, one file per kind, and is merged over the generated text.

## Add a provider (5 lines)

Register a function that returns `Entry`s, in `providers.py`:

```python
from delfin.dashboard.lookup import Entry, register_provider

def cli_provider() -> list[Entry]:
    return [Entry(kind="cli", name="delfin-recalc", summary="Re-run a calc.",
                 where="terminal", source="delfin/cli.py")]

register_provider("cli", cli_provider)
```

Add the kind to `KNOWN_KINDS` in `delfin/dashboard/lookup/__init__.py`.
The contract test (`tests/test_lookup_providers_return_valid_entries.py`)
then checks it automatically: non-empty name and summary, known kind,
no duplicate `(kind, name)`.

## Add a data file (5 lines)

Create `delfin/dashboard/lookup/data/<kind>.json`, keyed by entry name:

```json
{
  "maxcore": {
    "summary": "Memory per core in MB for the ORCA run.",
    "aliases": ["memory", "ram"]
  }
}
```

The provider merges it over the generated entry — `summary`,
`details`, `where`, `aliases` override; the generator keeps the name
and kind. A broken or missing file degrades to the generated text
only; it never breaks the dashboard.

## Kinds so far

| kind | provider | generated from |
|---|---|---|
| `key` | `key_provider` | `CONTROL_FIELD_SPECS` + `ALLOWED_BY_KEY` |
| `tab` | `tab_provider` | `delfin.common.help_tabs.TABS_HELP` (one entry per tab) |
| `control` | `controls_provider` | `TABS_HELP` widget blocks (one entry per button, toggle, dropdown, field — `where` names the tab to jump to) + `SMILES_CONVERTER_ROUTES` (AUTO, BEST) + `SMILES_CONVERTER_MODES` (the constructors); curated in `data/control.json` |

## Rules

- Providers read the code's own tables. Never copy an explanation into
  a provider — extend the table it came from, or curate it in `data/`.
- Ranking tiers (from `delfin.common.help_lookup._score`): exact name >
  alias/prefix > word > substring in text. Cached; the index rebuilds
  only when a provider registers.
- The 10k-entry keystroke budget (< 50 ms) is pinned by a test.
