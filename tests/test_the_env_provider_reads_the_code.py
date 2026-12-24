"""The ``env`` provider: environment switches the header search can find.

The entries are GENERATED from the code (an AST scan of the ``delfin``
package for ``os.environ.get(NAME, default)`` / ``os.environ[NAME]`` /
``os.getenv(NAME, default)``), so a new switch in the code shows up
without editing a data file.  Only switch NAMES, code-default literals
and one-line meanings are recorded -- never a live value, so no secret
value can reach the registry.
"""

from delfin.dashboard.lookup import (
    KNOWN_KINDS,
    entries_by_kind,
    registered_kinds,
    search,
)


def test_env_kind_is_known_and_registered():
    assert "env" in KNOWN_KINDS, "KNOWN_KINDS must list the env kind"
    assert "env" in registered_kinds(), "the env provider must be registered"


def test_env_provider_returns_valid_entries():
    entries = entries_by_kind("env")
    assert entries, "the env provider returned no entries"
    for e in entries:
        assert e.kind == "env"
        assert e.name, "empty env switch name"
        assert e.summary, f"env entry {e.name!r}: empty summary"


def test_known_switches_are_found_by_search():
    # One switch per family: GUPPY (argparse defaults), MANTA (the
    # construction-env dict) and WEDDELL (a detector constant).
    for name in (
        "GUPPY_RUNS",
        "DELFIN_MANTA_ML_DISTANCE_EDGES",
        "WEDDELL_BOND_FACTOR",
    ):
        hits = search(name, kinds=("env",))
        assert any(h.name == name for h in hits), (
            f"{name} must be found by the search of the env kind"
        )


def test_new_reader_in_code_shows_up_without_editing_a_data_file():
    """Generation test: a switch that exists only in scanned source text
    appears as an entry -- no data/env.json edit involved."""
    from delfin.dashboard.lookup.providers import entries_from_env_source

    source = (
        "import os\n"
        "\n"
        "def probe():\n"
        "    # the wave probe budget in seconds\n"
        "    return os.environ.get('DELFIN_PROBE_NEW_SWITCH', '7')\n"
    )
    entries = entries_from_env_source(source, where="probe.py")
    names = [e.name for e in entries]
    assert "DELFIN_PROBE_NEW_SWITCH" in names, (
        "a new switch in scanned code must appear without a data-file edit"
    )
    e = next(x for x in entries if x.name == "DELFIN_PROBE_NEW_SWITCH")
    assert e.default == "7", "the code default literal must be the entry default"
    assert "wave probe budget" in e.summary, (
        "the surrounding comment is the one-line meaning"
    )
