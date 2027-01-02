"""Every CONTROL key the code reads must be findable in the header search.

The provider ('control' work item: the completed ``key`` provider) generates
from the code's own tables — ``CONTROL_FIELD_SPECS`` and the
``delfin.define.TEMPLATE`` parse inside ``delfin.config``.  This test walks
what the CODE actually reads (``config.get`` / ``config[...]`` across
``delfin/``) and fails for any key that has neither a lookup entry nor a
place on the allowlist below.  It is the drift guard: a new key read in
code turns the test red until the table or the allowlist covers it — no
data-file edit is needed for the entry to appear, because the provider
generates from the tables, never from ``data/key.json``.
"""

import re
from pathlib import Path

from delfin.dashboard.lookup import entries_by_kind

REPO_ROOT = Path(__file__).resolve().parents[1]

#: Keys the code reads that are NOT user-settable CONTROL keys.  Each has a
#: reason; completeness means "every read key is an entry OR is allowlisted".
INTERNAL_KEYS = {
    # runtime state of the OCCUPIER / recalc engines — never set in a
    # CONTROL.txt, they exist between pipeline stages only
    "_occ_initial_completion_job": "occupier engine runtime state",
    "_occ_initial_energy_job": "occupier engine runtime state",
    "_occ_overrides_pending_rewrite": "occupier engine runtime state",
    "_occ_post_missing": "occupier engine runtime state",
    "_occ_post_planned": "occupier engine runtime state",
    "_occ_preferred_override": "occupier engine runtime state",
    "_occ_results_runtime": "occupier engine runtime state",
    "_used_combined_occupier": "occupier engine runtime state",
    "_occupier_sequence_blocks": "parser-internal sequence block store",
    "_occupier_sequence_cache": "parser-internal sequence block store",
    "_recalc_change": "recalc engine runtime state",
    "_recalc_force_outputs": "recalc engine runtime state",
    "_recalc_rebuild_structure": "recalc engine runtime state",
    "_recalc_regenerate_fob_inputs": "recalc engine runtime state",
    "_recalc_regenerate_main_inputs": "recalc engine runtime state",
    "_preset_fills": "workflow preset bookkeeping",
    "_keep_built_structure": "workflow stage bookkeeping",
    "_global_opt_stage_kept": "workflow stage bookkeeping",
    "_electron_count_source": "run-start bookkeeping: where the electron count came from",
    "_guppy_goat_completed": "workflow stage bookkeeping",
    "_multiplicity_display": "CLI display helper, not a CONTROL key",
    "_multiplicity_guess": "CLI display helper, not a CONTROL key",
    "_neutral_electrons": "occupier arithmetic helper",
    "_found_metals": "structure-tool internal",
    "_post_attach_callback": "workflow engine internal",
    "_fukui_explicit_basis": "delfin-fukui --basis carried in the merged "
                             "run config, not a CONTROL key",
    # bench / agent harness configuration, not the CONTROL.txt surface
    "accounting": "bench harness setting",
    "daily_budget_core_hours": "bench harness setting",
    "holdout_seed_path": "bench harness setting",
    "history_root": "bench harness setting",
    "instances": "bench harness setting",
    "host": "bench harness setting",
    "grader": "bench harness setting",
    "enabled": "bench harness flag",
    # dashboard viewer / UI internals
    "disableFog": "dashboard molecule viewer option",
    # one-off CLI helper values, not a persisted CONTROL key
    "afp_fwhm": "cli helper argument",
    "calc_method": "cli helper argument",
    "input_file_backup": "cli helper fallback",
    "inp_files": "cli helper argument",
    "m": "string method name captured by the scan, not a config key",
    "even": "OCCUPIER sequence tuple member, not a key",
    "geometry": "workflows engine label",
    "excitation": "workflows engine label",
    # remote archive / SSH transfer settings live outside CONTROL.txt
    "remote_path": "SSH transfer setting",
}


def _read_keys() -> set[str]:
    """Every key read via ``config.get(...)`` / ``config[...]`` in delfin/."""
    pattern = re.compile(
        r'''config\.get\(\s*['"]([A-Za-z_][A-Za-z0-9_]*)['"]'''
        r'''|config\[['"]([A-Za-z_][A-Za-z0-9_]*)['"]\]'''
        r'''|config\.get\(\s*([a-zA-Z_][A-Za-z0-9_]*)\s,'''
    )
    keys: set[str] = set()
    for path in (REPO_ROOT / "delfin").rglob("*.py"):
        for match in pattern.finditer(path.read_text(errors="ignore")):
            keys.add(next(g for g in match.groups() if g))
    return keys


def test_every_control_key_the_code_reads_has_an_entry():
    entries = {e.name for e in entries_by_kind("key")}
    allowlisted = set(INTERNAL_KEYS)
    missing = sorted(
        key for key in _read_keys()
        if key not in entries and key not in allowlisted
    )
    assert not missing, (
        "config keys read by the code with no lookup entry and no "
        f"allowlist reason: {missing}"
    )


def test_allowlist_has_reasons_and_only_matches_read_keys():
    for key, reason in INTERNAL_KEYS.items():
        assert reason, f"allowlist entry {key!r} needs a reason"
    read = _read_keys()
    stale = [key for key in INTERNAL_KEYS if key not in read]
    assert not stale, f"allowlist entries the code no longer reads: {stale}"


def test_known_control_keys_are_found_by_search():
    from delfin.dashboard.lookup import search

    for name in ("maxcore", "PAL", "solvent", "ESD_modul"):
        hits = search(name, kinds=("key",))
        assert any(h.name == name for h in hits), (
            f"search must find the CONTROL key {name!r}"
        )


def test_generated_entries_exist_without_a_data_file_entry():
    """Drift guard: the provider generates from the code's tables, so a
    key needs no ``data/key.json`` entry to be searchable.  TEMPLATE keys
    the code reads (e.g. the ESD block) must be entries even if the
    curated data file never mentioned them."""
    from delfin.dashboard.lookup import _curated, entries_by_kind

    curated = _curated("key")
    entries = {e.name for e in entries_by_kind("key")}
    # the strong form: a real read site is covered by a generated entry
    for name in ("ESD_MAXTIME", "deltaSCF_maxiter", "IMAG"):
        assert name in entries, (
            f"{name} is read by the code but has no generated entry"
        )
    # `_comment` is the curated file's metadata note, never an entry name
    # (same convention as data/tab.json); anything else orphaned is a
    # typo of a key name.
    orphans = {k for k in curated if k != "_comment"} - entries
    assert not orphans, f"curated file orphans: {orphans}"
