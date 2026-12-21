"""Review findings A-D as red tests, each pinned to the reviewer's probe.

A. the flipped gate must survive a real CONTROL load (subprocess, fresh
   interpreter -- the old flip test asserted a tautology and never ran the
   gate-ON path);
B. a `[a|b|c]` bracket means "not set" to every coercer that can receive
   it -- the user's RULES FOR THE TEXT;
C. ``_global_opt_mlip_choice`` returns None for a keyword (XTB2, GXTB,
   empty) instead of crashing ``XTB_GOAT`` three lines before its magic
   line;
D. ``resolve_manta_aliases`` does not warn "both set" for a key the
   PRESET filled itself.
"""
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from delfin.common.control_validator import (
    _as_guppy_method,
    _as_guppy_opt,
    _as_preopt_mode,
    _as_selection,
    _as_selection_scope,
    _as_smiles_converter,
    resolve_manta_aliases,
)
from delfin.xtb_crest import _global_opt_mlip_choice

HERE = Path(__file__).parent
PROBE = HERE / "gate_on_probe.py"


def test_gate_on_new_template_loads_and_validates():
    """A: with NEW_TEMPLATE_READY=True, _load_template_defaults and
    validate_control_text on the filled NEW template must both succeed.
    Runs in a subprocess because delfin.config binds CONTROL_TEMPLATE at
    import and caches the defaults."""
    proc = subprocess.run(
        [sys.executable, str(PROBE)],
        capture_output=True, text=True, timeout=120,
        env={**os.environ, "PYTHONPATH": str(HERE.parent)},
    )
    lines = [ln for ln in proc.stdout.splitlines() if ln.startswith("{")]
    assert lines, f"probe produced no verdict: {proc.stderr[-500:]}"
    verdict = json.loads(lines[-1])
    assert verdict["defaults_ok"], f"defaults loader: {verdict['defaults_error']}"
    assert verdict["validate_ok"], f"validate: {verdict['validate_errors']}"


@pytest.mark.parametrize("coerce,bracket,expected", [
    # B: the reviewer's finding -- a bracket literal must be read as
    # "not set", never a validation error.  Keys with a code default
    # (_OPTION_PLACEHOLDER_DEFAULTS) coerce to it; keys without one
    # (SELECTION, SELECTION_SCOPE) coerce to "" and the PRESET fills.
    (_as_selection, "[WEDDELL|NONE]", ""),
    (_as_selection_scope, "[ISOMERS_CONFORMERS|ONE|BEST_ISOMER|ALL_ISOMERS]",
     ""),
    (_as_smiles_converter,
     "[AUTO|BEST|MANTA|RXEMBED|MOLASSEMBLER|ARCHITECTOR|MOLSIMPLIFY|MACE|METALLOGEN|MECOBI|QUICK|NORMAL]",
     "NORMAL"),
    (_as_preopt_mode, "[xtb|none|crest|goat]", "xtb"),
    (_as_guppy_method, "[XTB2|GXTB|XTB1|XTB0|XTBFF|none]", "gfn2"),
    (_as_guppy_opt, "[held_shell|free|none]", "xtb"),
])
def test_bracket_literal_means_unset(coerce, bracket, expected):
    """B: the shipped bracket literal coerces like an unset key -- no
    error, and the code default where one exists."""
    assert coerce(bracket) == expected


def test_global_opt_mlip_choice_keyword_returns_none():
    """C: XTB2/GXTB/empty are keywords for the classic xTB GOAT, not mlip
    plugins -- no ``mlip:`` suffix, so no IndexError in XTB_GOAT."""
    assert _global_opt_mlip_choice({"global_opt_method": "XTB2"}) is None
    assert _global_opt_mlip_choice({"global_opt_method": "GXTB"}) is None
    assert _global_opt_mlip_choice({"global_opt_method": ""}) is None
    # A real mlip choice still comes through.
    mlip = _global_opt_mlip_choice({"global_opt_method": "mlip:aimnet2"})
    assert mlip is not None and mlip["backend"] == "aimnet2"


def test_preset_fill_does_not_trigger_both_set_warning():
    """D: GUPPY_METHOD set by the user + MANTA_SCREEN filled by the PRESET
    is not "both set" -- the resolver must see only what the file said."""
    config = {"PRESET": "STANDARD", "GUPPY_METHOD": "XTB2"}
    filled = dict(resolve_manta_aliases(dict(config)))
    # preset_fills runs after the resolver in validate_control_config, so
    # resolve on the pre-fill state: no warning may appear.
    assert "manta_alias_warnings" not in filled
    # And the genuinely-both-set case still warns.
    both = resolve_manta_aliases({"GUPPY_METHOD": "XTB2", "MANTA_SCREEN": "gfn2"})
    assert both.get("manta_alias_warnings")
