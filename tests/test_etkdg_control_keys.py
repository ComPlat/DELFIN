"""Reader tests for the CONTROL keys (review blockers 4 and N4).

Route side (funnel_plan -> route -> route_constructors, the PUBLIC path):
``AUTO_ORGANIC_ROUTE = yes`` routes ETKDG first for a metal-free SMILES;
absent is the default, on since 31.12.2026; no keeps the earlier route.
``ETKDG_CONFORMERS`` rides to the builder.

Validation side (N4): bad ``ETKDG_CONFORMERS`` values fail validation
visibly instead of riding through ``_as_str`` into a broken build.
"""
import json
import os
import subprocess
import sys

import pytest

pytest.importorskip("rdkit")

from delfin.common.control_validator import validate_control_config
from delfin.common.etkdg_builder import etkdg_conformer_count

PROBE = """
import json, sys
from delfin.workflows.constructor_funnel import funnel_plan
config = json.loads(sys.argv[1])
plan = funnel_plan(config, "AUTO", "CCO")
print(json.dumps({"tools": plan.tools, "notes": plan.notes}))
"""


def _plan(config):
    env = dict(os.environ)
    env.pop("AUTO_ORGANIC_ROUTE", None)   # env unset: the CONTROL dict is the switch
    env.pop("ETKDG_CONFORMERS", None)
    proc = subprocess.run([sys.executable, "-c", PROBE, json.dumps(config)],
                          capture_output=True, text=True, timeout=180,
                          env=env, check=True)
    return json.loads(proc.stdout.strip().splitlines()[-1])


def test_control_key_yes_routes_etkdg_first():
    out = _plan({"AUTO_ORGANIC_ROUTE": "yes"})
    assert out["tools"][0] == "etkdg", out
    joined = " ".join(out["notes"])
    assert "ETKDG builds first" in joined, joined
    assert "min(300" in joined, joined   # the size rule is in the note


def test_control_key_absent_is_the_default_on():
    out = _plan({})
    assert out["tools"][0] == "etkdg", out
    assert "ETKDG builds first" in " ".join(out["notes"]), out


def test_control_key_no_is_off():
    out = _plan({"AUTO_ORGANIC_ROUTE": "no"})
    assert "etkdg" not in out["tools"], out


def test_etkdg_conformers_key_reaches_the_builder():
    out = _plan({"AUTO_ORGANIC_ROUTE": "yes", "ETKDG_CONFORMERS": "7"})
    assert out["tools"][0] == "etkdg", out
    joined = " ".join(out["notes"])
    assert "7 conformers" in joined, joined


# --- the build side: the override reaches the runner's N, pinned by metadata ---

def test_override_lower_than_the_rule_limits_the_ensemble():
    """The key reaches the BUILD through the public path (build_frames with
    the environment the runner reads), pinned by the frame count."""
    from delfin.common import external_builders as eb
    frames, error = eb.build_frames("etkdg", "CC",
                                    environ={"ETKDG_CONFORMERS": "8"})
    assert error is None, error
    assert len(frames) <= 8, len(frames)


def test_override_unset_keeps_the_rule():
    from delfin.common import external_builders as eb
    frames, error = eb.build_frames("etkdg", "CC")
    assert error is None, error
    assert len(frames) <= 10, len(frames)


def test_override_reaches_the_build_metadata(monkeypatch):
    """The override changes the runner's own N, not just a note string.
    Octane: the rule asks 110, the override 8; the environment the runner
    reads is set for this test only (monkeypatch restores it)."""
    from delfin.common import external_builders as eb

    monkeypatch.setenv("ETKDG_CONFORMERS", "8")
    frames, error = eb.build_frames("etkdg", "CCCCCCCC")
    assert error is None, error
    assert 1 <= len(frames) <= 8, len(frames)
    # The builder's own answer names the request: 8, not the rule's 110.
    assert etkdg_conformer_count("CCCCCCCC",
                                 environ={"ETKDG_CONFORMERS": "8"}) == 8
    assert etkdg_conformer_count("CCCCCCCC", environ={}) == 110


# --- N4: validation refuses bad values visibly --------------------------------

@pytest.mark.parametrize("bad", ["abc", "-3", "0", "3.5"])
def test_etkdg_conformers_rejects_bad_values(bad):
    with pytest.raises(ValueError, match="ETKDG_CONFORMERS"):
        validate_control_config({"SMILES": "CC", "charge": 0, "method": "classic",
                                 "ETKDG_CONFORMERS": bad})


def test_etkdg_conformers_empty_is_legal():
    validated = validate_control_config({"SMILES": "CC", "charge": 0,
                                         "method": "classic",
                                         "ETKDG_CONFORMERS": ""})
    assert validated["ETKDG_CONFORMERS"] in ("", None), validated


def test_etkdg_conformers_positive_int_is_legal():
    validated = validate_control_config({"SMILES": "CC", "charge": 0,
                                         "method": "classic",
                                         "ETKDG_CONFORMERS": "8"})
    assert validated["ETKDG_CONFORMERS"] == 8, validated
