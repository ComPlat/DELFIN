"""The CONTROL keys the dashboard specialist is told about exist.

The calculation specialist sets up runs by writing a CONTROL.txt, so the key
names its preset lists are the key names it will use. A preset that lists a
spelling the validator does not have is worse than one that lists nothing: the
validator accepts the unknown key with **no error** (measured below), so the run
looks clean and the key is read by nothing.

Measured on the base commit: the preset's CONTROL quick reference named
``solvation_model`` and ``multiplicity``. A CONTROL with ``solvent=water`` plus
``solvation_model=CPCM`` returns no error from
``validate_control_text`` while ``implicit_solvation_model`` parses as ``None``
— the run is silently gas phase. ``multiplicity`` is the same shape: the key
``cli.py:2037`` reads is ``multiplicity_global_opt``.

These tests read the prompt the PRODUCT loads (``PromptLoader.load_role_prompt``,
the call the engine makes), not the file on disk: a preset that is correct but
never loaded changes nothing.
"""

from __future__ import annotations

import re

import pytest

from delfin.agent.prompt_loader import PromptLoader
from delfin.config import parse_control_text, validate_control_text


@pytest.fixture(autouse=True)
def _no_dns_lookup(monkeypatch):
    """Stop build_workflow's site-profile lookup from resolving a hostname.

    ``cluster_efficiency.advise`` -> ``slurm_submit.detect_site_profile`` calls
    the uncached ``socket.getfqdn()`` once per step; under a no-network run
    that lookup blocks. The tests here assert the drafted CONTROL, not the
    host's name, so the lookup is answered from the environment instead.
    """
    import socket

    monkeypatch.setattr(socket, "getfqdn", lambda *a, **k: "")



@pytest.fixture(scope="module")
def preset() -> str:
    """The dashboard role prompt as the engine composes it."""
    return PromptLoader().load_role_prompt("dashboard_agent")


def _enumerated_keys(preset: str) -> list[str]:
    """The keys the quick reference LISTS as CONTROL keys.

    A key name appearing anywhere in the preset proves nothing — the preset
    also names `solvation_model` to warn against it. The enumeration is the
    sentence that starts with "Common keys:", up to where the preset turns to
    the spellings that are NOT keys; each ``backticked`` name before that point
    is a spelling a model is invited to write.
    """
    quick_reference = preset.split("## CONTROL.txt", 1)[-1]
    paragraph = quick_reference.split("Common keys:", 1)[1].split("\n\n", 1)[0]
    enumeration = paragraph.split("NOT", 1)[0]
    return re.findall(r"`([a-zA-Z_][a-zA-Z0-9_]*)`", enumeration)


def test_the_phantom_solvation_key_is_not_listed_as_a_control_key(preset):
    """Red on the base: `solvation_model` was among the listed CONTROL keys."""
    keys = _enumerated_keys(preset)
    assert keys, "the quick reference no longer enumerates any key"
    assert "implicit_solvation_model" in keys, (
        "the CONTROL quick reference must list the key the validator reads, "
        f"otherwise a solvent request drafts gas phase; it lists {keys}")
    assert "solvation_model" not in keys, (
        f"the preset invites the phantom spelling again; it lists {keys}")


def test_the_documented_spin_key_is_the_one_the_pipeline_reads(preset):
    """Red on the base: `multiplicity` was listed, `multiplicity_global_opt` not."""
    assert "multiplicity_global_opt" in preset


def test_an_unknown_control_key_is_accepted_with_no_error():
    """Why the two tests above matter: the validator does not catch this.

    This is the control case that passes on the base and after the change —
    it binds to DELFIN's validator, not to this host and not to the preset.
    """
    phantom = (
        "input_file=input.txt\n"
        "charge=0\n"
        "method=classic\n"
        "solvent=water\n"
        "solvation_model=CPCM\n"
    )
    # A complete, valid CONTROL otherwise; the only odd thing is the spelling.
    assert validate_control_text(phantom) == [], (
        "if the validator ever starts refusing unknown CONTROL keys, the "
        "preset's warning can be dropped and this test is the signal")
    cfg = parse_control_text(phantom)
    assert cfg.get("implicit_solvation_model") is None
    assert cfg.get("solvation_model") == "CPCM"


def test_the_preset_points_the_specialist_at_the_builder(preset):
    """The hand-off rule 7 needs: the preset says where the CONTROL comes from."""
    assert "workflow_builder.build_workflow" in preset
    assert "control_text" in preset
