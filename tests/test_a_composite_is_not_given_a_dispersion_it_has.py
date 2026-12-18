"""A drafted CONTROL does not give a composite method a dispersion it has.

A ``-3c`` composite (``r2SCAN-3c``, ``B97-3c``, ``PBEh-3c``, ``HF-3c`` …)
defines its own basis *and* its own dispersion correction, fitted to that one
method together with gCP/SRB terms. Adding ``disp_corr=D4`` on top is at best
inert and at worst counts a correction twice — and either way the CONTROL says
something the method does not do.

DELFIN already knows this in two places:
``docs/physical_realism.md:20`` states the ``composite-with-dispersion`` rule
("a composite method plus an explicit dispersion it already includes"), and
``delfin/common/control_validator.py:1707`` raises
"D4 dispersion may not be parametrized for functional 'r2SCAN-3c'".

Measured on the commit before the fix: ``build_workflow("Optimise at r2SCAN-3c
in water")`` drafted ``functional=r2SCAN-3c`` **and** ``disp_corr=D4``, and
``validate_control_text`` returned ``[]`` — the warning exists only in a log
line, so a silently double-corrected run validates cleanly. That is the same
class of defect as a dropped level of theory: right-looking input, wrong
chemistry, no error.
"""

from __future__ import annotations

import pytest

from delfin.agent import workflow_builder as wb
from delfin.config import parse_control_text, validate_control_text
from delfin.tools._science import _COMPOSITE_METHODS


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


# DELFIN's own composite list, spelled the way ORCA spells them.
COMPOSITES = ["r2SCAN-3c", "B97-3c", "PBEh-3c", "HF-3c"]


@pytest.mark.parametrize("name", COMPOSITES)
def test_the_composite_is_in_delfins_own_composite_list(name):
    """Control half: green on both trees. The rule's list is DELFIN's, not mine."""
    assert name.lower() in _COMPOSITE_METHODS, (
        f"{name!r} is not a composite in delfin/tools/_science.py — this test "
        "would then be asserting a rule DELFIN does not have")


@pytest.mark.parametrize("name", COMPOSITES)
def test_a_composite_draft_carries_no_separate_dispersion(name):
    """Red before the fix: the draft said disp_corr=D4 next to a -3c method."""
    result = wb.build_workflow(f"Optimise this at {name} in water")
    text = result["control_text"]
    assert validate_control_text(text) == [], text

    cfg = parse_control_text(text)
    assert str(cfg.get("functional", "")).lower() in _COMPOSITE_METHODS, (
        f"the draft did not keep the composite the request named: "
        f"functional={cfg.get('functional')!r}\n{text}")
    assert not cfg.get("disp_corr"), (
        f"{name} carries its own dispersion; the draft also says "
        f"disp_corr={cfg.get('disp_corr')!r}\n{text}")


@pytest.mark.parametrize("name", ["B3LYP", "PBE0", "wB97X", "PBE"])
def test_a_plain_functional_still_gets_the_documented_dispersion(name):
    """The other direction: a non-composite keeps DELFIN's template D4.

    Without this, "drop disp_corr always" would pass the tests above and lose
    the dispersion correction for every ordinary functional — the documented
    default in ``define.py:184``.
    """
    cfg = parse_control_text(
        wb.build_workflow(f"Optimise this at {name} in water")["control_text"])
    assert cfg.get("disp_corr") == "D4", (
        f"{name} is not a composite; the template's D4 must survive, "
        f"got disp_corr={cfg.get('disp_corr')!r}")


def test_a_request_naming_a_composite_and_a_dispersion_keeps_the_chemists_word():
    """If the chemist states the dispersion, DELFIN's warning is no longer silent.

    This is the boundary of the rule: the draft must not ADD a correction the
    method already has, and it must not silently DELETE one the chemist wrote.
    """
    cfg = parse_control_text(
        wb.build_workflow("Optimise at r2SCAN-3c with D4 in water")["control_text"])
    # Named explicitly by the chemist: kept, and DELFIN's validator warns.
    assert cfg.get("disp_corr") == "D4"
