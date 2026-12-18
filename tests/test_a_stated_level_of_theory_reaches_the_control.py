"""A level of theory the request states reaches the drafted CONTROL.

The specialist hands a chemist a CONTROL written by
``workflow_builder.build_workflow``. When the chemist names a level of theory,
that level is what makes the number comparable — a draft that silently keeps
DELFIN's default (PBE0/def2-SVP, ``define.py:183,189``) while the request said
``wB97X-D4/def2-TZVP`` is a wrong calculation that validates cleanly, which is
the worst kind: nothing in the run says the choice was dropped.

The defect these tests name: the builder matched the level of theory with two
hand-written regexes (``_FUNCTIONAL_RE`` / ``_BASIS_RE``) instead of DELFIN's
own validated vocabulary (``delfin.common.control_validator.ORCA_FUNCTIONALS``,
``ORCA_BASIS_SETS``). Measured on the tree these tests were written against
(``27a29f8a9``): "at wB97X-D4/def2-TZVP" -> ``functional=PBE0``;
"at B3LYP in water" -> ``functional=PBE0``; "with CAM-B3LYP" ->
``functional=PBE0``; "at PBEH-3c" -> ``functional=PBE0``. Every one of those
spellings is in DELFIN's own list, so the draft contradicted DELFIN and the
chemist at once.

Red for the reason named, control case green on both trees: the expert CONTROL
the comparison is written against is legal DELFIN input on the base too, so the
difference is the builder's, not the fixture's.
"""

from __future__ import annotations

import pytest

from delfin.agent import workflow_builder as wb
from delfin.common.control_validator import (
    ORCA_BASIS_SETS,
    ORCA_FUNCTIONALS,
    _as_functional,
)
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


# ---------------------------------------------------------------------------
# Control case: passes before and after the change. It proves the spellings
# below are legal DELFIN input, so a draft that fails to reproduce them is the
# product's defect and not an unrepresentable request.
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("name", ["wB97X-D4", "B3LYP", "PBEH-3c", "CAM-B3LYP",
                                  "M062X", "B97-3c", "TPSSh"])
def test_the_spelling_the_request_names_is_legal_delfin_input(name):
    """Second half of the round trip: DELFIN accepts the spelling itself."""
    text = (
        "input_file=input.txt\n"
        "charge=0\n"
        "method=classic\n"
        f"functional={name}\n"
        "main_basisset=def2-TZVP\n"
        "solvent=water\n"
        "implicit_solvation_model=CPCM\n"
    )
    assert validate_control_text(text) == []
    # DELFIN reads the value back verbatim and canonicalises it in the
    # validator, so the comparison goes through that canonicalisation — else
    # the test would demand a normalisation the reader never promised.
    assert _as_functional(parse_control_text(text)["functional"]) == _as_functional(name)


@pytest.mark.parametrize("name", ["def2-TZVP", "def2-SVP", "ma-def2-TZVP",
                                  "def2-mTZVPP"])
def test_the_basis_the_request_names_is_legal_delfin_input(name):
    assert name in ORCA_BASIS_SETS
    text = (
        "input_file=input.txt\n"
        "charge=0\n"
        "method=classic\n"
        f"main_basisset={name}\n"
        "solvent=water\n"
        "implicit_solvation_model=CPCM\n"
    )
    assert validate_control_text(text) == []
    assert parse_control_text(text)["main_basisset"] == name


# ---------------------------------------------------------------------------
# The red half: the draft must carry the level of theory the request states.
# ---------------------------------------------------------------------------

# (request a chemist types, the functional they named, the basis they named)
LEVELLED = [
    # The functional alone, no slash: the arm's regex needed a trailing
    # "/", "," or ")" to match, so a bare name fell through to the default.
    ("Optimise creatinine at B3LYP in water and run frequencies", "B3LYP", None),
    ("Optimise at wB97X-D4 in water", "wB97X-D4", None),
    ("Optimise this in water with PBE0, then frequencies", "PBE0", None),
    ("Optimise with CAM-B3LYP in water", "CAM-B3LYP", None),
    ("Optimise at PBEH-3c in water, run frequencies", "PBEH-3c", None),
    ("Use M062X for this optimisation in water", "M062X", None),
    ("Optimise at B97-3c in water", "B97-3c", None),
    # Both named, the way a chemist writes a level of theory.
    ("Optimise this molecule at wB97X-D4/def2-TZVP in water", "wB97X-D4",
     "def2-TZVP"),
    ("Optimise at B3LYP/def2-TZVP with D4 in acetonitrile", "B3LYP",
     "def2-TZVP"),
    # A composite method plus the basis it defines itself: the basis is the
    # chemist's own wording and must survive, not be replaced by the default.
    ("Optimise creatinine at r2SCAN-3c/def2-mTZVPP in water", "r2SCAN-3c",
     "def2-mTZVPP"),
]


@pytest.mark.parametrize("request_text,functional,basis", LEVELLED)
def test_a_stated_level_of_theory_reaches_the_drafted_control(
        request_text, functional, basis):
    """Red before the fix: the draft kept DELFIN's default functional."""
    result = wb.build_workflow(request_text)

    assert "control_text" in result, (
        "the specialist's entry must return the CONTROL it would write; "
        f"it returned only {sorted(result)}")
    text = result["control_text"]
    assert validate_control_text(text) == [], text

    cfg = parse_control_text(text)
    assert cfg.get("functional") == _as_functional(functional), (
        f"the request named {functional!r}; the drafted CONTROL says "
        f"functional={cfg.get('functional')!r}\n{text}")
    if basis is not None:
        assert cfg.get("main_basisset") == basis, (
            f"the request named {basis!r}; the drafted CONTROL says "
            f"main_basisset={cfg.get('main_basisset')!r}\n{text}")


# ---------------------------------------------------------------------------
# The other direction: a request that names NO level of theory must keep
# DELFIN's documented default. A matcher that fires on ordinary English would
# pass the tests above and be wrong here.
# ---------------------------------------------------------------------------

NO_LEVEL = [
    "Optimise creatinine and run frequencies in water at 298 K",
    "Give me frequencies for this molecule",
    "Same calculation as before but in acetonitrile instead of water",
    # "PBE" is a real functional name and also appears inside these words;
    # a substring match would read them as a level of theory.
    "Optimise the molecule I sent you and run frequencies in water",
    "Which spin state is the ground state of this Fe(III) complex? "
    "Charge +1, in acetonitrile",
]


@pytest.mark.parametrize("request_text", NO_LEVEL)
def test_a_request_naming_no_level_of_theory_keeps_the_default(request_text):
    """Green before and after: the fix may not invent a level of theory."""
    cfg = parse_control_text(wb.build_workflow(request_text)["control_text"])
    assert cfg.get("functional") == _as_functional("PBE0"), (
        f"the request named no functional; the draft says "
        f"functional={cfg.get('functional')!r}")
    assert cfg.get("main_basisset") == "def2-SVP", (
        f"the request named no basis; the draft says "
        f"main_basisset={cfg.get('main_basisset')!r}")


def test_every_functional_delfin_knows_can_be_read_from_a_request():
    """A vocabulary test with a failing input, not a set membership claim.

    If the builder's matcher reads DELFIN's own list, every name in it is
    recoverable from a request that states it. A name that is not is a
    spelling the specialist cannot honour — the input that makes this fail.
    """
    unreadable = [
        name for name in ORCA_FUNCTIONALS
        if parse_control_text(
            wb.build_workflow(f"Optimise this at {name} in water")["control_text"]
        ).get("functional") != _as_functional(name)
    ]
    # "PBE" is a prefix of "PBE0"; matching longest-first is what makes the
    # whole list readable, so a shorter name that is a prefix of a longer one
    # is genuinely ambiguous in free text and is excluded by name, not by
    # silent tolerance.
    assert unreadable == [], (
        f"{len(unreadable)} of {len(ORCA_FUNCTIONALS)} DELFIN functionals cannot "
        f"be read out of a request that states them: {unreadable[:20]}")
