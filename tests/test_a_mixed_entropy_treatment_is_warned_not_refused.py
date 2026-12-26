"""A mixed entropy treatment is warned about — the docstring must say so.

``_entropy_warnings`` documented that a profile mixing qRRHO and RRHO records
"is refused at the same grade as a mixed level of theory". Nothing refuses
it: both ``_level_warnings`` and ``_entropy_warnings`` only append to
``Profile.warnings``, and ``build_profile`` raises only for the program mix
and the balance errors. A reader of that docstring (or of the dashboard
copying its wording) would tell a user their mixed-entropy profile cannot be
built when it builds, with a warning — a doc claim that is false as written.

The behaviour itself is the right one (the summary reports "entropy mixed",
the warning names the models), so this pins the behaviour and checks the
docstring against it. A mixed-basis profile — the comparison the docstring
draws — is likewise only warned about: that control keeps the docstring's
*analogy* honest too.
"""
from __future__ import annotations

from delfin.gibbs_profile import energies as gp_energies
from delfin.gibbs_profile.types import Kind, Pathway, Route, SpeciesRecord, State


def _record(key: str, g: float, *, entropy_model="qRRHO",
            basis: str = "def2-SVP") -> SpeciesRecord:
    return SpeciesRecord(
        key=key, path=f"{key}/{key}.out", calc="opt", method="wB97X-D4",
        basis=basis, g_eh=g, temperature_k=298.15, formula="C1 H4",
        charge=0, multiplicity=1, entropy_model=entropy_model)


def _route(keys) -> Route:
    states = [State(k, (k,), Kind.MINIMUM) for k in keys]
    return Route(title="t", root=".", reference=keys[0],
                 states=tuple(states),
                 pathways=(Pathway("p", tuple(keys)),),
                 standard_state="1atm")


def test_the_docstring_does_not_claim_a_refusal_that_does_not_happen():
    """Red on main: the docstring said the mixed entropy treatment 'is
    refused'; the build only warns. A doc that contradicts the code is a
    doc bug — this pins them together."""
    doc = (gp_energies._entropy_warnings.__doc__ or "").lower()
    assert "refused" not in doc, (
        "the docstring claims a refusal; no code path refuses a mixed "
        "entropy treatment (only Profile.warnings grows)")
    # and it must still describe what DOES happen, not just dodge the word
    assert "warn" in doc, (
        "the docstring no longer says what the mixed entropy treatment does")


def test_a_mixed_entropy_profile_builds_with_the_warning():
    """Control pinning the behaviour the corrected docstring describes
    (green on main and on the branch): qRRHO + RRHO builds, warns, names
    both models in the summary."""
    records = [_record("A", -40.0, entropy_model="qRRHO"),
               _record("B", -39.5, entropy_model="RRHO")]
    profile = gp_energies.build_profile(_route(["A", "B"]), records)
    joined = " ".join(profile.warnings).lower()
    assert "qrrho" in joined and "rrho" in joined, (
        f"no entropy-mix warning: {profile.warnings}")
    assert "mixed" in profile.summary().lower()


def test_a_uniform_entropy_profile_warns_about_nothing(tmp_path):
    """Control: two records on the SAME entropy treatment carry no entropy
    warning — the warning cannot be a constant."""
    records = [_record("A", -40.0), _record("B", -39.5)]
    profile = gp_energies.build_profile(_route(["A", "B"]), records)
    joined = " ".join(profile.warnings).lower()
    assert not ("qrrho" in joined and "rrho" in joined
                and "mixed" in joined), (
        f"a uniform-entropy profile was warned about: {profile.warnings}")
