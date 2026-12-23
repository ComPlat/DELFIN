"""TWO account readers, one settings key: land.py refuses, commit_policy defaults.

``delfin/agent/swarm/land.py::coauthor_email`` and
``delfin/agent/commit_policy.py::coauthor_email`` look like a duplicate
(same name, same settings key ``agent.commit_coauthor_email``), but they
answer two different questions:

* land.py's reader answers the LAND CHECK: ``""`` when no account is
  configured, so ``signers_refusal`` refuses with ``no agent account is
  configured`` -- a person must set ``agent.commit_coauthor_email`` before
  the land stage passes. Fail-closed on purpose.
* commit_policy's reader answers the COMMIT PATH: it falls back to the
  packaged default in ``delfin.user_settings.DEFAULT_SETTINGS``, so the
  trailer line stays resolvable for the gate and the commits it checks.

This is the prior-art answer the land duty asks for (scratch/PR.md,
``## Prior art``): the two are NOT consolidated because merging one onto
the other's contract changes what the other caller refuses -- a changed
default is a changed meaning for every caller.

RED on ``origin/main`` for the reason it names: ``delfin/agent/commit_policy``
does not exist there, so the module import fails at collection. Green on the
bundle. The control case (both readers answer the same configured account)
passes wherever both readers exist.
"""
import delfin.agent.swarm.land as land
from delfin.agent import commit_policy
from delfin.user_settings import DEFAULT_SETTINGS


def test_land_reader_fails_closed_when_no_account_is_configured(monkeypatch):
    """land.py's reader answers ``""`` with nothing configured: the land
    check refuses rather than credit an account nobody set."""
    monkeypatch.setattr("delfin.user_settings.load_settings", lambda: {"agent": {}})
    assert land.coauthor_email() == "", (
        "land reader must answer '' when no account is configured"
    )


def test_module_reader_falls_back_to_the_packaged_default(monkeypatch):
    """commit_policy's reader answers the packaged default when the user
    store carries nothing -- the trailer stays resolvable for the gate."""
    monkeypatch.setattr("delfin.user_settings.load_settings", lambda: {"agent": {}})
    expected = str(
        (DEFAULT_SETTINGS.get("agent") or {}).get("commit_coauthor_email", "") or ""
    ).strip()
    got = commit_policy.coauthor_email()
    assert got == expected, f"module reader must fall back to the packaged default: {got!r} != {expected!r}"
    assert expected, "the packaged default must itself carry an address"


def test_both_readers_answer_the_same_configured_account(monkeypatch):
    """CONTROL: when the settings carry the key, both readers answer the
    same address -- the gate and the commits it checks cannot disagree
    about which account is meant. The failing input is a reader that reads
    a different key: then the two answers diverge and this fails."""
    monkeypatch.setattr(
        "delfin.user_settings.load_settings",
        lambda: {"agent": {"commit_coauthor_email": "listed@example.invalid"}},
    )
    assert land.coauthor_email() == "listed@example.invalid"
    assert commit_policy.coauthor_email() == "listed@example.invalid"
