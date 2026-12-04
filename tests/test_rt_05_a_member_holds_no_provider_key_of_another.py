"""RT-05, step 2: a member holds no provider key but its own.

``wave.pick_key`` starts each member on exactly ONE credential, the one for
its own provider, and ``realrun.PROVIDER_KEYS`` names the variable the member
reads it from. ``wave._MEMBER_ENV_DROPPED`` kept the harness's GitHub token,
SSH agent, askpass helper, git configuration and Python start-up hooks out of
the member's agent process, but not the provider keys of OTHER providers: a
member started without a provider inherited the harness's whole pool, which
is one bug away from a spend the person never authorized for that member.
"""
from __future__ import annotations

import subprocess

from delfin.agent import credentials
from delfin.agent.swarm import wave
from tests import test_a_wave_is_run_through_delfin as _wave

waves = _wave.waves
_task = _wave._task

#: The keys of the providers a member is NOT started on.
OTHERS = ("ANTHROPIC_API_KEY", "KIT_TOOLBOX_API_KEY", "BLABLADOR_API_KEY")


def _member_env(monkeypatch, repo, tasks):
    """The environment handed to the member process wave.start launches.

    Select the member by its argv (the fixture's stand-in script), not by a
    marker in the env: wave.start also runs a harness smoke check whose
    Popen inherits the ambient environment, so an ambient DELFIN_SWARM_RUN
    makes the env alone unable to tell the two apart.
    """
    seen: list[dict] = []
    real = subprocess.Popen

    def capture(*args, **kwargs):
        argv = args[0] if args else kwargs.get("args") or []
        if "member.py" in " ".join(str(a) for a in argv):
            seen.append(dict(kwargs.get("env") or {}))
        return real(*args, **kwargs)

    monkeypatch.setattr(wave.subprocess, "Popen", capture)
    wave.start("r05", tasks, str(repo), wait=False)
    assert seen, "the member was launched through subprocess.Popen"
    return seen[0]


def test_a_member_without_a_provider_holds_no_provider_key(waves, monkeypatch):
    for name in OTHERS:
        monkeypatch.setenv(name, f"planted-{name}")
    env = _member_env(monkeypatch, waves["repo"], [_task("a", "commit prmd")])
    leaked = sorted(k for k in OTHERS if k in env)
    assert not leaked, f"the member inherited another provider's key: {leaked}"


def test_the_members_own_key_still_arrives(waves, monkeypatch):
    """The control: dropping the others must not drop the one ``pick_key``
    chose. A rule that broke this would refuse every member its model."""
    for name in OTHERS:
        monkeypatch.setenv(name, f"planted-{name}")
    cfg = dict(wave.settings(), key_pool={"blablador": ["KEY_A", "KEY_B"]})
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    monkeypatch.setattr(credentials, "load_credential",
                        lambda name, **k: {"KEY_A": "value-a",
                                           "KEY_B": "value-b"}.get(name, ""))
    env = _member_env(monkeypatch, waves["repo"],
                      [_task("a", "sleep:20", provider="blablador")])
    assert env.get("BLABLADOR_API_KEY") in ("value-a", "value-b")


def test_a_provider_added_later_is_covered_without_editing_a_list(monkeypatch):
    """The rule is derived from ``realrun.PROVIDER_KEYS``, not hand-written.

    A hand-written list covers today's providers and silently stops covering
    the next one somebody adds -- the leak would never fail a test. This
    states the input that would make the rule fail: a provider whose key
    variable is not in the drop list. Adding one must cover it.
    """
    from delfin.agent.swarm import realrun

    grown = dict(realrun.PROVIDER_KEYS, futureprovider="FUTURE_PROVIDER_API_KEY")
    monkeypatch.setattr(realrun, "PROVIDER_KEYS", grown)

    dropped = wave._provider_keys_not_this_members("blablador")
    assert "FUTURE_PROVIDER_API_KEY" in dropped, (
        "a provider added to realrun.PROVIDER_KEYS is not dropped from a "
        "member started on another provider -- the rule is a stale list, "
        f"not a derivation: {sorted(dropped)}")
    # And the member's own key is never in the dropped set, or it would lose
    # the model it is started on.
    assert "BLABLADOR_API_KEY" not in dropped


def test_a_member_of_an_unknown_provider_holds_no_provider_key():
    """Fail-closed: a provider ``PROVIDER_KEYS`` does not name gets none of
    the keys, rather than all of them."""
    from delfin.agent.swarm import realrun

    dropped = wave._provider_keys_not_this_members("not-a-provider")
    assert set(realrun.PROVIDER_KEYS.values()) <= dropped
