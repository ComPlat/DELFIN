"""The policy readers take settings from the DECLARED layers.

The launcher's people mode sets ``DELFIN_SETTINGS_DEFAULTS`` to the
account's settings file so everyone on the account shares what the account
admin installed: the host kind, the agent job settings, the contact
e-mail. ``delfin/user_settings.py:load_declared_settings`` is the owner of
that merge (defaults layer with the personal file on top, never writes).
Three readers used to parse the personal file with ``json.loads``
directly, so those values were ignored in exactly the mode the layer was
written for: ``hpc_guard._read_user_settings`` (and through it
``job_settings``, ``compute_node_argv``, ``swarm/job``,
``agent_sessions.login_node_sessions``, ``dashboard_job.job_spec``),
``calc_policy._declared_host_kind``, and ``scholarly_sources.contact_email``.

Each test sets the account layer, leaves the personal file empty, and
drives the reader's real product entry point. The host-kind test is built
so no host guess can produce the expected answer (``sbatch``/``squeue``
patched away, expected ``login_node``) — the failure is about the layer,
not about the machine. Red on a tree that reads the personal file alone.
"""
from __future__ import annotations

import json
from types import SimpleNamespace

import pytest

from delfin import hpc_guard, user_settings
from delfin.agent import calc_policy, scholarly_sources as ss


@pytest.fixture()
def layers(monkeypatch, tmp_path):
    """A two-layer settings home: an account file and an empty personal one."""
    personal = tmp_path / "settings.json"
    personal.write_text("{}", encoding="utf-8")
    account = tmp_path / "account-settings.json"
    monkeypatch.setattr(user_settings, "get_settings_path",
                        lambda *a, **k: personal)
    monkeypatch.delenv("DELFIN_SETTINGS_DEFAULTS", raising=False)
    monkeypatch.delenv("DELFIN_CONTACT_EMAIL", raising=False)
    monkeypatch.delenv("DELFIN_HOST_KIND", raising=False)

    def set_account(payload):
        account.write_text(json.dumps(payload), encoding="utf-8")
        monkeypatch.setenv("DELFIN_SETTINGS_DEFAULTS", str(account))

    def set_personal(payload):
        personal.write_text(json.dumps(payload), encoding="utf-8")

    return SimpleNamespace(account=account, personal=personal,
                           set_account=set_account, set_personal=set_personal)


# --- calc_policy: hpc.host_kind from the account layer ----------------------

def test_the_host_kind_of_the_account_layer_reaches_the_host_guess(layers,
                                                                    monkeypatch):
    """Product entry point: ``calc_policy.host_kind`` with no allocation.

    The account names this machine a login node; with SLURM's client
    absent, a personal-file-only reader falls back to the guess
    ``workstation`` and the account's declaration is lost.
    """
    layers.set_account({"hpc": {"host_kind": "login_node"}})
    monkeypatch.setattr(calc_policy.shutil, "which", lambda name: None)
    assert calc_policy.host_kind({}) == "login_node"


def test_declared_host_kind_reads_the_layered_file(layers):
    """The brief's direct check: empty personal file, account names
    ``workstation`` -> the declared kind is ``workstation``, not ``""``."""
    layers.set_account({"hpc": {"host_kind": "workstation"}})
    assert calc_policy._declared_host_kind({}) == "workstation"


def test_the_personal_host_kind_still_wins_over_the_account(layers):
    """Control (green on main too): the personal layer keeps precedence."""
    layers.set_account({"hpc": {"host_kind": "login_node"}})
    layers.set_personal({"hpc": {"host_kind": "workstation"}})
    assert calc_policy._declared_host_kind({}) == "workstation"


def test_an_env_host_kind_beats_both_layers(layers):
    """Control: ``DELFIN_HOST_KIND`` still outranks the files."""
    layers.set_account({"hpc": {"host_kind": "login_node"}})
    assert calc_policy._declared_host_kind(
        {"DELFIN_HOST_KIND": "workstation"}) == "workstation"


# --- hpc_guard: hpc.agent_* from the account layer --------------------------

def test_the_compute_node_job_takes_the_account_layer(layers):
    """Product entry point: ``compute_node_argv`` builds the srun command.

    The account sets the partition and time every session should use; a
    personal-file-only reader hands the srun command the built-in
    defaults instead.
    """
    layers.set_account({"hpc": {"agent_partition": "gpu_q",
                                "agent_time": "03:30:00"}})
    cmd = hpc_guard.compute_node_argv(["delfin-agent", "chat"])
    assert "--partition=gpu_q" in cmd
    assert "--time=03:30:00" in cmd


def test_read_user_settings_merges_the_layers(layers):
    layers.set_account({"hpc": {"login_node_sessions": 3},
                        "literature": {"contact_email": "acct@lab.example"}})
    layers.set_personal({"hpc": {"agent_time": "01:00:00"}})
    settings = hpc_guard._read_user_settings()
    assert settings.get("hpc", {}).get("login_node_sessions") == 3
    assert settings.get("hpc", {}).get("agent_time") == "01:00:00"
    assert settings.get("literature", {}).get("contact_email") == \
        "acct@lab.example"


def test_job_settings_personal_value_wins(layers):
    """Control: where both layers name a key, the personal one is used."""
    layers.set_account({"hpc": {"agent_partition": "gpu_q"}})
    layers.set_personal({"hpc": {"agent_partition": "own_q"}})
    assert hpc_guard.job_settings()["partition"] == "own_q"


def test_a_broken_account_layer_is_an_empty_layer(layers):
    """A damaged account file must not break the read: the owner treats
    it as an empty layer, so the DEFAULT_JOB fallback still answers."""
    layers.set_account({})                      # points the env at it...
    layers.account.write_text("{ not json", encoding="utf-8")  # ...breaks it
    assert hpc_guard.job_settings() == hpc_guard.DEFAULT_JOB


def test_a_json_array_personal_file_gives_the_defaults(layers):
    """A personal file that parses but is no object (a JSON list) is not
    settings: the reader answers {} and the callers keep their defaults.
    A `return data`-style shortcut in the guard would hand out the list
    and this test catches it."""
    layers.set_account({})
    layers.personal.write_text("[1, 2]", encoding="utf-8")
    assert hpc_guard._read_user_settings() == {}
    assert hpc_guard.job_settings() == hpc_guard.DEFAULT_JOB
    assert calc_policy._declared_host_kind({}) == ""
    assert ss.contact_email() == ""


def test_the_dashboard_job_spec_takes_the_account_layer(layers):
    """Product entry point: ``dashboard_job.job_spec`` (voila's sbatch spec)."""
    from delfin import dashboard_job
    layers.set_account({"hpc": {"agent_partition": "gpu_q",
                                "dashboard_time": "06:00:00"}})
    spec = dashboard_job.job_spec()
    assert spec["partition"] == "gpu_q"
    assert spec["time"] == "06:00:00"


def test_the_session_limit_of_the_account_layer_is_honoured(layers):
    """Product entry point: ``agent_sessions.login_node_sessions()``."""
    from delfin.dashboard import agent_sessions
    layers.set_account({"hpc": {"login_node_sessions": 2}})
    assert agent_sessions.login_node_sessions() == 2


def test_the_swarm_login_node_opt_in_reads_the_account_layer(layers,
                                                             monkeypatch):
    """Product entry point: ``swarm.job.login_node_opt_in()``."""
    from delfin.agent.swarm import job as swjob
    layers.set_account({"hpc": {"swarm_on_login_node": True}})
    monkeypatch.delenv("DELFIN_SWARM_ON_LOGIN_NODE", raising=False)
    assert swjob.login_node_opt_in(env={})


# --- scholarly_sources: literature.contact_email from the account layer -----

def test_the_contact_email_of_the_account_layer_reaches_the_sources(layers):
    """Product entry point: ``contact_email``, read by ``web_tools`` and
    the Literature tab (Unpaywall ``email=``)."""
    layers.set_account({"literature": {"contact_email": "acct@lab.example"}})
    assert ss.contact_email() == "acct@lab.example"


def test_the_personal_contact_email_wins_and_env_wins_over_all(layers,
                                                               monkeypatch):
    """Control: precedence personal > account, env > files, both kept."""
    layers.set_account({"literature": {"contact_email": "acct@lab.example"}})
    layers.set_personal({"literature": {"contact_email": "me@lab.example"}})
    assert ss.contact_email() == "me@lab.example"
    layers.set_personal({})
    monkeypatch.setenv("DELFIN_CONTACT_EMAIL", "env@lab.example")
    assert ss.contact_email() == "env@lab.example"


def test_a_malformed_personal_file_still_falls_back_to_empty(layers):
    """VERIFIER note: ``load_declared_settings`` raises on a malformed
    PERSONAL file, so the callers' try/except keeps its meaning: the
    reader answers empty, it does not raise."""
    layers.set_account({"hpc": {"host_kind": "workstation"},
                        "literature": {"contact_email": "acct@lab.example"}})
    layers.personal.write_text("{ truncated", encoding="utf-8")
    assert calc_policy._declared_host_kind({}) == ""
    assert ss.contact_email() == ""
    assert hpc_guard._read_user_settings() == {}


# --- the owner's contract, which makes the callers' guards redundant -------

def test_the_owner_never_returns_a_non_dict(layers, monkeypatch):
    """`load_declared_settings` answers a dict or raises, for every file
    state (missing / object / array / scalar / broken, on both layers).
    That is why the callers take its answer without an ``isinstance``
    guard of their own -- and if the owner's contract ever changed to
    hand out a list, THIS test is the one that fails."""
    for personal in (None, "{}", "[1, 2]", "5", "{ broken"):
        for account in (None, "{}", "[1]", "{ broken"):
            if personal is None:
                layers.personal.unlink(missing_ok=True)
            else:
                layers.personal.write_text(personal, encoding="utf-8")
            if account is None:
                monkeypatch.delenv("DELFIN_SETTINGS_DEFAULTS", raising=False)
            else:
                layers.account.write_text(account, encoding="utf-8")
                monkeypatch.setenv("DELFIN_SETTINGS_DEFAULTS",
                                   str(layers.account))
            try:
                got = user_settings.load_declared_settings()
            except Exception:
                continue                     # raising is the other allowed answer
            assert isinstance(got, dict), (
                "owner returned %r for personal=%r account=%r"
                % (type(got).__name__, personal, account))
