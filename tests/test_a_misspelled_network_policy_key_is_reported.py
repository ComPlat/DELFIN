"""A managed policy's `network` block is validated like `clusters`.

The `network` block was the only managed section whose inner keys were
never validated: a non-object `network` and a misspelled key such as
`allowed_domains` were dropped in silence -- no `errors` entry, no
unknown-key complaint -- leaving the administrator's domain ceiling
inactive while the sibling `clusters` block reported exactly that kind of
key in the same file.

Pinned: a misspelled `network` key and a non-object `network` each produce
an error naming the section and the key; a valid ceiling still loads clean
and is enforced; the same typo under `clusters` is reported as a control.
"""
from __future__ import annotations

import json
import os

import pytest

from delfin.agent import managed_policy as MP


@pytest.fixture
def policy(tmp_path, monkeypatch):
    etc = tmp_path / "etc" / "delfin"
    etc.mkdir(parents=True)
    for d in (etc, etc.parent):
        d.chmod(0o755)
    path = etc / "managed_policy.json"
    monkeypatch.delenv(MP.ENV_VAR, raising=False)
    monkeypatch.setattr(MP, "_PATHS_OVERRIDE", (str(path),))
    monkeypatch.setattr(MP, "_ADMIN_UIDS_OVERRIDE", frozenset({0, os.getuid()}))
    monkeypatch.setattr(MP, "_ISOLATION_PROBE", lambda backend="": True)
    MP.clear_cache()

    def write(data):
        path.write_text(json.dumps(data))
        path.chmod(0o644)
        MP.clear_cache()

    yield write
    MP.clear_cache()


def test_a_misspelled_network_key_is_reported(policy):
    """`allowed_domains` (the easily mis-typed `allowed_domains_max`)
    must not vanish without an error naming it."""
    policy({"network": {"allowed_domains": ["pypi.org"]}})
    pol = MP.load()
    assert pol.sources, "the environment policy file was not read"
    assert any("network.allowed_domains" in e and "allowed_domains_max" in e
               for e in pol.errors), pol.errors


def test_a_non_object_network_is_reported(policy):
    policy({"network": ["pypi.org"]})
    pol = MP.load()
    assert any("'network' is not an object" in e for e in pol.errors), pol.errors


def test_the_error_reaches_the_summary_lines(policy):
    """The product path: the admin's error is shown by capabilities/banner."""
    policy({"network": {"allowed_domains": ["pypi.org"]}})
    lines = MP.summary_lines()
    assert any("managed ERROR" in line and "network.allowed_domains" in line
               for line in lines), lines


def test_a_valid_network_ceiling_still_loads_clean(policy):
    """Control: the ordinary case passes on both trees."""
    policy({"network": {"allowed_domains_max": ["pypi.org", "*.github.com"]}})
    pol = MP.load()
    assert not pol.errors, pol.errors
    assert MP.network_ceiling_active()
    assert MP.domain_within_max("pypi.org")
    assert not MP.domain_within_max("evil.example")


def test_a_misspelled_clusters_key_is_still_reported(policy):
    """Control: the sibling block already reported this class of key."""
    policy({"clusters": {"allowd": ["login01"]}})
    pol = MP.load()
    assert any("clusters.allowd is not a managed cluster key" in e
               for e in pol.errors), pol.errors
