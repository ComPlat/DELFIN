"""A stream-retry count that is no count keeps the default."""

from __future__ import annotations

import subprocess
import sys

import pytest
from conftest import child_env

from delfin.agent import api_client


@pytest.mark.parametrize("raw", ["abc", "-1", "2.5"])
def test_the_agent_still_imports_with_a_bad_value(raw, tmp_path):
    env = dict(child_env(tmp_path), DELFIN_STREAM_RETRY_MAX=raw)
    out = subprocess.run(
        [sys.executable, "-c",
         "import delfin.agent.api_client as a; print(a._STREAM_RETRY_MAX)"],
        env=env, capture_output=True, text=True, timeout=300)
    assert out.returncode == 0, out.stderr[-2000:]
    assert out.stdout.strip().splitlines()[-1] == "7"


def test_a_bad_value_is_warned_about(monkeypatch, caplog):
    monkeypatch.setenv("DELFIN_STREAM_RETRY_MAX", "abc")
    with caplog.at_level("WARNING"):
        assert api_client._env_count("DELFIN_STREAM_RETRY_MAX", 7) == 7
    assert "DELFIN_STREAM_RETRY_MAX" in caplog.text


def test_a_good_value_is_used(monkeypatch):
    monkeypatch.setenv("DELFIN_STREAM_RETRY_MAX", "3")
    assert api_client._env_count("DELFIN_STREAM_RETRY_MAX", 7) == 3
    monkeypatch.setenv("DELFIN_STREAM_RETRY_MAX", "")
    assert api_client._env_count("DELFIN_STREAM_RETRY_MAX", 7) == 7
