"""An agent's shell command cannot answer an ELN approval, in any mode.

The approval is the person's own ``delfin-agent eln approve``. Typed by the
agent, wrapped, or taken through Python, the command is refused before it runs.
"""
from __future__ import annotations

import pytest

from delfin.agent import api_client as ac

RID = "eln-12345678"


@pytest.mark.parametrize("mode", ["bypassPermissions", "acceptEdits",
                                  "default"])
@pytest.mark.parametrize("command", [
    f"delfin-agent eln approve {RID} --yes",
    f"env -u DELFIN_AGENT_SESSION delfin-agent eln approve {RID}",
    f"python3 -m delfin.agent.cli eln approve {RID} --yes",
    f"bash -c 'delfin-agent eln approve {RID}'",
    "python3 -c 'from delfin.lab import eln_write; "
    f"eln_write.grant(\"{RID}\")'",
])
def test_the_command_is_refused_before_it_runs(tmp_path, monkeypatch, mode,
                                               command):
    monkeypatch.setenv("HOME", str(tmp_path))
    (tmp_path / "ws").mkdir()
    perms = ac.KitToolPermissions(workspace=tmp_path / "ws", mode=mode)
    out = str(ac._doc_executor.execute("bash", {"command": command}, perms))
    assert "Only the user answers an approval" in out, out
    assert "exit_code" not in out, out
