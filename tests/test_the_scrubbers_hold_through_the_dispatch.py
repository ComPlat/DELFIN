"""Secret scrubbing, recorded at the entry the model reaches.

Two behaviours, each observed on the message the client sends to the
model on the round AFTER a tool call -- the only place where a rename of
the helper cannot satisfy the assertion:

1. a shell command the model runs starts from an environment without
   secret-named variables (``*_API_KEY``, ``*_TOKEN``, ``*_PASSWORD``, the
   named provider keys), while an ordinary variable reaches it;
2. a credential a shell command prints comes back redacted.

Written before the scrubbers left ``api_client`` (agent-core
decomposition, step 1, docs/ARCHITECTURE_CORE.md section 3), so the move
is measured against the behaviour it had, not against the code it became.
"""

from __future__ import annotations

import json

from test_secrets_do_not_reach_the_model import (
    _messages_after_a_tool_call,
    _token,
)

#: Values a scrubbed variable must never show. Distinct per name, so a
#: failure says which rule let it through.
_SECRET_VARS = {
    "KIT_TOOLBOX_API_KEY": "kit-value-must-not-appear",
    "MY_SERVICE_TOKEN": "token-value-must-not-appear",
    "SOME_PASSWORD": "password-value-must-not-appear",
    "GH_TOKEN": "gh-value-must-not-appear",
}


def _tool_bodies(messages) -> str:
    return "\n".join(str(m.get("content") or "") for m in messages
                     if m.get("role") == "tool")


def test_a_shell_command_sees_no_secret_named_variable(tmp_path, monkeypatch):
    for name, value in _SECRET_VARS.items():
        monkeypatch.setenv(name, value)
    monkeypatch.setenv("DELFIN_SCRUB_PROBE_PLAIN", "plain-value-survives")

    messages = _messages_after_a_tool_call(
        tmp_path, "bash", {"command": "printenv"})

    body = _tool_bodies(messages)
    assert "plain-value-survives" in body, (
        "the command did not run or printed nothing, so the absence below "
        f"proves nothing: {body[:600]!r}")
    for name, value in _SECRET_VARS.items():
        assert value not in body, f"{name} reached the shell's environment"
        assert f"{name}=" not in body, f"{name} reached the shell's environment"


def test_a_credential_a_shell_command_prints_comes_back_redacted(tmp_path):
    secret = f"sk-proj-{_token(48, 'scrub-dispatch')}"
    (tmp_path / "key.txt").write_text(f"OPENAI_API_KEY={secret}\n",
                                      encoding="utf-8")

    messages = _messages_after_a_tool_call(
        tmp_path, "bash", {"command": "cat key.txt"})

    body = _tool_bodies(messages)
    assert "[redacted:" in body, (
        "nothing was redacted, so the absence below proves nothing: "
        f"{body[:600]!r}")
    assert secret not in json.dumps(messages, default=str), (
        "the credential reached the request the model is sent")
