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


def _PRINT_NAMED(*names: str) -> str:
    """A command that prints the values of exactly the named variables.

    Not a bare ``printenv``: on a CI runner the full environment is long
    enough that the tool keeps the output out of the result, and the test
    then saw an empty body (2026-12-06, GitHub Actions)."""
    return "printenv " + " ".join(names) + "; true"


def _tool_bodies(messages) -> str:
    return "\n".join(str(m.get("content") or "") for m in messages
                     if m.get("role") == "tool")


def test_a_shell_command_sees_no_secret_named_variable(tmp_path, monkeypatch):
    for name, value in _SECRET_VARS.items():
        monkeypatch.setenv(name, value)
    monkeypatch.setenv("DELFIN_SCRUB_PROBE_PLAIN", "plain-value-survives")

    messages = _messages_after_a_tool_call(
        tmp_path, "bash", {"command": _PRINT_NAMED(
            "DELFIN_SCRUB_PROBE_PLAIN", *_SECRET_VARS)})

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


# ---------------------------------------------------------------------------
# After the move: the new module is where a patch bites
# ---------------------------------------------------------------------------
# A compatibility re-export keeps callers working but not patches: a
# function resolves the names it reads in its OWN module. So a replacement
# made on ``delfin.agent.scrub`` must reach the dispatch, which is what the
# two tests below drive. The control for the first is
# test_a_shell_command_sees_no_secret_named_variable above, where the same
# plain variable arrives.

def test_a_secret_name_patched_on_scrub_reaches_the_shell(tmp_path,
                                                          monkeypatch):
    from delfin.agent import scrub

    monkeypatch.setenv("DELFIN_SCRUB_PROBE_PLAIN", "plain-value-survives")
    monkeypatch.setenv("DELFIN_SCRUB_PROBE_OTHER", "other-value-survives")
    monkeypatch.setattr(scrub, "_SECRET_ENV_NAMES",
                        scrub._SECRET_ENV_NAMES | {"DELFIN_SCRUB_PROBE_PLAIN"})

    messages = _messages_after_a_tool_call(
        tmp_path, "bash", {"command": _PRINT_NAMED(
            "DELFIN_SCRUB_PROBE_PLAIN", "DELFIN_SCRUB_PROBE_OTHER")})

    body = _tool_bodies(messages)
    assert "other-value-survives" in body, (
        "the command did not run, so the absence below proves nothing: "
        f"{body[:600]!r}")
    assert "plain-value-survives" not in body, (
        "a name added to scrub._SECRET_ENV_NAMES did not reach the shell's "
        "environment: the dispatch reads another copy")


def test_a_redactor_patched_on_scrub_reaches_the_tool_result(tmp_path,
                                                             monkeypatch):
    from delfin.agent import scrub

    (tmp_path / "plain.txt").write_text("nothing secret here\n",
                                        encoding="utf-8")
    monkeypatch.setattr(scrub, "_redact_tool_result",
                        lambda text: "[scrub-patch-reached]" if text else text)

    messages = _messages_after_a_tool_call(
        tmp_path, "bash", {"command": "cat plain.txt"})

    body = _tool_bodies(messages)
    assert "[scrub-patch-reached]" in body, (
        "a redactor set on scrub._redact_tool_result did not reach the "
        f"result the model is sent: {body[:600]!r}")
    assert "nothing secret here" not in body


def test_scrub_imports_nothing_from_api_client():
    """The re-export runs at api_client's import time; an import of
    api_client from scrub, deferred or not, would make the leaf depend on
    the module it was cut out of (docs/ARCHITECTURE_CORE.md, rule 2)."""
    import ast
    from pathlib import Path

    from delfin.agent import scrub

    tree = ast.parse(Path(scrub.__file__).read_text(encoding="utf-8"))
    hits = []
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom):
            names = [node.module or ""] + [a.name for a in node.names]
        elif isinstance(node, ast.Import):
            names = [a.name for a in node.names]
        else:
            continue
        if any("api_client" in n for n in names):
            hits.append(node.lineno)
    assert not hits, f"scrub.py imports api_client at line(s) {hits}"


def test_the_old_names_are_the_moved_ones():
    """Callers that import from api_client get the scrub objects, not a
    second copy that could drift."""
    from delfin.agent import api_client, scrub

    assert api_client._redact_tool_result is scrub._redact_tool_result
    assert api_client._SECRET_ENV_NAMES is scrub._SECRET_ENV_NAMES
    assert api_client._SECRET_ENV_MARKERS is scrub._SECRET_ENV_MARKERS


def test_no_call_site_in_api_client_bypasses_the_scrub_module():
    """Every redaction call in api_client goes through ``scrub``, so a patch
    there reaches all of them. The dispatch test above reaches one call site;
    a bare ``_redact_tool_result(...)`` at any of the others would keep a
    patched redactor from applying there (review of step 1, 2026-12-06)."""
    import ast
    from pathlib import Path
    src = Path(__file__).resolve().parents[1] / "delfin" / "agent" / "api_client.py"
    bare = [n.lineno for n in ast.walk(ast.parse(src.read_text()))
            if isinstance(n, ast.Call) and isinstance(n.func, ast.Name)
            and n.func.id == "_redact_tool_result"]
    assert bare == [], f"bare _redact_tool_result calls at api_client.py lines {bare}"
