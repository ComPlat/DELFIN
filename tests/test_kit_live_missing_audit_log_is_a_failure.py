"""test_kit_live must FAIL when no audit log proves the agent ran pytest.

F3: `scripts/test_kit_live.py` wrapped the "agent actually ran pytest" check in
`if audit_log.exists():` with no else branch, so a run that wrote no audit log
silently skipped the check and could report TEST PASSED.

The script's real entry point (`main`) is driven with a scripted model client
(no network, no live call) and the real audit-log writer as the fixture.
"""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "test_kit_live.py"


def _load_script():
    spec = importlib.util.spec_from_file_location("_kit_live_under_test", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class _FakeClient:
    """Scripted stand-in for OpenAIClient: writes the task files, yields events.

    The real tool-call events the script prints come from this stream; the
    files the script asserts on are created here (the model's supposed work).
    """

    write_pytest_record = False

    def __init__(self, *, api_key, model, base_url, permissions):
        self.permissions = permissions

    def stream_message(self, *, messages, system, max_tokens):
        from delfin.agent import audit_log as al
        from delfin.agent.api_client import StreamEvent

        ws = Path(self.permissions.workspace)
        (ws / "calc.py").write_text("def add(a, b):\n    return a + b\n")
        (ws / "test_calc.py").write_text(
            "from calc import add\n\ndef test_add():\n    assert add(2, 3) == 5\n")
        if self.write_pytest_record:
            al.append(
                al.make_record(tool="bash", decision="auto",
                               command="python -m pytest test_calc.py -q"),
                log_path=Path(al._default_log_path()),
            )
        yield StreamEvent(type="tool_use", tool_name="write_file",
                          tool_input="calc.py")
        yield StreamEvent(type="tool_use", tool_name="bash",
                          tool_input="python -m pytest test_calc.py -q")
        yield StreamEvent(type="message_delta", input_tokens=10,
                          output_tokens=5)


def _run_main(monkeypatch, *, write_pytest_record: bool):
    module = _load_script()
    from delfin.agent import audit_log as al

    monkeypatch.setattr(al, "_default_log_path", al._default_log_path)

    def _fake_client(**kwargs):
        client = _FakeClient(**kwargs)
        client.write_pytest_record = write_pytest_record
        return client

    monkeypatch.setattr(module, "OpenAIClient", _fake_client)
    monkeypatch.setenv("KIT_TOOLBOX_API_KEY", "test-key")
    return module.main()


def test_a_missing_audit_log_is_a_failure_not_a_skip(tmp_path, monkeypatch, capsys):
    rc = _run_main(monkeypatch, write_pytest_record=False)
    out = capsys.readouterr().out
    assert rc == 1, f"TEST PASSED without an audit log proving pytest ran:\n{out}"
    assert "audit log" in out, out


def test_a_recorded_pytest_call_passes_control(tmp_path, monkeypatch, capsys):
    rc = _run_main(monkeypatch, write_pytest_record=True)
    out = capsys.readouterr().out
    assert rc == 0, out
    assert "TEST PASSED" in out, out
    assert "1 pytest run(s) recorded" in out, out
