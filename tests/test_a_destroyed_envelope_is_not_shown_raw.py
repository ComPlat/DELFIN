"""A destroyed envelope is not shown as if it were the answer.

Measured on the control run at HEAD bb4e513b1 (scratch/baseline.md): a
bash call refused by the cage returns a one-line JSON envelope whose
 packaging is destroyed before the renderer sees it -- the engine's
head slice cuts the carrying field's literal, so ``_envelope_carrying``
declines (no longer valid JSON) and ``_cut_envelope_carrying`` can
decline too (the regex sees two carrying keys once stderr joins). The
line that reaches the screen is the raw destroyed packaging:

    {"exit_code": 126, "elapsed_s": 0.153, "stdout"…": "seq 1 400", ...}

The reader sees a truncated JSON fragment instead of what the call
said -- exactly the failure ``_envelope_carrying`` was written to
prevent, one layer further down. The fix: when the output LOOKS like a
one-line JSON object but neither unwrap accepted it, say so and show
the head, not the destroyed middle. The control case (a healthy
envelope still unwraps to its carrying field) passes on the base and
after.
"""

import json

from delfin.agent.repl_render import tool_result_line


def _plain(text: str) -> list[str]:
    import re
    return [re.sub(r"\x1b\[[0-9;]*m", "", ln)
            for ln in (text or "").splitlines() if ln.strip()]


def _screen(output: str, meta: dict | None = None, width: int = 80) -> list[str]:
    return _plain(tool_result_line(
        "kit-coding:bash", output, meta=meta if meta is not None
        else {"ok": True, "chars": len(output)}, width=width))


#: A refusal envelope whose packaging was destroyed by the head slice:
#: the carrying field's literal is cut mid-escape, so the text is no
#: longer valid JSON and no unwrap can recover stdout.
REFUSED_ENVELOPE = '{"exit_code": 126, "elapsed_s": 0.153, "stdout"…": "seq 1 400", "description": "", "cwd": "."}'


def test_a_destroyed_envelope_does_not_reach_the_screen_raw():
    """RED on the base for the named reason: the destroyed packaging is
    printed as-is, and the reader cannot tell the answer is not in it."""
    lines = _screen(REFUSED_ENVELOPE)
    joined = "\n".join(lines)
    assert '"exit_code"' not in joined, joined


def test_a_destroyed_envelope_says_what_happened():
    """The honest replacement: the line names the shape and does not
    pretend the payload is readable."""
    lines = _screen(REFUSED_ENVELOPE)
    joined = "\n".join(lines)
    assert "not shown" in joined or "cut" in joined or "packaging" in joined, joined


def test_a_healthy_envelope_still_unwraps():
    """CONTROL -- green on the base and after: a valid one-line envelope
    with one carrying field still shows the carrying field, never the
    packaging."""
    envelope = json.dumps({"exit_code": 0, "elapsed_s": 0.095,
                           "stdout": "136\n", "cwd": "."})
    lines = _screen(envelope)
    joined = "\n".join(lines)
    assert "136" in joined, joined
    assert '"exit_code"' not in joined, joined
