"""A swarm member runs at the reasoning effort its task names.

Before this, a task carried provider and model but no effort, so every member
ran at its model profile's default and a wave could not compare levels.

The level also has to reach a model whose server ignores ``reasoning_effort``.
Probed on deepseek-v4.1-flash-at-hzdr on 2026-12-24, one short coding prompt,
two runs per arm (reasoning tokens from the usage block):

    no parameter                              159, 78
    reasoning_effort "low"                    235, 103
    reasoning_effort "high"                   54, 199
    chat_template_kwargs {"thinking": false}  0, 0  (and 0, 0 with tool calls)

The parameter is ignored; the chat-template switch turns thinking off and the
model still answers with native tool calls. So for that model the lowest
level ("low") sends the switch, and every other level sends what it did before.
"""

import inspect

from delfin.agent import api_client
from delfin.agent.model_profiles import thinking_off_body
from delfin.agent.swarm import compose, wave

_DS = "deepseek-v4.1-flash-at-hzdr"


def _argv(task: dict) -> list[str]:
    return wave.member_argv("r1", {"id": "a", "brief": "x", **task},
                            cfg={"seconds": 60, "turns": 5}, python="py")


def test_the_task_effort_becomes_the_cli_flag():
    argv = _argv({"provider": "blablador", "model": _DS, "effort": "low"})
    i = argv.index("--effort")
    assert argv[i + 1] == "low"
    assert argv[argv.index("--model") + 1] == _DS
    assert argv[argv.index("--provider") + 1] == "blablador"


def test_a_task_without_effort_runs_as_before():
    assert "--effort" not in _argv({"provider": "blablador", "model": _DS})


def test_an_unknown_effort_is_not_passed_on():
    """The value lands in a member's argv: only a known level does."""
    for bad in ("--permission-mode", "turbo", "", None):
        assert "--effort" not in _argv({"model": _DS, "effort": bad})


def test_compose_carries_the_arm_effort_into_its_task():
    arms = [{"provider": "blablador", "model": _DS},
            {"provider": "blablador", "model": _DS, "effort": "low"}]
    tasks = compose.compose("x-r", [{"id": "p", "body": "b"}], arms=arms,
                            integrator={}, lander={}, reviewer={}, fixer={},
                            stages=("arms",))
    by_id = {t["id"]: t for t in tasks}
    assert "effort" not in by_id["p-a1"]
    assert by_id["p-a2"]["effort"] == "low"
    assert by_id["p-a1"]["brief"] == by_id["p-a2"]["brief"]


def test_low_turns_thinking_off_where_the_server_only_has_a_switch():
    off = {"chat_template_kwargs": {"thinking": False}}
    assert thinking_off_body(_DS, "low") == off
    assert thinking_off_body("blablador." + _DS, "low") == off
    for level in ("", "medium", "high", "xhigh", "max"):
        assert thinking_off_body(_DS, level) == {}


def test_other_models_are_sent_no_switch():
    for model in ("kit.deepseek-v4-flash", "kit.glm-5.3", "alias-qwen3.8-flash-next", ""):
        assert thinking_off_body(model, "low") == {}


def test_the_request_merges_the_switch_where_reasoning_effort_is_not_sent():
    src = inspect.getsource(api_client.OpenAIClient.stream_message)
    i = src.index("_eff = _reasoning_effort_param(")
    tail = src[i:i + 600]
    assert "thinking_off_body" in tail
    assert 'kwargs.setdefault("extra_body", {}).update(' in tail
