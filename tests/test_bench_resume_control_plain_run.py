"""Control for the resume package: the PLAIN run path is unchanged.

This test passes on the base AND on the branch: it drives run_suite
with no resume keyword at all, which exists on both trees. Its job is
to show the resume change did not alter the default path.
"""
from delfin.agent import benchmark as bm
from delfin.agent import benchmark_runner as br


def _tasks(n=3):
    return [bm.Task(id=f"t{i}", task_class="misc", mode="solo",
                    prompt="say ok", expected_signals=(
                        bm.Signal(pattern="ok"),),
                    max_duration_s=10.0, max_cost_usd=0.05,
                    max_tool_calls=2)
            for i in range(n)]


class _FakeEngine:
    def __init__(self):
        self.cost_usd = 0.0


class _CountingEndpoint:
    def __init__(self):
        self.count = 0

    def __call__(self, engine, prompt, **kw):
        self.count += 1
        return {"text": "ACTION: ok", "tool_calls": [],
                "input_tokens": 10, "output_tokens": 5, "error": ""}


def _fake_factory(model, backend, provider, mode, task_class=""):
    return _FakeEngine()


def test_control_run_suite_without_resume_is_unchanged():
    """Control: the untouched path (no resume keyword) still runs every
    task and returns one result each. Passes on base and branch."""
    tasks = _tasks(3)
    endpoint = _CountingEndpoint()
    results = br.run_suite(tasks, model="m1", engine_factory=_fake_factory,
                           run_once=endpoint)
    assert endpoint.count == 3
    assert len(results) == 3
    assert all(r.success for r in results)
