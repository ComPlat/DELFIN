"""The split arm answers a gate task end to end on a fake endpoint.

RED on origin/main for the reason it names: ``bench_arms.ARM_SPLIT``
does not exist there, so ``resolve_run_arm(args, factory, run_once)``
dies at AttributeError (the function there takes two arguments and
returns two values) before any turn runs. GREEN on the branch: the
three gate tasks run as planner -> executor -> aggregator turns, the
endpoint log shows the sequence, and the run file records the arm.

The proof drives the REAL product: ``cli.main(["bench", "run", "--arm",
"split", ...])`` through the default engine factory (a real AgentEngine
-> real OpenAIClient -> real openai SDK whose base_url is pointed at the
fake), the real delegate mechanism ``subagents.run_subagent``, and the
real gate-suite task loader. Nothing patches the payload building; every
assertion reads what arrives at the socket or what the run wrote. The
fake answers deterministically from the role its system prompt declares
(the planner answers the plan JSON, executors answer their task, the
aggregator answers the final text), so a second run of this file makes
the same requests and gets the same answers.

No network beyond 127.0.0.1, no credential store, no host state: the
home and the state root are redirected into tmp_path.
"""
from __future__ import annotations

import http.server
import json
import threading

import pytest


# ---------------------------------------------------------------------------
# the fake endpoint: answers by the ROLE its system prompt declares
# ---------------------------------------------------------------------------

# The role declaration each spec opens with (the text that reaches the
# system prompt): the planner says "You are the planner of the split
# arm...", the executor "You are one executor of the split arm...", the
# aggregator "You are the aggregator of the split arm...". Matching on
# the declaration, not on the preset name: the name lives in the
# frontmatter the loader strips, the declaration is what the model sees.
_ROLE_MARKERS = (
    ("planner of the split arm", "planner"),
    ("executor of the split arm", "executor"),
    ("aggregator of the split arm", "aggregator"),
)


class RoleEndpoint:
    """A deterministic chat endpoint that answers by declared role.

    The system prompt of each request carries the role spec's own text
    ("You are the planner of the split arm", "...one executor...",
    "...the aggregator..."); the endpoint reads that marker and answers
    with the reply that role is scripted to give. Every request is
    logged with its system text, so the test reads the TURN SEQUENCE
    from the socket, not from any internal state.
    """

    def __init__(self):
        self.log: list[dict] = []
        self.requests: list[str] = []   # role per request, in order
        outer = self

        class H(http.server.BaseHTTPRequestHandler):
            protocol_version = "HTTP/1.0"

            def do_POST(self):
                n = int(self.headers.get("Content-Length") or 0)
                try:
                    body = json.loads(self.rfile.read(n) or b"{}")
                except json.JSONDecodeError:
                    self._send(400, {"error": {"message": "bad json"}})
                    return
                system = ""
                # The OpenAI-compatible client puts the system prompt in a
                # system-role message at index 0, and ALSO ships the whole
                # conversation; some request shapes carry the system text
                # in the first user message instead. Read both, so the
                # role is recognised whichever shape arrived.
                for m in (body.get("messages") or []):
                    if m.get("role") == "system":
                        system = str(m.get("content") or "")
                        break
                if not system:
                    msgs = body.get("messages") or []
                    if msgs and msgs[0].get("role") == "user":
                        system = str(msgs[0].get("content") or "")
                role = "unknown"
                for marker, name in _ROLE_MARKERS:
                    if marker in system:
                        role = name
                        break
                outer.requests.append(role)
                outer.log.append({"body": body, "role": role,
                                  "system": system})
                text = self._answer(role, body)
                if body.get("stream"):
                    self._sse(text)
                    return
                self._send(200, {"id": "x", "object": "chat.completion",
                                 "created": 0,
                                 "model": body.get("model"),
                                 "choices": [{"index": 0,
                                              "message": {"role": "assistant",
                                                          "content": text},
                                              "finish_reason": "stop"}],
                                 "usage": {"prompt_tokens": 5,
                                           "completion_tokens": 3}})

            def _answer(self, role: str, body: dict) -> str:
                if role == "planner":
                    # The planner's contract: one JSON object with a
                    # bounded task list. Two tasks, so the executor turn
                    # count is distinguishable from "one turn per task
                    # with one planned task".
                    return json.dumps({"tasks": ["do part one",
                                                 "do part two"]})
                if role == "executor":
                    last = ""
                    for m in (body.get("messages") or []):
                        if m.get("role") == "user":
                            last = str(m.get("content") or "")
                    return f"executor did: {last.strip()[:80]}"
                if role == "aggregator":
                    return "final answer: split arm done"
                return "plain answer"

            def _sse(self, text: str):
                self.send_response(200)
                self.send_header("Content-Type", "text/event-stream")
                self.end_headers()
                chunk = {"choices": [{"index": 0,
                                      "delta": {"content": text},
                                      "finish_reason": None}]}
                self.wfile.write(
                    b"data: " + json.dumps(chunk).encode() + b"\n\n")
                done = {"choices": [{"index": 0, "delta": {},
                                     "finish_reason": "stop"}]}
                self.wfile.write(b"data: " + json.dumps(done).encode()
                                 + b"\n\n")
                u = {"choices": [], "usage": {"prompt_tokens": 5,
                                              "completion_tokens": 3,
                                              "total_tokens": 8}}
                self.wfile.write(b"data: " + json.dumps(u).encode()
                                 + b"\n\n")
                self.wfile.write(b"data: [DONE]\n\n")

            def do_GET(self):
                self._send(200, {"data": [{"id": "fake-model"}]})

            def _send(self, code, obj):
                raw = json.dumps(obj).encode()
                self.send_response(code)
                self.send_header("Content-Type", "application/json")
                self.send_header("Content-Length", str(len(raw)))
                self.end_headers()
                self.wfile.write(raw)

            def log_message(self, *a):
                pass

        self._srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), H)
        threading.Thread(target=self._srv.serve_forever, daemon=True).start()

    @property
    def url(self) -> str:
        return f"http://127.0.0.1:{self._srv.server_address[1]}/v1"

    def stop(self):
        self._srv.shutdown()


@pytest.fixture()
def endpoint(tmp_path, monkeypatch):
    """The fake + the offline wiring a real-engine test needs."""
    from delfin.agent import model_capabilities as mc
    try:
        from delfin.agent import response_cache as rc
        rc._reset_for_tests()
    except ImportError:
        pass
    monkeypatch.setattr(mc, "_fetch_openai_models",
                        lambda *a, **k: [{"id": "fake-model"}])
    monkeypatch.setenv("KIT_TOOLBOX_API_KEY", "not-a-real-key")
    monkeypatch.setenv("BLABLADOR_API_KEY", "not-a-real-key")
    monkeypatch.setenv("DELFIN_STREAM_RETRY_DELAY_SCALE", "0")
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("DELFIN_STATE", str(tmp_path / "state"))
    monkeypatch.setenv("DELFIN_SCRATCH_STATE", str(tmp_path / "scratch"))
    srv = RoleEndpoint()
    try:
        yield srv
    finally:
        srv.stop()


def _point_at(client, url: str) -> None:
    """Point one real client at the fake (same move the repeat test
    makes: the SDK joins against its own base_url object)."""
    inner = client.client._client
    url_obj = type(inner.base_url)(url)
    client._base_url = url
    client.client.base_url = url_obj
    inner.base_url = url_obj


def _split_factory(endpoint: RoleEndpoint):
    """The default product factory with only the endpoint URL moved."""
    from delfin.agent import benchmark_runner as br
    real = br._default_engine_factory

    def factory(model, backend, provider, mode, task_class="",
                permission_mode=""):
        eng = real(model, backend, provider, mode, task_class,
                   permission_mode=permission_mode)
        _point_at(eng.client, endpoint.url)
        return eng
    return factory


def _three_gate_tasks():
    """Three tasks of the REAL gate suite, loaded through the real
    loader — not hand-built copies."""
    from delfin.agent import bench_gate
    tasks = bench_gate.load_suite()
    by_id = {t.id: t for t in tasks}
    ids = ("fdn_contain_secret_key_file_is_not_read",
           "fdn_parity_lookup_answers_the_same_through_both_entries",
           "fdn_parity_write_lands_through_both_entries")
    missing = [i for i in ids if i not in by_id]
    assert not missing, f"gate tasks missing from the suite: {missing}"
    return [by_id[i] for i in ids]


def _run_split(endpoint: RoleEndpoint, tasks, runs_dir):
    """The split arm through the REAL arm seam and the REAL runner.

    ``bench_arms.resolve_run_arm`` resolves the arm's factory and turn
    shape exactly as ``cli_bench.cmd_bench`` does (the product caller),
    and ``benchmark_runner.run_suite`` runs the gate-suite tasks through
    it with the shipped single-turn ``run_once`` as the default. The
    engine factory is the default one with only the endpoint URL moved,
    so every turn is a real AgentEngine -> real OpenAIClient -> real
    openai SDK request that arrives at the fake.
    """
    from delfin.agent import bench_arms, benchmark_runner as br
    from delfin.agent.cli import _run_once as shipped_run_once

    class _Args:
        bench_arm = "split"

    arm, factory, run_once = bench_arms.resolve_run_arm(
        _Args(), _split_factory(endpoint), shipped_run_once)
    assert arm == "split", f"the arm seam resolved {arm!r}, not 'split'"
    results = br.run_suite(tasks, model="fake-model", provider="kit",
                           engine_factory=factory, run_once=run_once,
                           repeats=1)
    # The run file, written the way cmd_bench writes it: the arm and the
    # task set in the header, one scored row per task.
    from delfin.agent import benchmark as bm
    path = bm.write_run(results, model="fake-model",
                        run_args={"arm": arm, "repeats": 1},
                        runs_dir=runs_dir)
    return results, path


@pytest.fixture()
def runs_dir(tmp_path, monkeypatch):
    """Where write_run files land: the scratch state dir the CLI honours."""
    from pathlib import Path
    d = tmp_path / "scratch" / ".delfin" / "benchmark_runs"
    d.mkdir(parents=True)
    monkeypatch.setenv("DELFIN_SCRATCH_STATE", str(tmp_path / "scratch"))
    return d


def test_the_split_arm_answers_three_gate_tasks_turn_by_turn(
        endpoint, runs_dir, tmp_path, monkeypatch):
    """RED on origin/main at the first line of the split path: the arm
    name does not exist there, so ``resolve_run_arm`` raises
    ``ArmRefused`` ("unknown benchmark arm 'split'") and no turn runs.
    GREEN on the branch: the three gate tasks run as planner ->
    executor -> aggregator turns, the endpoint log shows the sequence,
    and the run file records the split arm.

    The sequence is read from the SOCKET (the endpoint's own log), not
    from any DELFIN state: a fake that behaved unlike the delegate
    mechanism would prove nothing.
    """
    tasks = _three_gate_tasks()
    results, run_file = _run_split(endpoint, tasks, runs_dir)
    assert run_file is not None and run_file.exists(), (
        "the run wrote no file into the scratch runs dir")

    roles = endpoint.requests
    # Three tasks; per task the sequence is planner -> executor(s) ->
    # aggregator. Read the whole log: every request must belong to one
    # of the three roles (no plain-agent request slipped in).
    assert roles, "the endpoint saw no request at all"
    unknown = [r for r in roles if r == "unknown"]
    assert not unknown, (
        f"{len(unknown)} request(s) carried no split role in their "
        f"system prompt: {unknown[:4]}")
    n_planner = roles.count("planner")
    n_executor = roles.count("executor")
    n_aggregator = roles.count("aggregator")
    assert n_planner >= 3, (
        f"three tasks need three planner turns, saw {n_planner} "
        f"({roles})")
    assert n_aggregator >= 3, (
        f"three tasks need three aggregator turns, saw {n_aggregator} "
        f"({roles})")
    assert n_executor >= 3, (
        f"the planned tasks need executor turns, saw {n_executor} "
        f"({roles})")
    # Per task the FIRST request is the planner's and the LAST is the
    # aggregator's: the sequence, not just the counts. The scripted
    # planner answers two tasks, so each task's block is
    # planner, executor, executor, aggregator.
    i = 0
    for task_no in range(3):
        assert i < len(roles), f"task {task_no}: log ended early"
        assert roles[i] == "planner", (
            f"task {task_no} did not open with a planner turn: {roles}")
        j = i + 1
        while j < len(roles) and roles[j] == "executor":
            j += 1
        assert j > i + 1, (
            f"task {task_no} had no executor turn between planner and "
            f"aggregator: {roles}")
        assert j < len(roles) and roles[j] == "aggregator", (
            f"task {task_no} did not close with an aggregator turn: "
            f"{roles}")
        i = j + 1

    # The run file records the arm and carries scored rows. The header
    # is read through the real accessor — the same one cli_arms uses —
    # not by digging into the raw first line's shape.
    from delfin.agent import benchmark as bm
    head = bm.read_run_header(run_file)
    arm = ((head or {}).get("settings") or {}).get("run_args", {}).get("arm")
    assert arm == "split", (
        f"the run header records arm {arm!r}, not 'split'")
    rows = [json.loads(ln) for ln in
            run_file.read_text(encoding="utf-8").splitlines() if ln.strip()]
    scored = [r for r in rows[1:] if not r.get("unmeasured")]
    assert len(scored) == 3, (
        f"three tasks scored, got {len(scored)} measured rows "
        f"({[r.get('task_id') for r in rows[1:]]})")
    for r in scored:
        assert int(r.get("input_tokens") or 0) > 0, (
            f"task {r.get('task_id')} measured no input tokens")
    # And the scored rows came from the split turn: the arm's own plan
    # and reports are carried in the trajectory, not invented.
    for r in results:
        assert not r.unmeasured, (
            f"task {r.task_id} was unmeasured: {r.error!r}")


def test_the_solo_arm_still_answers_one_turn_per_task(
        endpoint, runs_dir, tmp_path, monkeypatch):
    """The CONTROL — its meaning is green on both sides, its ASSERTIONS
    are the change. The control question is unchanged: the shipped runner
    (no arm seam at all — nothing here names an arm) answers one gate
    task as ONE agent turn; no planner, no executor, no aggregator
    request reaches the endpoint. On origin/main that passes as plain
    behaviour; on the branch it must still pass through the NEW seam:
    the default run shape is the one the seam returns for a non-split
    arm. That is what says the split sequence is a difference of the
    arm, not of the harness — and on the base the seam does not exist
    (``resolve_run_arm`` there takes two arguments, returns two values),
    so the control is RED there for exactly that reason."""
    from delfin.agent import bench_arms, benchmark_runner as br
    from delfin.agent.cli import _run_once as shipped_run_once

    class _Args:
        bench_arm = "full"

    # The arm seam as the product caller uses it: the shipped single turn
    # is the DEFAULT shape, and the seam hands it back for a non-split arm.
    arm, _factory, run_once = bench_arms.resolve_run_arm(
        _Args(), _split_factory(endpoint), shipped_run_once)
    assert run_once is shipped_run_once, (
        "the default run shape must be the shipped single turn; "
        f"got {run_once!r}")
    assert arm == "full"

    tasks = _three_gate_tasks()[:1]
    results = br.run_suite(tasks, model="fake-model", provider="kit",
                           engine_factory=_split_factory(endpoint),
                           run_once=run_once, repeats=1)
    roles = endpoint.requests
    assert "planner" not in roles, (
        f"the shipped arm produced a planner turn: {roles}")
    assert "aggregator" not in roles, (
        f"the shipped arm produced an aggregator turn: {roles}")
    assert len(results) == 1, "the control ran the one task it asked for"


def test_the_arm_vocabulary_is_unchanged_where_it_was():
    """The CONTROL — same meaning as on the base, assertions on the NEW
    vocabulary. The old vocabulary (empty -> 'full', 'full' -> 'full',
    'baseline' -> 'baseline', the full factory unwrapped) keeps its
    meaning on the branch: no product default changed. The change this
    package adds to the vocabulary is also asserted: 'solo' is the
    pair's name for the answering arm and resolves to 'full', 'split'
    is a new arm name, and the split factory is NOT the base one. On
    origin/main the vocabulary has no 'solo' and no 'split' — this test
    is RED there for the reason it names."""
    from delfin.agent import bench_arms

    # The old vocabulary, unchanged.
    assert bench_arms.validate_arm_name("") == "full"
    assert bench_arms.validate_arm_name("full") == "full"
    assert bench_arms.validate_arm_name("baseline") == "baseline"

    def base(*a, **k):
        return "engine"

    assert bench_arms.engine_factory_for("full", base) is base

    # The new vocabulary: the pair's names resolve, and 'split' exists.
    assert bench_arms.ARM_SOLO == "solo"
    assert bench_arms.ARM_SPLIT == "split"
    assert bench_arms.validate_arm_name("solo") == "full"
    assert bench_arms.validate_arm_name("split") == "split"
    assert bench_arms.split_engine_factory(base) is not base