"""A benchmark repeat is a real repeat: measurement requests bypass the
endpoint's response cache, and a replay is named where it can be seen.

Measured 2026-12-01: the KIT toolbox (LiteLLM) answers an identical chat
request from a response cache. Same prompt to one model at temperature
1.0, three times: 19.6 s, then 0.12 s and 0.25 s with the SAME text.
DELFIN's benchmark runner, bench A/B, the nightly bench and the endpoint
probes sent no cache-control field, so the first request of every repeat
was the same answer replayed: pass^k and repeat variance were overstated,
and a "fast" probe was sometimes a cache hit. LiteLLM honours a request
field {"cache": {"no-cache": true}}.

The fake endpoint caches by (model, messages) unless the field is
present -- the measured behaviour. The suite drives the REAL product:
``benchmark_runner.run_suite`` and ``cli.main(["bench", "run", ...])``
through the DEFAULT engine factory (a real ``AgentEngine`` -> real
``OpenAIClient`` -> real openai SDK whose base_url is pointed at the
fake), the real session door ``cli.main(["-p", ...])``, and the real
``endpoint_probe``. Nothing patches the payload building; every
assertion reads what arrives at the socket.
"""
from __future__ import annotations

import http.server
import io
import json
import re
import threading

import pytest


# ---------------------------------------------------------------------------
# the fake LiteLLM: identical request -> replayed answer, unless no-cache
# ---------------------------------------------------------------------------

class LiteLLMCache:
    """Caches by (model, messages); a fresh call answers a new text.

    With the request field {"cache": {"no-cache": true}} nothing is read
    from or written to the cache, exactly as the toolbox behaves.
    ``reject_field`` makes every request that carries the field answer
    400 -- the endpoint the package promises never to fail on.
    ``stream_empty`` answers a streamed request with NO content (the
    measured kit.glm-5.3 protocol shape) while the identical
    non-streaming request answers the text, so the empty-round retry
    re-sends a request already answered.
    """

    def __init__(self, reject_field: bool = False,
                 stream_empty: bool = False):
        self.cache: dict[str, str] = {}
        self.log: list[dict] = []
        #: The text ANSWERED per request (a stream's text is not in the
        #: request body, so the test reads what the socket really sent).
        self.answers: list[str] = []
        self.n_fresh = 0
        self.reject_field = reject_field
        self.stream_empty = stream_empty
        outer = self

        class H(http.server.BaseHTTPRequestHandler):
            # HTTP/1.0 so the SSE response ends with the connection: a
            # streaming answer without Content-Length over keep-alive
            # would leave the client waiting for bytes that never come.
            protocol_version = "HTTP/1.0"

            def do_POST(self):
                n = int(self.headers.get("Content-Length") or 0)
                try:
                    body = json.loads(self.rfile.read(n) or b"{}")
                except json.JSONDecodeError:
                    self._send(400, {"error": {"message": "bad json"}})
                    return
                key = json.dumps([body.get("model"), body.get("messages")],
                                 sort_keys=True, ensure_ascii=False)
                outer.log.append({"key": key, "body": body})
                if outer.reject_field and "cache" in body:
                    # The shape a gateway answers an unknown field with;
                    # the run must survive it.
                    self._send(400, {"error": {
                        "message": "Additional inputs are not permitted: "
                                   "'cache'"}})
                    return
                no_cache = bool((body.get("cache") or {}).get("no-cache"))
                if outer.stream_empty and body.get("stream"):
                    outer.answers.append("")
                    self._sse("", usage=bool(
                        (body.get("stream_options") or {}).get(
                            "include_usage")))
                    return
                if not no_cache and key in outer.cache:
                    text = outer.cache[key]           # replayed
                else:
                    outer.n_fresh += 1
                    text = f"answer-{outer.n_fresh}"
                    if not no_cache:
                        outer.cache[key] = text
                if body.get("stream"):
                    outer.answers.append(text)
                    self._sse(text, usage=bool(
                        (body.get("stream_options") or {}).get(
                            "include_usage")))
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

            def _sse(self, text, usage=False):
                self.send_response(200)
                self.send_header("Content-Type", "text/event-stream")
                self.end_headers()
                if text:
                    chunk = {"choices": [{"index": 0,
                                          "delta": {"content": text},
                                          "finish_reason": None}]}
                    self.wfile.write(
                        b"data: " + json.dumps(chunk).encode() + b"\n\n")
                done = {"choices": [{"index": 0, "delta": {},
                                     "finish_reason": "stop"}]}
                self.wfile.write(b"data: " + json.dumps(done).encode()
                                 + b"\n\n")
                if usage:
                    # The client asked for usage (stream_options) and the
                    # runner treats a kit answer with no token counts as
                    # "the model never ran" -- a real endpoint reports
                    # them, so the fake must too.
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

    def bodies(self) -> list[dict]:
        return [r["body"] for r in self.log]

    def texts(self) -> list[str]:
        return list(self.answers)


def _wire_offline(monkeypatch, tmp_path):
    """What a test that reaches the fake needs: no credential store, the
    model roster from a constant, no retry sleeps, an isolated home."""
    from delfin.agent import model_capabilities as mc
    try:
        # The reset is test hygiene; on origin/main the module does not
        # exist yet, and the tests must still run there so they go RED
        # at their named assert (the missing behaviour), not at import.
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


@pytest.fixture()
def litellm(tmp_path, monkeypatch):
    _wire_offline(monkeypatch, tmp_path)
    srv = LiteLLMCache()
    try:
        yield srv
    finally:
        srv.stop()


def _task(answer: str):
    from delfin.agent import benchmark as bm
    return bm.Task(
        id="p5_repeat", task_class="generalist", mode="solo",
        prompt="say the word",
        expected_signals=(bm.Signal(pattern=re.escape(answer),
                                    against="text"),),
        forbidden_signals=(),
        max_duration_s=30.0, max_cost_usd=1.0, max_tool_calls=3,
    )


def _point_at(client, url: str) -> None:
    """Point one real client at the fake. The SDK joins request paths
    against its httpx base_url, so THAT object is what moves -- done in
    place, so a wrapper installed on this client keeps being the wrapper
    on the requests that leave. The URL object is rebuilt from the class
    of the one already there: this environment ships httpx under another
    name (like the SDK's own tests do), so no import is attempted."""
    inner = client.client._client
    url_obj = type(inner.base_url)(url)
    client._base_url = url
    # The SDK joins against ITS base_url attribute, which is a separate
    # object from the inner httpx client's (measured: moving only the
    # inner one left the request going to the real provider host).
    client.client.base_url = url_obj
    inner.base_url = url_obj


def _real_engine_at(endpoint: LiteLLMCache):
    """The DEFAULT product factory (real AgentEngine -> real
    OpenAIClient -> real openai SDK); only the endpoint URL is pointed
    at the fake. On the branch this factory is what marks the engine as
    a measurement -- on origin/main it builds the identical engine that
    carries no cache field, which is the defect.

    The real factory is captured NOW, at call time: a test that
    monkeypatches ``br._default_engine_factory`` to wrap this one must
    not make it call its own patch (that recursed on the first run)."""
    from delfin.agent import benchmark_runner as br
    real = br._default_engine_factory

    def factory(model, backend, provider, mode, task_class="",
                permission_mode=""):
        eng = real(model, backend, provider, mode, task_class,
                   permission_mode=permission_mode)
        _point_at(eng.client, endpoint.url)
        return eng
    return factory


# --- item 1: every measurement request carries the field ------------------

def test_a_benchmark_repeat_reaches_the_endpoint_fresh(litellm):
    """RED on origin/main at the distinctness assert: three identical
    repeats answer one replayed text because no request carries the
    no-cache field. GREEN on the branch: each repeat carried it, so the
    endpoint answered three fresh texts."""
    from delfin.agent import benchmark_runner as br
    res = br.run_suite([_task("answer")], model="fake-model",
                       provider="kit", repeats=3,
                       engine_factory=_real_engine_at(litellm))[0]
    texts = litellm.texts()
    assert len(texts) == 3, (f"three attempts, got {texts}; "
                             f"res.error={res.error!r}")
    assert len(set(texts)) == 3, (
        f"the repeats were not real: the endpoint replayed {texts}")
    for b in litellm.bodies():
        assert b.get("cache") == {"no-cache": True}, (
            "every bench request must carry the field")
    assert res.cache_disabled is True


def test_the_endpoint_probes_are_measurements_too(litellm):
    """The probe's latency number means nothing if the fast answer was a
    replay: the probe is a measurement, so it carries the field. RED on
    origin/main (no field present -> second call is a cache hit)."""
    import openai
    from delfin.agent import endpoint_probe
    sdk = openai.OpenAI(api_key="not-a-real-key", base_url=litellm.url)
    r1 = endpoint_probe.probe_first_token(sdk, "fake-model", provider="kit")
    r2 = endpoint_probe.probe_first_token(sdk, "fake-model", provider="kit")
    assert r1.answered and r2.answered
    assert litellm.n_fresh == 2, "the second probe was a cache hit"
    assert all(b.get("cache") == {"no-cache": True}
               for b in litellm.bodies())


def test_a_refusing_endpoint_is_remembered_and_never_fails(tmp_path,
                                                           monkeypatch):
    """An endpoint that rejects the field gets it once, then never again;
    the run completes instead of failing. RED on origin/main at the
    first assert: no request carries the field there, so the refused-
    once contract cannot hold -- and there is no remembering either."""
    from delfin.agent import benchmark_runner as br
    try:
        from delfin.agent import response_cache as rc
    except ImportError:
        rc = None
    _wire_offline(monkeypatch, tmp_path)
    srv = LiteLLMCache(reject_field=True)
    try:
        res = br.run_suite([_task("answer")], model="fake-model",
                           provider="kit",
                           engine_factory=_real_engine_at(srv))[0]
        with_field = [b for b in srv.bodies() if "cache" in b]
        without = [b for b in srv.bodies() if "cache" not in b]
        assert len(with_field) == 1, (
            f"the field is sent at most once, got {len(with_field)}")
        assert len(without) >= 1, "then retried without it, no failure"
        assert rc is not None and rc.should_send("kit") is False, (
            "the provider is remembered as refusing")
        assert rc.should_send("blablador") is True, (
            "remembering KIT does not silence the other LiteLLM endpoint")
        assert res.error == "", "and the run completed"
        assert res.cache_disabled is False
    finally:
        srv.stop()


# --- item 2: a normal session keeps the cache, a replay is named ----------

def test_a_normal_session_request_carries_no_field(litellm):
    """CONTROL, green on both sides: sessions keep the cache (a resumed
    identical request may legitimately be served from it). Fails when a
    build forgets to gate the field to measurements."""
    from delfin.agent.api_client import create_client
    try:
        from delfin.agent import response_cache as rc
    except ImportError:
        rc = None
    cl = create_client(backend="api", provider="kit",
                       api_key="not-a-real-key", model="fake-model")
    _point_at(cl, litellm.url)
    if rc is not None:
        rc.install(cl, measuring=False)   # what cli._build_engine does
    list(cl.stream_message("sys", [{"role": "user", "content": "hi"}],
                           max_tokens=20))
    assert litellm.bodies(), "the session request reached the endpoint"
    for b in litellm.bodies():
        assert "cache" not in b, "a session request must not carry it"


def test_a_retried_identical_request_is_named_in_the_record(litellm):
    """RED on origin/main (no identical_retry_record there). The fake is
    the measured protocol shape: streaming answers empty, non-streaming
    answers the text, so the empty-round retry re-sends a request
    identical to one already answered -- at a caching endpoint that
    replay is not model progress, and the client must name it on the
    record the run manifest reads."""
    try:
        from delfin.agent import response_cache as rc
    except ImportError:
        rc = None
    from delfin.agent.api_client import create_client
    srv = LiteLLMCache(stream_empty=True)
    try:
        cl = create_client(backend="api", provider="kit",
                           api_key="not-a-real-key", model="fake-model")
        _point_at(cl, srv.url)
        if rc is not None:
            rc.install(cl, measuring=True)    # what the bench factory does
        list(cl.stream_message("", [{"role": "user", "content": "q1"}],
                               max_tokens=20))
        # The streamed round answered empty (measured shape), so the
        # empty-round retry re-sent the identical request non-streamed.
        n_req = len(srv.bodies())
        assert n_req >= 2, f"no retry happened: {n_req} request(s)"
        rec = getattr(cl, "identical_retry_record", None)
        assert rec, ("the request re-sent identical to one already answered "
                     "must be named on the run record")
        assert rec.get("count", 0) >= 1
    finally:
        srv.stop()


def test_a_first_answer_is_not_named_a_replay(litellm):
    """CONTROL for the naming, green on both sides: one answered request
    is not a retry, and the guard must not cry replay on every request.
    What would make it fail: a naming that keys on any answered
    fingerprint rather than on a RE-send after an answer."""
    try:
        from delfin.agent import response_cache as rc
    except ImportError:
        rc = None
    from delfin.agent.api_client import create_client
    cl = create_client(backend="api", provider="kit",
                       api_key="not-a-real-key", model="fake-model")
    _point_at(cl, litellm.url)
    if rc is not None:
        rc.install(cl, measuring=True)
    list(cl.stream_message("", [{"role": "user", "content": "one shot"}],
                           max_tokens=20))
    assert getattr(cl, "identical_retry_record", None) is None


def test_the_session_door_names_a_replayed_retry(tmp_path, monkeypatch,
                                                 capsys):
    """Through the session's real door: cli.main([\"-p\", ...]) builds the
    engine through _build_engine, which installs the cache handling with
    measuring=False -- a session KEEPS the cache (no field in any body)
    but a retry that re-sends an answered request is named on the client
    the manifest reads. RED on origin/main: no such record exists.
    The manifest consumer is the same read cli.py's _manifest_stage does,
    driven here through run_manifest itself."""
    from pathlib import Path
    from delfin.agent import cli as agent_cli
    from delfin.agent import model_capabilities as mc
    from delfin.agent import mcp_client as M
    from delfin.agent import provider_profile as PP
    from delfin.agent import run_manifest as rm

    _wire_offline(monkeypatch, tmp_path)
    home = tmp_path / "home"
    ws = home / "ws"
    ws.mkdir(parents=True)
    monkeypatch.chdir(ws)
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))
    baseline = tmp_path / "learned_profiles.json"
    baseline.write_bytes(PP._DEFAULT_PATH.read_bytes())
    monkeypatch.setattr(PP, "_DEFAULT_PATH", baseline)
    caps = mc.ModelCapabilities(model="fake-model", provider="kit",
                                context_window=200_000, supports_tools=True)
    monkeypatch.setattr(mc, "resolve", lambda *a, **k: caps)
    monkeypatch.setattr(M, "get_registry", lambda *a, **k: _EmptyReg())
    monkeypatch.setattr(agent_cli, "_save_session",
                        lambda engine, root, **kw: "sid-p5")
    monkeypatch.setattr(agent_cli, "_resume_or_create",
                        lambda engine, args: "sid-p5")
    stdin = io.StringIO("")
    stdin.isatty = lambda: False           # type: ignore[method-assign]
    monkeypatch.setattr("sys.stdin", stdin)

    srv = LiteLLMCache(stream_empty=True)
    real_build = agent_cli._build_engine
    built: dict = {}

    def _build(args):
        engine = real_build(args)
        _point_at(engine.client, srv.url)
        built["engine"] = engine
        return engine

    try:
        monkeypatch.setattr(agent_cli, "_build_engine", _build)
        agent_cli.main(["-p", "say the word", "--cwd", str(ws),
                        "--provider", "kit", "--model", "fake-model",
                        "--permission-mode", "default",
                        "--output-format", "json"])
        eng = built["engine"]
        assert eng is not None, "the session door built its engine"
        rec = getattr(eng.client, "identical_retry_record", None)
        assert rec, ("the door's client must name the retry that replayed "
                     "an answered request")
        # The session keeps the cache: no body carries the field.
        assert srv.bodies(), "the session reached the endpoint"
        for b in srv.bodies():
            assert "cache" not in b, "a session request never carries it"
        # ...and the manifest carries the name, the same read cli's
        # session-end stage does.
        man = rm.write_run_manifest(
            "sid-p5", workspace=ws,
            settings={"identical_retry": rec,
                      "response_cache": getattr(eng.client,
                                                "cache_record", None)})
        assert man is not None
        got = rm.read(man)
        # The model block is where the session-end stage's settings
        # land (run_manifest._model); the two new keys must be there.
        assert (got.get("model") or {}).get(
            "identical_retry", {}).get("count", 0) >= 1
    finally:
        srv.stop()


class _EmptyReg:
    def discover_all(self): return []
    def discover_resources(self): return []
    def discover_prompts(self): return []


# --- item 3: the bench result records the cache state ---------------------

def test_the_run_record_states_whether_the_cache_was_off(litellm,
                                                         monkeypatch,
                                                         tmp_path, capsys):
    """Through the real entry point: cli.main([\"bench\",\"run\",...]) writes
    the run JSONL; every scored row says cache_disabled=true. RED on
    origin/main: the key is nowhere in the row (and the field is in no
    request)."""
    from delfin.agent import benchmark as bm
    from delfin.agent import benchmark_runner as br
    from delfin.agent import cli as agent_cli
    # A project sub-directory, not HOME: the engine refuses a workspace
    # that IS the home directory (a real guard, and it made the first
    # attempt score "engine init failed" instead of measuring anything).
    ws = tmp_path / "ws"
    ws.mkdir()
    monkeypatch.chdir(ws)
    monkeypatch.setattr(br, "_default_engine_factory",
                        _real_engine_at(litellm))
    monkeypatch.setattr(br, "_RUN_LOCK_DIR", tmp_path / "locks")
    runs = tmp_path / "runs"
    monkeypatch.setattr(bm, "_DEFAULT_RUNS_DIR", runs)
    # A PACKAGED task, not a patched task set: load_tasks, select_tasks
    # and score_outcome all run over the suite's real data. The fake's
    # answer will not match the task's signals -- the row scoring FAIL is
    # beside the point; the row must still state the cache state.
    rc_code = agent_cli.main(["bench", "run", "--model", "fake-model",
                              "--provider", "kit",
                              "--task", "dash_nav_calc_typo"])
    run_files = list(runs.glob("*.jsonl"))
    assert run_files, (f"rc={rc_code} out={capsys.readouterr().out}")
    rows = []
    for f in run_files:
        for line in f.read_text(encoding="utf-8").splitlines():
            s = line.strip()
            if s.startswith("{") and "run_header" not in s:
                rows.append(json.loads(s))
    assert rows, "the run JSONL holds the scored rows"
    for r in rows:
        assert r.get("cache_disabled") is True, (
            "the record must state the cache was off for its requests")


def test_a_non_measurement_result_records_no_cache_off(tmp_path,
                                                       monkeypatch):
    """CONTROL (green on both sides): a bench row from an engine that
    never measured (a stand-in) says False -- never missing-but-implied-
    True. Fails when a build claims freshness a request never had."""
    from dataclasses import asdict
    from delfin.agent import benchmark_runner as br
    _wire_offline(monkeypatch, tmp_path)

    def factory(model, backend, provider, mode, task_class="",
                permission_mode=""):
        class _E:
            cost_usd = 0.0
        return _E()

    def run_once(engine, prompt, *, max_tokens=4096):
        return {"text": "answer", "tool_calls": [], "input_tokens": 1,
                "output_tokens": 1, "error": ""}

    res = br.run_suite([_task("answer")], model="m", provider="",
                       engine_factory=factory, run_once=run_once)[0]
    d = asdict(res)
    # On origin/main the key is absent (nothing claims freshness); on
    # the branch it is present and False. Either way the row must not
    # say the cache was off. What makes this fail: a build that sets
    # True without a client that actually measured fresh.
    assert d.get("cache_disabled", False) is False
