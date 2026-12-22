# The DELFIN agent SDK

`delfin.agent.sdk` is a small Python API for embedding DELFIN's agent in a
program: give it a workspace and a prompt, read the answer and the events,
answer an approval if it asks one.

It is versioned. `SDK_VERSION` names the *surface*, not the product, and
`tests/test_sdk_surface_is_frozen.py` pins every public name and `Result`
field against `tests/fixtures/sdk_surface.json`. A change to the surface
without a version bump fails that test, so a program can pin a version and
mean it.

The rule the version carries: **additions are allowed within a minor bump;
a removal or a change to anything a caller could rely on needs the next
major.** The fixture's `releases` history remembers what each published
version exposed, so deleting a name and editing the fixture under a minor
bump still fails — see `docs/EXTENSIONS.md` for this and the other
versioned surfaces.

## A first program

```python
from delfin.agent.sdk import Agent

agent = Agent("/path/to/project", backend="fake")   # no key, no network
result = agent.run("write me a plan file")

print(result.text)
print([call["name"] for call in result.tool_calls])
print(result.usage)
```

`backend="fake"` runs on the scripted engine (`service/fake_engine.py`), the
same stand-in the TUI is built and tested against, so this example needs no
credential and touches nothing outside the workspace.

## Runnable examples

`examples/sdk/` holds three programs the test suite runs against the fake
backend on every machine, so they cannot rot:

| program | the shape it shows |
|---|---|
| `examples/sdk/one_shot.py` | one prompt, one `run()`, the `Result` read back |
| `examples/sdk/streaming_with_approvals.py` | a `stream()` whose `permission.asked` is answered with an offered key while the turn waits |
| `examples/sdk/resume_and_fork.py` | `Session.save` / `resume` / `fork` through the product's own session store |

Each takes `--workspace` and runs with no key and no network; run one from
the repository root, e.g. `python examples/sdk/one_shot.py`.

## The objects

### `Agent`

```python
Agent(workspace, *, model="", provider="", permission_mode="default",
      mode="solo", effort="", add_dirs=(), read_dirs=(),
      backend="real")
```

| argument | meaning |
|---|---|
| `workspace` | the directory the agent works in; must exist |
| `backend` | `"real"` drives `AgentEngine` over your provider, `"fake"` the scripted engine |
| `permission_mode` | `"default"`, `"acceptEdits"`, `"plan"`, `"bypassPermissions"` |
| `mode` | the agent mode (`"solo"`, `"dashboard"`, `"office"`, `"research"`) |
| `add_dirs` / `read_dirs` | extra writable / readable roots, as `delfin-agent --add-dir` takes them |

Methods:

* `run(prompt, *, unattended=False, timeout_s=None) -> Result` — one whole
  turn.
* `stream(prompt, *, unattended=False, timeout_s=None) -> Iterator[Event]` —
  the same turn, event by event, with `approve()` answerable while it runs.
* `approve(request_id, choice) -> bool` — answer a `permission.asked`.
* `session_id` — the session this agent's turns belong to.
* `session()` — a `Session` for this conversation.

### `run()` versus `stream()`

`run()` is synchronous, so there is no moment at which it could answer a
question. It therefore asks none: the gate answers inside its own rules
(read-only commands and writes inside the workspace pass; anything needing an
approval is refused and recorded). That is the product's own rule for a run
nobody watches, and it fails closed — a question is never answered "yes" on
your behalf.

`stream()` is for a turn that may ask. The turn runs on its own thread, so a
`permission.asked` reaches you while the turn is still waiting on it:

```python
for event in agent.stream("fix the failing test"):
    if event.type == "permission.asked":
        print(event["tool"], event["preview"])
        agent.approve(event["requestId"], "y")   # a key it offered
```

`approve()` takes a key the request offered — its `options` list them (`y`,
`n`, `a`, `s`, `c`, `d`). An id that is not open, or a key that was not
offered, raises `SDKError`: a key never shown must not mean "yes".

### `Event`

`Event.type` is always a name in `delfin.agent.service.protocol.EVENTS` — the
table the worker emits into and the TUI draws from. The SDK adds no
vocabulary of its own, and an unknown name raises rather than being passed
along. `Event.data` is the event's own payload, reachable with
`event["requestId"]` or `event.get(...)`; `Event.text` reads whichever field
carries the text for that event type.

### `Result`

| field | meaning |
|---|---|
| `text` | the assistant's final answer, stripped |
| `tool_calls` | one `{"name", "input"}` per call, in call order |
| `denials` | what the gate refused during the turn |
| `usage` | `{"input_tokens", "output_tokens", "cost_usd"}` for this turn |
| `session_id` | the session the turn belongs to |
| `error` | `""` on a completed turn |

`result.ok` is `not result.error`. `tool_names(result)` gives the distinct
names a turn called.

### `Session`

`agent.session()` returns a conversation that outlives the process:

* `save(*, title="")` writes it through `session_store` — the same record
  `delfin-agent --resume` reads.
* `Session.resume(session_id, *, workspace=None, **options)` reopens it.
* `fork(*, new_id=None)` copies it under a fresh id and leaves the original
  untouched.

## Over the agent service

`connect(socket=None, **options)` returns the same `Agent` API with the turn
running in an agent-service worker instead of your own process:

```python
from delfin.agent.sdk import connect

with connect() as agent:                 # the service of this user
    print(agent.run("summarise the last run").text)
```

Nothing new is spoken on the wire — `session.create`, `session.prompt`,
`permission.reply` and the event stream are the protocol the TUI already
uses. Whether a connection may *act* (create and prompt sessions) is the
service's decision, not the SDK's: a connection it files as a window may, and
one it files as an agent's own child may only watch. A refusal arrives as
`SDKError` naming the protocol's reason.

## What it is built on

Every part is a public seam of the product; nothing is reimplemented.

| the SDK uses | for |
|---|---|
| `repl.run_turn` | the turn itself — the driver `delfin-agent chat` and the dashboard use |
| `service.protocol.EVENTS` | the event vocabulary |
| `service.transcript.ProtocolTranscript` | `RenderItem` → protocol events, the worker's own object |
| `service.approvals.ProtocolBroker` | questions with ids, answered by `approve()` |
| `api_client._DocToolExecutor.execute` | the fake backend's local tool calls, through the real gate |
| `engine.AgentEngine` / `service.fake_engine.FakeEngine` | the engines behind `backend="real"` / `"fake"` |
| `session_store` | `Session.save` / `resume` / `fork` |
| `service.client.ServiceClient` | `connect()` |

## Limits worth knowing

* `backend="fake"` performs only the local tools (`write_file`,
  `edit_file`, `multi_edit`, `read_file`, `list_files`, `grep_file`). Its
  scripted turn also announces `web_fetch`, `subagent`, MCP and shell calls,
  which are reported and **not** performed: that backend promises no network.
* `unattended=True` on a stream declines each question as it arrives rather
  than leaving the worker waiting.
* A `timeout_s` that expires stops the turn and raises `SDKError`; the
  partial events already produced are yours.
