# The agent surface from a program

The examples under `examples/sdk/` show how to drive DELFIN's agent from
your own code. Each one runs with `--fake`, the scripted engine
(`delfin.agent.service.fake_engine`): a real turn with real protocol
events and no model, no key and no network. Drop `--fake` and the same
code talks to a real provider through your configured settings.

Run them from the repository root:

```bash
python examples/sdk/one_shot.py --fake
python examples/sdk/streaming_with_approvals.py --fake
python examples/sdk/resume_and_fork.py --fake
python examples/sdk/over_the_service.py --fake
```

CI runs all four on every merge (`sdk-examples` job) with a private HOME
per example — see
`tests/test_the_sdk_examples_run_on_the_fake_backend.py`.

## What each example shows

| Example | Route | What it demonstrates |
|---|---|---|
| `one_shot.py` | worker over its pipes | Start `delfin.agent.service.worker`, `initialize`, one `session.prompt`, stream `text.delta` until `turn.ended`. |
| `streaming_with_approvals.py` | worker over its pipes | A turn that asks: answer `permission.asked` with **one of the keys it offered** (its `options`) through `permission.reply`. A key that was not offered changes nothing. |
| `resume_and_fork.py` | worker over its pipes | Save a session (`--fake-save`), resume it under the same id (`--resume`), fork it to a new id (`--fork-session`) while the original stays. |
| `over_the_service.py` | service over its socket | Start the agent service, connect with `ServiceClient`, host a fake session with `session.create`, prompt it (`session.prompt`, forwarded by the service to the worker), read events, shut down. |

## The rules the examples follow

- **The protocol is the door.** Everything goes through the JSON-RPC
  messages in `delfin.agent/service/protocol.py` (`REQUESTS` for the
  worker, `SERVICE_REQUESTS` for the service, `EVENTS` for what streams
  back). Read those tables for the full vocabulary; the examples each
  use three or four of them.
- **Notifications and answers interleave.** Events arrive between a
  request and its answer, so match answers by `id` and events by
  `method == "event"`, as the examples do.
- **Answer an approval with an offered key.** `permission.asked`
  carries `options`, each with a `key`; the reply's `choice` must be one
  of them (`"y"` approves once). The service ignores a key it did not
  offer — the turn would wait forever.
- **A service answers its user.** `session.create` and the other acting
  requests are refused (`-32003`) for a connection that comes from an
  agent session's own process. Run `over_the_service.py` from a
  terminal; it says so and exits 0 when the service refuses.
- **The service forwards, the worker answers.** Through the service,
  `session.prompt` carries a `sessionId`; the same method on the
  worker's own pipe does not. The events gained a `session` field to
  tell hosted sessions apart.

## Version promise

The supported surface is the wire protocol (`protocol.py`) plus the
worker's command line (`python -m delfin.agent.service.worker --help`),
at version 0.1: changes inside a minor release are additive. The engine
classes behind the worker are internal and may move.
