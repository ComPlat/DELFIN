# The "could not check" answer: four shapes, one proposal

Status: **design note**. Nothing in this package moves code between the
shapes below; it lists them, states what each one can and cannot say, and
proposes the one shape and the migration order a later package can land.

The reason it matters: every one of these shapes answers "is this clean?".
A shape that cannot say "I did not look" is a security answer that reads
`clean` when the check never ran, and a shape that carries the reason in a
second answer (or in a module global) can be paired with the wrong subject.

## The four shapes as they are

### 1. `credentials.held_secret_values_complete` -> `(values, complete)`

`delfin/agent/credentials.py`. The best of the four: the values and whether
every store could be READ come back from one call, so a caller cannot pair
the values of one store with the completeness of another. `complete` is a
plain bool: it says *that* something could not be read, never *what*.

Readers after this package: `web_tools._known_secret_values` (which turns it
into shape 3 for the value consumers), `output_guard.scrub_secrets_certified`
and `swarm.land._harness_secrets` (both through shape 3, both one call).

### 2. `(value, error text)` -- three functions

* `audit_log._read_anchor(path)` -> `(anchor | None, why)`. `(None, "")` is
  "this log carries no anchor"; `(None, "<why>")` is "the tamper check could
  not run".
* `auto_guard.read_ssh_hosts(settings)` -> `(hosts, error)`.
* `egress_proxy._rule_verdict(host, perms)` -> `(verdict, rule text, error)`,
  where an unreadable rule answers `("deny", "", <error type>)` rather than
  `None`: `None` means "no rule named this host", which is a different and
  safe answer.

This shape says more than shape 1 -- the reason travels with the value, as
text -- and its weakness is that the pair is positional: `(x, "")` and
`(x, "why")` are distinguished only by the caller remembering which half is
which, and by the empty string meaning "no problem". Two of the three were
process-global "last error" slots before 2026-12-06 (`_LOOKUP_ERROR`,
`_SSH_HOSTS_ERROR`), which is the same defect as an empty string used as a
sentinel: the reason was cleared by the next successful read.

### 3. The list carrying `.problem` -- `web_tools._known_secret_values`

A `list` subclass (`_HeldValues`) whose `problem` is `""` when every store
was read, `"store"` when a store exists and could not be read, and the error
type name when the lookup raised. It is a list because the value consumers
and every test that injects a held credential use it as one.

What it buys: the values and the reason cannot be separated, and the
`problem` is specific enough to word a different refusal for "a store exists
and could not be read" (repair or remove it) than for "the lookup raised".
What it costs: the reason is an ATTRIBUTE on a builtin type, so
`list(_known_secret_values())` silently loses it, `==` against a plain list
is true whatever the problem says, and mypy/pyright cannot see the field
(`getattr(x, "problem", "")` is the only way to read it, which is what
`output_guard` and `swarm.land` now do).

### 4. The raised `state_file.StateFileUnreadable`

`state_file.read_json(path, strict=True)` and
`trust_store.read_record(name, strict=True)` RAISE instead of returning a
marker. This one fails closed hardest and is the only one a caller cannot
ignore by default; the cost is that every caller needs the `try`, and an
`except Exception: return <clean answer>` around it re-opens the hole. It is
also the only shape here that carries a real exception with a path and a
cause.

## Proposal: one shape, `Unanswered(reason)` returned, never a sentinel

One small value object, in `state_file` (the module the other three already
import for the strict read):

```python
@dataclass(frozen=True)
class Unanswered:
    """A check that did not run, and why. Never empty, never True/False."""
    reason: str

    def __bool__(self) -> bool:       # a check that did not run is not a pass
        return False
```

and the answer type `Answer[T]` = `T | Unanswered`, one call per check.

Why this over the four: `reason` is REQUIRED (no `""` sentinel, so "no
problem" cannot be written as an empty string), `bool` is `False` (so
`if answer:` in a caller that was not migrated yet says "not clean", not
"clean"), and it is a plain object -- not an attribute on a builtin, not a
positional second element, not a raise. `str(reason)` words the refusal.

## Migration order (each step lands alone, each with its own red test)

1. `state_file.Unanswered` + `Answer`, with no caller changed. Its test pins
   `bool(Unanswered("x")) is False` and that `reason` cannot be empty.
2. `web_tools._known_secret_values`: return `Answer[list[str]]`. The two
   readers this package just unified move to it; `outbound_secret_reason`,
   the OTLP export, the bug report and service redaction follow in the same
   step, because they are the consumers of the attribute. This is the step
   that removes shape 3, and the tests that patch the seam have to be
   rewritten with it (four were rewritten here already).
3. `credentials.held_secret_values_complete` keeps its `(values, complete)`
   tuple as the STORE-level answer -- it is the one that knows about file and
   keyring separately -- and gains a thin `held_secret_values() -> Answer`
   for the readers. Shape 1 stays; it is not the problem.
4. `audit_log._read_anchor`, `auto_guard.read_ssh_hosts`,
   `egress_proxy._rule_verdict`: shape 2 -> `Answer`, one module per commit,
   each keeping its current refusal wording so no message changes.
5. `strict=True` readers: keep RAISING. Shape 4 is the correct answer at the
   boundary where the caller must decide, and `Answer` is what a caller that
   has decided returns upward. Do not convert the raise into `Unanswered` at
   the point of the read; convert it where the answer is RETURNED.

## What not to do

* Do not make `Unanswered` falsy AND silent: a caller that logs it must be
  able to print the reason, and one that does not log it still fails closed.
* Do not add a `problem`-style attribute to another builtin on the way.
* Do not migrate two shapes in one commit: the tests that pin each refusal's
  wording are what makes the move reviewable.
