"""The characterization tables the repl split is verified against.

The move of the fresh-turn, shell-escape and block-reading helpers out of
``repl.py`` is bound by one sentence: nothing observable changes. That is only
measurable if the SAME code produces the table on the base and on the branch,
so the table lives here -- one implementation, driven against whichever module
namespace it is given.

Why a module under ``tests/`` and not a function in the product: a
``characterization()`` shipped in ``repl_fresh`` would have no caller outside
the suite, and dead code in the product is what this package is trying to
remove, not add.

Why a namespace argument: on the base commit the names live on
``delfin.agent.repl``; after the move the same objects live on
``repl_fresh``/``repl_shell`` and ``repl`` re-exports them. Passing the module
in lets one table be recorded from the base and replayed against the branch,
and it makes the test a measurement of the new module rather than of an
import that happens to still resolve.

Hierarchy: ``repl_fresh``/``repl_shell`` are imported lazily inside the
functions, so this file imports cleanly on a tree that does not have them yet
(it must, to record the golden on the base).
"""
from __future__ import annotations

import json


# ---------------------------------------------------------------------------
# the fresh-turn group
# ---------------------------------------------------------------------------

class _Client:
    def __init__(self, summary: dict) -> None:
        self._summary = summary

    def _open_task_state(self) -> dict:
        return self._summary


class _Engine:
    """One fake engine shape per history, covering every branch of the hook.

    ``estimates`` is a QUEUE: each read of the estimator takes the next value
    and the last repeats. ``_compact_to_fit`` reads the size once to decide
    the context is over budget and again after compacting, so only a size that
    actually changes can show whether the compacted context fits.

    ``_compact_history`` (leading underscore) is the name ``_compact_to_fit``
    looks for, and the result is judged by ``last_compaction_info`` changing to
    a summary kind -- both are reproduced here exactly.
    """

    def __init__(self, spec: dict) -> None:
        self.messages = [{"role": "user", "content": "x" * spec["chars"]}
                         for _ in range(spec["n"])]
        self.session_id = spec.get("session_id", "")
        self.token_usage = dict(spec.get("token_usage")
                                or {"input": 0, "output": 0})
        if "context_budget" in spec:
            self.context_budget = spec["context_budget"]
        window = spec.get("context_window")
        if window is not None:
            self.context_window_tokens = window
        values = list(spec.get("estimates") or [])
        self.estimate_reads: list[int] = []

        def _next_estimate() -> int:
            i = len(self.estimate_reads)
            value = values[min(i, len(values) - 1)]
            self.estimate_reads.append(value)
            return value
        if values:
            if spec.get("estimate") == "public":
                self.estimate_context_tokens = _next_estimate
            else:
                self._estimate_context_tokens = _next_estimate
        elif spec.get("estimate") == "raises":
            def _boom():
                raise RuntimeError("estimator broken")
            self._estimate_context_tokens = _boom
        self.start_fresh = False
        self._archived = None
        self.last_compaction_info = None
        if spec.get("compaction"):
            kind = spec["compaction"].get("kind")

            def _compact(force: bool = False, **_kw) -> str:
                self.last_compaction_info = {"kind": kind, "force": force}
                return str(kind)
            if spec.get("compaction_raises"):
                def _compact_boom(force: bool = False, **_kw):
                    raise RuntimeError("summariser broken")
                self._compact_history = _compact_boom
            else:
                self._compact_history = _compact
        if spec.get("tasks") is not None:
            self.client = _Client(spec["tasks"])
        elif spec.get("broken_tasks"):
            class _Broken:
                def _open_task_state(self):
                    raise RuntimeError("store unreadable")
            self.client = _Broken()


HISTORIES: list[dict] = [
    # -- under budget: the prompt comes back untouched, nothing archived
    dict(name="under_budget", n=1, chars=40, context_budget=1_000),
    # -- over budget, no compaction available: the fresh start fires
    dict(name="over_budget_plain", n=40, chars=200, context_budget=1_000),
    dict(name="over_budget_with_tasks", n=40, chars=200, context_budget=1_000,
         tasks={"state": "open",
                "in_progress": [{"id": 1, "subject": "Write the split"}],
                "pending": [{"id": 2, "subject": "Run the suites"}],
                "blocked": [{"id": 3, "subject": "Await review",
                             "blocked_reason": "queue"}]}),
    # A subject over 160 chars and a reason over 120 are cut; the row without
    # a subject is skipped. Both bounds are lines in _OpenTasksBlock.render.
    dict(name="tasks_are_bounded", n=40, chars=200, context_budget=1_000,
         tasks={"state": "open",
                "in_progress": [{"id": 1, "subject": "S" * 200}],
                "pending": [{"id": 2}],
                "blocked": [{"id": 3, "subject": "blocked one",
                             "blocked_reason": "R" * 200}]}),
    dict(name="more_than_six_rows", n=40, chars=200, context_budget=1_000,
         tasks={"state": "open",
                "in_progress": [{"id": i, "subject": f"task {i}"}
                                for i in range(1, 10)],
                "pending": [], "blocked": []}),
    dict(name="tasks_but_no_task_rows", n=40, chars=200, context_budget=1_000,
         tasks={"state": "none", "in_progress": [], "pending": [],
                "blocked": []}),
    dict(name="broken_task_store", n=40, chars=200, context_budget=1_000,
         broken_tasks=True),
    # -- a 0 budget disables the hook entirely
    dict(name="budget_zero_disables", n=40, chars=200, context_budget=0),
    # -- no budget on the engine: the window, capped by the operator default
    dict(name="window_below_default", n=40, chars=200, context_window=200),
    dict(name="window_above_default", n=40, chars=200, context_window=10 ** 9),
    # -- the estimators are duck-typed: public, underscored and raising
    dict(name="public_estimator", n=3, chars=10, context_budget=1_000,
         estimate="public", estimates=[5_000]),
    dict(name="underscored_estimator", n=3, chars=10, context_budget=1_000,
         estimates=[5_000]),
    dict(name="estimator_raises", n=2, chars=8, context_budget=1_000,
         estimate="raises"),
    # -- compaction that succeeds and fits: the prompt is kept
    dict(name="compaction_fits", n=3, chars=10, context_budget=1_000,
         estimate="public", estimates=[5_000, 10],
         compaction={"kind": "summary"}),
    # -- compaction that runs but still does not fit: the fresh start follows
    dict(name="compaction_does_not_fit", n=3, chars=10, context_budget=1_000,
         estimate="public", estimates=[5_000, 5_000],
         compaction={"kind": "summary"}),
    # -- a trim-only compaction does not count as a compaction
    dict(name="compaction_trim_only", n=3, chars=10, context_budget=1_000,
         estimate="public", estimates=[5_000, 10],
         compaction={"kind": "trim"}),
    # -- a compaction that raises is no compaction
    dict(name="compaction_raises", n=3, chars=10, context_budget=1_000,
         estimate="public", estimates=[5_000, 10],
         compaction={"kind": "summary"}, compaction_raises=True),
    # -- a task_state handed in by the caller is rendered instead of the store
    dict(name="caller_supplied_task_state", n=40, chars=200,
         context_budget=1_000, broken_tasks=True),
]


class _TaskState:
    """The duck type ``fresh_context_for_turn`` documents: anything with
    ``render()``. One case hands its own in, to cover the branch where the
    caller passes a task state and the store is never consulted."""

    def __init__(self, text: str = "", *, raises: bool = False) -> None:
        self._text = text
        self._raises = raises

    def render(self) -> str:
        if self._raises:
            raise RuntimeError("task state unreadable")
        return self._text


def fresh_table(ns) -> list[dict]:
    """``prepare_fresh_turn`` over every history, twice per engine.

    The second call records that the hook is not one-shot in any way the move
    could lose (the estimator queue has run out, so it repeats its last value).
    """
    out = []
    for spec in HISTORIES:
        engine = _Engine(spec)
        task_state = None
        if spec["name"] == "caller_supplied_task_state":
            task_state = _TaskState("  - [in_progress] handed in by the caller  ")
        try:
            msg = ns.prepare_fresh_turn(engine, "go on", task_state=task_state)
        except Exception as exc:                    # never expected; recorded
            msg = f"<raised {type(exc).__name__}>"
        try:
            again = ns.prepare_fresh_turn(engine, "and again")
        except Exception as exc:
            again = f"<raised {type(exc).__name__}>"
        out.append({
            "name": spec["name"],
            "message": msg,
            "again": again,
            "start_fresh": bool(getattr(engine, "start_fresh", False)),
            "archived": (len(engine._archived)
                         if isinstance(engine._archived, list) else None),
            "estimate_reads": list(engine.estimate_reads),
        })
    return out


def fresh_edges(ns) -> list[dict]:
    """The branches of the fresh group a budget decision cannot reach."""
    out = []

    class _UsageEngine:
        pass
    for label, value in (("dict", {"input": 7, "output": 9}),
                         ("empty", {}),
                         ("none", None),
                         ("missing", "absent"),
                         ("strings", {"input": "3", "output": None})):
        engine = _UsageEngine()
        if label != "missing":
            engine.token_usage = value
        out.append({"name": f"usage_{label}", "usage": list(ns._usage(engine))})

    # _resolve_fresh_budget: each of the three sources, in order.
    class _B:
        def __init__(self, **kw):
            for k, v in kw.items():
                setattr(self, k, v)
    for label, engine, given in (
            ("option_wins", _B(context_budget=500), 900),
            ("engine_next", _B(context_budget=500), None),
            ("default_last", _B(), None),
            ("window_caps", _B(context_window_tokens=131_072), None),
            ("window_larger_than_default", _B(context_window_tokens=10 ** 9), None),
            ("window_zero_ignored", _B(context_window_tokens=0), None),
            ("option_zero_disables", _B(context_budget=500), 0),
    ):
        out.append({"name": f"budget_{label}",
                    "value": ns._resolve_fresh_budget(given, engine)})

    # fresh_context_for_turn: at, over, no tasks, a broken render, a block.
    class _Eng:
        def __init__(self, tokens):
            self.estimate_context_tokens = lambda: tokens
    for label, tokens, ts, block in (
            ("at_budget", 1_000, _TaskState("TASK"), ""),
            ("over_budget", 1_001, _TaskState("TASK"), ""),
            ("over_no_tasks", 2_000, None, ""),
            ("over_broken_render", 2_000, _TaskState(raises=True), ""),
            ("over_working_state", 2_000, _TaskState("TASK"), "  WS  "),
    ):
        out.append({"name": f"ctx_{label}", "message":
                    ns.fresh_context_for_turn(_Eng(tokens), ts,
                                              token_budget=1_000,
                                              working_state_block=block)})

    # _archive_cut_history: the setter shape, the _archived slot, a broken one.
    class _Setter:
        def __init__(self):
            self.seen = None

        def cut_history(self, history):
            self.seen = list(history)

    class _Slot:
        pass

    class _Broken:
        def cut_history(self, history):
            raise RuntimeError("no")

    for label, engine in (("setter", _Setter()), ("slot", _Slot()),
                          ("broken", _Broken())):
        try:
            ns._archive_cut_history(engine, [1, 2, 3])
            ok = True
        except Exception:
            ok = False
        out.append({"name": f"archive_{label}", "raised": not ok,
                    "seen": getattr(engine, "seen", None),
                    "archived": getattr(engine, "_archived", None)})

    # _context_tokens: the char/4 fallback and its edge shapes.
    class _Fallback:
        def __init__(self, messages):
            self.messages = messages
    for label, engine in (
            ("fallback", _Fallback([{"content": "x" * 400}])),
            ("fallback_no_messages", _Fallback(None)),
            ("fallback_non_dict", _Fallback(["not a dict", {"content": 5}])),
            ("fallback_empty", _Fallback([])),
    ):
        out.append({"name": f"ctxtok_{label}", "value": ns._context_tokens(engine)})

    # open_tasks_for_fresh_start: no client, a non-dict, a closed store.
    for label, engine in (
            ("no_client", _UsageEngine()),
            ("not_open", _UsageEngine.__new__(_UsageEngine)),
    ):
        if label == "not_open":
            engine.client = _Client({"state": "closed"})
        out.append({"name": f"tasks_{label}",
                    "value": ns.open_tasks_for_fresh_start(engine) is not None})
    return out


# ---------------------------------------------------------------------------
# the shell-escape group
# ---------------------------------------------------------------------------

#: Every shape an executor can hand back: the API client's envelopes, the two
#: the docstrings name, the non-JSON answers, the oversized one.
SHELL_PAYLOADS: list[object] = [
    "",                                                     # nothing came back
    "plain text, not an envelope",                          # not JSON
    '{"stdout": "ok\\n", "stderr": "", "exit_code": 0}',     # success
    '{"stdout": "", "stderr": "boom\\n", "exit_code": 1}',   # failure on stderr
    '{"exit_code": 1, "stdout": "", "stderr": "", "error": "denied by the gate"}',
    '{"error": "the sandbox could not be applied", "exit_code": null}',
    '{"stdout": "a\\nb\\n", "stderr": "warn\\n", "exit_code": 2}',
    '{"stdout": "x", "exit_code": "not-an-int"}',
    '["not", "a", "dict"]',
    "null",
    "\x1b[31mred\x1b[0m\x07 control chars",                  # stripped on both
    "\n".join(str(i) for i in range(300)),                   # over the 200 cap
]


class _ShellEngine:
    def __init__(self, payload: object, *,
                 raises: Exception | None = None) -> None:
        self._payload = payload
        self._raises = raises

    def run_gated_bash(self, command: str):
        if self._raises is not None:
            raise self._raises
        return self._payload


class _NoGateEngine:
    """A backend with no gate at all -- the branch both functions name."""


def shell_table(ns) -> list[dict]:
    engines = [(_ShellEngine(p), f"payload[{i}]")
               for i, p in enumerate(SHELL_PAYLOADS)]
    engines += [
        (_ShellEngine("", raises=RuntimeError("executor exploded")), "raises"),
        (_NoGateEngine(), "no_gate"),
    ]
    out = []
    for engine, label in engines:
        out.append({
            "engine": label,
            "lines": ns.shell_escape(engine, "git status"),
            "result": ns.shell_escape_result(engine, "git status"),
            "empty_command_lines": ns.shell_escape(engine, "  "),
            "empty_command_result": ns.shell_escape_result(engine, ""),
        })
    return out


def block_table(ns) -> list[dict]:
    """``read_block``/``_fit_to_width``/``_is_a_note``, one case per branch."""
    out = []

    def reader(*lines):
        it = iter(lines)
        return lambda _prompt="": next(it)

    out.append({"name": "block_fence",
                "value": ns.read_block(reader('"""', "a", "b", '"""'))})
    # A continuation is a line ENDING in one backslash. chr(92) keeps the
    # literal readable and identical to what a terminal would deliver.
    out.append({"name": "block_backslash",
                "value": ns.read_block(
                    reader("do this " + chr(92), "and that"))})
    out.append({"name": "block_plain",
                "value": ns.read_block(reader("just this"))})
    out.append({"name": "block_empty_fence",
                "value": ns.read_block(reader('"""', '"""'))})

    # Each pair is (the text, what the rule must answer). The recorded value
    # is the FUNCTION's answer over the text, so a move that inverted the rule
    # would change the table; passing the expectation as the input would
    # record `_is_a_note(True)` and prove nothing.
    for text, expected in (("# a note", True), ("#", False), ("#  ", False),
                           ("# one\n# two", False), ("# one\ntext", False),
                           ("plain", False), ("", False),
                           ("  # indented", False)):
        out.append({"name": f"note_{text!r}",
                    "value": ns._is_a_note(text),
                    "expected": expected})

    for label, text, width in (
            ("fits", "abcdef", 10),
            ("cut", "abcdefghij", 5),
            ("zero_width", "abc", 0),
            ("one_column", "abc", 1),
            ("empty", "", 5),
            ("emoji", "\U0001f600" * 6, 5),
            ("sgr_kept", "\x1b[31mred\x1b[0m", 10),
            ("sgr_cut", "\x1b[31mred and more\x1b[0m", 4),
    ):
        out.append({"name": f"fit_{label}",
                    "value": ns._fit_to_width(text, width)})
    return out


def dump(path, ns) -> None:
    """Write all four tables from ``ns`` -- the recorder's only entry point."""
    payload = {
        "surface": sorted(n for n in dir(ns) if not n.startswith("__")),
        "fresh": fresh_table(ns),
        "shell": shell_table(ns),
        "edges": {"fresh": fresh_edges(ns), "blocks": block_table(ns)},
    }
    from pathlib import Path
    Path(path).mkdir(parents=True, exist_ok=True)
    # One line per file: these are machine-read tables, and a pretty-printed
    # copy spends 1200 lines of diff on whitespace. `sort_keys` keeps the
    # output byte-stable so a re-record that changes nothing writes nothing.
    for name, value in payload.items():
        (Path(path) / f"{name}.json").write_text(
            json.dumps(value, sort_keys=True, separators=(",", ":")) + "\n",
            encoding="utf-8")
