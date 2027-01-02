"""The resume journal of a benchmark suite: one stamped result line per
finished task, and the refusal that protects it.

A benchmark run that dies at task 4 of 8 has paid for 4 tasks already.
Without a journal those 4 results exist only in memory and the resume
re-runs all 8 -- double spend, and the resumed file is a different
measurement from the interrupted one. This module writes one line per
FINISHED task as soon as it is scored, stamped with the four hashes that
decide whether a later run may reuse it:

* ``task_set`` -- the drawn/selected tasks (ids + prompts), order-free,
  via :func:`bench_nightly.task_set_version` (reused, never copied);
* ``model``    -- the model the tasks ran against;
* ``settings`` -- :func:`benchmark.effective_behaviour_settings` folded
  with this run's own ``run_args`` (repeats, backend, arm, ...): the
  settings that change what an attempt can do;
* ``code``     -- :func:`benchmark.instrument_digest` (the scorer, the
  runner, the task pack).

``--resume`` opens the journal, checks the four stamps, and skips every
task the journal already holds. A changed stamp is a REFUSAL naming the
axis that changed -- resuming a round measured with different code,
model or task set would put two measurements on one chart.

The writes are append-only through
:func:`bench_history._append_line` (O_APPEND + fsync, owner-only): the
line for a finished task is on disk BEFORE the next task starts, so a
kill cannot lose it. The reader fails CLOSED on a journal whose stamp
line is missing or unreadable (a journal that cannot be verified is not
resumed); an unparseable RESULT line past a valid stamp is skipped and
counted (a torn last line from a machine lost mid-write costs one
re-run of that task, never the whole journal).

This module exists beside ``benchmark_runner.py`` because that module
sits exactly at its size-budget ceiling (tests/fixtures/module_size_budget.txt)
and the ratchet says a module that must grow extracts code; the resume
logic is that extraction. Nothing here is a second copy: every hash is
the product's own, imported from the module that owns it.
"""

from __future__ import annotations

import dataclasses
import hashlib
import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable, Optional


#: The marker key of the journal's first line (the stamp).
STAMP_KEY = "resume_stamp"


class ResumeRefused(RuntimeError):
    """A resume may not continue from this journal. The message names
    the axis that changed, so the operator knows what moved."""


def _h(value: Any) -> str:
    """A short sha256 of one JSON-serialisable value."""
    blob = json.dumps(value, sort_keys=True, default=str,
                      ensure_ascii=False).encode("utf-8")
    return hashlib.sha256(blob).hexdigest()[:16]


def resume_stamp(*, tasks: Iterable[Any], model: str,
                 run_args: Optional[dict] = None,
                 extra_code: Iterable[Any] = ()) -> dict:
    """The four stamps of one suite, from the product's own hashes.

    ``tasks`` are the tasks THIS run would run (selection already
    applied). ``run_args`` are folded into the settings axis: repeats,
    backend and arm change what an attempt can do exactly like a
    behaviour setting does. ``extra_code`` are module files whose code
    produces the journal payload itself (the nightly side: its
    ``InstanceRecord`` lives outside the instrument digest); their
    contents fold into the code axis.
    """
    from . import benchmark as _bm
    from .bench_nightly import task_set_version as _task_set_version
    settings = dict(_bm.effective_behaviour_settings() or {})
    settings["run_args"] = dict(run_args or {})
    code = str(((_bm.instrument_digest() or {}).get("sha256")) or "")
    if extra_code:
        h = hashlib.sha256(code.encode("utf-8"))
        for p in sorted(Path(p) for p in extra_code):
            try:
                h.update(p.read_bytes())
            except OSError:
                h.update(b"<unreadable>")
            h.update(b"\0")
        code = h.hexdigest()[:16]
    return {
        "task_set": str(_task_set_version(tasks)),
        "model": str(model or ""),
        "settings": _h(settings),
        "code": code,
    }


def _check(stamp: dict, current: dict) -> None:
    """Refuse unless all four axes match; the refusal names the axis."""
    for axis in ("task_set", "model", "settings", "code"):
        old = str(stamp.get(axis, ""))
        new = str(current.get(axis, ""))
        if old != new:
            raise ResumeRefused(
                f"the {axis} changed since the journal was written "
                f"(journal {old!r} vs now {new!r}); resuming would put "
                "two measurements on one chart -- start a fresh run "
                "instead of --resume")


@dataclass
class ResumeJournal:
    """The stamped lines of one interrupted run, read and appendable.

    ``rows`` maps task id -> payload (the scored result of the suite
    side, the graded instance of the nightly side). Creation is
    explicit: :func:`open_journal` writes the stamp line when the file
    does not exist yet, so a journal that exists always says what it
    measured.
    """

    path: Path
    stamp: dict = field(default_factory=dict)
    rows: dict = field(default_factory=dict)
    skipped_lines: int = 0

    def done_ids(self) -> set:
        return set(self.rows)

    def payload_for(self, task_id: str) -> Optional[dict]:
        return self.rows.get(task_id)

    def reconstruct_result(self, payload: dict) -> Any:
        """The scored card of a stamped task, back from its journal row.

        Only the fields ``BenchmarkResult`` accepts are carried over; a
        journal written by a newer scorer with extra fields degrades to
        the card the running scorer knows instead of failing the whole
        resume (the task re-runs if its row cannot be read back).
        """
        from .benchmark import BenchmarkResult
        init_names = {f.name
                      for f in dataclasses.fields(BenchmarkResult)
                      if f.init}
        return BenchmarkResult(
            **{k: v for k, v in payload.items() if k in init_names})

    def append(self, task: Any, payload: dict) -> None:
        """Append ONE finished task's line, stamped, fsynced, now.

        Raised failures propagate: a journal that cannot hold a
        finished task must not shrug, or the resume it exists for would
        silently re-run the task.
        """
        from . import bench_history as _bh
        task_id = str(getattr(task, "id", "") or payload.get("task_id", ""))
        _bh._append_line(
            self.path,
            {"task_id": task_id, "stamp": self.stamp, "payload": payload},
            "resume row")


def _read(path: Path) -> tuple[dict, dict, int]:
    """(stamp, rows, skipped) of an existing journal. Fail closed."""
    stamp: dict = {}
    rows: dict = {}
    skipped = 0
    text = path.read_text(encoding="utf-8", errors="replace")
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        try:
            row = json.loads(line)
        except json.JSONDecodeError:
            if not stamp:
                # The stamp line itself is torn: nothing can be verified.
                raise ResumeRefused(
                    f"the resume journal {path} has no readable stamp "
                    "line; it cannot be verified and is not resumed")
            skipped += 1
            continue
        if not isinstance(row, dict):
            if not stamp:
                raise ResumeRefused(
                    f"the resume journal {path} has no stamp object on "
                    "its first line; it is not resumed")
            skipped += 1
            continue
        if STAMP_KEY in row:
            if stamp:
                # A second stamp line: the journal holds two runs.
                raise ResumeRefused(
                    f"the resume journal {path} holds more than one "
                    "stamp line; two runs share it and it is not resumed")
            stamp = dict(row.get(STAMP_KEY) or {})
            if not stamp:
                raise ResumeRefused(
                    f"the resume journal {path} carries an empty stamp; "
                    "it is not resumed")
            continue
        tid = str(row.get("task_id", "") or "")
        if not tid or not isinstance(row.get("payload"), dict):
            if not stamp:
                raise ResumeRefused(
                    f"the resume journal {path} holds a row without a "
                    "stamp or task id; it is not resumed")
            skipped += 1
            continue
        rows[tid] = dict(row["payload"])
    if not stamp:
        raise ResumeRefused(
            f"the resume journal {path} has no stamp line; a journal "
            "that does not say what it measured is not resumed")
    return stamp, rows, skipped


def open_journal(path: Path | str, *, tasks: Iterable[Any], model: str,
                 run_args: Optional[dict] = None,
                 extra_code: Iterable[Any] = ()) -> ResumeJournal:
    """Open (or create) the resume journal at ``path``.

    An existing journal is verified against the CURRENT stamps and a
    changed axis raises :class:`ResumeRefused` naming it. A new path
    gets its stamp line written before any task runs, so the file always
    says what it measures even if the run dies before the first result.
    """
    p = Path(path).expanduser()
    tasks = list(tasks)
    current = resume_stamp(tasks=tasks, model=model, run_args=run_args,
                           extra_code=extra_code)
    if p.exists():
        stamp, rows, skipped = _read(p)
        _check(stamp, current)
        jr = ResumeJournal(path=p, stamp=stamp, rows=rows,
                           skipped_lines=skipped)
    else:
        p.parent.mkdir(parents=True, exist_ok=True)
        from . import bench_history as _bh
        _bh._append_line(p, {STAMP_KEY: current}, "resume stamp")
        jr = ResumeJournal(path=p, stamp=current, rows={},
                           skipped_lines=0)
    return jr


def run_task_loop(tasks, out, *, model, backend, provider, profile_name,
                  engine_factory, max_tokens, repeats, progress,
                  on_replicate, run_once, learning_home,
                  journal=None) -> None:
    """Every task of the suite, appended to ``out`` as it is scored.

    The per-task loop of a suite, kept here -- not in benchmark_runner
    -- so the runner holds only the suite seam (lock, fingerprint,
    journal open) and the growth of the resumable run stays in the
    module the feature itself built.

    With a ``journal`` (a resumable run) a task already stamped in the
    journal is skipped and its recorded result reused verbatim; every
    newly finished task is appended to the journal BEFORE the next one
    starts, so a crash loses at most the task in flight, never a
    finished result.
    """
    from . import benchmark as _bm
    from .benchmark_runner import run_task
    for task in tasks:
        if journal is not None:
            done = journal.payload_for(str(task.id))
            if done is not None:
                out.append(journal.reconstruct_result(done))
                if progress is not None:
                    try:
                        progress(task, out[-1])
                    except Exception:
                        pass  # best-effort progress reporting
                continue
        per_task_replicate: Any | None = (
            (lambda t: (lambda i, r: on_replicate(t, i, r)))(task)
            if on_replicate is not None else None
        )
        result = run_task(
            task,
            model=model, backend=backend, provider=provider,
            profile_name=profile_name, engine_factory=engine_factory,
            max_tokens=max_tokens, repeats=repeats,
            run_once=run_once,
            on_replicate=per_task_replicate,
            learning_home=learning_home,
        )
        out.append(result)
        if journal is not None:
            journal.append(task, _bm.asdict(result))
        if progress is not None:
            try:
                progress(task, result)
            except Exception:
                pass  # best-effort progress reporting


def read_journal(path: Path | str) -> ResumeJournal:
    """Read (never create) the journal at ``path``.

    The read-only entry point: an operator or a test asks what a journal
    holds without the write side of :func:`open_journal` (no stamp line
    is ever created here). A journal that does not exist, or whose stamp
    line cannot be read, raises :class:`ResumeRefused` saying why --
    fail closed, never an empty journal pretending to be clean.
    """
    p = Path(path).expanduser()
    if not p.exists():
        raise ResumeRefused(
            f"the resume journal {p} does not exist; there is nothing "
            "to read -- run the suite first (or drop --resume)")
    stamp, rows, skipped = _read(p)
    return ResumeJournal(path=p, stamp=stamp, rows=rows,
                         skipped_lines=skipped)


__all__ = ["ResumeJournal", "ResumeRefused", "STAMP_KEY",
           "open_journal", "resume_stamp", "read_journal"]
