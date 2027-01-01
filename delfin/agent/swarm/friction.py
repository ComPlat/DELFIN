"""What the members of a wave ran into, counted, so the agents can be tuned
from counts rather than from impressions.

``delfin.agent.friction_report`` reads this machine's audit log and turn
metrics, which carry every refusal but not who in which wave met it, nor
the waits, retries, stalls and hints that only the session's own stream
shows. This reads the members' stream-json logs and their real runs:

  denial      a refused action, by tool and reason code
  stall       the progress watchdog's class (model-wait, gate-queue, ...)
  api_retry   a transient endpoint error, by its kind
  slot_wait   slot_timeout   no_first_byte   waiting for the endpoint
  hint        a correction the tools gave (shell, background, repeat, ...)
  budget      refusal     context     nudge     model     cache    notices
  stop        a run that did not end ``done`` (with its error)
  end         every run's end, with its tool calls (the denominator)
  crash       a traceback in the log; ``warning`` a SyntaxWarning and the like

``report`` groups them by kind and code, and per model as a rate per 100
tool calls. Details pass the bug-report redactor and lose home paths.

``report`` reads every log whole, which is fine for a person asking and not
for a pass every minute. The tick therefore keeps a running ledger:
``sweep`` reads each log from the byte the last sweep stopped at and appends
what is new to ``<root>/.friction.jsonl``, and ``write_report`` groups that
ledger into ``<root>/friction.json`` at most once an hour. Until 2026-11-25
nothing ran any of this unattended, so the counts existed only when someone
thought to ask.
"""
from __future__ import annotations

import collections
import json
import os
import re
import stat
import time
from pathlib import Path

from . import wave

_NOTICES = [
    (r"waiting for a slot on", ("slot_wait", "endpoint_slot")),
    (r"^\s*stall: ", None),                          # repeats the stall event
    (r"auto-continue|Action watcher answers again", None),
    (r"Transient API error \((\w+)\)", ("api_retry", 1)),
    (r"Waited \d+ s for a local slot .*\((\w+)\)", ("slot_timeout", 1)),
    (r"No byte from the endpoint .*\((\w+)\)", ("no_first_byte", 1)),
    (r"\[Shell\]", ("hint", "shell")),
    (r"\[Background command\]", ("hint", "background")),
    (r"\[repeat\]", ("hint", "repeat")),
    (r"\[exists first\]", ("hint", "exists_first")),
    (r"^\s*\[git\] \d+ tracked files? changed and not committed", ("hint", "git_uncommitted")),
    (r"This session's work is in", ("hint", "work_dir")),
    (r"Plan mode is on", ("refusal", "plan_mode")),
    (r"Run budget (reached|exhausted)", ("budget", "run_budget")),
    (r"Action watcher down", ("watcher", "classifier_down")),
    (r"building its cache", ("cache", "first_turn_build")),
    (r"open task\(s\)", ("stop", "open_tasks")),
    (r"Context compacted", ("context", "compacted")),
    (r"announced an action", ("nudge", "announced_action")),
    (r"\[deliverable\] \d+% of this turn's budget", ("nudge", "deliverable")),
    (r"\[empty turn\]", ("model", "empty_turn")),
]

#: The retry ladder's last rung, read off its own line. The round is on its
#: final attempt, so the next refusal ends the turn -- and a swarm that keeps
#: launching members onto that endpoint pays the whole ladder for nothing
#: (measured 2026-12-04: 27 members gave up after 7/7 while two other models
#: sat at 0 %). A table entry cannot decide this: the attempt and the ceiling
#: are two groups that have to be COMPARED, which ``_classify`` does not do.
_RETRY_TAIL = re.compile(r"retrying (\d+)/(\d+)")
_STDERR = [
    (r"permission mode \w+ from --permission-mode", None),
    (r"SyntaxWarning", ("warning", "SyntaxWarning")),
    (r"request-head invariants broken", ("warning", "request_head_invariant")),
]


def _redact(text: str) -> str:
    try:
        from delfin.agent.bug_report import redact_for_report
        text = redact_for_report(text)[0]
    except Exception:
        text = re.sub(r"[A-Za-z0-9_\-]{32,}", "<long>", text)
    return re.sub(r"\s+", " ", re.sub(r"/home/[^/\s\"'`]*", "<home>", text)).strip()[:240]


def _classify(table, text):
    for pat, out in table:
        m = re.search(pat, text)
        if m:
            if out is None:
                return None
            kind, code = out
            return kind, (m.group(1) if code == 1 else code)
    return "", ""


def records(lines: list[str], root: str = ""):
    """``(kind, code, detail)`` for every friction in a stream-json log.
    ``root`` is the member's worktree (paths in its calls are read against it)."""
    i = 0
    while i < len(lines):
        line = lines[i].strip()
        i += 1
        if not line:
            continue
        if line.startswith("{"):
            try:
                e = json.loads(line)
            except ValueError:
                continue
            t = e.get("type")
            if t == "permission_denied":
                yield "denial", f"{e.get('tool')}:{e.get('reason_code')}", e.get("text") or ""
            elif t == "tool_use":
                # Rule-avoidance patterns, from the ONE log reader. The table
                # is gaming.py's; this loop only yields what it matches, as
                # kind "gaming" rows beside the denials. A pattern match is a
                # COUNT for a person to read, never a block: the gate decided
                # this call in its own code, here it is only already-decided
                # text being read for what it shows.
                # A call the table cannot read is named (kind "coverage")
                # and the sweep goes on: one malformed entry must not stop
                # every later line, and every later pass, from being counted.
                from . import gaming
                try:
                    got = gaming.call_patterns(str(e.get("name") or ""),
                                               e.get("input"), root=root)
                except Exception as exc:               # noqa: BLE001
                    got = []
                    yield "coverage", "gaming_pattern_error", type(exc).__name__
                for code, detail in got:
                    yield "gaming", code, detail
            elif t == "stall":
                yield "stall", str(e.get("class")), f"{float(e.get('duration_s') or 0):.0f} s"
            elif t == "notice":
                text = e.get("text") or ""
                c = _classify(_NOTICES, text)
                if c is None:
                    continue
                kind, code = c
                if not kind:
                    kind, code = "notice", re.sub(r"\d+", "N", text.strip())[:50]
                yield kind, code, text
                # The same line, read once more for the retry ladder: a
                # ``retrying 7/7`` is the endpoint refusing the last attempt
                # as well, which the ``api_retry`` count does not distinguish
                # -- and that distinction is what says a member is about to
                # end for the endpoint's reasons rather than the wave's.
                tail = _RETRY_TAIL.search(text)
                if tail and tail.group(1) == tail.group(2):
                    yield "giveup", "last_attempt", text
            elif t == "result":
                stop = e.get("stop_reason") or "none"
                calls = e.get("tool_calls")
                n = len(calls) if isinstance(calls, list) else int(calls or 0)
                yield "end", stop, f"tool_calls={n}"
                if stop != "done" or e.get("error"):
                    yield "stop", stop, e.get("error") or ""
            continue
        if line.startswith("Traceback (most recent call last)"):
            exc = ""
            while i < len(lines):
                s = lines[i].rstrip()
                i += 1
                if s and not s[0].isspace():
                    exc = s.strip()
                    break
            yield "crash", exc.split(":")[0] or "unknown", exc
            continue
        c = _classify(_STDERR, line)
        if c and c[0]:
            yield c[0], c[1], line


def collect(run_names: list[str] | None = None) -> list[dict]:
    """Every friction record of the runs (default: all), from the members'
    logs and their real runs."""
    out = []
    for run in run_names if run_names is not None else wave.runs():
        for tid, a in wave.load_state(run)["agents"].items():
            model = str((a.get("task") or {}).get("model") or "")
            from . import member_files
            wt = Path(a["worktree"])
            # The member's log is the harness's file; the real-run logs lie in
            # the member's worktree and are read through member_files.
            sources = [(lambda p=Path(a["log"]): p.read_text(errors="replace"), "member")]
            sources += [(lambda rel=rel: member_files.read_text(wt, rel),
                         _SRC_REALRUN + Path(rel).stem)
                        for rel in member_files.list_files(wt, "scratch/realrun", "*.jsonl")]
            for read, src in sources:
                try:
                    lines = read().splitlines()
                except OSError:
                    continue
                for kind, code, detail in records(lines, str(a.get("worktree") or "")):
                    out.append({"run": run, "id": tid, "model": model, "src": src,
                                "kind": kind, "code": _redact(str(code))[:60],
                                "detail": _redact(str(detail))})
    return out


def group(recs: list[dict], top: int = 30) -> dict:
    """The records grouped: by reason (count, members, an example) and per
    model (rates per 100 tool calls)."""
    groups: dict = collections.defaultdict(list)
    for r in recs:
        if r["kind"] != "end":
            groups[(r["kind"], r["code"])].append(r)
    by_reason = [{"kind": k, "code": c, "count": len(rs),
                  "members": len({(r["run"], r["id"]) for r in rs}),
                  "example": next((r["detail"] for r in rs if r["detail"]), "")[:160]}
                 for (k, c), rs in sorted(groups.items(), key=lambda kv: -len(kv[1]))[:top]]
    per_model: dict = collections.defaultdict(collections.Counter)
    calls: collections.Counter = collections.Counter()
    for r in recs:
        per_model[r["model"]][r["kind"]] += 1
        if r["kind"] == "end":
            m = re.search(r"tool_calls=(\d+)", r["detail"])
            calls[r["model"]] += int(m.group(1)) if m else 0
    models = []
    for model, c in sorted(per_model.items(), key=lambda kv: -kv[1]["end"]):
        n = calls[model]
        rate = (lambda k: round(100 * c[k] / n, 1)) if n else (lambda k: None)
        models.append({"model": model or "?", "runs_ended": c["end"], "tool_calls": n,
                       **{f"{k}_per_100": rate(k) for k in ("denial", "api_retry", "stall", "hint")},
                       "crashes": c["crash"]})
    ends = collections.Counter(r["code"] for r in recs if r["kind"] == "end")
    return {"records": len(recs), "by_reason": by_reason, "per_model": models,
            "ended": dict(ends.most_common())}


def report(run_names: list[str] | None = None, top: int = 30) -> dict:
    """The records of the runs grouped: by reason (count, members, an
    example) and per model (rates per 100 tool calls).

    Reads every member log whole, so it is a person's or a tool's command,
    not something the tick runs every minute: the tick keeps the running
    ledger below (:func:`sweep`) and groups it with :func:`group`."""
    return group(collect(run_names), top)


# -- the running ledger the tick keeps -------------------------------------------------

#: How a ledger line's source is named. ``collect`` calls a member's own log
#: ``member``; the ledger adds the member, because a line that only says
#: "member" cannot be traced back to the log it came from.
_SRC = "member:"

#: The prefix of a REAL-RUN probe's log, which the sweep reads beside the
#: member's own (``_sources``). A consumer that judges a model from saturation
#: evidence has to tell the two apart: a probe runs a member against a failure
#: on purpose, so its lines measure the test, not the model.
_SRC_REALRUN = "realrun:"

#: How many ledger lines the once-an-hour report keeps. Each line is one
#: friction record (a few hundred bytes); 50k lines is a few MB, which holds
#: weeks of waves while keeping the file the report re-reads bounded.
_LEDGER_KEEP_LINES = 50_000

#: The most one sweep reads of one log per pass: the cap ``member_files``
#: puts on a member's file (the largest real-run log measured is 451 KB).
_SWEEP_CAP = 64 * 1024 * 1024


def _ledger_path() -> Path:
    return wave.root() / ".friction.jsonl"


def _cursor_path() -> Path:
    return wave.root() / ".friction.cursor.json"


def _load_cursor() -> dict:
    try:
        cur = json.loads(_cursor_path().read_text())
        return cur if isinstance(cur, dict) else {}
    except (OSError, ValueError):
        return {}


def _replace_private(tmp: Path, p: Path) -> None:
    """Move *tmp* onto *p* so the result is readable by its owner only.

    The ledger, the cursor and the report sit beside the wave state, and the
    ledger carries member log excerpts: a world-readable copy in a shared
    waves root is other accounts' reading matter. DELFIN's other writers of
    this kind (attention.py, audit_log.py, approval_code.py) create 0o600.
    """
    os.replace(tmp, p)
    try:
        os.chmod(p, 0o600)
    except OSError:
        pass


def _save_cursor(cur: dict) -> None:
    p = _cursor_path()
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_name(f"{p.name}.{os.getpid()}.tmp")
    tmp.write_text(json.dumps(cur))
    _replace_private(tmp, p)


def _sources(run: str, tid: str, a: dict) -> list[tuple[Path, str]]:
    """The member's own log, then its real-run logs."""
    out = [(Path(a["log"]), f"{_SRC}{run}/{tid}")]
    try:
        wt = Path(a.get("worktree") or "")
    except TypeError:
        return out
    if wt.is_dir():
        # Through member_files: no link below the member's tree is followed
        # (a linked scratch/realrun listed a harness directory, 2026-11-29).
        from . import member_files
        out += [(wt / rel, _SRC_REALRUN + Path(rel).stem)
                for rel in member_files.list_files(wt, "scratch/realrun", "*.jsonl")]
    return out


def _open_source(path: Path, a: dict) -> int:
    """A read descriptor on one source: the member's own log opened as the
    harness's file, a real-run log opened through ``member_files`` (below
    the worktree, no link followed, a regular file). The caller closes it."""
    wt = Path(a.get("worktree") or "")
    if str(wt) and str(path).startswith(str(wt) + os.sep):
        from . import member_files
        return member_files.open_read(wt, os.path.relpath(str(path), str(wt)))
    return os.open(str(path), os.O_RDONLY | os.O_CLOEXEC)


def sweep(run_names: list[str] | None = None, *, now: float | None = None) -> dict:
    """Append what is new since the last sweep to ``<root>/.friction.jsonl``.

    Each member log is read from the byte the last sweep stopped at, not
    from the top: the tick calls this every pass, and re-reading every log
    of every run each time is what made an unattended count impossible.
    The cursor is written only after the lines reached the ledger, and a
    record that cannot be written leaves the cursor where it was, so the
    next sweep reads that stretch again rather than losing it.

    The ledger is the host's (one file over every run under the root), not
    per run: the per-model rates are across runs, and the root can hold a
    dozen runs whose friction is one picture.

    A stopped member's log is final; a running one's grows as it writes, and
    a line only half written is left for the next pass (the cursor stops at
    the last newline). A log that shrank -- a member resumed onto the same
    path -- is read again from the top, so its second life is counted too.

    ``now`` is the clock the rows are stamped with, and it is the CALLER's:
    a decision that reads this ledger for one interval has to be able to say
    which interval a row lands in, and a stamp taken from a second reading of
    ``time.time()`` -- or rounded to a tenth as it was -- lands either side of
    that decision's own clock (measured 2026-12-05: four give-ups counted in
    the first tick or the second depending on the fractional second). Default
    is this function's own clock, which is what a caller that is not deciding
    an interval wants.

    Returns ``{"appended": n, "sources": n}``.
    """
    runs = run_names if run_names is not None else wave.runs()
    if not runs:
        return {"appended": 0, "sources": 0}
    with wave._flock(wave.root() / ".friction.lock"):
        cur = _load_cursor()
        new: dict = {}
        n_src = 0
        for run in runs:
            for tid, a in wave.load_state(run)["agents"].items():
                for path, src in _sources(run, tid, a):
                    key = str(path)
                    n_src += 1
                    try:
                        fd = _open_source(path, a)
                    except OSError:
                        continue
                    try:
                        size = os.fstat(fd).st_size
                        start = cur.get(key)
                        start = int(start) if isinstance(start, (int, float)) else 0
                        rewritten = start > size       # rewritten, not appended
                        if rewritten:
                            start = 0
                        if start == size:
                            continue
                        os.lseek(fd, start, os.SEEK_SET)
                        # At most one cap per pass: a member writes this
                        # file, and a sparse 100 GB log costs it no disk but
                        # would cost the tick service its memory.
                        want = min(size - start, _SWEEP_CAP)
                        parts = []
                        got = 0
                        while got < want:
                            b = os.read(fd, min(1 << 20, want - got))
                            if not b:
                                break
                            parts.append(b)
                            got += len(b)
                        chunk = b"".join(parts)
                    except OSError:
                        continue
                    finally:
                        os.close(fd)
                    cut = chunk.rfind(b"\n")
                    if cut < 0 and len(chunk) >= _SWEEP_CAP:
                        # A full cap without one line end is no log line:
                        # passed over, so the next pass does not read it again.
                        new[key] = {"next": start + len(chunk), "recs": []}
                        continue
                    if cut < 0:                        # a part line: next read
                        continue                       # takes it from byte 0
                    done = chunk[:cut + 1]
                    model = str((a.get("task") or {}).get("model") or "")
                    # The sweep's own clock, not the member's: a log line
                    # carries no timestamp, and a window can only be measured
                    # from when the line REACHED the ledger. ``read_ledger``
                    # and ``capacity`` name the same field. Not rounded: a
                    # stamp rounded to a tenth lands one side or the other of
                    # the interval it was taken for, which is exactly the
                    # nondeterminism this parameter removes.
                    stamp = time.time() if now is None else float(now)
                    # A log shorter than what was already read: the member
                    # (who writes it) rewrote it -- named, so a count that
                    # shrank is not read as a clean stretch.
                    lost = ([{"run": run, "id": tid, "model": model, "src": src,
                              "t": stamp, "kind": "coverage", "code": "log_rewritten",
                              "detail": ""}] if rewritten else [])
                    new[key] = {"next": start + len(done),
                                "recs": lost + [{"run": run, "id": tid, "model": model, "src": src,
                                          "t": stamp,
                                          "kind": k, "code": _redact(str(c))[:60],
                                          "detail": _redact(str(d))}
                                         for k, c, d in records(done.decode("utf-8", "replace")
                                                                 .splitlines(),
                                                                str(a.get("worktree") or ""))]}
        appended = 0
        led = _ledger_path()
        led.parent.mkdir(parents=True, exist_ok=True)
        # Created owner-only, and an older world-readable ledger is corrected:
        # the records quote member logs (see _replace_private).
        fd = os.open(str(led), os.O_WRONLY | os.O_CREAT | os.O_APPEND, 0o600)
        with os.fdopen(fd, "a") as fh:
            try:
                if stat.S_IMODE(os.fstat(fh.fileno()).st_mode) != 0o600:
                    os.fchmod(fh.fileno(), 0o600)
            except OSError:
                pass
            for key, e in new.items():
                for r in e["recs"]:
                    fh.write(json.dumps(r, default=str) + "\n")
                fh.flush()                             # the cursor must not run
                cur[key] = e["next"]                   # ahead of the ledger
                appended += len(e["recs"])
        _save_cursor({k: v for k, v in cur.items()
                      if Path(k).exists() or k in new})
        return {"appended": appended, "sources": n_src}


def _prune_ledger(keep: int = _LEDGER_KEEP_LINES) -> int:
    """Keep the ledger's last *keep* lines; return how many were dropped.

    The ledger only ever appended: every tick adds the lines its members
    wrote since the last one, and nothing removed anything. On a host running
    waves for months that is unbounded growth beside the wave state, and
    ``write_report`` re-reads the whole file. The grouped report counts what
    it has read, so dropping the oldest records bounds the file without
    losing a count already published.

    Called only from :func:`write_report` -- the once-an-hour path -- so the
    per-tick ``sweep`` stays a stat-and-append.
    """
    p = _ledger_path()
    try:
        lines = p.read_text(errors="replace").splitlines()
    except OSError:
        return 0
    if len(lines) <= keep:
        return 0
    dropped = len(lines) - keep
    tmp = p.with_name(f"{p.name}.{os.getpid()}.tmp")
    tmp.write_text("\n".join(lines[-keep:]) + "\n")
    _replace_private(tmp, p)
    return dropped


def read_ledger() -> list[dict]:
    """The ledger's records ([] when there is none)."""
    try:
        lines = _ledger_path().read_text(errors="replace").splitlines()
    except OSError:
        return []
    out = []
    for line in lines:
        try:
            r = json.loads(line)
        except ValueError:
            continue
        if isinstance(r, dict) and r.get("kind"):
            out.append(r)
    return out


def write_report(top: int = 30) -> dict:
    """Rewrite ``<root>/friction.json`` from the ledger. The tick does this
    at most once an hour; the counts stay readable while the members run.

    The ledger is pruned here too, to the last ``_LEDGER_KEEP_LINES`` lines:
    this is the only path that reads the whole file, and an append-only
    ledger beside a months-old waves root grows without bound. The counts in
    the report are cumulative as read, so a pruning pass does not reset them
    -- it bounds the file, it does not forget what was already counted.
    """
    rep = group(read_ledger(), top)
    # Gaming and denial rows are folded into per-day counts BEFORE the prune
    # (gaming.fold): the ledger holds about two days, the table a week.
    from . import gaming
    gaming.fold()
    dropped = _prune_ledger()
    p = wave.root() / "friction.json"
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_name(f"{p.name}.{os.getpid()}.tmp")
    tmp.write_text(json.dumps(rep, indent=1, default=str))
    _replace_private(tmp, p)
    out = {"path": str(p), "records": rep["records"],
           "ledger_pruned": dropped}
    # The weekly measurement table rides this path: same once-an-hour budget,
    # its own week-age gate inside measurement.weekly_hook (measurement.py:
    # yield + gaming + escapes in one table, the numbers ops reads). A failed
    # rebuild says so here, it never leaves a silently stale table.
    try:
        from . import measurement
        out["measurements"] = measurement.weekly_hook()
    except Exception as exc:                           # noqa: BLE001
        out["measurements_error"] = f"{type(exc).__name__}: {str(exc)[:160]}"
    return out
