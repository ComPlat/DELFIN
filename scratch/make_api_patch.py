"""Emit scratch/api_client.py.patch: the classifier-outage counters (S8).

api_client.py is on the self-modification guard, so the change ships as a
patch a person applies in review. This script writes the patch only.
"""
import difflib
import pathlib

TARGET = "delfin/agent/api_client.py"
path = pathlib.Path(TARGET)
old = path.read_text()
new = old

# --- 1. the counter itself, beside the health record it extends -------------
anchor = '''def _watcher_record(perms, ok: bool, reason: str = "") -> None:'''
assert new.count(anchor) == 1, "the _watcher_record anchor moved"

counters = '''#: The shapes a watcher outage takes. Counted separately because they mean
#: different things to the person reading the session: a stalled model, a
#: model never asked (latched), a server refusing the watcher's requests, and
#: a reply that carried no decision. Held for any of them is still held, but
#: "held for a classifier outage" must be distinguishable from "held because
#: the action was judged and doubted" (S8) -- otherwise an outage reads as a
#: refusal and the operator cannot tell a proxy hiccup from a real one.
_WATCHER_OUTAGE_SHAPES = ("timeout", "latched", "429", "empty")


def watcher_outage_counts(perms) -> dict:
    """The session's outage counts by shape, newest session state, or {}.

    Never raises: an unreadable record answers {} rather than inventing
    counts. A fresh session has no counts, so the caller can tell "no outage
    yet" from "outage of a shape I did not expect".
    """
    try:
        health = getattr(perms, "classifier_health", None)
        counts = health.get("outages") if isinstance(health, dict) else None
        return dict(counts) if isinstance(counts, dict) else {}
    except Exception:
        return {}


def _watcher_outage(perms, shape: str, detail: str = "") -> None:
    """Count one outage of *shape* on the session, and record the event.

    Per session, on the permissions object (the same place ``_watcher_health``
    keeps its record), so two sessions in one process never share a count.
    Any shape is counted, including one this module does not know yet: a new
    failure kind must not be invisible in the one place an outage is read.
    Never raises -- counting must not change whether an action runs.
    """
    try:
        health = _watcher_health(perms)
        counts = health.get("outages")
        if not isinstance(counts, dict):
            counts = {}
            health["outages"] = counts
        key = str(shape or "unknown")
        counts[key] = int(counts.get(key, 0) or 0) + 1
        health["last_outage"] = key
        health["last_outage_wall"] = time.strftime("%H:%M:%S")
    except Exception:
        return
    try:
        _record_security_event(
            "classifier_outage", "classifier",
            f"{shape}{': ' + str(detail)[:120] if detail else ''}",
            blocked=False)
    except Exception:
        pass


def _watcher_failure_shape(exc: BaseException) -> str:
    """Which outage shape *exc* is: ``"429"``, ``"latched"`` or ``"timeout"``.

    The same two tests ``_classifier_retry_delay`` uses to decide how long to
    wait -- a stated rate limit or a 429 status -- so the counter and the
    retry rule can never drift into disagreeing about what a rate limit is.
    """
    status = getattr(exc, "status_code", None)
    if status == 429 or "ratelimit" in type(exc).__name__.lower():
        return "429"
    text = str(exc or "").lower()
    if "latched" in text:
        return "latched"
    return "timeout"


'''
new = new.replace(anchor, counters + anchor, 1)

# --- 2. count a latched model (the skip that was never a call) -------------
latch_old = '''                _reasons.append("down" if health.get("down") else "stalled")
                failed.extend(_reasons)
                raise TimeoutError("model latched this turn")'''
assert new.count(latch_old) == 1, "the latch anchor moved"
latch_new = '''                _reasons.append("down" if health.get("down") else "stalled")
                failed.extend(_reasons)
                _watcher_outage(perms, "latched",
                                "down" if health.get("down") else "stalled")
                raise TimeoutError("model latched this turn")'''
new = new.replace(latch_old, latch_new, 1)

# --- 3. count a timeout and an empty reply ---------------------------------
timeout_old = '''                if worker.is_alive():
                    state.setdefault("stalled_models", set()).add(model)
                    _reasons.append("timeout")
                    break  # this model timed out; no verdict'''
assert new.count(timeout_old) == 1, "the timeout anchor moved"
timeout_new = '''                if worker.is_alive():
                    state.setdefault("stalled_models", set()).add(model)
                    _reasons.append("timeout")
                    _watcher_outage(perms, "timeout", model)
                    break  # this model timed out; no verdict'''
new = new.replace(timeout_old, timeout_new, 1)

exc_old = '''                    _reasons.append(type(box["exc"]).__name__)
                    failed.extend(_reasons)'''
assert new.count(exc_old) == 1, "the exception anchor moved"
exc_new = '''                    _reasons.append(type(box["exc"]).__name__)
                    failed.extend(_reasons)
                    _watcher_outage(perms, _watcher_failure_shape(box["exc"]),
                                    f"{model}: {box['exc']}")'''
new = new.replace(exc_old, exc_new, 1)

# --- 4. an empty reply is an outage shape too ------------------------------
empty_old = '''        watcher_failed = bool(failed) or reason.startswith(_ac.ERROR_PREFIX)'''
assert new.count(empty_old) == 1, "the watcher_failed anchor moved"
empty_new = '''        watcher_failed = bool(failed) or reason.startswith(_ac.ERROR_PREFIX)
        if watcher_failed and str(reason).startswith(_ac.ERROR_PREFIX) \\
                and "empty" in str(reason).lower():
            # A reply arrived and carried no decision (a budget cut, a stalled
            # endpoint): its own shape, not a timeout on our side.
            _watcher_outage(perms, "empty", str(reason)[:120])'''
new = new.replace(empty_old, empty_new, 1)

# --- 5. the status line says the counts -----------------------------------
status_old = '''        tail = (f"last failure{(' ' + when) if when else ''}: {last}"
                if last else "no failure")
        return f"{state} · {cfg.get('model')} · scope {scope} · {tail}"'''
assert new.count(status_old) == 1, "the status tail anchor moved"
status_new = '''        tail = (f"last failure{(' ' + when) if when else ''}: {last}"
                if last else "no failure")
        counts = watcher_outage_counts(perms)
        if counts:
            # Loud in the one line an operator actually reads: an action held
            # for an outage reads as a refusal otherwise (S8).
            shown = " ".join(f"{k} {v}" for k, v in sorted(counts.items()))
            line = (f"{state} · {cfg.get('model')} · scope {scope} · "
                    f"OUTAGE {shown} · {tail}")
            if not health.get("down"):
                line += " (held for a classifier outage, not a refusal)"
            return line
        return f"{state} · {cfg.get('model')} · scope {scope} · {tail}"'''
new = new.replace(status_old, status_new, 1)

diff = "".join(difflib.unified_diff(
    old.splitlines(keepends=True), new.splitlines(keepends=True),
    fromfile="a/" + TARGET, tofile="b/" + TARGET, n=3))
header = f"diff --git a/{TARGET} b/{TARGET}\n"
pathlib.Path("scratch/api_client.py.patch").write_text(header + diff)
print("patch bytes:", len(header) + len(diff))
print(header + diff[:1500])
