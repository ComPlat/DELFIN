"""Structured test-runner wrapper.

The agent currently runs ``pytest`` via the ``bash`` tool and parses
human-readable output, which is fragile (cosmetic changes in pytest
break parsing). ``run_tests()`` shells out to pytest with the
``--json-report`` plugin if installed, falls back to ``--junitxml``
otherwise, and returns a stable JSON shape::

    {
        "framework": "pytest",
        "summary": {"passed": 12, "failed": 1, "errors": 0,
                    "skipped": 0, "duration_s": 4.21},
        "failures": [
            {"node_id": "tests/test_x.py::test_y",
             "message": "AssertionError: 1 != 2",
             "duration_s": 0.05}
        ],
        "raw_stdout_tail": "..."     // last 30 lines for context
    }

The function NEVER raises — failures (missing pytest, plugin error,
timeout, …) are reported via ``status``. Output is capped so a
runaway test suite doesn't blow up the agent's context.
"""

from __future__ import annotations

import json
import re
import shutil
import subprocess
import tempfile
import time
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any, Callable, Optional
from delfin.tool_registry import find_tool


_DEFAULT_TIMEOUT_S = 300
_TAIL_LINES = 30


def _pytest_missing_from(python: str) -> str:
    """A sentence naming the interpreter that has no pytest, or "".

    Asked of the interpreter the run will USE, which is not always this
    one: the agent runs the suite in the project's environment while
    DELFIN itself may live in another. Checking `importlib` here would
    answer about the wrong interpreter.

    One short subprocess, and any failure to ask counts as present -- a
    preflight that cannot reach the interpreter must not stand in for a
    verdict about the suite.
    """
    import subprocess as _sp
    try:
        done = _sp.run([python, "-c", "import pytest"],
                       capture_output=True, text=True, timeout=30)
    except (OSError, _sp.SubprocessError):
        return ""
    if done.returncode == 0:
        return ""
    return f"pytest is not installed in {python}"


def _has_json_report() -> bool:
    """Detect pytest-json-report installation in the active interpreter."""
    try:
        import importlib.util
        return importlib.util.find_spec("pytest_jsonreport") is not None
    except ImportError:
        return False


def _tail(text, n: int = _TAIL_LINES) -> str:
    if not text:
        return ""
    # subprocess.TimeoutExpired carries bytes even with text=True; joining
    # them crashed the timeout path ("sequence item 0: expected str
    # instance, bytes found", driven 2026-09-16) and hid the timeout.
    if isinstance(text, bytes):
        text = text.decode("utf-8", errors="replace")
    lines = text.splitlines()
    if len(lines) <= n:
        return text
    return "...\n" + "\n".join(lines[-n:])


def split_target(target: str, workspace) -> list[str]:
    """The pytest arguments a ``target`` string stands for.

    One path or node id stays one argument -- a node id can hold spaces in
    its parameter brackets. Several space-separated paths become several
    arguments when every one of them names something in the workspace:
    "tests/a.py tests/b.py" reached pytest as a single missing path, exit
    code 4, reported as a failed run (driven 2026-09-16).
    """
    import shlex
    text = str(target or "").strip()
    if not text:
        return []
    try:
        tokens = shlex.split(text)
    except ValueError:
        return [text]
    if len(tokens) < 2:
        return [text]
    base = Path(str(workspace))
    for tok in tokens:
        head = tok.split("::", 1)[0]
        cand = Path(head) if Path(head).is_absolute() else base / head
        if not cand.exists():
            return [text]
    return tokens


def _parse_json_report(path: Path) -> dict[str, Any]:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        return {"summary": {}, "failures": [], "_parse_error": str(exc)}
    summary = data.get("summary") or {}
    out: dict[str, Any] = {
        "summary": {
            "passed": int(summary.get("passed", 0)),
            "failed": int(summary.get("failed", 0)),
            "errors": int(summary.get("error", 0)),
            "skipped": int(summary.get("skipped", 0)),
            "xfailed": int(summary.get("xfailed", 0)),
            "duration_s": round(float(data.get("duration", 0.0)), 3),
        },
        "failures": [],
    }
    for test in data.get("tests", []) or []:
        outcome = test.get("outcome", "")
        if outcome not in ("failed", "error"):
            continue
        # The failure message is most reliably in the longrepr / call.crash
        crash = (test.get("call") or {}).get("crash") or {}
        message = (
            crash.get("message")
            or (test.get("call") or {}).get("longrepr")
            or test.get("longrepr")
            or "<no message>"
        )
        if isinstance(message, dict):
            message = json.dumps(message)[:600]
        out["failures"].append({
            "node_id": test.get("nodeid", ""),
            "outcome": outcome,
            "message": str(message)[:600],
            "duration_s": round(float(
                (test.get("call") or {}).get("duration", 0.0)
            ), 3),
        })
    return out


def _parse_junitxml(path: Path) -> dict[str, Any]:
    try:
        tree = ET.parse(str(path))
        root = tree.getroot()
    except (OSError, ET.ParseError) as exc:
        return {"summary": {}, "failures": [], "_parse_error": str(exc)}
    # Either <testsuites> wraps multiple, or a lone <testsuite>
    suites = root.findall("testsuite") if root.tag == "testsuites" else [root]
    passed = failed = errors = skipped = xfailed = 0
    duration = 0.0
    failures: list[dict[str, Any]] = []
    for s in suites:
        # pytest writes an expected failure as <skipped type="pytest.xfail">.
        for tc in s.findall("testcase"):
            sk = tc.find("skipped")
            if sk is not None and "xfail" in (
                    (sk.get("type") or "") + (sk.get("message") or "")):
                xfailed += 1
        try:
            failed += int(s.get("failures", 0))
            errors += int(s.get("errors", 0))
            skipped += int(s.get("skipped", 0))
            tests = int(s.get("tests", 0))
            duration += float(s.get("time", 0.0))
            passed += tests - failed - errors - skipped
        except (TypeError, ValueError):
            continue
        for tc in s.findall("testcase"):
            for tag in ("failure", "error"):
                fail = tc.find(tag)
                if fail is None:
                    continue
                node_id = (
                    f"{tc.get('classname', '')}::{tc.get('name', '')}"
                    if tc.get("classname")
                    else tc.get("name", "")
                )
                msg = (fail.get("message")
                       or (fail.text or "").strip()
                       or "<no message>")
                failures.append({
                    "node_id": node_id,
                    "outcome": tag,
                    "message": msg[:600],
                    "duration_s": round(float(tc.get("time", 0.0)), 3),
                })
    return {
        "summary": {
            "passed": max(0, passed),
            "failed": failed,
            "errors": errors,
            "skipped": skipped,
            "xfailed": xfailed,
            "duration_s": round(duration, 3),
        },
        "failures": failures,
    }


def build_command(
    workspace: Path | str,
    *,
    target: str = "",
    pytest_args: list[str] | None = None,
    python: str = "",
    report_path: Path | str | None = None,
) -> list[str]:
    """The pytest command this module runs, as a list.

    Split out so that a run handed to the background is the SAME command
    as one run here — a second spelling of it is how a producer and a
    renderer came to disagree elsewhere in this codebase, and the cost
    was six wake-ups that named nothing.
    """
    import sys
    py = python or sys.executable
    cmd = [py, "-m", "pytest"]
    if target:
        cmd.extend(split_target(target, workspace))
    if pytest_args:
        cmd.extend([str(a) for a in pytest_args])
    if report_path is not None:
        if _has_json_report():
            cmd.extend(["--json-report",
                        f"--json-report-file={report_path}"])
        else:
            cmd.extend([f"--junitxml={report_path}"])
    # Quiet output keeps the captured stdout small.
    cmd.append("-q")
    return cmd


def run_tests(
    workspace: Path | str,
    *,
    target: str = "",
    pytest_args: list[str] | None = None,
    timeout_s: int = _DEFAULT_TIMEOUT_S,
    should_stop=None,
    python: str = "",
    env: Optional[dict] = None,
    wrap: Optional[Callable[[list[str], Path], list[str]]] = None,
) -> dict[str, Any]:
    """Run pytest on ``target`` (relative to ``workspace``) and return JSON.

    Parameters
    ----------
    workspace : Path
        Working directory. pytest is invoked with ``cwd=workspace``.
    target : str
        Optional test path / nodeid. Empty = run pytest's default discovery.
    pytest_args : list[str]
        Extra pytest CLI args (``-x``, ``-k pattern``, etc.).
    timeout_s : int
        Wall-clock cap. Hitting it returns ``status='timeout'``.
    python : str
        Python interpreter to use. Default = ``sys.executable``.
    env : dict, optional
        The child's environment. The agent passes the shell's scrubbed
        environment: a test file the agent wrote is code the agent runs.
    wrap : callable, optional
        ``wrap(argv, report_dir) -> argv``: runs pytest inside the same
        cage as the agent's shell. ``report_dir`` must stay reachable
        from inside it, since the report is read back from there.
    """
    import sys
    workspace = Path(workspace).expanduser().resolve()
    if not workspace.is_dir():
        return {
            "status": "error",
            "framework": "pytest",
            "error": f"workspace not a directory: {workspace}",
        }
    # Refuse to guess the stack. This is the funnel every run_tests route
    # passes through (the tool dispatch, branch_ops and any direct caller),
    # so the check sits HERE rather than in the dispatch, which is protected
    # and reaches this function for every foreground run. An unsupported
    # target was answered with pytest at the workspace root -- another
    # project's suite, reported as this target's result (item 21).
    #
    # Fail closed: if the stack cannot be DECIDED, nothing runs. Returning
    # to the pytest path there would be the same guess with a different
    # cause.
    try:
        from . import stack_tests as _st
        _refusal = _st.refusal_for(workspace, target)
    except Exception as exc:          # noqa: BLE001 -- the decision itself
        return {
            "status": "error",
            "framework": "unknown",
            "error": (f"could not decide which test runner target {target!r} "
                      f"belongs to ({type(exc).__name__}: {exc}); nothing was "
                      "run. Name the runner explicitly, or report this."),
        }
    if _refusal is not None:
        return _refusal
    py = python or sys.executable
    if not Path(py).is_file() and find_tool(py, scope="path") is None:
        return {
            "status": "error", "framework": "pytest",
            "error": f"python interpreter not found: {py}",
        }

    # Is there a pytest to run, in THAT interpreter. `python -m pytest`
    # with no pytest exits 1 and writes no report, which arrived as
    # "no report file produced" -- a parse complaint about a run that never
    # started. A field report describes the consequence: told that, the
    # agent builds a runner of its own, in a venv or as a wrapper script
    # under the home directory. Naming the real condition, with the command
    # that fixes it, removes the reason to improvise.
    _missing = _pytest_missing_from(py)
    if _missing:
        return {
            "status": "error", "framework": "pytest",
            "error": _missing,
            "fix": ("install it into THAT interpreter: "
                    f"'{py} -m pip install delfin-complat[test]'"),
            "note": ("this is the environment, not the tests: nothing was "
                     "run, so nothing follows about the suite. Do NOT build "
                     "a second interpreter or a pytest wrapper of your own "
                     "-- report this to the user instead."),
        }

    use_json = _has_json_report()
    tmpdir = Path(tempfile.mkdtemp(prefix="delfin_tests_"))
    report_path = tmpdir / ("report.json" if use_json else "report.xml")
    cmd = build_command(workspace, target=target, pytest_args=pytest_args,
                        python=py, report_path=report_path)

    t0 = time.monotonic()
    try:
        from . import contained_run as _contained
        proc = _contained.run(
            wrap(cmd, tmpdir) if wrap is not None else cmd,
            cwd=str(workspace),
            timeout=max(5, timeout_s),
            env=env,
            should_stop=should_stop,
            # A suite fans out through pytest and its own subprocesses:
            # the wider "tests" profile bounds that without foreground
            # numbers (phase 4, no process without a budget).
            budget_profile="tests",
        )
        if proc.returncode == _contained.STOPPED_RETURNCODE:
            shutil.rmtree(tmpdir, ignore_errors=True)
            return {
                "status": "stopped",
                "framework": "pytest",
                "elapsed_s": round(time.monotonic() - t0, 2),
                "raw_stdout_tail": _tail(proc.stdout or ""),
                "raw_stderr_tail": _tail(proc.stderr or ""),
                "note": ("the run was ended on request before it finished; "
                         "nothing about the suite's state follows from this"),
            }
    except subprocess.TimeoutExpired as exc:
        shutil.rmtree(tmpdir, ignore_errors=True)
        return {
            "status": "timeout",
            "framework": "pytest",
            "elapsed_s": round(time.monotonic() - t0, 2),
            "raw_stdout_tail": _tail(exc.stdout or ""),
            "raw_stderr_tail": _tail(exc.stderr or ""),
            # A whole suite can run far longer than a turn should wait,
            # and this tool only runs synchronously: a session waited
            # 1500 seconds for a run it could have started and come back
            # to (2026-09-17). Say the way that exists.
            "note": ("the run was cut off, not finished — nothing about the "
                     "suite follows from this. A run this long belongs in "
                     "the background: start it with bash_background "
                     "(`python -m pytest -q …`), then bash_status(job_id, "
                     "wait_seconds=300) waits for it and bash_output reads "
                     "the result. A finished background job wakes the "
                     "session by itself."),
        }
    except FileNotFoundError as exc:
        return {
            "status": "error", "framework": "pytest",
            "error": f"failed to launch pytest: {exc}",
        }
    finally:
        # The temp report file will be cleaned up below; the dir survives
        # until the process exits if Python errors before us.
        pass

    elapsed = round(time.monotonic() - t0, 2)
    parsed: dict[str, Any]
    if report_path.is_file():
        parsed = (_parse_json_report(report_path)
                  if use_json else _parse_junitxml(report_path))
    else:
        parsed = {"summary": {}, "failures": [],
                  "_parse_error": "no report file produced"}
    try:
        shutil.rmtree(tmpdir, ignore_errors=True)
    except OSError:
        pass

    summary = parsed.get("summary") or {}
    status = "ok"
    _ran = sum(int(summary.get(k, 0) or 0)
               for k in ("passed", "failed", "errors"))
    if proc.returncode == 4:
        # A usage error (a path pytest could not find): no test ran;
        # "failed" told the agent its tests were red while the same files
        # passed from bash (2026-09-16).
        status = "error"
        parsed.setdefault("_parse_error",
                          "pytest usage error: a target was not found")
    elif proc.returncode == 5 or (proc.returncode == 0 and _ran == 0):
        # Nothing collected, or everything skipped: exit 0 is not a pass.
        # It was reported as "ok" with 0 passed / 5 skipped, which a model
        # reads as green (fund_b, diagnosis 2026-10-15).
        status = "nothing_ran"
        parsed.setdefault("_parse_error", (
            "no tests were collected" if proc.returncode == 5 else
            "every collected test was skipped or deselected"))
    elif proc.returncode == 0:
        status = "ok"
    elif summary.get("failed", 0) or summary.get("errors", 0):
        status = "failed"
    elif "_parse_error" in parsed:
        status = "error"
    else:
        status = "failed"

    out = {
        "status": status,
        "framework": "pytest",
        "report_format": "json-report" if use_json else "junitxml",
        "exit_code": proc.returncode,
        "elapsed_s": elapsed,
        "summary": summary,
        "failures": parsed.get("failures", []),
        "raw_stdout_tail": _tail(proc.stdout or ""),
        "raw_stderr_tail": _tail(proc.stderr or ""),
    }
    if status == "nothing_ran":
        out["note"] = (parsed.get("_parse_error") or "nothing ran") + \
            " -- no test passed, so nothing about the code follows."
    return out


__all__ = ["run_tests"]
