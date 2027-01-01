"""What the engine records from the tool results of a turn.

The exec-command ledger (which commands ran, whether they failed, which
checks they were), edit signals, new definitions, repeated command
sequences, ambiguous column totals and truncated tool output.  The
answer caveats (:mod:`.answer_caveats`) read what is recorded here.

Moved unchanged out of ``delfin/agent/engine.py``; ``AgentEngine``
inherits it, so every name stays reachable as ``AgentEngine.<name>``.
"""

from __future__ import annotations

import json
import re
from typing import Any


class TurnEvidenceMixin:
    """Tool-result ledgers of :class:`delfin.agent.engine.AgentEngine`."""

    # Result text that means the command did not run, or ran and failed.
    # A functional claim ("it works now") must not be able to cite any of
    # these as the run that proves it.
    # Deliberately narrow, and narrower than the first attempt at it.
    #
    # That attempt matched "traceback", "permission denied" and "no such
    # file or directory" as substrings anywhere in the output. A pytest
    # run with one failing test contains a traceback, so a run that
    # demonstrably happened was discarded and the guard then told an
    # accurate report that the file had never been exercised. Ordinary
    # stdout says "3 files skipped (Permission denied)" all the time.
    # A marker that fires on real output makes the guard louder on
    # CORRECT answers, which is the failure mode that teaches a model to
    # write around a guard instead of satisfying it.
    #
    # What is left are statements that the command itself did not run:
    # the shell could not find it, a gate refused it, a hook blocked it.
    # Whether what ran then FAILED is a different question, answered by
    # the exit code below.
    _EXEC_FAILURE_MARKERS = (
        "command not found", "blocked by hook",
        "is not available to the", "permission denied: cannot execute",
    )

    # A python traceback that the output ENDS on.
    #
    # The commonest way a command fails, and the one _commit_exec_command's
    # docstring names first, was not detected at all: `python app.py` dying
    # with ModuleNotFoundError produces a traceback, no "command not found"
    # and no exit-code line, so the run was recorded as evidence that the
    # script had been exercised. The test for it existed and passed for the
    # wrong reason — it used the bare tool name `bash`, which the engine's
    # role filter hid before the ledger was written, so the outcome logic
    # was never asked.
    #
    # Matched on the SHAPE, not on the word. A first attempt at this
    # matched "traceback" anywhere, and a pytest run with one failure
    # contains one — so a run that demonstrably happened was discarded and
    # the guard told an accurate report that the file was never exercised
    # (test_a_failing_test_run_still_counts_as_having_run). A crashed
    # script ENDS on its exception; a test runner keeps going and ends on
    # its summary.
    _TRACEBACK_MARKER = "traceback (most recent call last)"

    _TRACEBACK_TAIL_RE = re.compile(
        r"^\s*(?:\w[\w.]*\.)?\w*(?:Error|Exception|Exit)\b")

    _EXIT_CODE_RE = re.compile(r"exit(?:\s+code)?[:= ]\s*([1-9]\d*)\b",
                               re.IGNORECASE)

    def _edit_signal_key(self) -> str:
        """The key edit_signals files this session's changes under: the
        permissions' task session id, which the write path also reads."""
        perms = getattr(self, "kit_permissions", None)
        return str(getattr(perms, "task_session_id", "") or "")

    def _note_check_run(self, tool_name: str, tool_input: Any,
                        tool_output: str) -> None:
        """Hand a test run, red or green, to edit_signals. A run_tests
        result is JSON; its summary is rendered as runner text. Never
        raises."""
        try:
            from .. import edit_signals as _es
            from .. import verify_guard as _vg
            name = str(tool_name or "").rsplit("__", 1)[-1]
            out = tool_output or ""
            if isinstance(tool_input, str) and tool_input.lstrip().startswith("{"):
                try:
                    tool_input = json.loads(tool_input)
                except ValueError:
                    pass
            if name == "run_tests":
                data = json.loads(out) if out.lstrip().startswith("{") else {}
                summary = (data or {}).get("summary") or {}
                out = (f"{int(summary.get('passed', 0) or 0)} passed, "
                       f"{int(summary.get('failed', 0) or 0)} failed")
                cmd = "pytest " + str((tool_input or {}).get("target", "")
                                      if isinstance(tool_input, dict) else "")
            else:
                cmd = _vg.extract_exec_command(tool_name, tool_input)
                cmd = cmd.split(" ", 1)[1] if " " in cmd else ""
            if cmd:
                _es.note_command(self._edit_signal_key(), cmd, out)
                # A CI run read through gh: a failing check is a red check
                # the turn may set out to make pass.
                if (self._GH_CHECKS_RE.search(cmd)
                        and self._GH_FAILED_RE.search(out)):
                    _es.note_red_check(self._edit_signal_key())
        except Exception:
            pass

    _GH_CHECKS_RE = re.compile(r"\bgh\s+(?:pr\s+checks|run\s+(?:view|watch|list))\b")

    _GH_FAILED_RE = re.compile(r"\bfail(?:ure|ed|ing)?\b|\bX\s", re.IGNORECASE)

    def _note_running_job_writes(self) -> None:
        """Hand the write gate's running-job notes to the run-note rail
        (bash_jobs.take_in_use_notes; one per job). Never raises."""
        try:
            from .. import bash_jobs as _bj
            for text in _bj.take_in_use_notes():
                self.client.push_run_note(text)
        except Exception:
            pass

    def _note_new_definitions(self) -> None:
        """Say it mid-turn when a write defined a function whose name, or
        nearly its name, is already defined in another file
        (exists_first). Once per turn, at most five names judged, test
        files skipped; the definition index is built once per turn.
        Advises; a second definition can be deliberate. Never raises."""
        try:
            from .. import edit_signals as _es
            defs = _es.take_new_defs(self._edit_signal_key())
            state = getattr(self, "_exists_first_turn", None)
            if state is None:
                state = self._exists_first_turn = {"noted": False,
                                                   "index": None}
            if not defs or state.get("noted"):
                return
            defs = [(p, n) for p, n in defs if _es.role(p) != "test"][:5]
            if not defs:
                return
            from .. import exists_first as _xf
            if not _xf.enabled():
                return
            perms = getattr(self, "kit_permissions", None)
            ws = str(getattr(perms, "workspace", "") or "")
            if not ws:
                return
            if state.get("index") is None:
                state["index"] = _xf.build_index(ws)
            text = _xf.note(defs, state["index"], workspace=ws)
            if text:
                state["noted"] = True
                self.client.push_run_note(text)
        except Exception:
            pass

    def _commit_exec_command(self, tool_name: str, tool_output: str) -> None:
        """Record a held command, but only if its result shows it ran.

        The ledger used to be written at the CALL. Everything that can go
        wrong between deciding to run something and it succeeding -- a
        permission gate, a hook block, a missing interpreter, a traceback,
        a non-zero exit -- was therefore invisible to it, and the guard
        that asks "was this artifact ever exercised?" found evidence for a
        command that never produced output. Best-effort; bookkeeping must
        never break a turn.
        """
        try:
            pending = self._exec_pending
            if not pending:
                return
            # Results arrive in call order, so the OLDEST unmatched call of
            # this name is the one this result belongs to. Taking the
            # newest was guaranteed wrong for a batched round: two bash
            # calls in one round, the first one's traceback arrives first
            # and pops the second one's entry -- so the crashed command
            # ended up in the ledger and the successful one was dropped.
            for idx, (pname, _) in enumerate(pending):
                if pname == tool_name:
                    name, tool_input = pending.pop(idx)
                    break
            else:
                return
            # Red runs too: what the turn set out to make pass.
            self._note_check_run(name, tool_input, tool_output)
            out = (tool_output or "").strip()
            if out.lstrip().startswith('{"error"'):
                return
            low = out.lower()
            if any(marker in low for marker in self._EXEC_FAILURE_MARKERS):
                return
            # A traceback the output ends on: the script died there.
            if self._TRACEBACK_MARKER in low:
                tail = [ln for ln in out.splitlines() if ln.strip()][-1:]
                if tail and self._TRACEBACK_TAIL_RE.match(tail[0]):
                    return
            # A non-zero exit reported in the last few lines, where a
            # runner puts it. Searching the whole body would match a
            # program that merely PRINTS about exit codes.
            if self._EXIT_CODE_RE.search("\n".join(out.splitlines()[-3:])):
                return
            self._note_exec_command(name, tool_input)
        except Exception:
            pass

    def _note_exec_command(self, tool_name: str, tool_input: str) -> None:
        """Record an executed command in the session ledger.

        Only execution tools contribute (verify_guard.extract_exec_command
        decides); read-only job inspectors and every other tool are ignored.
        Bounded and de-duplicated so a long session cannot grow it without
        limit. Best-effort — bookkeeping must never break a turn."""
        try:
            from .. import verify_guard as _vg
            cmd = _vg.extract_exec_command(tool_name, tool_input)
            if not cmd:
                return
            self._note_repeated_sequence(tool_name, tool_input)
            ledger = self._exec_commands_session
            if cmd in ledger:
                return
            ledger.append(cmd)
            # The per-turn twin: the citation guard exempts a path
            # THIS turn executed (a fresh real user turn clears it;
            # see the reset beside the other one-shots).
            try:
                self._exec_commands_turn.append(cmd)
            except AttributeError:
                self._exec_commands_turn = [cmd]
            except Exception:
                pass
            if len(ledger) > 200:
                del ledger[:len(ledger) - 200]
        except Exception:
            pass

    #: Segments that only look around; a sequence of them is no check.
    _LOOK_SEGMENT_RE = re.compile(
        r"^\s*(?:cd|ls|pwd|echo|cat|head|tail|wc|true|printf|clear|sleep|"
        r"sed\s+-n|grep|rg|find|git\s+(?:status|log|diff|show|branch|"
        r"rev-parse))\b")

    @classmethod
    def repeated_sequence_key(cls, command: str) -> str:
        """The key a multi-step command is counted under, or "".

        Its segments (split at ``&&``, ``||``, ``;``, ``|`` outside
        quotes) without the ones that only look around; fewer than two
        left is no sequence. Quoted strings, hex ids and numbers are
        normalised away: the repetitions that matter are the same check
        with another number, commit or inline script, not the same text."""
        try:
            from ..api_client import _split_shell_segments
            segs = [" ".join(x.split()) for x in _split_shell_segments(command)
                    if not cls._LOOK_SEGMENT_RE.match(x)]
        except Exception:
            return ""
        if len(segs) < 2:
            return ""
        key = " && ".join(segs)
        key = re.sub(r"'[^']*'|\"[^\"]*\"", "Q", key)
        key = re.sub(r"\b[0-9a-f]{7,40}\b", "H", key)
        return re.sub(r"\d+", "N", key)

    def _note_repeated_sequence(self, tool_name: str, tool_input: Any) -> None:
        """The third run of one multi-step shell command in a session gets
        one run note: a check repeated by hand belongs in a script or a
        hook. Counted only for commands that ran; said once per sequence.

        Measured on 94 archived sessions (read only): 5 notes in 3
        sessions, each on a command a script would carry -- an environment
        plus interpreter incantation run with three inline scripts, and two
        hand-built push commands repeated. Rejected: counting identical
        text only (the field repetitions were the same check with another
        number or inline script); a hook written by the harness (hooks run commands,
        and only the user installs one). Never raises."""
        try:
            name = str(tool_name or "").rsplit("__", 1)[-1]
            if name not in ("bash", "bash_background"):
                return
            data = tool_input
            if isinstance(data, str) and data.lstrip().startswith("{"):
                data = json.loads(data)
            cmd = (str(data.get("command") or "") if isinstance(data, dict)
                   else str(data or ""))
            key = self.repeated_sequence_key(cmd)
            if not key:
                return
            counts = getattr(self, "_repeated_sequences", None)
            if counts is None:
                counts = self._repeated_sequences = {}
            if key not in counts and len(counts) >= 300:
                return
            counts[key] = counts.get(key, 0) + 1
            if counts[key] != 3:
                return
            shown = " ".join(cmd.split())[:100]
            self.client.push_run_note(
                "[repeat] This multi-step command has now run three times "
                f"in this session: `{shown}`. A check repeated by hand "
                "belongs in a script in the repository (or a hook the user "
                "installs in .delfin/settings.json): write it once and call "
                "it.")
        except Exception:
            pass

    def _note_ambiguous_columns(self, tool_output: str) -> None:
        """Record columns a document reader reported as undecidable.

        Per TURN, not per session: the question is whether THIS answer
        totals a column THIS turn could not read. Best-effort — the
        bookkeeping must never break the turn it observes."""
        try:
            from .. import verify_guard as _vg
            found = _vg.extract_ambiguous_columns(tool_output)
            if not found:
                return
            ledger = getattr(self, "_ambiguous_columns_turn", None)
            if ledger is None:
                ledger = self._ambiguous_columns_turn = []
            for name in found:
                if name not in ledger:
                    ledger.append(name)
            if len(ledger) > 40:
                del ledger[:len(ledger) - 40]
        except Exception:
            pass

    def _note_truncated_tool(self, tool_name: str) -> None:
        """Record that a tool result was cut short this turn.

        Per TURN, like the ambiguous-column ledger and for the same
        reason: the question is whether THIS answer counts from output
        THIS turn could not see in full."""
        try:
            ledger = getattr(self, "_truncated_tools_turn", None)
            if ledger is None:
                ledger = self._truncated_tools_turn = []
            name = str(tool_name or "a tool")
            if name not in ledger:
                ledger.append(name)
            if len(ledger) > 20:
                del ledger[:len(ledger) - 20]
        except Exception:
            pass
