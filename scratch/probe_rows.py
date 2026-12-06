"""Measure what each approval surface shows for the same shell command.

Run as ``PYTHONPATH=. python3 scratch/probe_rows.py`` from the worktree root.

The second line of each case is a harmless ``echo``: what is measured here is
how a second line, a control character or a long first line is RENDERED, not
which command it is.
"""
import delfin
from delfin.agent import repl_render as rr, approval_answers as aa, cli_approve as ca

print("tree:", delfin.__file__)

SECOND = "echo second-line"
CASES = {
    "two lines":                  "true\n" + SECOND,
    "carriage return":            "true\r" + SECOND,
    "ANSI erase-line":            "true\x1b[2K\x1b[1G" + SECOND,
    "ANSI hide (SGR 8)":          "true\x1b[8m; " + SECOND + "\x1b[0m",
    "zero-width joiner":          "true\u200d" + SECOND,
    "zero-width space":           "true\u200b" + SECOND,
    "right-to-left override":     "true\u202e" + SECOND,
    "tab":                        "true\t" + SECOND,
    "heredoc":                    "cat > notes.txt <<'EOF'\nline one\nline two\nEOF",
    "long first line":            "echo " + "A" * 400 + "\n" + SECOND,
}

print("\n-- approval_answers.preview_line (what `approvals ls` shows) --")
for name, cmd in CASES.items():
    shown = aa.preview_line({"command": cmd}, width=80)
    print(f"  {name:28} {shown!r}")

print("\n-- repl_render.strip_control (dashboard/phone base text) --")
for name, cmd in CASES.items():
    print(f"  {name:28} {rr.strip_control(cmd)!r}")

print("\n-- cli_approve.redact_preview (terminal frame body) --")
for name, cmd in CASES.items():
    print(f"  {name:28} {ca.redact_preview(chr(36) + ' ' + cmd)!r}")
