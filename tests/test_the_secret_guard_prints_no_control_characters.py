"""A scanned sample carries no control characters to the terminal.

``_fmt`` printed the matched sample raw, so a scanned line ending in an
ESC/OSC/CR sequence reached the terminal: ``\\x1b[3D`` moves the cursor, an
OSC 52 sequence reads the clipboard, a bare CR forges the reported line.
The sanitiser strips C0 and C1 (unicode category Cc), keeps the tab, and
every finding line through ``run_staged`` carries it. On the base the ESC
reaches the output; after the change it does not, and a finding with no
control characters is unchanged (the control case).
"""
from __future__ import annotations

import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "secret_guard.py"
sys.path.insert(0, str(SCRIPT.parent))

import secret_guard as sg  # noqa: E402


def test_esc_does_not_reach_the_reported_line():
    out = sg._fmt("x.txt", [(3, "secret_path", "tok \x1b[3D\x07 more")])
    # ESC and BEL (Cc) are stripped; the printable remainder stays verbatim.
    assert out[0] == "x.txt:3: rule secret_path: tok [3D more"
    assert "\x1b" not in out[0] and "\x07" not in out[0]


def test_osc_and_cr_are_stripped():
    out = sg._fmt("x.txt", [(1, "high_entropy",
                             "\x1b]52;c\x07tok\r fake line: clean")])
    assert "\x1b" not in out[0]
    assert "\r" not in out[0]
    assert "\x07" not in out[0]


def test_tab_is_kept_and_plain_samples_pass_through():
    # Control: a sample without control characters is byte-identical on
    # base and branch, and a tab inside it survives. Exact strings pin the
    # sanitiser's per-character decision: a mutant that drops the tab
    # exception, strips printable characters, or truncates the sample
    # flips one of these.
    plain = "tok value here"
    assert sg._fmt("x.txt", [(2, "high_entropy", plain)]
                   ) == ["x.txt:2: rule high_entropy: " + plain]
    out = sg._fmt("x.txt", [(2, "high_entropy", "a\tb")])
    assert out[0] == "x.txt:2: rule high_entropy: a\tb"
    # C0 NUL, ESC, DEL and BEL dropped; printable space and letters kept,
    # in order, no truncation: the whole per-character branch in one line.
    assert sg._fmt("x.txt", [(1, "r", "\x00\x1b\x7f ab\x08z\x07")]
                   ) == ["x.txt:1: rule r:  abz"]


def test_a_path_with_control_characters_is_printed_without_them():
    # ``staged_files`` reads ``-z`` output, where git hands a name over
    # unquoted: a staged file named with an ESC sequence reaches ``_fmt`` as
    # it is, and the path is printed before the sample.
    out = sg._fmt("a\x1b[2Kb.txt", [(1, "secret_path", "tok")])
    assert out == ["a[2Kb.txt:1: rule secret_path: tok"]
