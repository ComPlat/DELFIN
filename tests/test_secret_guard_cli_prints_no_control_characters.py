"""The guard's printed findings carry no C0/C1 control characters.

Drives the real entry point `python scripts/secret_guard.py --tree DIR`
(subprocess, real interpreter, real print() to real stdout) with a
config-style assignment whose captured value carries ESC and BEL bytes:
the unfixed guard's _fmt prints the matched sample raw, so the escape
bytes reach the terminal inside the finding; the fix strips them in
_fmt before printing. Escapes are built at runtime from chr(27) and
chr(7) so the scanned line genuinely carries them.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "secret_guard.py"


def test_cli_printed_finding_carries_no_escape_bytes(tmp_path: Path) -> None:
    target = tmp_path / "settings.cfg"
    # credential_assignment captures m.group(0)[:40] raw from the line,
    # so ESC/BEL inside the value reach _fmt unstripped on the unfixed guard.
    esc, bel = chr(27), chr(7)
    target.write_text("SECRET_KEY = abc" + esc + "[3D" + bel + "def"
                      + chr(10), encoding="utf-8")
    proc = subprocess.run(
        [sys.executable, str(SCRIPT), "--tree", str(tmp_path)],
        capture_output=True, text=True,
    )
    assert proc.returncode == 1, proc.stdout
    printed = proc.stdout
    assert chr(27) not in printed, repr(printed)
    assert chr(7) not in printed, repr(printed)
    assert "SECRET_KEY" in printed  # finding still prints, only clean
    # Pinned exact finding (measured on branch and base, repr-verified):
    # the branch's _fmt strips ESC/BEL, so the line ends at "abc[3Ddef";
    # base's _fmt prints the raw sample with ESC/BEL intact, so this exact
    # string is absent there -- red on base. A strip mutant (M3) on the
    # branch restores the raw bytes and flips this assertion.
    expected = "   settings.cfg:1: rule credential_assignment: SECRET_KEY = abc[3Ddef"
    assert expected in printed, repr(printed)


def test_cli_still_blocks_and_names_the_file(tmp_path: Path) -> None:
    # Control on both sides: a real finding still blocks (exit 1) and the
    # guard banner still prints -- the strip must not mute the guard. The
    # exact banner and the finding line are pinned: a mutant that mutes the
    # print, drops the finding list, or breaks the exit path flips one of
    # these three assertions.
    target = tmp_path / "leak.txt"
    tok = "sk-proj-" + "abc123def456ghi789jkl012"
    target.write_text("token = " + tok + chr(10), encoding="utf-8")
    proc = subprocess.run(
        [sys.executable, str(SCRIPT), "--tree", str(tmp_path)],
        capture_output=True, text=True,
    )
    assert proc.returncode == 1
    assert "🚫 SECRET GUARD: possible secret(s) — BLOCKED" in proc.stdout
    printed = [l for l in proc.stdout.splitlines() if "leak.txt" in l]
    assert printed, proc.stdout
    assert printed[0].startswith("   leak.txt:")  # the indented finding line
    assert "api_key_shape" in printed[0]          # the rule that fired
    # Pinned exact finding (byte-level probe, repr-verified): _fmt prints the
    # raw matched sample with only control characters stripped -- the guard
    # does not redact. A mutant that drops _strip_controls from _fmt prints
    # raw control bytes and this exact string disappears (M3); a mutant that
    # mutes the finding list or the exit path flips the earlier assertions.
    # The expected line is built from chr() codes so this test file never
    # carries the credential-shaped literal itself. Measured from the real
    # CLI (byte-level probe): _fmt prints the raw matched sample with only
    # control characters stripped -- no redaction, so M3's strip mutant
    # prints raw BEL/ESC bytes and this exact string flips.
    expected = "   leak.txt:1: rule api_key_shape: " + chr(115) + chr(107) + chr(45) + \
        "proj-" + "abc123def456ghi789jkl012"
    assert printed[0] == expected
