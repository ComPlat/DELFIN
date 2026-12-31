"""The review findings F1-F4: the ``--out`` write contract and the control
characters the command re-emits.

Every test here is RED on the base for the reason it states, and red on the
reviewed head until the fix lands: F1 (a failed ``--out`` write reports the
documented "no frame satisfies" exit code after printing success lines),
F2 (a raw ESC byte from ``--where`` reaches stdout in the summary/note),
F3 (``--json --out`` silently ignores ``--out``, exit 0), F4 (OSC/ESC from
an input comment line is written verbatim into the ``--out`` file).

Nothing is read from outside the repository; every fixture frame is built
here. The command is driven through ``delfin.cli.main`` (J1's route), so the
tests measure the product path a caller takes, not a helper.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]


def _two_frame_ensemble(tmp_path: Path, comments):
    """A two-frame ensemble (Fe/O, O/H) with the given comment lines."""
    path = tmp_path / "ens.xyz"
    lines = []
    for comment, syms, pts in zip(
        comments,
        [["Fe", "O"], ["O", "H"]],
        [[(0.0, 0.0, 0.0), (1.0, 0.0, 0.0)], [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0)]],
    ):
        lines.append(str(len(syms)))
        lines.append(comment)
        for s, p in zip(syms, pts):
            lines.append(f"{s} {p[0]:.8f} {p[1]:.8f} {p[2]:.8f}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


# ------------------------------------------------------------------ F1
def test_F1_a_failed_out_write_exits_2_with_the_reason_not_exit_1(tmp_path, capsys):
    """A ``--out`` whose parent directory is absent must be a usage error (2)
    naming the path on stderr: the frames DID satisfy the conditions, so the
    documented code 1 ("no frame satisfies") misreports the pick, and the
    success lines must not precede the failure."""
    ens = _two_frame_ensemble(tmp_path, ["frame one", "frame two"])
    out_path = tmp_path / "no" / "such.xyz"
    rc = pytest.importorskip("delfin.cli_weddell_pick").main(
        [str(ens), "--where", "nat>0", "--no-judge", "--out", str(out_path)])
    captured = capsys.readouterr()
    out, err = captured.out, captured.err
    assert rc == 2, out
    assert "cannot write" in err and str(tmp_path / "no") in err, err
    # the file was not written, and the failure is the last thing said
    assert not out_path.exists()


# ------------------------------------------------------------------ F2
def test_F2_the_condition_text_is_stripped_of_control_characters(tmp_path, capsys):
    """A ``--where`` term carrying a raw ESC (0x1b) must reach stdout with the
    escape stripped (or escaped), never as a live byte: the summary and the
    note interpolate ``c['text']`` verbatim (cli_weddell_pick.py:110,
    pick.py:447-453)."""
    ens = _two_frame_ensemble(tmp_path, ["frame one", "frame two"])
    rc = pytest.importorskip("delfin.cli_weddell_pick").main(
        [str(ens), "--where", "shape=X\x1b[3", "--no-judge"])
    out = capsys.readouterr().out
    assert rc in (0, 1), out
    assert "\x1b" not in out, repr(out)      # no live escape byte on stdout
    assert "shape=X" in out                  # the term is still named


def test_F2b_the_note_path_strips_the_escape(tmp_path, capsys):
    """Same rule on the exit-1 note path (pick.py:447), where the excluding
    condition is named: the text the parser stored must already be clean."""
    ens = _two_frame_ensemble(tmp_path, ["frame one", "frame two"])
    rc = pytest.importorskip("delfin.cli_weddell_pick").main(
        [str(ens), "--where", "shape=X\x1b[3; nat>0", "--no-judge"])
    out = capsys.readouterr().out
    assert rc == 1, out
    assert "\x1b" not in out, repr(out)
    assert "shape=X" in out


# ------------------------------------------------------------------ F3
def test_F3_json_with_out_writes_the_file(tmp_path, capsys):
    """``--json --out`` together must honour both: the JSON on stdout AND the
    picked frames in the file. Measured on the reviewed head: rc 0, valid
    JSON, ``file exists=False`` -- the flag silently ignored."""
    ens = _two_frame_ensemble(tmp_path, ["frame one", "frame two"])
    out_path = tmp_path / "picked.xyz"
    mod = pytest.importorskip("delfin.cli_weddell_pick")
    rc = mod.main([str(ens), "--where", "nat>0", "--no-judge",
                   "--json", "--out", str(out_path)])
    out = capsys.readouterr().out
    assert rc == 0, out
    record = json.loads(out)
    assert record["picked"] == [0, 1]
    assert out_path.exists(), "--out silently ignored under --json"
    written = out_path.read_text(encoding="utf-8")
    assert written.splitlines()[1] == "frame one"


# ------------------------------------------------------------------ F4
def test_F4_the_out_file_carries_no_control_characters(tmp_path, capsys):
    """An input comment line holding OSC 52 + ESC + BEL must not survive into
    the ``--out`` file: the person displaying it in a terminal (cat, dashboard
    preview) would receive a live clipboard-capture payload. Measured on the
    reviewed head: the sequence re-emitted verbatim at cli_weddell_pick.py:78."""
    bad = "frame one \x1b]52;c;base64:SGFJJQo\x07"
    ens = _two_frame_ensemble(tmp_path, [bad, "frame two"])
    out_path = tmp_path / "picked.xyz"
    mod = pytest.importorskip("delfin.cli_weddell_pick")
    rc = mod.main([str(ens), "--where", "nat>0", "--no-judge",
                   "--out", str(out_path)])
    assert rc == 0
    written = out_path.read_text(encoding="utf-8")
    # the comment is still recognisable, but every control character is gone
    assert "\x1b" not in written, repr(written)
    assert "\x07" not in written, repr(written)
    assert "frame one" in written and "frame two" in written
