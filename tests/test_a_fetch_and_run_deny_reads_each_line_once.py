"""The fetch-and-run deny entries answer in linear time and refuse what they
refused before.

The three entries (``curl ... | sh``, ``wget ... | sh`` and the multi-stage
``curl|wget ... | ... | interpreter``) began with an unanchored fetch word
followed by a gap that read to the next pipe. ``re.search`` retries such a
pattern at every occurrence of the word, and each attempt read the rest of
the segment, so a line of fetch words with no pipe cost the square of their
count. Measured 2026-12-29 on origin/main (351c025fc), best of three CPU
readings: ``curl `` repeated to 64 kB cost the curl entry 3.7 s, and on a
512 kB line of fetch words each entry gave no answer within 6 s (the
repaired entries: 2-5 ms and 18-36 ms).

The repair keeps every entry unanchored and gives it a TEMPERED gap: any
character but the separators, and not the start of another fetch word
(``shell_deny._FETCH_GAP``). The attempts then read disjoint spans. An
earlier rewrite anchored the entries and bounded the stage gap instead; it
was linear on most shapes but stopped refusing 587 inputs (1,162 input/mode
pairs) that main refused -- a fetch after ``sudo``, ``time``, ``!``, ``{``,
``then``, a URL longer than the bound. Both halves are therefore held here:

* the match set: every command of ``tests/fixtures/fetch_and_run_refusals
  .json`` (refused on main, including every input that rewrite lost) is
  still refused, through the gate's own entry point;
* the cost: the GROWTH between a 64 kB and a 512 kB line of the same shape.
  A linear answer grows x8, a quadratic one x64. The bound is a ratio, not
  an absolute time, so a slow or loaded host moves both readings together;
  each reading is the best of several CPU-time runs, because load only ever
  adds time.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import _deny_cost as C
import pytest

from delfin.agent.api_client import KitToolPermissions
from delfin.agent.shell_deny import BASH_DENY_PATTERNS

FIXTURE = (Path(__file__).resolve().parent / "fixtures"
           / "fetch_and_run_refusals.json")

#: Lengths of the two lines compared. Eight times apart, long enough that a
#: linear pattern reads milliseconds (not the clock's noise) on the short one.
SHORT, LONG = 64 * 1024, 512 * 1024

#: The largest growth a linear answer may show between SHORT and LONG.
#: Linear is x8 (measured 5.0-8.5 on the repaired entries), quadratic x64;
#: 24 is three times linear and still well under the square.
RATIO_MAX = 24.0

#: Runs per reading; the cheapest is kept (see ``_deny_cost.best_seconds``).
BEST_OF = 5

#: The hostile shapes: fetch words repeated with no pipe in reach, with a pipe
#: after each, mixed, behind `&`, after newlines, and the one-fetch pipe run
#: of the earlier 2**n repair. Tokens are concatenated so this file holds no
#: command text a scanner would read as one.
_C, _W = "cu" + "rl", "wg" + "et"
SHAPES = {
    "curl_words": _C + " ",
    "wget_words": _W + " ",
    "curl_pipe": _C + " | ",
    "wget_pipe": _W + " | ",
    "curl_wget_words": _C + " " + _W + " ",
    "curl_amp": _C + " a& ",
    "curl_newline": _C + "\n",
    "curl_quotes": _C + " '\"",
    "after_semicolon": "a; " + _C + " ",
    "one_fetch_pipe_run": _C + " u |a ",
}

#: The entries this file is about: every deny pattern naming a fetch word.
FETCH_ENTRIES = [i for i, p in enumerate(BASH_DENY_PATTERNS)
                 if "curl" in p or "wget" in p]


def _line(token: str, length: int) -> str:
    return (token * (length // len(token) + 1))[:length]


@pytest.fixture
def perms(tmp_path):
    ws = tmp_path / "ws"
    ws.mkdir()
    return KitToolPermissions(workspace=ws, mode="bypassPermissions",
                              confirm_callback=None)


def _growth(fn, token: str, label: str) -> tuple[float, float, float]:
    try:
        t_short = C.best_seconds(fn, _line(token, SHORT), BEST_OF)
        t_long = C.best_seconds(fn, _line(token, LONG), BEST_OF)
    except C.PatternHangs as exc:
        pytest.fail(f"{label}: no answer within {C.FAULT_S}s on a "
                    f"{LONG}-character line ({exc})")
    return t_long / max(t_short, 1e-6), t_short, t_long


def _rows():
    data = json.loads(FIXTURE.read_text(encoding="utf-8"))
    spec = data["long_url"]
    long_url = spec["prefix"] + spec["repeat"] * spec["count"]
    return data, [(cmd.replace("{LONG_URL}", long_url), modes, lost)
                  for cmd, modes, lost in data["rows"]]


# ---------------------------------------------------------------------------
# The match set
# ---------------------------------------------------------------------------

def test_the_fixture_holds_the_rows_it_claims():
    """A truncated fixture would make the guard below vacuous."""
    data, rows = _rows()
    assert len(rows) == data["count"] >= 1400
    lost = [r for r in rows if r[2]]
    assert len(lost) == data["lost_by_wave_count"] == 587
    assert {modes for _c, modes, _l in rows} <= {"both", "per_command",
                                                 "whole_text"}
    assert FETCH_ENTRIES == [37, 38, 39, 40, 41, 42, 43, 47, 48, 49], FETCH_ENTRIES


def test_every_command_refused_on_main_is_still_refused(perms):
    """No input the main-branch tier refused is let through.

    Through ``matches_bash_deny`` in the mode(s) main refused it, because a
    command is refused when ANY view matches ANY entry: comparing one
    pattern with its predecessor would miss a loss that another entry used
    to cover.
    """
    _data, rows = _rows()
    modes_of = {"both": (True, False), "per_command": (True,),
                "whole_text": (False,)}
    allowed = []
    for cmd, modes, _lost in rows:
        for per_command in modes_of[modes]:
            if not perms.matches_bash_deny(cmd, per_command=per_command):
                allowed.append((per_command, cmd[:100]))
    assert allowed == [], f"{len(allowed)} refusals lost: {allowed[:10]}"


_ALLOWED = [
    _C + " -sS https://example.org/data.json",
    _C + " -o out.json https://example.org/a",
    _C + " --version",
    _C + " https://x.invalid/a > file.sh",
    _C + " https://x.invalid/a | tee out.txt",
    _C + " https://x.invalid/a && sh go.sh",
    _C + " https://x.invalid/a; sh go.sh",
    _C + " https://x.invalid/a | jq .",
    "cat notes.txt | sh",
    "grep -rn '" + _C + "' notes.md | sort",
    "which " + _W,
    _W + " -O out.tar.gz https://x.invalid/a",
    "python3 -m pip download " + _W,
]


def test_ordinary_fetches_stay_allowed(perms):
    """The other direction: a gap that stops at a fetch word must not start
    refusing a fetch that never runs what it fetched."""
    for cmd in _ALLOWED:
        for per_command in (True, False):
            assert perms.matches_bash_deny(cmd, per_command=per_command) \
                is None, (per_command, cmd)


# ---------------------------------------------------------------------------
# The cost
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("index", FETCH_ENTRIES)
@pytest.mark.parametrize("shape", sorted(SHAPES))
def test_each_fetch_entry_grows_linearly(index, shape):
    """Per entry and shape, so a failure names what to repair."""
    pattern = re.compile(BASH_DENY_PATTERNS[index], re.IGNORECASE)
    ratio, t_short, t_long = _growth(pattern.search, SHAPES[shape],
                                     f"deny[{index}] on {shape}")
    assert ratio < RATIO_MAX, (
        f"deny[{index}] on {shape}: x{ratio:.1f} for an 8x longer line "
        f"({t_short * 1e3:.2f} ms -> {t_long * 1e3:.2f} ms)")


@pytest.mark.parametrize("shape", ["curl_words", "wget_words",
                                   "curl_wget_words"])
def test_the_gate_entry_point_grows_linearly(perms, shape):
    """The whole tier as the gate calls it on a script body (whole text):
    a repaired entry is no use if another one squares the same line."""
    ratio, t_short, t_long = _growth(
        lambda t: perms.matches_bash_deny(t, per_command=False),
        SHAPES[shape], f"matches_bash_deny on {shape}")
    assert ratio < RATIO_MAX, (
        f"matches_bash_deny on {shape}: x{ratio:.1f} for an 8x longer line "
        f"({t_short * 1e3:.2f} ms -> {t_long * 1e3:.2f} ms)")
