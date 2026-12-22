"""Mutation killers for the land gate: verify_guard_sources.py.

Each test names the mutated line it guards and asserts the exact branch the
mutation flips, driven through the engine's own turn with a scripted
provider (the same harness the proof suite uses). A mutation of one of these
lines with no failing test here means the property is not held by code the
gate measured — the gate refuses the bundle.

Red on origin/main: the whole module is missing there, so every test in
this file fails at import (pytest.fail in the fixture).
"""

from __future__ import annotations

import textwrap
from unittest.mock import MagicMock, patch

import pytest

from delfin.agent.api_client import StreamEvent


def _sources_module():
    try:
        from delfin.agent import verify_guard_sources as _sources
        return _sources
    except ImportError:
        return None


ORCA_OUT = """\
-------------------------   TERMINATED NORMALLY   -------------------------

FINAL SINGLE POINT ENERGY      -1234.567891234

                            ****ORCA TERMINATED NORMALLY****
TOTAL RUN TIME: 0 days 0 hours 0 minutes 12 seconds 345 msec
"""

ENERGY_LINE = 3
ANSWER = "The final energy is -1234.5678 Eh."

#: The absolute-floor boundary: for a 0.0 Eh claim, reach = max(0 * 1e-4,
#: 5e-3) = 0.005, and a tool returning exactly 0.005 sits at
#: abs(0.005 - 0.0) == 0.005 in binary floating point.
FLOOR_OUT = "FINAL SINGLE POINT ENERGY      0.005\n"
FLOOR_ANSWER = "The final energy is 0.0 Eh."


@pytest.fixture(autouse=True)
def _module_required():
    if _sources_module() is None:
        pytest.fail("delfin.agent.verify_guard_sources is missing (base)")
    _sources_module().reset_number_sources()
    yield
    _sources_module().reset_number_sources()


def _turn(answer: str, result: StreamEvent, tmp_path,
          call: StreamEvent | None = None) -> str:
    from delfin.agent import engine as engine_mod
    modes = tmp_path / "pack_lite" / "modes"
    modes.mkdir(parents=True, exist_ok=True)
    (modes / "solo.md").write_text("# quick mode")
    (tmp_path / "pack_lite" / "manifest.yaml").write_text(textwrap.dedent("""\
        pack_name: DELFIN_AGENT_LITE
        version: 1
        modes:
          - id: solo
            file: modes/solo.md
            route:
              - session_manager
    """))
    fake = MagicMock()
    fake._observed_files_session = set()
    calls = {"n": 0}

    def _stream(*_a, **_k):
        calls["n"] += 1
        if calls["n"] == 1:
            if call is not None:
                yield call
            yield result
        yield StreamEvent(type="text_delta", text=answer)
        yield StreamEvent(type="message_delta", output_tokens=5, cost_usd=0.0)

    fake.stream_message = MagicMock(side_effect=_stream)
    with patch.object(engine_mod, "create_client", return_value=fake):
        engine = engine_mod.AgentEngine(repo_dir=tmp_path, backend="cli",
                                        mode="quick", pack_dir=tmp_path)
    return engine.stream_response("What is the final energy?")


def _numbered(body: str, path) -> tuple[StreamEvent, StreamEvent]:
    """A read_file result whose lines carry the file's own numbering."""
    numbered = "\n".join(f"{i}  {ln}" for i, ln in
                        enumerate(body.split("\n"), 1))
    result = StreamEvent(type="tool_result", tool_name="read_file",
                         tool_output=numbered[:2000],
                         output_chars=len(numbered))
    result.tool_input = f'{{"path": "{path}"}}'
    result.seen_text = numbered
    call = StreamEvent(type="tool_use", tool_name="read_file",
                        tool_input=f'{{"path": "{path}"}}')
    return result, call


# ---------------------------------------------------------------------------
# 145: 'if len(pool) >= 20_000: return added'
# ---------------------------------------------------------------------------
def test_pool_cap_stops_recording_at_20_000(tmp_path):
    """The '>' mutant lets the pool reach 20_001; '<' stops it early.

    Recording 20_001 numbers must leave exactly 20_000 in the pool — the
    20_001st is refused — and pool[-1] must be the 20_000th number.
    """
    module = _sources_module()
    out = tmp_path / "cap.out"
    out.write_text(ORCA_OUT)
    # One bare number per line, 20_001 lines: the cap fires on the 20_000th.
    numbers = "\n".join(str(20000 + i) for i in range(20_001))
    result = StreamEvent(type="tool_result", tool_name="read_file",
                         tool_output=numbers, output_chars=len(numbers))
    result.tool_input = f'{{"path": "{out}"}}'
    result.seen_text = numbers
    call = StreamEvent(type="tool_use", tool_name="read_file",
                       tool_input=f'{{"path": "{out}"}}')
    answer = _turn("The final energy is -1234.5678 Eh.", result, tmp_path,
                    call=call)
    pool = module.number_sources()
    assert len(pool) == 20_000, len(pool)
    assert pool[-1].value == 39999.0, pool[-1].value
    assert pool[-1].where == "cap.out"


# ---------------------------------------------------------------------------
# 178: 'if abs(entry.value - value) <= reach'
# ---------------------------------------------------------------------------
def test_place_matches_within_tolerance_and_none_outside(tmp_path):
    """'>' places nothing (exact matches rejected); '<' matches everything.

    An exact recorded figure must place to its own entry and line; a figure
    no tool returned must place to nothing. The boundary case kills the
    swap_operator mutant: a figure exactly `reach` away from a returned
    number matches under ``<=`` and refuses under ``<`` — the two spellings
    disagree exactly at diff == reach, so the test asserts both sides.
    """
    out = tmp_path / "tol.out"
    out.write_text(ORCA_OUT)
    result, call = _numbered(ORCA_OUT, out)
    answer = _turn(ANSWER, result, tmp_path, call=call)
    # the answer carries the placed reference
    assert "tol.out:3" in answer, answer
    module = _sources_module()
    placed = module.place(-1234.5678)
    assert placed is not None
    assert placed.value == -1234.567891234
    assert placed.line == ENERGY_LINE
    assert placed.where == "tol.out"
    # out of tolerance: no placement
    assert module.place(-9999.0) is None
    assert module.place(-1234.567891234 + 0.5) is None
    # boundary: diff == reach exactly. place() takes reach from the CLAIM
    # value, so equality lives on the absolute floor: a 0.0 Eh claim has
    # reach = max(0 * 1e-4, 5e-3) = 0.005, and a tool that returned exactly
    # 0.005 sits at abs(0.005 - 0.0) == 0.005. Under '<=' it places; the
    # swap_operator mutant '<' refuses it and the answer says untraced.
    floor_out = tmp_path / "floor.out"
    floor_out.write_text(FLOOR_OUT)
    floor_result, floor_call = _numbered(FLOOR_OUT, floor_out)
    floor_answer = _turn(FLOOR_ANSWER, floor_result, tmp_path,
                         call=floor_call)
    assert "floor.out:1" in floor_answer, floor_answer
    assert "untraced" not in floor_answer, floor_answer
    at_floor = module.place(0.0)
    assert at_floor is not None, "boundary figure must place under <="
    assert at_floor.value == 0.005
    assert at_floor.line == 1
    # outside the reach by 0.001: refused under both spellings, so the
    # assertion above is the boundary itself and not a slack one.
    assert module.place(0.011) is None


# ---------------------------------------------------------------------------
# 234: 'if placed is not None: break'
# ---------------------------------------------------------------------------
def test_the_first_matching_reading_places(tmp_path):
    """The negated mutant flips a placed multi-reading entry to untraced.

    ``1.234`` yields TWO readings, ``[1.234, 1234.0]`` (a grouped thousand
    or a decimal — the guard reads both). The tool returned 1.234, so the
    FIRST reading places at tol.out:3. Under ``if placed is not None:
    break`` the entry cites tol.out:3; under the negated spelling the loop
    skips the placed reading, the second reading places nothing, and the
    entry flips to ``untraced``. Asserting the placed reference of the
    first reading kills the mutant.
    """
    out = tmp_path / "tol.out"
    out.write_text("FINAL SINGLE POINT ENERGY      1.2345678\n")
    result, call = _numbered("FINAL SINGLE POINT ENERGY      1.2345678", out)
    answer = _turn("The final energy is 1.234 Eh.", result, tmp_path,
                   call=call)
    assert "tol.out:1" in answer, answer
    assert "1.234 Eh → untraced" not in answer, answer


# ---------------------------------------------------------------------------
# 241: 'if len(entries) >= MAX_SOURCES: break'
# ---------------------------------------------------------------------------
def test_the_block_lists_exactly_MAX_SOURCES_entries(tmp_path):
    """'>' lists a 9th entry; '<' stops at 7 and drops a figure.

    An answer stating ten figures must carry exactly MAX_SOURCES entries.
    """
    out = tmp_path / "many.out"
    out.write_text(ORCA_OUT)
    result, call = _numbered(ORCA_OUT, out)
    answer = _turn(
        "Eh 1, 2 eV, 3 nm, 4 cm-1, 5 Debye, 6 ps, 7 fs, 8 K, "
        "9 kcal/mol, 10 GHz.",
        result, tmp_path, call=call)
    module = _sources_module()
    if "Sources:" not in answer:
        assert False, answer
    entries = answer.split("\n\nSources: ", 1)[1].splitlines()[0].split("; ")
    assert len(entries) == module.MAX_SOURCES, entries
