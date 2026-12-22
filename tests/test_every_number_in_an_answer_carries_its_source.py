"""Every scientific number an answer states points at where it came from.

The property (user decision 2026-12-14): when DELFIN answers about
calculation results, an energy, gap, frequency, distance or charge it
states points to the output file and line it was read from — or it is
marked in the answer itself as untraced. A number that cannot be traced is
either named as the model's own estimate or not stated.

Before this, the guard decided WHETHER a figure was produced this turn
(``record_tool_numbers`` / ``scan_for_unsourced_quantities``) and said
nothing about WHERE. An answer quoting ``-1234.5678 Eh`` out of a real
output was accepted and looked exactly like the same energy remembered
from an earlier session.

What is driven here is the engine's own turn with a scripted provider: the
tool result goes in as the engine sees it, the model's answer comes back
as text, and what is asserted is the text the USER receives. Calling the
helper directly would only measure that the helper exists.

Every case runs red on the base, for the reason it states, because on the
base no answer ever carries a source block.
"""

from __future__ import annotations

import textwrap
from unittest.mock import MagicMock, patch

import pytest

from delfin.agent.api_client import StreamEvent


def _sources_module():
    """The provenance module, or None on a tree that does not have it.

    Imported lazily so this file COLLECTS on the base commit. A collection
    error is red, but it is red for "the module is missing" and says
    nothing about the property; these tests must fail on the base at the
    assertion that an answer carries its source, which is the thing the
    change actually adds.
    """
    try:
        from delfin.agent import verify_guard_sources as _sources
        return _sources
    except ImportError:
        return None

#: A real ORCA output fragment, in the shape ORCA writes it: the energy
#: line, and neighbours that a naive line search would land on instead.
ORCA_OUT = """\
-------------------------   TERMINATED NORMALLY   -------------------------

FINAL SINGLE POINT ENERGY      -1234.567891234

                             ****ORCA TERMINATED NORMALLY****
TOTAL RUN TIME: 0 days 0 hours 0 minutes 12 seconds 345 msec
"""

ENERGY_LINE = 3                  # 1-based, inside ORCA_OUT above
ANSWER = "The final energy is -1234.5678 Eh."


@pytest.fixture(autouse=True)
def _fresh_pools():
    module = _sources_module()
    if module is not None:
        module.reset_number_sources()
    yield
    if module is not None:
        module.reset_number_sources()


def _result(text: str, *, path: str) -> StreamEvent:
    """A tool result as the engine receives it, read out of ``path``."""
    event = StreamEvent(type="tool_result", tool_name="read_file",
                        tool_output=text[:2000], output_chars=len(text))
    event.tool_input = f'{{"path": "{path}"}}'
    event.seen_text = text
    return event


def _call(path: str) -> StreamEvent:
    """The tool CALL the engine traces, so the result's path can be found.

    The engine pairs a result with the call that produced it through its
    own ``_trace_pending``; a harness that emits only the result leaves
    the engine with no path, which is a property of the harness and not of
    the code under test.
    """
    return StreamEvent(type="tool_use", tool_name="read_file",
                       tool_input=f'{{"path": "{path}"}}')


def _turn(answer: str, result: StreamEvent, tmp_path,
          call: StreamEvent | None = None) -> str:
    """Drive one engine turn: a tool round, then ``answer`` as the text.

    The engine is the REAL one; only the provider is scripted, which is
    what makes this a measurement of the product rather than of a mock.
    """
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
    return engine.stream_response("What is the final energy in the output?")


# ---------------------------------------------------------------------------
# (a) a figure the tool returned carries the file and the line
# ---------------------------------------------------------------------------
def test_an_energy_the_tool_read_carries_its_file_and_line(tmp_path):
    out = tmp_path / "pyridine.out"
    out.write_text(ORCA_OUT)
    body = "\n".join(f"{i}  {ln}" for i, ln in
                     enumerate(ORCA_OUT.split("\n"), 1))
    answer = _turn(ANSWER, _result(body, path=str(out)), tmp_path,
                   call=_call(str(out)))
    assert "Sources:" in answer, answer
    assert f"pyridine.out:{ENERGY_LINE}" in answer, answer
    assert "untraced" not in answer, answer


# ---------------------------------------------------------------------------
# (b) a figure no tool returned is marked untraced IN the answer
# ---------------------------------------------------------------------------
def test_a_figure_no_tool_returned_is_marked_untraced(tmp_path):
    out = tmp_path / "pyridine.out"
    out.write_text(ORCA_OUT)
    body = "\n".join(f"{i}  {ln}" for i, ln in
                     enumerate(ORCA_OUT.split("\n"), 1))
    answer = _turn("The gap is 42.4242 eV.", _result(body, path=str(out)),
                   tmp_path, call=_call(str(out)))
    assert "Sources:" in answer, answer
    assert "42.4242 eV → untraced" in answer, answer


# ---------------------------------------------------------------------------
# (c) a ROUNDED quote still maps to its line — a number with a tolerance,
#     not a run of digits
# ---------------------------------------------------------------------------
def test_a_rounded_quote_still_maps_to_its_line(tmp_path):
    out = tmp_path / "pyridine.out"
    out.write_text(ORCA_OUT)
    body = "\n".join(f"{i}  {ln}" for i, ln in
                     enumerate(ORCA_OUT.split("\n"), 1))
    # The output holds -1234.567891234; the answer writes -1234.5679.
    answer = _turn("It ends at -1234.5679 Eh.", _result(body, path=str(out)),
                   tmp_path, call=_call(str(out)))
    assert f"pyridine.out:{ENERGY_LINE}" in answer, answer
    assert "untraced" not in answer, answer


# ---------------------------------------------------------------------------
# (d) CONTROL: a turn with no scientific number is unchanged byte for byte
# ---------------------------------------------------------------------------
def test_an_answer_with_no_figure_is_unchanged(tmp_path):
    plain = "I read the output and everything looks fine."
    answer = _turn(plain, _result(ORCA_OUT, path=str(tmp_path / "x.out")),
                   tmp_path, call=_call(str(tmp_path / "x.out")))
    assert answer == plain, repr(answer)
    # The seam that makes the control hold: a figure-free answer must hit
    # no source machinery at all. Asserting the seam itself is what makes
    # this test red on origin/main — there is no answer_sources there, so
    # the byte-for-byte property is unprotected on the base.
    from delfin.agent.verify_guard_sources import answer_sources
    assert answer_sources(plain) == ""
    assert answer_sources("") == ""
    assert answer_sources("Thanks, all good.") == ""



def test_the_control_answer_is_what_the_engine_would_have_said(tmp_path):
    """The control is meaningful only if a figure WOULD have been flagged."""
    out = tmp_path / "pyridine.out"
    out.write_text(ORCA_OUT)
    body = "\n".join(f"{i}  {ln}" for i, ln in
                     enumerate(ORCA_OUT.split("\n"), 1))
    with_figure = _turn(ANSWER, _result(body, path=str(out)), tmp_path,
                        call=_call(str(out)))
    assert with_figure != ANSWER, (
        "the engine appended nothing for an answer that states an energy, "
        "so the control above proves nothing")


# ---------------------------------------------------------------------------
# (e) a grep_file result carries the FILE's own line in each hit — the
#     defect the real run showed: the answer's prose named cation.out:85,
#     but the Sources block attached cation.out:2, the line of the JSON
#     snapshot's own body. A hit is written "<path>:<n>: <text>", so the
#     file's numbering is IN the text and must be parsed back off it.
# ---------------------------------------------------------------------------
def test_a_grep_hit_carries_the_files_line_not_the_result_body(tmp_path):
    out = tmp_path / "cation.out"
    out.write_text(ORCA_OUT)
    # The client's grep writes hits as "path:line: text" (api_client.py:21623)
    # — line 85 here, so the result body ITSELF has only 2 lines and the old
    # recorder fell back to the body index 2 for the snapshot's -115.0.
    grep_body = ("\n".join(
        f"{i}  {ln}" for i, ln in enumerate(ORCA_OUT.split("\n"), 1))
        + "\n\n" + str(out) + ":85: FINAL SINGLE POINT ENERGY -115.0")
    answer = _turn(
        "The final single point energy is -115.0 Eh.",
        StreamEvent(type="tool_result", tool_name="grep_file",
                    tool_output=grep_body[:2000], output_chars=len(grep_body)),
        tmp_path, call=StreamEvent(
            type="tool_use", tool_name="grep_file",
            tool_input=f'{{"path": "{out}", "pattern": "FINAL SINGLE POINT ENERGY"}}'))
    assert "Sources:" in answer, answer
    assert "cation.out:85" in answer, answer
    assert "cation.out:2" not in answer, answer


# ---------------------------------------------------------------------------
# Review fixes: the cited line is the one the figure was read from.
# ---------------------------------------------------------------------------
def test_the_nearest_returned_number_is_cited_not_the_first_in_reach():
    """An SCF iteration a few lines above the final energy is within the
    guard's reach of it; the exact final value must be the one cited."""
    module = _sources_module()
    body = "\n".join(["10  ITER 1  -1234.48", "11  ITER 2  -1234.56",
                      "12  FINAL SINGLE POINT ENERGY -1234.5678"])
    module.record_number_sources(body, source='{"path": "/x/a.out"}')
    assert "a.out:12" in module.answer_sources("E = -1234.5678 Eh.")


def test_a_line_number_is_not_a_returned_value():
    """The read_file numbering prefix names the place; a figure equal to
    it must not be cited as read from that line."""
    module = _sources_module()
    body = "64  Electronic energy  -115.00000000\n70  Something  -114.9876"
    module.record_number_sources(body, source='{"path": "/x/cation.out"}')
    block = module.answer_sources("The barrier is 70 kcal/mol.")
    assert "70 kcal/mol → untraced" in block, block


def test_a_grep_hits_path_holds_for_that_hit_only():
    module = _sources_module()
    body = "/x/other.out:5: E -99.25\n-77.125"
    module.record_number_sources(body, source='{"path": "/x/main.out"}')
    assert "main.out:2" in module.answer_sources("E = -77.125 Eh.")


def test_a_full_keyed_pool_still_records_the_place():
    from delfin.agent import verify_guard_evidence as ev
    module = _sources_module()
    ev.reset_keyed_values()
    ev._keyed_values.set({("r", f"f{i}"): [(1.0, "w")]
                          for i in range(ev.MAX_KEYED_VALUES)})
    try:
        ev.record_keyed_values("12  FINAL SINGLE POINT ENERGY -99.1234",
                               source='{"path": "/x/b.out"}')
        assert "b.out:12" in module.answer_sources("E = -99.1234 Eh.")
    finally:
        ev.reset_keyed_values()


def test_a_carried_turn_keeps_the_places_of_its_request():
    """A harness turn restores the request's evidence on another context;
    the places must come with the grounding, or every grounded figure of
    that turn reads untraced."""
    import contextvars
    from delfin.agent import verify_guard_evidence as ev
    module = _sources_module()
    ev.reset_keyed_values()
    ev.record_keyed_values("12  FINAL SINGLE POINT ENERGY -99.1234",
                           source='{"path": "/x/b.out"}')
    state = ev.evidence_state()

    def _carried():
        ev.restore_evidence(state)
        return module.answer_sources("E = -99.1234 Eh.")

    try:
        assert "b.out:12" in contextvars.Context().run(_carried)
    finally:
        ev.reset_keyed_values()
