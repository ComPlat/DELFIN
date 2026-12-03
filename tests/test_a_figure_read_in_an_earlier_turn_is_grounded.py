"""A figure read earlier in the SESSION is evidence, not an invention.

The field report (lab user on the Pi, session a2104cf0..., 2026-11-30):
the figure checker flagged "414", "27,4" and "253" in a mass-spec answer.
All three were real — 253 was the row count a tool had returned two
turns earlier, 414 an m/z value in the table it had read, and 27.4 %
was 2.30e6 / 8.39e6, two values of that same table. The checker was
right about what it had been built to catch (a total nobody computed)
and wrong about everything the session had actually read, because the
evidence ledger was scoped to ONE turn: at the next turn boundary the
read was forgotten, and a correct restatement read exactly like an
invention. A cell of a read grid also never entered the derivation base,
so even in the turn of the read itself the share of two cells could not
ground "27,4 %".

What is pinned here, through the engine's own caveat chain
(``AgentEngine._append_answer_caveats``, the product caller of
``office.figure_coverage_caveat``):

  * a value and a row count from a file read in an EARLIER turn of the
    same session are passed in silence (414, 253);
  * a percentage of two cell values of a table that was read is passed,
    German comma included, in the turn of the read and in a later one
    (27,4 = 2.30e6 / 8.39e6 within the rounding it was written to);
  * a total and a share with no source in the session are still flagged
    (45.231,50 EUR; 63,2 %) — the widening did not empty the check;
  * figures from ANOTHER session's reads ground nothing here;
  * a COMPUTED total (sum_column) still does not carry across a turn
    boundary — reading outlives its turn, a calculation belongs to its
    turn (the rule reset_figure_ledger documents).
"""

from __future__ import annotations

from unittest.mock import MagicMock, patch

import pytest

from delfin.agent import office
from delfin.agent.api_client import KitToolPermissions, _DocToolExecutor

openpyxl = pytest.importorskip("openpyxl")

SESSION = "pi-figures"


@pytest.fixture(autouse=True)
def clean_ledger():
    """No leftover turn scope, ledger or session pool in or out.

    The session-pool clear is guarded because the CONTROL side of this
    file — the figures that must stay flagged — has to run on a tree
    that predates the pool; there is nothing of its own to clean there.
    """
    outer = office._LEDGER_SCOPE.set("")
    office.reset_figure_ledger()
    pool = getattr(office, "_SESSION_LEDGERS", None)
    saved = dict(pool) if pool is not None else {}
    if pool is not None:
        pool.clear()
    yield
    if pool is not None:
        pool.clear()
        pool.update(saved)
    office.reset_figure_ledger()
    office._LEDGER_SCOPE.reset(outer)


@pytest.fixture
def tables(tmp_path):
    """The peak table of the field report, plus an unrelated booking
    table a later turn reads for a different question."""
    peaks = tmp_path / "peaks.xlsx"
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.append(["m/z", "Intensity"])
    ws.append([414, 2300000])
    ws.append([430, 500000])
    ws.append([445, 8390000])
    for i in range(250):
        ws.append([460 + i, 1000])
    wb.save(peaks)
    wb.close()
    other = tmp_path / "andere.xlsx"
    wb2 = openpyxl.Workbook()
    ws2 = wb2.active
    ws2.append(["Beleg", "Betrag"])
    for row in (("A-9001", "17,30"), ("A-9002", "42,60"), ("A-9003", "88,10")):
        ws2.append(list(row))
    wb2.save(other)
    wb2.close()
    return peaks, other


@pytest.fixture
def engine(tmp_path):
    """A real engine, as the caveat-chain tests build one."""
    from delfin.agent.engine import AgentEngine
    client = MagicMock()
    with patch("delfin.agent.engine.create_client", return_value=client):
        eng = AgentEngine(repo_dir=tmp_path, backend="cli", mode="quick")
    client._permissions = KitToolPermissions(workspace=str(tmp_path))
    eng._last_user_message = "Auswertung des Peakspektrums."
    return eng


def _caveat(eng, answer: str) -> str:
    return eng._append_answer_caveats(answer, functional=[], ambiguous=[])


def _session(engine, peaks, other):
    """Open two turns of one session: turn 1 reads the peak table (254
    rows, base peak 414 with 2.30e6 against the largest intensity
    8.39e6), turn 2 reads an unrelated table, so the checked turn's OWN
    ledger holds none of the peak numbers — exactly the state the field
    report answered in. Returns the turn-2 token."""
    ident = engine.session_id
    t1 = office.begin_figure_turn(ident)
    engine._figure_ledger_token = t1
    _DocToolExecutor().execute("read_document", {"path": str(peaks)},
                               _perms_of(engine, peaks))
    t2 = office.begin_figure_turn(ident)
    engine._figure_ledger_token = t2
    _DocToolExecutor().execute("read_document", {"path": str(other)},
                               _perms_of(engine, other))
    return t2


def _perms_of(engine, path):
    p = KitToolPermissions(workspace=str(path.parent))
    p.mode = "default"
    return p


# ---------------------------------------------------------------------------
# The three field figures, through the engine's caveat chain
# ---------------------------------------------------------------------------

def test_a_value_read_in_an_earlier_turn_is_not_flagged(engine, tables):
    peaks, other = tables
    _session(engine, peaks, other)
    answer = "Der Base Peak liegt bei m/z 414."
    assert "did not come from a tool result" not in _caveat(engine, answer)


def test_a_row_count_restated_a_turn_later_is_not_flagged(engine, tables):
    peaks, other = tables
    _session(engine, peaks, other)
    answer = "Die Tabelle hat 254 Zeilen."
    assert "did not come from a tool result" not in _caveat(engine, answer)


def test_a_share_of_two_read_cells_is_not_flagged_in_its_own_turn(
        engine, tables):
    """27,4 % = 2.30e6 / 8.39e6 from the grid read THIS turn. This half
    was broken even before the session pool: cells never entered the
    derivation base at all."""
    peaks, _ = tables
    ident = engine.session_id
    engine._figure_ledger_token = office.begin_figure_turn(ident)
    _DocToolExecutor().execute("read_document", {"path": str(peaks)},
                               _perms_of(engine, peaks))
    answer = "Der Anteil des Basispeaks an der groessten Intensitaet betraegt 27,4 %."
    assert "did not come from a tool result" not in _caveat(engine, answer)


def test_a_share_of_two_cells_read_in_an_earlier_turn_is_not_flagged(
        engine, tables):
    peaks, other = tables
    _session(engine, peaks, other)
    answer = "Der Anteil betraegt 27,4 %."
    assert "did not come from a tool result" not in _caveat(engine, answer)


# ---------------------------------------------------------------------------
# The invented figures: flagged on the base AND on this branch.
# These are what keep the widening honest.
# ---------------------------------------------------------------------------

def test_an_invented_total_is_still_flagged(engine, tables):
    peaks, other = tables
    _session(engine, peaks, other)
    answer = "Die Gesamtsumme betraegt 45.231,50 EUR."
    caveat = _caveat(engine, answer)
    assert "did not come from a tool result" in caveat
    assert "45.231,50" in caveat


def test_an_invented_share_is_still_flagged(engine, tables):
    """63,2 % is no quotient within rounding of anything the session
    read: the nearest share of the table's numbers is 27,4 % (and
    500000/8390000 = 5,96 %). Half a unit in the last written place is
    all the tolerance the percentage gets."""
    peaks, other = tables
    _session(engine, peaks, other)
    answer = "Der groesste Anteil betraegt 63,2 %."
    caveat = _caveat(engine, answer)
    assert "did not come from a tool result" in caveat
    assert "63,2" in caveat


def test_a_number_from_another_sessions_read_grounds_nothing(engine, tables):
    """The session pool is per session. Reads of a different session are
    as foreign as they were before this existed."""
    peaks, other = tables
    _session(engine, peaks, other)
    foreign = office.begin_figure_turn("eine-andere-session")
    engine.session_id = "eine-andere-session"
    engine._figure_ledger_token = foreign
    _DocToolExecutor().execute("read_document", {"path": str(other)},
                               _perms_of(engine, other))
    caveat = _caveat(engine, "Der Base Peak liegt bei m/z 414.")
    assert "did not come from a tool result" in caveat
    assert "414" in caveat


def test_a_computed_total_does_not_ground_a_later_turn(engine, tables):
    """The boundary this deliberately does NOT move: a sum a tool
    COMPUTED belongs to its turn; only what a read READ outlives it.
    Restating a stale computed total is still the mistake the per-turn
    ledger exists to catch."""
    peaks, other = tables
    ident = engine.session_id
    t1 = office.begin_figure_turn(ident)
    engine._figure_ledger_token = t1
    summed = _DocToolExecutor().execute(
        "sum_column", {"path": str(peaks), "column": "Intensity"},
        _perms_of(engine, peaks))
    total = sum([2300000, 500000, 8390000] + [1000] * 250)
    assert str(int(total)) in str(summed), ("the fixture total is wrong",
                                            summed)
    t2 = office.begin_figure_turn(ident)
    engine._figure_ledger_token = t2
    _DocToolExecutor().execute("read_document", {"path": str(other)},
                               _perms_of(engine, other))
    answer = "Die Gesamtsumme betraegt 11.490.000 EUR."
    caveat = _caveat(engine, answer)
    assert "did not come from a tool result" in caveat
