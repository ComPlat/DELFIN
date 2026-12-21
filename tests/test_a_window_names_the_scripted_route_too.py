"""A window over a table names BOTH ways of reaching the rest of it.

Measured 2026-11-27, on a weak model in Code mode: a 737-row by 21-column
sheet was to be split into one sheet per value of one column. The model read
the sheet whole into the conversation -- ``read_document`` twice with
identical arguments, 277,880 characters each -- then copied the rows out
sheet by sheet with ``edit_sheet``, one call per sheet.

A previous fix (``c36f00e2a``) put "write a Python script with openpyxl and
run it with bash" into the note the LOOP adds when it cuts a grid to the
model's tool-result cap. That leaves the case where no cut happens: a window
that already fits -- a tall narrow sheet, or a ``max_rows`` small enough to
stay under the cap -- is signed by the READER's own note, and that note named
one remedy only:

    showing rows 1-200 of 738 — pass start_row to page further

so the model paged. Paging is the shape the maintainer ruled out: the whole
table streamed through the conversation, a window at a time. The size that
decides the instrument (738 rows, a window of 100) was in the sentence and
the conclusion was not.

So the reader's note now states the size and both routes -- paging for the
rows next to these, a script for the whole table -- and says it wherever a
window is reported: .xlsx, .ods and .csv.

Driven through ``agent_cli.main`` for the .xlsx, the route a session takes;
the .csv case goes through ``read_sheet``, which shares the one helper.
"""

from __future__ import annotations

import csv
import io
from pathlib import Path

import openpyxl

from tests.agent_terminal_probes import fake_model


#: Tall and narrow on purpose: the whole default window renders to ~3.0k
#: chars, UNDER the 5,120-char tool-result cap, so the loop adds no cut note
#: and only the reader's own note can carry the steer. A wide sheet would be
#: cut and pass for the wrong reason.
_WINDOW_ROWS = 100


def _tall_book(path: Path) -> None:
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "Collaboratoren"
    ws.append(["id", "collaborator"])
    for r in range(1, 738):
        ws.append([r, f"Collaborator {r % 9}"])
    wb.save(path)


def _small_book(path: Path) -> None:
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "Collaboratoren"
    ws.append(["id", "collaborator"])
    for r in range(1, 6):
        ws.append([r, f"Collaborator {r % 9}"])
    wb.save(path)


class _Launch:
    """The scripted model, and every text row it was shown."""

    def __init__(self, plan_fn):
        self._plan_fn = plan_fn
        self.seen_rows: list[str] = []

    def plan(self, messages):
        for m in messages:
            if m.get("role") == "tool":
                text = str(m.get("content") or "")
                if text not in self.seen_rows:
                    self.seen_rows.append(text)
        return self._plan_fn(messages)


def _read_once(messages):
    """Read the sheet once, then answer. One read, so no repeat guard fires."""
    if messages and messages[-1].get("role") == "tool":
        return {"text": "Fertig."}
    return {"tool": "read_document",
            "args": {"path": "Collaboratoren.xlsx",
                     "max_rows": _WINDOW_ROWS}}


def _read_small(messages):
    if messages and messages[-1].get("role") == "tool":
        return {"text": "Fertig."}
    return {"tool": "read_document", "args": {"path": "Collaboratoren.xlsx"}}


def _run(monkeypatch, tmp_path, capsys, plan_fn, book=_tall_book):
    """One turn through the real headless engine; returns the launch."""
    from delfin.agent import api_client as _A
    from delfin.agent import cli as agent_cli
    from delfin.agent import mcp_client as M
    from delfin.agent import model_capabilities as mc
    from delfin.agent import provider_profile as PP

    home = tmp_path / "home"
    ws = home / "ws"
    ws.mkdir(parents=True)
    book(ws / "Collaboratoren.xlsx")
    monkeypatch.chdir(ws)
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))

    class _EmptyReg:
        def discover_all(self):
            return []

        def discover_resources(self):
            return []

        def discover_prompts(self):
            return []

    cap = mc.ModelCapabilities(model=fake_model.MODEL, provider="ollama",
                              context_window=200_000, supports_tools=True)
    monkeypatch.setattr(mc, "resolve", lambda *a, **k: cap)
    monkeypatch.setattr(M, "get_registry", lambda *a, **k: _EmptyReg())
    baseline = tmp_path / "learned_profiles.json"
    baseline.write_bytes(PP._DEFAULT_PATH.read_bytes())
    monkeypatch.setattr(PP, "_DEFAULT_PATH", baseline)
    monkeypatch.setattr(agent_cli, "_save_session",
                        lambda engine, root, **kw: "sid-1")
    monkeypatch.setattr(agent_cli, "_resume_or_create",
                        lambda engine, args: "")
    stdin = io.StringIO("")
    stdin.isatty = lambda: False              # type: ignore[method-assign]
    monkeypatch.setattr("sys.stdin", stdin)

    launch = _Launch(plan_fn)
    monkeypatch.setattr(fake_model, "plan", launch.plan)
    srv, port = fake_model.serve(log_path=str(tmp_path / "model.log"))
    monkeypatch.setenv("OLLAMA_HOST", f"http://127.0.0.1:{port}")
    monkeypatch.setenv("DELFIN_CLASSIFIER", "off")
    monkeypatch.setenv("DELFIN_ANNOUNCE_CONTINUATIONS", "0")
    # The cap the product resolves for the measured model.
    monkeypatch.setattr(_A, "_resolve_tool_result_cap", lambda *a, **k: 5120)
    monkeypatch.setattr(_A, "_resolve_max_tool_rounds", lambda *a, **k: 12)
    try:
        agent_cli.main(["-p", "lege für jeden Wert in Spalte E ein "
                              "Tabellenblatt an", "--cwd", str(ws),
                        "--provider", "ollama", "--model", fake_model.MODEL,
                        "--permission-mode", "default",
                        "--output-format", "json"])
    finally:
        srv.shutdown()
    capsys.readouterr()
    return launch


def _sheet_row(launch) -> str:
    """The one tool row carrying the sheet read."""
    rows = [t for t in launch.seen_rows if "rows x 2 columns" in t]
    assert rows, f"the model never received the sheet read: {launch.seen_rows}"
    return rows[0]


# --------------------------------------------------------------------------
# Red on the base: a window that fits the cap names the scripted route too
# --------------------------------------------------------------------------

def test_a_window_that_fits_names_the_scripted_route(monkeypatch, tmp_path,
                                                     capsys):
    """The measured case. 738 rows, a window of 100, no cap cut.

    Would the assertion fail on code that only ever paged? Yes: the base
    note ends at "pass start_row to page further", so neither "openpyxl"
    nor "bash" appears anywhere in the row -- and the row is under the cap,
    so nothing else could add them.
    """
    launch = _run(monkeypatch, tmp_path, capsys, _read_once)
    seen = _sheet_row(launch)
    assert len(seen) < 5120, (
        "the read was cut by the loop, so this would pass on the cap-cut "
        "note instead of the reader's own -- the case would be vacuous")
    assert "rows 1-100 of 738" in seen, seen
    assert "openpyxl" in seen and "bash" in seen, (
        "a window of 100 rows in a 738-row sheet is signed as a paging job; "
        "the scripted route the maintainer asked for is missing: " + seen)


def test_the_csv_reader_signs_its_window_the_same_way(tmp_path):
    """The same sentence on a .csv, which is a different reader.

    Three call sites (xlsx, ods, csv) build the window note; a change to
    one of them alone would leave the other two paging.
    """
    from delfin.agent import office as O

    p = tmp_path / "buchungen.csv"
    with p.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(["id", "collaborator"])
        for r in range(1, 738):
            writer.writerow([r, f"Collaborator {r % 9}"])
    notes = " ".join(O.read_document(p).get("notes") or [])
    assert "rows 1-200 of 738" in notes, notes
    assert "openpyxl" in notes and "bash" in notes, notes


# --------------------------------------------------------------------------
# Controls: green before and after, for the thing each could break
# --------------------------------------------------------------------------

def test_control_paging_is_still_offered(monkeypatch, tmp_path, capsys):
    """The scripted route joins paging; it does not replace it.

    Fails if the new sentence crowds out the old remedy -- reading rows
    101-200 is a legitimate next step and was the only one offered before.
    """
    launch = _run(monkeypatch, tmp_path, capsys, _read_once)
    assert "start_row" in _sheet_row(launch)


def test_control_a_sheet_that_arrives_whole_is_not_told_to_script(monkeypatch,
                                                                  tmp_path,
                                                                  capsys):
    """Five rows, read whole: no window, so no steer.

    Fails if the steer is sprayed on every read_document result, which
    would tell a model to write a script where it needs none.
    """
    launch = _run(monkeypatch, tmp_path, capsys, _read_small,
                  book=_small_book)
    seen = _sheet_row(launch)
    assert "openpyxl" not in seen, seen
    assert "page further" not in seen, seen
