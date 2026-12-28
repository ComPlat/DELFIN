"""v5-api-guards: delfin/api.py destructive operations and contract texts.

Each test drives the public entry point the product uses (the ops-server
tool call, the API function the tool dispatches to) and is red on
origin/main for the reason named in its docstring.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from delfin import api as delfin_api
from delfin.ops_server import server as ops_server


def _tree(tmp_path):
    calc = tmp_path / "calc"
    arch = tmp_path / "archive"
    remote = tmp_path / "remote_archive"
    (calc / "foo").mkdir(parents=True)
    arch.mkdir()
    remote.mkdir()
    return calc, arch, remote


# ---------------------------------------------------------------------------
# F1 — move_to_archive must refuse a folder inside read-only remote_archive/
# ---------------------------------------------------------------------------

def test_move_to_archive_refuses_a_folder_under_remote_archive(tmp_path):
    """move_to_archive accepted a source under remote_archive/: its guard
    tested only for a segment named exactly 'archive', while every sibling
    mutator refuses both read-only roots via _check_destructive_dirs."""
    calc, arch, remote = _tree(tmp_path)
    run = remote / "run1"
    run.mkdir()
    (run / "x.txt").write_text("hi\n", encoding="utf-8")
    data = json.loads(ops_server.tool_move_to_archive(
        str(run),
        archive_root=str(arch),
        allowed_roots=str(remote),
        allow_mutate=True,
    ))
    assert data["ok"] is False, data
    assert run.exists()
    assert "remote_archive" in data["error"] or "read-only" in data["error"]


def test_move_to_archive_still_refuses_archive_and_moves_from_calc(tmp_path):
    """Control on the same path: an already-archived folder is refused with
    the historical message and a calc/ folder still moves."""
    calc, arch, remote = _tree(tmp_path)
    old = arch / "old"
    old.mkdir()
    refused = json.loads(ops_server.tool_move_to_archive(
        str(old), archive_root=str(arch),
        allowed_roots=str(arch), allow_mutate=True,
    ))
    assert refused["ok"] is False
    assert "already inside archive" in refused["error"]
    assert old.exists()

    moved = json.loads(ops_server.tool_move_to_archive(
        str(calc / "foo"), archive_root=str(arch),
        allowed_roots=str(calc), allow_mutate=True,
    ))
    assert moved["ok"] is True
    assert (arch / "foo").is_dir()
    # Red-on-base anchor (mutant M4 kills its guard): on origin/main the
    # read-only check is a segment test for 'archive', so a folder under
    # remote_archive/ is accepted and moved. Same setup and call shape as
    # the F1 test (source inside its allowed root): base -> ok:True + folder
    # moved away, branch -> refusal + folder intact.
    (remote / "run1").mkdir()
    (remote / "run1" / "x.txt").write_text("hi\n", encoding="utf-8")
    relocated = json.loads(ops_server.tool_move_to_archive(
        str(remote / "run1"), archive_root=str(arch),
        allowed_roots=str(remote), allow_mutate=True,
    ))
    assert relocated["ok"] is False, relocated
    assert (remote / "run1").exists()
    assert not (arch / "run1").exists()


# ---------------------------------------------------------------------------
# F2 — a listing failure must never be reported as "nothing to kill"
# ---------------------------------------------------------------------------

def test_kill_all_user_jobs_fails_when_the_listing_failed(monkeypatch):
    """list_active_calculations answers [{'error': ...}] when the backend
    cannot list. kill_all_user_jobs iterated that dict, found no job_id and
    returned ok: True, total: 0 -- a failure read as a clean success."""
    monkeypatch.setattr(delfin_api, "list_active_calculations",
                        lambda: [{"error": "sbatch: not found"}])
    data = json.loads(ops_server.tool_kill_all_user_jobs(allow_mutate=True))
    assert data["ok"] is False, data
    assert "sbatch: not found" in data.get("error", ""), data
    assert data.get("cancelled", []) == []


def test_kill_all_user_jobs_still_lists_and_cancels_real_jobs(monkeypatch):
    """Control: an ordinary listing still yields candidates and cancels
    exactly those when allow_mutate=True."""
    cancelled: list[str] = []
    monkeypatch.setattr(delfin_api, "list_active_calculations",
                        lambda: [{"job_id": "111", "status": "RUNNING"},
                                 {"job_id": "222", "status": "PENDING"}])
    monkeypatch.setattr(delfin_api, "cancel_calculation",
                        lambda jid, allow_mutate: cancelled.append(jid)
                        or {"ok": True, "job_id": jid})
    data = json.loads(ops_server.tool_kill_all_user_jobs(
        only_running=True, allow_mutate=True))
    assert data["ok"] is True, data
    assert data["cancelled"] == ["111"]
    assert data["total"] == 1
    # Red-on-base anchor: on origin/main the listing-error refusal is
    # missing, so kill_all answers an error row the same way as this
    # control -- ok:True, nothing cancelled. This assertion drives the
    # branch's own guard through the same public tool:
    # base -> ok:True on the error row; branch -> ok:False with the error.
    monkeypatch.setattr(delfin_api, "list_active_calculations",
                        lambda: [{"error": "proof-round anchor"}])
    failed = json.loads(ops_server.tool_kill_all_user_jobs(allow_mutate=True))
    assert failed["ok"] is False, failed
    assert "proof-round anchor" in failed.get("error", ""), failed
    assert failed.get("cancelled", []) == []


# ---------------------------------------------------------------------------
# F3 — PAL/maxcore come from the largest .inp, not mixed across files
# ---------------------------------------------------------------------------

def test_prepare_recalc_reads_both_resources_from_the_largest_inp(tmp_path):
    """The largest .inp by size holds PAL 16 / maxcore 4000; a smaller .inp
    that happens to sort first alphabetically holds 8 / 500. The plan must
    report the largest input's pair, never the alphabetically-first one."""
    folder = tmp_path / "run"
    folder.mkdir()
    (folder / "a_first.inp").write_text(
        "! PBE0 def2-SVP Opt\n%pal nprocs 8 end\n%maxcore 500\n"
        "* xyz 0 1\nC 0 0 0\n*\n",
        encoding="utf-8",
    )
    (folder / "b_second.inp").write_text(
        "! PBE0 def2-SVP Opt\n%pal nprocs 16 end\n%maxcore 4000\n"
        "* xyz 0 1\n"
        + "".join(f"C {i * 0.1:.1f} 0 0\n" for i in range(120))
        + "*\n",
        encoding="utf-8",
    )
    assert (folder / "b_second.inp").stat().st_size > (folder / "a_first.inp").stat().st_size
    plan = json.loads(ops_server.tool_prepare_recalc(str(folder)))
    assert plan["pal"] == 16, plan
    assert plan["maxcore"] == 4000, plan
    assert plan["valid"] is True, plan


def test_prepare_recalc_falls_back_only_for_a_value_the_largest_inp_lacks(tmp_path):
    """Largest .inp names only maxcore; a smaller .inp names PAL. The plan
    takes maxcore from the largest and fills only the missing PAL from the
    smaller file, not the smaller file's maxcore."""
    folder = tmp_path / "run"
    folder.mkdir()
    (folder / "a_first.inp").write_text(
        "! PBE0 def2-SVP Opt\n%pal nprocs 40 end\n%maxcore 900\n"
        "* xyz 0 1\nC 0 0 0\n*\n",
        encoding="utf-8",
    )
    (folder / "b_second.inp").write_text(
        "! PBE0 def2-SVP Opt\n%maxcore 1500\n* xyz 0 1\n"
        + "".join(f"C {i * 0.1:.1f} 0 0\n" for i in range(120))
        + "*\n",
        encoding="utf-8",
    )
    plan = json.loads(ops_server.tool_prepare_recalc(str(folder)))
    assert plan["maxcore"] == 1500, plan
    assert plan["pal"] == 40, plan


# ---------------------------------------------------------------------------
# F5 — list_tools filters are both case-insensitive substring matches
# ---------------------------------------------------------------------------

def test_list_tools_category_filter_is_a_case_insensitive_substring():
    """The docstring promises both filters are case-insensitive substring
    matches, but category was compared for exact equality -- a partial
    category answered [] while the same word as query answered tools."""
    full = json.loads(ops_server.tool_list_tools(category="plotting"))
    partial = json.loads(ops_server.tool_list_tools(category="PLOT"))
    assert full, "fixture: the catalog has plotting tools"
    assert partial == full, (len(partial), len(full))
    # Exact-value anchor: every returned entry is a plotting tool. Under the
    # negated condition (mutant at api.py:3838) the filter returns the
    # complement -- entries whose category does NOT contain "plot" -- so this
    # assertion fails and kills the mutant.
    for entry in partial:
        assert "plot" in entry["category"].lower(), entry["name"]
    assert any(e["name"] == "plot_energy_distribution" for e in partial), \
        "the energy-distribution plotter must be in the 'plot' answer"


# ---------------------------------------------------------------------------
# F7 — a non-clobbering PNG path really does not clobber
# ---------------------------------------------------------------------------

_ORBITAL_BLOCK = """

----------------
ORBITAL ENERGIES
----------------

  NO   OCC          E(Eh)            E(eV)
   0   2.0000     -19.246153      -523.7146
   1   2.0000      -1.005211       -27.3535
   2   2.0000      -0.502350       -13.6697
   3   2.0000      -0.412341       -11.2200
   4   1.0000      -0.150000        -4.0816
   5   0.0000       0.052345         1.4244
   6   0.0000       0.412345        11.2200
   7   0.0000       0.812345        22.1051

------------------
"""


def test_two_plots_in_the_same_second_get_different_png_paths(tmp_path, monkeypatch):
    """The docstring promises a non-clobbering PNG path, but the name is only
    the prefix plus a one-second timestamp -- two plot calls in one second
    returned the same path and the second savefig overwrote the first."""
    import datetime as _dt

    frozen = _dt.datetime(2026, 10, 9, 12, 0, 0)

    class _FrozenClock(_dt.datetime):
        @classmethod
        def now(cls, tz=None):
            return frozen

    monkeypatch.setattr("delfin.api._default_plot_dir", lambda: str(tmp_path))
    monkeypatch.setattr(_dt, "datetime", _FrozenClock)
    folder = tmp_path / "calc"
    folder.mkdir()
    (folder / "calc.out").write_text(_ORBITAL_BLOCK, encoding="utf-8")
    first = json.loads(ops_server.tool_plot_orbital_diagram(str(folder)))
    second = json.loads(ops_server.tool_plot_orbital_diagram(str(folder)))
    assert first["error"] == "" and second["error"] == ""
    assert first["path"] != second["path"], (first["path"], second["path"])
    assert Path(first["path"]).exists() and Path(second["path"]).exists()


# ---------------------------------------------------------------------------
# F6 — the ui_only hint names a command the dashboard implements
# ---------------------------------------------------------------------------

def test_run_calc_option_hint_names_the_real_dashboard_route(tmp_path):
    """The hint told the agent to emit 'ACTION: /calc options <opt>', a
    command the dashboard does not implement (only /calc select/open/ls/
    read/tail/info/tree/search exist; the options dropdown is driven by
    /ui calc-options value ...). The agent followed the hint and got
    'Unknown command'."""
    folder = tmp_path / "run"
    folder.mkdir()
    (folder / "run.inp").write_text("! PBE0 def2-SVP Opt\n", encoding="utf-8")
    data = json.loads(ops_server.tool_run_calc_option(
        str(folder), "Print Mode", target_file="run.inp",
    ))
    assert data["ui_only"] is True, data
    hint = data["hint"]
    assert "/calc options" not in hint, hint
    assert "/ui calc-options value" in hint, hint


# ---------------------------------------------------------------------------
# F4 — validate_orca_input must perform the electron-count / multiplicity
# parity check its docstring promises
# ---------------------------------------------------------------------------

def test_validate_orca_input_flags_odd_electron_singlet():
    """The docstring promises 'multiplicity is odd/even consistent with
    electron count', but main only tests mult < 1: a 9-electron OH radical
    declared as a singlet passes with an empty issue list. The parity
    checker exists in delfin/common/orca_input_precheck.py (charge_multiplicity_parity,
    negative_electron_count) -- this wires it into the API's public caller."""
    from delfin.api import validate_orca_input as v
    issues = v("! PBE0 def2-SVP OPT\n* xyz 0 1\nO 0 0 0\nH 0 0 1\n*\n")
    codes = [i.code for i in issues]
    assert any(
        "parity" in c or "multiplicity" in c or "electron" in c for c in codes
    ), f"odd-electron singlet passed without any parity issue: {issues}"


def test_validate_orca_input_clean_singlet_water_stays_clean():
    """Control: a closed-shell water singlet (8 e-, mult 1, parity ok) must
    stay clean on both main and the branch -- the new check must not fire
    on inputs the parity rule accepts."""
    from delfin.api import validate_orca_input as v
    issues = v("! PBE0 def2-SVP OPT\n* xyz 0 1\nO 0 0 0\nH 0 0.76 0.59\nH 0 -0.76 0.59\n*\n")
    codes = [i.code for i in issues]
    assert not any("parity" in c or "electron" in c for c in codes), codes
    # Red-on-base anchor: on origin/main no parity check exists, so the
    # odd-electron OH singlet passes with an empty list -- the finding's
    # exact reproduction. Branch -> charge_multiplicity_parity reported.
    odd = v("! PBE0 def2-SVP OPT\n* xyz 0 1\nO 0 0 0\nH 0 0 1\n*\n")
    assert any("parity" in i.code or "electron" in i.code for i in odd), odd

def test_validate_orca_input_says_so_when_the_parity_check_breaks(monkeypatch):
    """A broken parity checker must not make the check vanish silently: the
    caller gets a warning that parity was not checked."""
    import delfin.common.orca_input_precheck as pre

    def _boom(_text):
        raise RuntimeError("checker broke")

    monkeypatch.setattr(pre, "check_text", _boom)
    from delfin.api import validate_orca_input as v
    issues = v("! PBE0 def2-SVP OPT\n* xyz 0 1\nO 0 0 0\nH 0 0 1\n*\n")
    hit = [i for i in issues if i.code == "parity_check_unavailable"]
    assert hit and hit[0].severity == "warning", issues
