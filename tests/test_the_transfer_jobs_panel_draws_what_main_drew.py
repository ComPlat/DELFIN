"""Both dashboard tabs draw the transfer-jobs panel exactly as main drew it.

The two copies of the panel became one module (``calc_listing``). A test that
compares one tab with the other cannot see a change to that shared module --
it moves both tabs alike (seven such changes stayed green, review of #1100).
So each tab's markup, after its own Refresh button, is held to the markup
main drew for the same 13 job records plus a listing error, recorded in
``tests/fixtures/transfer_jobs_panel_main.json`` before the merge.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from delfin.dashboard import tab_calculations_browser as browser
from delfin.dashboard import tab_remote_archive as remote
from delfin.dashboard.context import DashboardContext

MAIN = json.loads((Path(__file__).parent / "fixtures"
                   / "transfer_jobs_panel_main.json").read_text())

_BASE = dict(user="u", host="h", remote_path="/r", attempt=1, max_retries=2,
             log_path="/l/x.log")
CASES = {
    "empty": [],
    "push": [dict(_BASE, job_id="p", status="success", direction="push",
                  sources=["/a/b.nc", "/a/c/"], source_count=2,
                  updated_at="2026-01-01T00:00:00+00:00")],
    "pull_tgt": [dict(_BASE, job_id="q", status="retrying", direction="pull",
                      local_target="/t", sources=["/r/x.nc"],
                      retry_in_seconds=7.9, last_summary="s")],
    "pull_notgt": [dict(_BASE, job_id="q2", status="failed", direction="pull",
                        sources=[], last_error="e")],
    "pull_blank_tgt": [dict(_BASE, job_id="q3", status="queued",
                            direction="pull", local_target="   ", sources=["."])],
    "PULL_upper": [dict(_BASE, job_id="q4", status="RUNNING", direction="PULL",
                        sources=["/r/y"])],
    "no_direction": [dict(_BASE, job_id="n", status=None,
                          sources=["/z/w.nc"] * 6, source_count=6)],
    "sync_direction": [dict(_BASE, job_id="s", status="failed",
                            direction="sync",
                            last_error="Unsupported transfer direction: sync",
                            sources=["/r/k.nc"])],
    "html_special": [dict(_BASE, job_id="<j&>", status='weird"',
                          direction="pull", local_target="<t>",
                          sources=["/r/<a>&b.nc", "", " ", "C:\\x\\y.nc"],
                          last_summary="<b>x</b>", log_path="<l>")],
    "missing_all": [{}],
    "retry_no_secs": [dict(_BASE, job_id="r", status="retrying",
                           retry_in_seconds=0)],
}
CASES["mixed"] = sum((v for v in CASES.values() if v), [])

TABS = [(browser, "calc_transfer_jobs_refresh_btn", "calc_transfer_jobs_html"),
        (remote, "transfer_jobs_refresh_btn", "transfer_jobs_html")]


def _drawn(mod, refresh, html, tmp_path, monkeypatch):
    for f in ("calc", "archive", "office"):
        (tmp_path / f).mkdir(exist_ok=True)
    ctx = DashboardContext(calc_dir=tmp_path / "calc",
                           archive_dir=tmp_path / "archive",
                           office_dir=tmp_path / "office")
    ctx.run_js = lambda s: None
    monkeypatch.setattr(mod, "ensure_jobs_dir", lambda: tmp_path / "jobs")
    holder: dict = {}

    def listing(jobs_dir=None, limit=8):
        if "exc" in holder:
            raise holder["exc"]
        return list(holder["e"])
    monkeypatch.setattr(mod, "list_transfer_jobs", listing)
    _w, refs = mod.create_tab(ctx)
    out = {}
    for name, entries in CASES.items():
        holder.clear()
        holder["e"] = entries
        refs[refresh].click()
        out[name] = refs[html].value
    holder.clear()
    holder["exc"] = OSError("bad <idx>")
    refs[refresh].click()
    out["error"] = refs[html].value
    return out


@pytest.mark.parametrize("mod,refresh,html", TABS,
                         ids=["calculations-browser", "remote-archive"])
def test_each_tab_draws_what_main_drew(mod, refresh, html, tmp_path, monkeypatch):
    drawn = _drawn(mod, refresh, html, tmp_path, monkeypatch)
    tab = mod.__name__.split(".")[-1]
    changed = [name for name, value in drawn.items()
               if MAIN[f"{tab}::{name}"] != value]
    assert not changed, f"{tab} draws {changed} differently from main"
