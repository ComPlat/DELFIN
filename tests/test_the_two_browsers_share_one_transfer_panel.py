"""The transfer-jobs panel is one implementation, and neither tab changed.

Both browser tabs drew their own copy of the background-transfer panel, and
the copies had drifted: a *pull* job whose record names no local target read
as a bare endpoint in the Calculations browser (as if it were a push) and as
``-> ?`` in the Remote Archive. Merging them may not change what either tab
shows, so this suite pins both panels on real job records by clicking each
tab's own "Refresh Jobs" button -- the entry point a person uses -- and only
then asserts that the markup comes from the one shared module.

The job records below are the shapes
:func:`delfin.ssh_transfer_jobs.list_transfer_jobs` returns, including the two
the copies disagreed about: a pull with a recorded local target and a pull
without one.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from delfin.dashboard import tab_calculations_browser as browser
from delfin.dashboard import tab_remote_archive as remote
from delfin.dashboard.context import DashboardContext

PUSH = {
    "job_id": "a-push",
    "status": "success",
    "direction": "push",
    "user": "someone",
    "host": "a-host",
    "remote_path": "/remote/dir",
    "source_count": 1,
    "sources": ["/local/one.nc"],
    "attempt": 0,
    "max_retries": 2,
    "updated_at": "2026-01-02T03:04:05+00:00",
    "log_path": "/tmp/a-push.log",
}

# a pull that says where it lands
PULL_WITH_TARGET = {
    "job_id": "a-pull",
    "status": "retrying",
    "direction": "pull",
    "user": "someone",
    "host": "a-host",
    "remote_path": "/remote/dir",
    "local_target": "/local/target",
    "source_count": 2,
    "sources": ["/remote/dir/first.nc", "/remote/dir/second.nc"],
    "attempt": 1,
    "max_retries": 3,
    "retry_in_seconds": 42,
    "last_summary": "connection reset",
    "updated_at": "2026-01-02T03:04:05",
    "log_path": "/tmp/a-pull.log",
}

# a pull whose record names no target: the one shape the copies rendered
# differently, so the one shape a merge must not silently decide
PULL_WITHOUT_TARGET = {
    "job_id": "a-pull-blind",
    "status": "failed",
    "direction": "pull",
    "user": "someone",
    "host": "a-host",
    "remote_path": "/remote/dir",
    "source_count": 0,
    "sources": [],
    "attempt": 2,
    "max_retries": 2,
    "last_error": "permission denied",
}

ALL_JOBS = [PUSH, PULL_WITH_TARGET, PULL_WITHOUT_TARGET]


def _ctx(tmp_path: Path) -> DashboardContext:
    for folder in ("calc", "archive", "office"):
        (tmp_path / folder).mkdir(exist_ok=True)
    ctx = DashboardContext(
        calc_dir=tmp_path / "calc",
        archive_dir=tmp_path / "archive",
        office_dir=tmp_path / "office",
    )
    ctx.run_js = lambda script: None
    return ctx


def _panel(monkeypatch, module, tmp_path, entries):
    """Click one tab's "Refresh Jobs" button and give back what it rendered.

    The button's own ``on_click`` handler is the product entry point, so the
    test drives that, not the renderer. The job index is replaced in the
    module's own namespace, which is where the tab looks it up, so nothing
    reads the real per-account state.
    """
    monkeypatch.setattr(module, "ensure_jobs_dir", lambda: tmp_path / "jobs")
    monkeypatch.setattr(
        module, "list_transfer_jobs",
        lambda jobs_dir=None, limit=8: list(entries),
    )
    _widget, refs = module.create_tab(_ctx(tmp_path))
    refresh = (refs["calc_transfer_jobs_refresh_btn"] if module is browser
               else refs["transfer_jobs_refresh_btn"])
    html = (refs["calc_transfer_jobs_html"] if module is browser
            else refs["transfer_jobs_html"])
    refresh.click()
    return html.value


# -- both tabs render the same record the same way -------------------------

@pytest.mark.parametrize("entry", [PUSH, PULL_WITH_TARGET],
                         ids=["push", "pull-with-target"])
def test_the_two_tabs_draw_the_same_job_the_same_way(monkeypatch, tmp_path, entry):
    """A job that names everything it needs may not depend on which tab is open."""
    from_browser = _panel(monkeypatch, browser, tmp_path, [entry])
    from_remote = _panel(monkeypatch, remote, tmp_path, [entry])

    assert from_browser == from_remote
    assert entry["job_id"] in from_browser
    assert entry["status"].upper() in from_browser


# -- and they keep the one difference they had -----------------------------

def test_a_pull_with_no_target_reads_differently_in_each_tab_as_before(
        monkeypatch, tmp_path):
    """The merge may not decide this: each tab keeps its own old output.

    The Remote Archive says ``-> ?`` so a pull never reads as a push; the
    Calculations browser prints the bare endpoint, which is what it has always
    done. Pinning both is the point -- a merge that quietly picked one would
    change the other tab's output, and this assertion names which.
    """
    from_browser = _panel(monkeypatch, browser, tmp_path, [PULL_WITHOUT_TARGET])
    from_remote = _panel(monkeypatch, remote, tmp_path, [PULL_WITHOUT_TARGET])

    # the panel escapes its endpoint row, so the arrow arrives as ``-&gt;``
    assert "someone@a-host:/remote/dir -&gt; ?" in from_remote
    assert "someone@a-host:/remote/dir -&gt; ?" not in from_browser
    assert "<code>someone@a-host:/remote/dir</code>" in from_browser
    assert from_browser != from_remote


# -- the panel is built once ----------------------------------------------

def test_both_tabs_read_the_shared_panel_not_a_copy_of_their_own():
    """One implementation: each tab delegates, and neither keeps its own copy.

    An import is not a call, so this asserts the call too: each tab's renderer
    must hand the panel to :mod:`delfin.dashboard.calc_listing`.
    """
    import inspect

    for module, renderer, status, items in (
        (browser, "_calc_render_transfer_jobs",
         "_calc_transfer_status_color", "_calc_transfer_items_html"),
        (remote, "_render_transfer_jobs",
         "_transfer_status_color", "_transfer_items_html"),
    ):
        source = inspect.getsource(module.create_tab)
        assert "_calc_listing.render_jobs(" in source
        assert "_calc_listing.render_error(" in source
        # the copies are gone, so a change here cannot drift from the other tab
        assert f"def {status}(" not in source
        assert f"def {items}(" not in source
        # and the renderer that does the work is still the one the button calls
        assert f"def {renderer}(" in source


def test_the_shared_panel_lays_out_every_field_the_tabs_show():
    """The block layout moved too, so it is pinned here, not by eyeballing.

    The module is imported here, not at file level: on the base the module does
    not exist, and a module-level import would make pytest stop at COLLECTION
    for the whole file. Every test would then be unrun rather than red for its
    own reason -- the pull-with-no-target case included, which is the one this
    suite exists to pin.
    """
    from delfin.dashboard import calc_listing

    markup = calc_listing.render_jobs(ALL_JOBS, unknown_target="")

    for entry in ALL_JOBS:
        assert entry["job_id"] in markup
    assert "a-pull-blind" in markup
    assert "Retry in about 42 s." in markup          # the retrying note
    assert "UTC" in markup                           # the timestamp normalised
    assert "a-pull.log" in markup
    # a job that recorded no summary falls back to the error, and a job with
    # neither says so rather than showing an empty row
    assert "permission denied" in markup             # a-pull-blind's last_error
    assert markup.count("No status message.") == 1   # only the push, which has neither


def test_an_unreadable_job_index_is_reported_not_swallowed(monkeypatch, tmp_path):
    """Fail closed: a broken index says so, it does not render as "no jobs"."""
    for module, refresh_key, html_key in (
        (browser, "calc_transfer_jobs_refresh_btn", "calc_transfer_jobs_html"),
        (remote, "transfer_jobs_refresh_btn", "transfer_jobs_html"),
    ):
        monkeypatch.setattr(module, "ensure_jobs_dir", lambda: tmp_path / "jobs")

        def boom(jobs_dir=None, limit=8):
            raise OSError("job index unreadable")

        monkeypatch.setattr(module, "list_transfer_jobs", boom)
        _widget, refs = module.create_tab(_ctx(tmp_path))
        refs[refresh_key].click()
        value = refs[html_key].value

        assert "Could not load transfer jobs" in value
        assert "job index unreadable" in value
        # a failure must not be dressed up as the empty case
        assert "No background transfer jobs yet." not in value


def test_an_empty_source_is_skipped_and_the_count_still_says_how_many_follow():
    """A blank entry in ``sources`` is not an item, and the remainder is honest.

    ``items_html`` skips a source that is empty after stripping, returns ``n/a``
    when nothing survived that, and counts the remainder from the LIST rather
    than from what it printed. Each of those three is a separate line, and a
    test that only ever passed a filled list left all three alive.
    """
    from delfin.dashboard import calc_listing

    # (a) every source empty -> nothing was rendered, so the panel says n/a
    #     rather than an empty cell.
    assert calc_listing.items_html({"sources": ["", "   "]}) == "n/a"
    # (b) a blank FIRST source is skipped, and the real one is still shown.
    two = calc_listing.items_html({"sources": ["", "/remote/real.nc"]})
    assert ">real.nc<" in two
    assert two.endswith(" + 1 more")
    # (c) the remainder counts the unprinted list entries, blanks included:
    #     four sources with a limit of 2 prints two and says "2 more".
    four = calc_listing.items_html(
        {"sources": ["/remote/a.nc", "/remote/b.nc", "/remote/c.nc", "/remote/d.nc"]},
        limit=2)
    assert four.endswith(" + 2 more")
    assert ">a.nc<" in four and ">b.nc<" in four
    assert ">c.nc<" not in four and ">d.nc<" not in four


def test_a_timestamp_with_an_offset_that_is_not_utc_is_left_alone():
    """Only a ``+00:00`` suffix becomes ``UTC``; any other offset is not UTC.

    The line normalises a timestamp that ends in ``+00:00`` and leaves every
    other one as it was. Negating that test, or cutting six characters off a
    timestamp that has no offset, changes what a job's age reads as; asserting
    merely that "UTC" appears somewhere cannot see it, because the fixtures
    carry one UTC timestamp and one with no offset at all.
    """
    from delfin.dashboard import calc_listing

    utc = calc_listing.render_jobs(
        [{"job_id": "u", "status": "queued", "updated_at": "2026-01-02T03:04:05+00:00"}])
    assert "2026-01-02 03:04:05 UTC" in utc

    # A timestamp with NO offset keeps its trailing characters: the code must
    # not "normalise" it by cutting six characters that are not there.
    plain = calc_listing.render_jobs(
        [{"job_id": "p", "status": "queued", "updated_at": "2026-01-02T03:04:05"}])
    assert "2026-01-02 03:04:05<" in plain
    assert "UTC" not in plain

    # A non-UTC offset is a different instant and is not relabelled.
    shifted = calc_listing.render_jobs(
        [{"job_id": "s", "status": "queued", "updated_at": "2026-01-02T03:04:05+02:00"}])
    assert "+02:00" in shifted
    assert "UTC" not in shifted


def test_the_remainder_counts_what_it_did_not_print_not_what_it_did():
    """``len(raw_sources) - len(rendered)`` vs ``> 0`` are different questions.

    One asks "how many are left", the other "is anything left". Swapping them
    for each other, or negating the comparison, changes the number a person
    reads beside a job with more sources than the panel shows.
    """
    from delfin.dashboard import calc_listing

    exact = calc_listing.items_html(
        {"sources": ["/remote/a.nc", "/remote/b.nc"]}, limit=2)
    assert "more" not in exact            # nothing left over: no suffix at all

    one_left = calc_listing.items_html(
        {"sources": ["/remote/a.nc", "/remote/b.nc", "/remote/c.nc"]}, limit=2)
    assert one_left.endswith(" + 1 more")

    five_left = calc_listing.items_html(
        {"sources": [f"/remote/{i}.nc" for i in range(6)]}, limit=1)
    assert five_left.endswith(" + 5 more")
