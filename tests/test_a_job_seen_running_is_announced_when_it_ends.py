"""A job seen running is announced when it ends.

Input: delfin/dashboard/job_events.py (diff_job_states, seen_statuses) and
the dashboard poller tab_agent._check_job_events_once, which keeps the
last poll as ``{job_id: status}`` between ticks.

Before: the poller stored a bare status string per job, while
diff_job_states read ``before[job_id].status`` through ``_attr``, which
returns None for a string. Every transition then read as a first sighting
(from_status ""), is_notable_event rejected it, and no completion or
failure message ever reached the chat after the first poll; ``/jobs
check`` answered "No job-state changes".
"""
from __future__ import annotations

from delfin.dashboard import job_events
from delfin.dashboard.backend_base import JobInfo


def _poll(*jobs):
    return job_events.snapshot_jobs(list(jobs))


def test_a_bare_status_kept_between_polls_is_the_from_status():
    events = job_events.diff_job_states(
        {"7": "RUNNING"}, _poll(JobInfo(job_id="7", name="opt",
                                        status="COMPLETED")))
    assert [(e.from_status, e.to_status) for e in events] == [
        ("RUNNING", "COMPLETED")]
    assert job_events.is_notable_event(events[0])


def test_two_polls_through_the_kept_snapshot_announce_the_end():
    first = _poll(JobInfo(job_id="7", name="opt", status="RUNNING"),
                  JobInfo(job_id="8", name="freq", status="PENDING"))
    kept = job_events.seen_statuses(first)
    assert kept == {"7": "RUNNING", "8": "PENDING"}
    second = _poll(JobInfo(job_id="7", name="opt", status="FAILED"),
                   JobInfo(job_id="8", name="freq", status="RUNNING"))
    notable = [e for e in job_events.diff_job_states(kept, second)
               if job_events.is_notable_event(e)]
    assert [(e.job_id, e.transition) for e in notable] == [
        ("7", "RUNNING→FAILED")]
    assert "failed" in job_events.format_job_event_message(notable[0])


def test_an_unchanged_status_is_no_event():
    kept = job_events.seen_statuses(
        _poll(JobInfo(job_id="7", status="RUNNING")))
    assert job_events.diff_job_states(
        kept, _poll(JobInfo(job_id="7", status="RUNNING"))) == []
