"""The background transfer-jobs panel, once, for both browsers.

The Calculations/Archive browser and the Remote Archive browser each show the
same thing in their left pane: the background ssh transfer jobs of this
account, one bordered block per job, with its status, its endpoint, how many
items it carries, what it last said and where its log is. Both tabs had grown
their own copy of that panel -- the status colours, the item labels, the
endpoint line and the whole block layout.

Exactly one thing differed between the copies, and it is measured rather than
assumed (tests/test_the_transfer_jobs_panel_draws_what_main_drew.py holds
both tabs to the markup main drew for the same job records): a *pull* job whose record does not name a local
target printed ``user@host:/remote`` in the Calculations browser -- the bare
endpoint, reading as if it were a push -- and ``user@host:/remote -> ?`` in
the Remote Archive. Merging the copies may not change either tab's output, so
that difference comes back as an argument instead of being decided here:
``unknown_target`` is what a pull with no recorded target shows. A tab that
wants the plain endpoint passes ``""`` and nothing is appended; the Remote
Archive passes its default ``"?"``. Everything else in this module reproduces
both copies byte for byte, which is what the differential shows.

The two copies did *differ* in how they labelled an item -- ``Path`` in the
Calculations browser, ``PurePosixPath`` in the Remote Archive -- but on the
platform DELFIN runs on the two agree for both a push and a pull source, so no
output depends on the choice. This module keeps the stricter one
(``PurePosixPath`` for a remote path, ``Path`` for a local one) because that is
what the remote side has always used and a remote path is written in posix
syntax.

Nothing here reads the job files; the tab hands in the list it got from
:func:`delfin.ssh_transfer_jobs.list_transfer_jobs` and gets markup back.
"""

from __future__ import annotations

import html
from pathlib import Path, PurePosixPath

#: The colour a job's status word takes, by status.
STATUS_COLORS = {
    "queued": "#1976d2",
    "running": "#1976d2",
    "retrying": "#ef6c00",
    "success": "#2e7d32",
    "warning": "#ef6c00",
    "failed": "#d32f2f",
}


def status_color(status):
    """The status word's colour; an unknown status is plain grey, not an error."""
    return STATUS_COLORS.get(str(status or "").lower(), "#555")


def endpoint(entry, unknown_target="?"):
    """Where a job goes, and where it lands when it is pulling something back.

    ``unknown_target`` is what a pull shows when the record names no local
    target: ``"?"`` where the panel must not let a pull read as a push, and
    ``""`` where the bare endpoint is what the tab has always shown.
    """
    remote = (
        f'{entry.get("user", "?")}@{entry.get("host", "?")}:'
        f'{entry.get("remote_path", "?")}'
    )
    direction = str(entry.get("direction") or "push").lower()
    if direction == "push":
        return remote
    if direction != "pull":
        # Neither push nor pull (a record the worker refused, e.g. "sync"):
        # the placeholder says the target is unknown, as both tabs did.
        label = str(unknown_target or "")
        return f"{remote} -> {label}" if label else remote
    local_target = str(entry.get("local_target") or "").strip()
    if local_target:
        return f"{remote} -> {local_target}"
    # No recorded target. One tab appends the placeholder so a pull never
    # reads as a push; the other appends nothing at all.
    label = str(unknown_target or "")
    return f"{remote} -> {label}" if label else remote


def items_html(entry, limit=4):
    """The first ``limit`` sources of a job as inline code, plus how many follow.

    A push source is a path on this machine and a pull source is a path on the
    remote one, so the label comes from the matching flavour: ``PurePosixPath``
    for a remote path, because that is the syntax the remote path is written in.
    """
    raw_sources = entry.get("sources", []) or []
    direction = str(entry.get("direction") or "push").lower()
    rendered = []
    for raw_source in raw_sources[:limit]:
        source_text = str(raw_source or "").strip()
        if not source_text:
            continue
        if direction == "push":
            label = Path(source_text).name or source_text
        else:
            label = PurePosixPath(source_text).name or source_text
        rendered.append(f'<code title="{html.escape(source_text)}">{html.escape(label)}</code>')
    if not rendered:
        return "n/a"
    remaining = len(raw_sources) - len(rendered)
    summary = ", ".join(rendered)
    if remaining > 0:
        summary = f"{summary} + {remaining} more"
    return summary


def render_jobs(entries, unknown_target="?"):
    """The panel's body: one bordered block per background job, newest first."""
    if not entries:
        return '<span style="color:#555;">No background transfer jobs yet.</span>'
    blocks = []
    for entry in entries:
        status = str(entry.get("status") or "unknown")
        color = status_color(status)
        summary = str(entry.get("last_summary") or entry.get("last_error") or "").strip()
        retry_note = ""
        retry_in = entry.get("retry_in_seconds", 0) or 0
        if status == "retrying" and retry_in:
            retry_note = f" Retry in about {int(retry_in)} s."
        attempts = entry.get("attempt", 0)
        max_retries = entry.get("max_retries", 0)
        log_path = entry.get("log_path", "")
        updated = str(entry.get("updated_at") or "").replace("T", " ")
        if updated.endswith("+00:00"):
            updated = updated[:-6] + " UTC"
        blocks.append(
            '<div style="border:1px solid #d9dee3;border-radius:6px;padding:8px 10px;'
            'margin:0 0 8px 0;background:#fafbfc;">'
            f'<div><b>{html.escape(entry.get("job_id", "job"))}</b> '
            f'<span style="color:{color};font-weight:600;">{html.escape(status.upper())}</span></div>'
            f'<div><code>{html.escape(endpoint(entry, unknown_target))}</code></div>'
            f'<div>{int(entry.get("source_count", 0) or 0)} item(s), '
            f'attempt {int(attempts or 0)}/{int(max_retries or 0) + 1}</div>'
            f"<div>Items: {items_html(entry)}</div>"
            f'<div>{html.escape(summary or "No status message.")}{html.escape(retry_note)}</div>'
            f'<div style="color:#555;">Updated: {html.escape(updated or "-")}</div>'
            f'<div style="color:#555;">Log: <code>{html.escape(str(log_path))}</code></div>'
            "</div>"
        )
    return "".join(blocks)


def render_error(exc):
    """The panel's body when the job index itself cannot be read."""
    return (
        '<span style="color:#d32f2f;">Could not load transfer jobs: '
        f"{html.escape(str(exc))}</span>"
    )
