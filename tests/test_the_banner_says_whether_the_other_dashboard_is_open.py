"""The line over a session that another dashboard hosts says whether that
dashboard is still open.

Seen 2026-12-04 in a page run (scenario ``hosted``): dashboard A hosted a
session, dashboard B opened it from its list while A was still open, and
B's view read "Coming over from the dashboard that was closed". The line
decided "closed" from the time alone: within a closed window's grace every
hosting dashboard read as closed.

Input: a session hosted by a dashboard kernel that holds its writer lock
under its kernel id, and the server's record of kernels without a window
(``window_state``). Output: the view's transit line --

* the holder has a window: "Open in another dashboard ..." at once;
* the server recorded it without a window: "Coming over from the dashboard
  that was closed ...";
* nothing known (no kernel id in the lock): as before, "Coming over" within
  the grace.
"""

import json
import time

import pytest

pytest.importorskip("ipywidgets")

import test_ks2_a_reopened_dashboard_takes_its_kept_session_back as _ks2  # noqa: E402
from fake_host import FakeHost  # noqa: E402

from delfin.dashboard import agent_sessions as AS  # noqa: E402
from delfin.dashboard import kept_agent_sessions as K  # noqa: E402

CHAT, HSID, _Build, _ctx, _until = _ks2.CHAT, _ks2.HSID, _ks2._Build, _ks2._ctx, _ks2._until
# Its fixtures, shared: the same home, agent service and closed window's kernel.
home = _ks2.home
svc = _ks2.svc
kernel_mode = _ks2.kernel_mode
old_kernel = _ks2.old_kernel

KID = "k-still-there-0001"


@pytest.fixture
def windows(tmp_path, monkeypatch):
    from delfin.dashboard import window_state
    root = tmp_path / "windowless"
    monkeypatch.setattr(window_state, "RECORD_DIR", str(root))
    return window_state


def _held_by(proc, kernel: str) -> None:
    from delfin.agent import session_store
    lock = session_store._lock_path(HSID)
    lock.parent.mkdir(parents=True, exist_ok=True)
    body = {"pid": proc.pid, "ts": time.time(), "host": session_store._this_host()}
    if kernel:
        body["kernel"] = kernel
    lock.write_text(json.dumps(body))


def _open_line(home, svc, kernel_mode, old_kernel):
    host = FakeHost(svc.socket, HSID, str(home / "launch"), keep=True)
    host.emit("dashboard.chat", v=1, html=CHAT)
    K.arm(HSID, str(home / "launch"), pid=old_kernel.pid, title="kept job")
    build = _Build()
    _w, refs = AS.create_tab(_ctx(home), build=build, service=lambda: kernel_mode,
                              start_in="kernel")
    try:
        assert _until(lambda: refs["running"].summary(HSID))
        assert refs["running"].summary(HSID).get("host") == "dashboard"
        view = refs["open_from_list"](HSID)
        assert view.get("live")
        return view["refs"]["transit_html"].value
    finally:
        refs["stop_refresh"]()
        host.close()


def test_a_dashboard_still_open_is_named_open_not_closed(
        home, svc, kernel_mode, old_kernel, windows):
    _held_by(old_kernel, KID)
    line = _open_line(home, svc, kernel_mode, old_kernel)
    assert "Open in another dashboard" in line, line
    assert "closed:" not in line and "was closed" not in line, line
    assert "type" in line, line


def test_a_dashboard_whose_window_closed_is_coming_over(
        home, svc, kernel_mode, old_kernel, windows):
    _held_by(old_kernel, KID)
    windows.mark(KID, True)
    assert windows.is_windowless(KID)
    line = _open_line(home, svc, kernel_mode, old_kernel)
    assert "Coming over from the dashboard that was closed" in line, line


def test_a_holder_that_did_not_name_its_kernel_keeps_the_grace(
        home, svc, kernel_mode, old_kernel, windows):
    _held_by(old_kernel, "")
    line = _open_line(home, svc, kernel_mode, old_kernel)
    assert "Coming over" in line, line


def test_a_record_from_another_host_says_nothing_about_this_one(
        home, svc, kernel_mode, old_kernel, windows, tmp_path):
    """The windowless record of another machine sharing the home is no
    evidence here: the holder still reads as open."""
    _held_by(old_kernel, KID)
    windows.mark(KID, True)
    path = windows._path(KID)
    record = json.loads(open(path, encoding="utf-8").read())
    record["host"] = "some-other-node"
    with open(path, "w", encoding="utf-8") as handle:
        json.dump(record, handle)
    line = _open_line(home, svc, kernel_mode, old_kernel)
    assert "Open in another dashboard" in line, line
