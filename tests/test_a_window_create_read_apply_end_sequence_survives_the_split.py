"""A window's create -> read -> apply -> end through Client, as one sequence.

This is the CONTROL for the supervisor_sessions split (step 1 of splitting
``supervisor.py``): it imports ONLY the old module's rig, so it exists on
both trees and must answer the same way before and after the move. The
drive goes through the suite's ``ServiceProcess`` (a real supervisor
subprocess serving a real Unix socket). The expected sequence is the one
the green suite already pins for the same verbs -- session.create returns
an id (tui_service.session), session.attach answers with its state,
session.setMode answers {"approval": <mode>}
(test_the_agent_service_keeps_sessions_across_windows.py:157 pins
session.shutdown answering {"closing": True}; test_a_dashboard_tab_hosts...
:292 the same), and the window ends with session.ended. A behaviour change
in the move turns this red.

Note on the host: like every suite test that drives the socket as a window
(test_the_agent_service_keeps_sessions_across_windows.py and friends), this
needs the kernel's real SO_PEERCRED answer. On a host inside a nested pid
namespace the option reports the sandbox supervisor instead of the peer and
the admission fails closed ("may watch, not act") -- the condition
tests/conftest.py's ``truthful_peer`` documents (measured 2026-11-20). That
is the host, not the code: on such a host this file is red on BOTH trees,
identically, which is itself the control's other half.
"""

from __future__ import annotations

from tui_service import ServiceProcess


def test_create_read_apply_end_sequence_as_recorded_on_the_base(tmp_path):
    svc = ServiceProcess(tmp_path)
    try:
        c = svc.client()
        sid = svc.session(c)                       # session.create (fake worker)
        seq = ["created"]
        got = c.request("session.attach", {"sessionId": sid}, timeout=60)
        seq.append(f"attached:{got['state']}")
        applied = c.request("session.setMode", {"sessionId": sid, "mode": "plan"},
                            timeout=60)
        seq.append(f"setMode:{applied['approval']}")
        ended = c.request("session.shutdown", {"sessionId": sid}, timeout=60)
        seq.append(f"shutdown:{ended['closing']}")
        c.wait_for(lambda e: e.get("type") == "session.ended"
                   and e.get("session") == sid, timeout=60)
        assert seq == ["created", "attached:running", "setMode:plan",
                       "shutdown:True"]
        live = [e["type"] for e in c.events if e.get("session") == sid]
        assert "session.info" in live and "session.ended" in live
        fin = [e for e in live if e["type"] == "session.ended"]
        assert fin[-1]["reason"] == "shutdown"
    finally:
        svc.stop()
