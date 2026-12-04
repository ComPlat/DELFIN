"""The URL cannot choose anything but the agent window or the whole dashboard.

`?only=agent&agent=<session id>` makes `create_dashboard` build ONE tab on
one session (the agent beside the home tab, in a second window). The query
string is written by whoever types the address, so it is the untrusted
input of this feature and is held to three rules here, each at the product's
own entry point (`create_dashboard`, not a helper):

* it can select exactly two pages -- the agent window, or the whole
  dashboard -- and nothing else, whatever the value says;
* a session id that the product could not have minted (it mints
  `uuid.uuid4().hex`, 32 lowercase hex) is refused, so a path traversal,
  a 400-character string or an HTML fragment never becomes one;
* a session that is not openable is said so, and no empty session is
  handed over in its place.

The tests run `create_dashboard` in a CHILD process, the way the dashboard
tests in this repo drive a real render (tests/test_tab_schedule.py): a
build of the whole page in the test process would build every tab and
leave tab-local timers and threads behind. The child prints one JSON line
the test reads, so a failed build is reported as an error rather than
silently counted as "no tab".
"""

from __future__ import annotations

import json
import os
import subprocess
import sys

import pytest

#: A session id of the shape the product mints (`uuid.uuid4().hex`).
SID = "0123456789abcdef0123456789abcdef"


def _build(tmp_path, *, request_url: str | None, explicit: str = "",
           explicit_sid: str = "", running_elsewhere: bool = False):
    """Run `create_dashboard` in a child and report what it built.

    ``explicit`` (``"only"``/``"session"``) forces the arguments instead of
    the URL, which is the caller route (a script, a test); otherwise the
    request is only in ``VOILA_REQUEST_URL`` -- the channel Voila actually
    sets in a rendered kernel.
    """
    from conftest import child_env

    env = child_env(tmp_path)
    env.pop("VOILA_REQUEST_URL", None)
    if request_url is not None:
        env["VOILA_REQUEST_URL"] = request_url
    # The child must import the tree this suite runs FROM, not whatever a
    # PYTHONPATH happens to put first: under a harness that carries its own
    # copy of delfin, the child would otherwise build THAT code and the
    # test would pass without ever reaching the branch under test.
    import delfin
    from pathlib import Path
    repo_root = Path(delfin.__file__).resolve().parent.parent
    env["PYTHONPATH"] = str(repo_root) + (
        os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    code = (
        "import json\n"
        "import delfin.dashboard as d\n"
        "d.display = lambda *a, **k: None\n"
        + ("import ipywidgets as _w\n"
           "_asked = []\n"
           "d._session.build_returning_banner = lambda *a, **k: "
           "(_asked.append(1), _w.HTML('running elsewhere'))[1]\n"
           if running_elsewhere else "_asked = []\n")
        + ("kw = {'only': 'agent', 'agent_session': %r}\n" % (explicit_sid or SID)
           if explicit else "kw = {}\n")
        + "ctx = d.create_dashboard(backend='local', **kw)\n"
        "print(json.dumps({\n"
        "  'ids': [s.get('id') for s in ctx.tab_specs],\n"
        "  'titles': [s.get('title') for s in ctx.tab_specs],\n"
        "  'solo_agent': getattr(ctx, 'solo_agent', None),\n"
        "  'banner_asked': len(_asked),\n"
        "}))\n"
    )
    done = subprocess.run([sys.executable, "-c", code], capture_output=True,
                          text=True, env=env, cwd=str(tmp_path))
    assert done.returncode == 0, done.stderr[-1500:]
    line = [l for l in done.stdout.splitlines() if l.startswith("{")]
    assert line, f"the build printed no report: {done.stdout[-800:]!r}"
    return json.loads(line[-1])


# -- the request selects one of exactly two pages ---------------------------------

def test_a_valid_request_builds_the_agent_tab_alone(tmp_path):
    """The feature itself: one tab -- the agent tab -- on that session."""
    got = _build(tmp_path, request_url=f"http://h:8888/voila/render/d.ipynb"
                                       f"?only=agent&agent={SID}")
    assert got["ids"] == ["agent"], got
    assert got["solo_agent"] == SID, got
    # A value the URL route refuses builds the whole dashboard here too:
    # '../../planted' read a file outside the sessions directory before.
    bad = _build(tmp_path, request_url=None, explicit="only",
                 explicit_sid="../../planted")
    assert len(bad["ids"]) > 1 and bad["solo_agent"] is None, bad


def test_the_whole_dashboard_is_built_without_a_solo_request(tmp_path):
    """The control for the test above: with no query the page is whole, so
    "one tab" is about the request and not about a build that always gives
    one tab."""
    got = _build(tmp_path, request_url="http://h:8888/voila/render/d.ipynb")
    assert len(got["ids"]) > 1, got
    assert "agent" in got["ids"], got
    assert got["solo_agent"] is None, got


@pytest.mark.parametrize("only", ["home", "agentx", "AGENT2", "", "agent/../home"])
def test_no_other_only_value_selects_a_page(tmp_path, only):
    """A typo must not quietly give a page with one tab: anything but the
    one known value is the whole dashboard (not a crash, not a solo page)."""
    got = _build(tmp_path, request_url=f"http://h:8888/voila/render/d.ipynb"
                                       f"?only={only}&agent={SID}")
    assert len(got["ids"]) > 1, (only, got)
    assert got["solo_agent"] is None, (only, got)


# -- the session id is allow-listed ----------------------------------------------

@pytest.mark.parametrize("bad", [
    "../../../etc/passwd",              # traversal
    "A" * 400,                          # unbounded length
    "<img src=x onerror=alert(1)>",     # an HTML fragment
    "0123456789abcdef0123456789abcde",  # one character short
    "0123456789abcdef0123456789abcdefx",  # one character long
    "0123456789ABCDEF0123456789ABCDEF",   # right length, not lowercase hex
    "someone-elses-session",            # a well-meant but impossible id
])
def test_a_value_that_is_not_a_session_id_is_refused(tmp_path, bad):
    """The query is untrusted input. A value that is not 32 lowercase hex
    characters is not a session id, so it does not select a solo window: the
    page stays the whole dashboard and the bad value reaches nothing."""
    got = _build(tmp_path, request_url="http://h:8888/voila/render/d.ipynb"
                                       f"?only=agent&agent={bad}")
    assert len(got["ids"]) > 1, (bad, got)
    assert got["solo_agent"] is None, (bad, got)
    # The refused value is nowhere in the page's own report.
    assert bad not in json.dumps(got), (bad, got)


def test_a_window_of_its_own_never_says_another_session_is_running(tmp_path):
    """The banner "A session is still running -- this window is a new, empty
    one" is for a person landing on a fresh dashboard. A window opened FOR a
    running session is attached to it; the session the banner named was the
    window that opened it (reported 2026-12-04). The whole dashboard still
    asks (control)."""
    solo = _build(tmp_path, request_url="http://h:8888/voila/render/d.ipynb"
                                        f"?only=agent&agent={SID}",
                  running_elsewhere=True)
    assert solo["ids"] == ["agent"], solo
    assert solo["banner_asked"] == 0, solo
    whole = _build(tmp_path, request_url="http://h:8888/voila/render/d.ipynb",
                   running_elsewhere=True)
    assert whole["banner_asked"] == 1, whole


def test_the_caller_route_is_allow_listed_too(tmp_path):
    """A script passes the two arguments instead of the URL; it must not be
    able to select a page by a value the URL would have refused."""
    got = _build(tmp_path, request_url=None, explicit="only")
    # The explicit route is a caller's own choice, so it does build the
    # window -- and it is the SAME window: nothing here can reach another
    # page. What it must never do is carry an invalid id into the page.
    assert got["ids"] == ["agent"], got
    assert got["solo_agent"] == SID, got
    # A value the URL route refuses builds the whole dashboard here too:
    # '../../planted' read a file outside the sessions directory before.
    bad = _build(tmp_path, request_url=None, explicit="only",
                 explicit_sid="../../planted")
    assert len(bad["ids"]) > 1 and bad["solo_agent"] is None, bad
