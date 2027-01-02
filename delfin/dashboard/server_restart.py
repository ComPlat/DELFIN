"""Older code after a deploy: say so, and start the dashboard again in place.

A deploy replaces the installed tree; a running dashboard (launcher, server,
kernels) keeps the modules it loaded. This module compares the build each of
them started with to the installed one (``delfin.build_marker``), says so in
``delfin-voila status`` and at the top of the page, and restarts on request.

The restart is the launcher's own (``cli_voila._RestartOrder``): on SIGUSR2
it ends its server the way Ctrl+C does -- kept agent sessions go on in the
agent service -- and then replaces itself by a fresh launcher (``execve``):
same process id, terminal, tmux window, working folder, options, port and
login token, so an SSH tunnel and the browser's login stay valid.

Never while something runs that it would cut (:func:`blockers`): a turn, a
background shell, a subagent. Asked by the requester and once more by the
launcher itself, which also refuses. There is no force switch;
``delfin-voila stop`` is the deliberate end.

Rejected: ``stop`` followed by a new start from the outside -- the starter
would have to know the launch's options and environment (its sandbox
settings among them), which are deliberately unreadable to other processes.
A launcher from before this module has no handler, and SIGUSR2 would kill
it: its record lacks ``restart`` and it is never signalled.
"""

from __future__ import annotations

import json
import os
import signal
import subprocess
import sys
import threading
import time
from pathlib import Path
from typing import Optional

from delfin import build_marker
from delfin.dashboard import server_record as _sr

#: What the launcher tells its server and kernels: the build it started with.
BUILD_ENV = "DELFIN_VOILA_BUILD"

#: How often an open page looks at the installed build.
LOOK_EVERY_S = 60.0

#: A page still there this long after its restart was asked for says so.
NOT_RESTARTED_S = 60.0

OLD_LAUNCHER = ("It started before dashboards could restart themselves: end it once with "
                "`delfin-voila stop` (in the Windows app: More > Stop dashboard), then start "
                "it again the way you always do.")


# -- what a restart would cut -------------------------------------------------------

def _below(pid: int, ancestor: int) -> bool:
    """Whether ``pid`` is ``ancestor`` or runs below it."""
    from delfin.agent.service.supervisor import _ppid
    hops = 0
    while pid > 1 and hops < 64:
        if pid == ancestor:
            return True
        pid, hops = _ppid(pid), hops + 1
    return False


def blockers(record: Optional[dict]) -> list[str]:
    """What a restart of ``record``'s dashboard would cut, in words; [] when
    nothing. What cannot be told apart from its own counts as its own."""
    if not record:
        return ["the dashboard server's record is missing"]
    launcher = int(record.get("pid") or 0)
    found = []
    # Here, not above: it loads delfin.agent, and the dashboard package (the
    # lab stop with it) must load where that is broken.
    from delfin.dashboard import turn_record
    turns = turn_record.running_kernel_ids()
    if turns:
        listed = _sr.kernels(record)
        if listed is not None:
            turns &= {str(k.get("id") or "") for k in listed if isinstance(k, dict)}
    if turns:
        found.append("an agent turn runs" if len(turns) == 1
                     else f"{len(turns)} agent turns run")
    from delfin.agent import lifeline, subagents
    listed_children = lifeline.children(launcher)
    if listed_children is None:
        found.append("background shells that could not be counted")
    shells = [pid for pid, kind in listed_children or () if kind == "shell"]
    if shells:
        found.append(f"{len(shells)} background shell{'s' * (len(shells) != 1)} of the "
                     f"agent run{'s' * (len(shells) == 1)}")
    running = list(subagents.read_running().values())
    if any(not (e or {}).get("owner_pid") for e in running):
        found.append("a subagent whose owner cannot be read")
    helpers = [e for e in running
               if _below(int((e or {}).get("owner_pid") or 0), launcher)]
    if helpers:
        found.append(f"{len(helpers)} subagent{'s' * (len(helpers) != 1)} "
                     f"run{'s' * (len(helpers) == 1)}")
    return found


# -- asking for it --------------------------------------------------------------------

def _new_code_loads() -> str:
    """"" when a new launcher would import; else why not (a deploy that is
    half done, a broken one): the running dashboard then stays."""
    code = ("import sys; sys.path[:] = [p for p in sys.path if p not in ('', '.')]; "
            "import delfin.cli_voila, delfin.dashboard.server_restart")
    try:
        done = subprocess.run([sys.executable, "-c", code], stdin=subprocess.DEVNULL,
                              capture_output=True, text=True, timeout=120)
    except (OSError, subprocess.SubprocessError) as exc:
        return f"the installed code could not be tried ({type(exc).__name__})"
    if done.returncode == 0:
        return ""
    last = (done.stderr.strip().splitlines() or ["?"])[-1]
    return f"the installed code does not load ({build_marker.clean(last)})"


def refusal(record: Optional[dict]) -> str:
    """Why this dashboard is not restarted now, or ""."""
    if not record or not _sr.alive(record):
        return "No dashboard server runs on this host."
    if record.get("restart") is not True:
        return "Not restarted. " + OLD_LAUNCHER
    cut = blockers(record)
    if cut:
        return ("Not restarted: " + ", ".join(cut) + ". Nothing was stopped; try again "
                "once that is done.")
    why = _new_code_loads()
    return f"Not restarted: {why}. Nothing was stopped." if why else ""


def order(record: dict) -> bool:
    """Tell the launcher to restart (after :func:`refusal` said "")."""
    if not _sr.alive(record) or record.get("restart") is not True:
        return False
    try:
        os.kill(int(record["pid"]), signal.SIGUSR2)
    except (OSError, ValueError, KeyError):
        return False
    return True


def wait_restarted(record: dict, timeout: float) -> Optional[dict]:
    """The record of the restarted server once it answers, or None. The
    process is the same one; its record is a new one."""
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        now = _sr.read()
        if (now and _sr.alive(now) and _sr.port_answers(now)
                and float(now.get("started_at") or 0) > float(record.get("started_at") or 0)):
            return now
        if not _sr.alive(record):
            return None
        time.sleep(0.25)
    return None


# -- saying it --------------------------------------------------------------------------

def status_lines(record: Optional[dict]) -> list[str]:
    """What ``delfin-voila status`` says about the code that runs; [] on an
    install without a build marker."""
    now = build_marker.installed()
    if not now:
        return []
    lines = []
    if record is not None:
        if build_marker.outdated(record.get("build"), now):
            lines += [f"  Older code: this dashboard started with "
                      f"{build_marker.words(record.get('build'))}; installed is "
                      f"{build_marker.words(now)}.",
                      "  Restart it: delfin-voila restart  (same address; refuses while a turn runs)"
                      if record.get("restart") is True else "  " + OLD_LAUNCHER]
        else:
            lines.append(f"  Code: {build_marker.words(now)} (the installed one)")
    from delfin.agent.service import rundir
    pid = rundir.service_pid()
    run = rundir.read_run_file() or {}
    if pid and int(run.get("pid") or 0) == pid and build_marker.outdated(run.get("build"), now):
        lines.append(f"  Older code: your agent service (pid {pid}) started with "
                     f"{build_marker.words(run.get('build'))}. It moves over by itself the next "
                     "time a window connects while it is idle; now: delfin-agent service restart")
    return lines


def page_state(env: Optional[dict] = None) -> tuple[bool, str]:
    """(older code runs behind this page, the sentence that says so)."""
    env = os.environ if env is None else env
    now = build_marker.installed()
    if not now:
        return False, ""
    mine = build_marker.STARTED
    # Only under a launcher: its build, or none from one that never said.
    server = env.get(BUILD_ENV, "") if env.get("DELFIN_VOILA_PORT") else now
    for started in (server, mine):
        if build_marker.outdated(started, now):
            return True, (f"DELFIN was updated ({build_marker.words(now)}). This dashboard still "
                          f"runs {build_marker.words(started)}.")
    return False, ""


_RELOAD_JS = """
(function () {
  if (window.__delfinRestart) return;
  window.__delfinRestart = true;
  var to = %(to)s, down = false, began = Date.now();
  function again() {
    if (Date.now() - began < 180000) setTimeout(look, 1000);
    else window.__delfinRestart = false;
  }
  function look() {
    fetch('/login', {cache: 'no-store', credentials: 'same-origin'}).then(function (r) {
      if (r.ok && down) window.location.assign(to); else again();
    }).catch(function () { down = true; again(); });
  }
  look();
})();
"""


def reload_js(env: Optional[dict] = None) -> str:
    """The page waits for the server to go and come back, then opens the
    dashboard's own address (this page's kernel is gone by then)."""
    from delfin.dashboard.session import DASHBOARD_PATH_ENV
    env = os.environ if env is None else env
    path = str(env.get(DASHBOARD_PATH_ENV) or "/").split("?")[0]
    if not path.startswith("/") or path.startswith("//"):
        path = "/"
    return _RELOAD_JS % {"to": json.dumps(path).replace("<", "\\u003c")}


class Notice:
    """The bar at the top of the page: hidden until the code behind it is
    older than the installed one, then what runs and Restart now."""

    def __init__(self, run_js, *, env: Optional[dict] = None, poll: bool = True):
        import ipywidgets as W

        from delfin.dashboard import header_ui as HU
        self._run_js = run_js
        self._env = env
        self.text = W.HTML("")
        self.button = HU.icon_button(
            "Restart now", "Start this dashboard again on the installed code: same address and "
            "login. Refuses while an agent turn runs; kept agent sessions go on.",
            "delfin-btn", on_click=self.restart)
        self.box = HU.classed(W.HBox([self.text, self.button]), "delfin-preview-bar")
        self.box.layout.display = "none"
        self.look()
        if poll and build_marker.installed():
            threading.Thread(target=self._poll, name="delfin-build-look", daemon=True).start()

    def _poll(self) -> None:
        while self.box.layout.display == "none":
            time.sleep(LOOK_EVERY_S)
            try:
                self.look()
            except Exception:  # noqa: BLE001 - looked at again in a minute
                pass

    def _say(self, text: str) -> None:
        import html
        self.text.value = f"<div>{html.escape(text)}</div>"

    def look(self) -> bool:
        old, sentence = page_state(self._env)
        if old:
            record = _sr.read()
            can = bool(record and record.get("restart") is True)
            self.button.layout.display = "" if can else "none"
            self._say(sentence + (" A restart takes about half a minute; text you have not sent "
                                  "yet is lost." if can else " " + OLD_LAUNCHER))
            self.box.layout.display = ""
        return old

    def restart(self) -> None:
        self.button.disabled = True
        self._say("Checking that nothing is running ...")
        record = _sr.read()
        try:
            why = refusal(record)
        except Exception as exc:  # noqa: BLE001 - what runs cannot be told: not now
            why = f"Not restarted: what runs could not be checked ({type(exc).__name__})."
        if not why:
            self._say("Restarting. This page opens again by itself.")
            self._run_js(reload_js(self._env))
            if order(record):
                late = threading.Timer(NOT_RESTARTED_S, self._still_here)
                late.daemon = True
                late.start()
                return
            why = "Not restarted: the dashboard's launcher could not be reached."
        self._say(why)
        self.button.disabled = False

    def _still_here(self) -> None:
        self._say("The dashboard did not restart; something may have started meanwhile. "
                  "`delfin-voila status` shows what runs.")
        self.button.disabled = False


def notice_boxes(ctx, in_preview: bool) -> list:
    """The bar for the page header; [] in a preview or when it cannot be built."""
    if in_preview:
        return []
    try:
        return [Notice(ctx.run_js).box]
    except Exception:  # noqa: BLE001 - the page goes without the bar
        return []
