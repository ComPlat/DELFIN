#!/usr/bin/env python3
"""Real-page check of the dashboard's agent tab, in one command.

Starts the real dashboard (``python -m delfin.cli_voila``) against a
scripted model server, opens it in headless Chromium and records what the
agent tab shows.

Input:
    --out DIR          where record.json, screenshots and logs are written
    --tree PATH        the DELFIN checkout the dashboard runs from
                       (default: the checkout this script lives in)
    --scenario NAME    composer | service-session
    --timeout S        hard deadline for the whole check (SIGALRM)
    --server-python P  interpreter that runs the dashboard and the agent
                       service (default: $DELFIN_PAGE_CHECK_SERVER_PYTHON,
                       else this interpreter)

This script itself must run on an interpreter that has ``playwright`` and
its chromium. The dashboard interpreter needs voila and DELFIN's
dashboard dependencies; the two may be different environments.

Output: ``DIR/record.json`` (also printed), ``DIR/*.png``,
``DIR/logs/{voila,service,model}.log``. Exit code 0 when the scenario's
check passed, 1 when it ran and failed, 2 on a usage error.

Scenarios:
    composer         open the agent tab, select the scripted provider and
                     model, send one prompt, wait for the agent's reply
    service-session  start a private agent service, run one turn in a
                     session there, then open the dashboard and record
                     what the sidebar's running-sessions list shows
    sidebar          a service with a front session, a background run and
                     a saved (ended) session; the agent tab's sidebar and
                     control row photographed at 1366x768 and 1920x1080,
                     the resume field with a typed filter, and the
                     sidebar's text recorded
    keep             the keep switches measured by process: page A runs
                     three sessions, one switched to "Keep session" and
                     working when the page closes; the
                     page is closed; the record says whether A's kernel
                     process ended (pid, not id), which session the
                     agent service runs afterwards, and what a newly
                     opened page B lists as running. Then B switches the
                     kept session off and is closed: the session must
                     end with it. On a tree without the switches the
                     same steps run as the control, and the record says
                     which switch was missing
    hosted           one session, every surface: started in page A, it is
                     listed and joined by a window of the agent service
                     (the TUI's hello name) and opened by page B with
                     A's chat; a turn sent from B, and one from the
                     terminal, shows in A; B streams a long answer and
                     stops it, answers an approval whose write draws a 3D
                     card in both pages; a file attached in A and a slash
                     command typed in B show in both; A and B at six
                     sizes. Keep session off, every window closed: it
                     ends. On: it runs on, and page D lists it running and
                     opens it in the full chat. Run on a tree without
                     hosting it is the control: the record says which
                     step had nothing to show

Isolation, each point measured as a failure before it was encoded here:
  * The dashboard's environment is built from nothing (no VSCODE_*,
    BROWSER, TERM_PROGRAM, LD_LIBRARY_PATH, no provider keys of the
    caller); a VS Code terminal's variables made the dashboard open a tab
    on the desktop, and LD_LIBRARY_PATH swapped libstdc++ under sqlite3.
  * Its own HOME, DELFIN_SCRATCH_STATE and workspace: no write reaches the
    caller's ~/.delfin.
  * DELFIN_RUNTIME_DIR is a short 0700 directory under /tmp: AF_UNIX
    paths are limited to 108 bytes, and a longer runtime path breaks the
    agent service's socket without an error on the page.
  * The agent tab is only built when a backend is configured; a
    placeholder ANTHROPIC_API_KEY makes it visible, and the page is then
    switched to the scripted ollama endpoint (OLLAMA_HOST).
  * Cleanup runs in ``finally`` and on the deadline: the dashboard's
    process group is terminated, an agent service on the private socket
    is asked to shut down, any remaining process carrying this run's
    DELFIN_RUNTIME_DIR is killed, and the runtime directory is removed.
    Only processes this check started are touched. An earlier ad-hoc
    check without this left a dashboard running for seven hours.
  * No CDP debugger: Debugger.enable/pause hangs this page.

Rejected: a pytest test with a real browser. The suite's browser tests
are skipped on most machines and take minutes under load; this is a tool
a person or an agent runs on purpose, with its record kept as evidence.
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import signal
import socket
import subprocess
import sys
import tempfile
import time
import urllib.request
from pathlib import Path
from typing import Optional

SCENARIOS = ("composer", "service-session", "sidebar", "keep", "sync", "hosted")

#: The viewports the sidebar scenario photographs: a laptop and a wide
#: screen.
VIEWPORTS = ((1366, 768), (1920, 1080), (1280, 720), (2560, 1440),
             (900, 1400), (390, 844))

#: Measured at every viewport: whether the page itself scrolls (it should
#: fit the window; inner areas scroll), and every pair of visible controls
#: in the sidebar and in the session's control row that overlap.
_LAYOUT_JS = """() => {
  const vis = e => { const r = e.getBoundingClientRect();
    return e.offsetParent !== null && r.width > 0 && r.height > 0 ? r : null; };
  const doc = document.scrollingElement || document.documentElement;
  const cells = document.querySelector('#rendered_cells');
  const out = {page_scroll_y: Math.max(0, doc.scrollHeight - window.innerHeight),
               page_scroll_x: Math.max(0, doc.scrollWidth - window.innerWidth),
               cells_scroll_y: cells ? Math.max(0, cells.scrollHeight - cells.clientHeight) : null,
               overlaps: []};
  const groups = [];
  const side = document.querySelector('.delfin-sessions');
  if (side) {
    groups.push(['sidebar', Array.from(side.children)]);
    const list = side.querySelector('.delfin-session-list');
    if (list) groups.push(['list', Array.from(list.children)]);
  }
  const rows = Array.from(document.querySelectorAll('.delfin-agent-root .widget-hbox'))
    .filter(e => vis(e));
  if (rows.length) groups.push(['controls', Array.from(rows[0].children)]);
  for (const [name, kids] of groups) {
    const boxes = kids.map(k => [k, vis(k)]).filter(p => p[1]);
    for (let i = 0; i < boxes.length; i++) for (let j = i + 1; j < boxes.length; j++) {
      const a = boxes[i][1], b = boxes[j][1];
      const w = Math.min(a.right, b.right) - Math.max(a.left, b.left);
      const h = Math.min(a.bottom, b.bottom) - Math.max(a.top, b.top);
      if (w > 1 && h > 1) out.overlaps.push(name + ': ' +
        (boxes[i][0].innerText || boxes[i][0].className).slice(0, 30) + ' / ' +
        (boxes[j][0].innerText || boxes[j][0].className).slice(0, 30));
    }
  }
  if (side) { const r = side.getBoundingClientRect();
    out.sidebar = [Math.round(r.left), Math.round(r.top), Math.round(r.width), Math.round(r.height)];
    out.sidebar_offscreen_x = r.right > window.innerWidth + 1 || r.left < -1; }
  return out;
}"""

#: The keep scenario's window grace (DELFIN_SESSION_GRACE_SECONDS): short,
#: so a closed page's kernel ends within the check, not after 90 s.
KEEP_GRACE_S = 8
#: How long the keep scenario waits for a kernel process to end, and for a
#: kept session to appear in (or leave) the agent service.
WAIT_KERNEL_END = 180
WAIT_HANDOVER = 180
TOKEN = "delfin-page-check-token-0123456789abcdef"
PLACEHOLDER_KEY = "placeholder-only-shows-the-agent-tab"
PROMPT = "hello from the page check"
SERVER_PYTHON_ENV = "DELFIN_PAGE_CHECK_SERVER_PYTHON"

#: AF_UNIX sun_path is 108 bytes on Linux; leave room for the name.
MAX_SOCKET_PATH = 100

# Waits, in seconds. Generous on purpose: on a shared host at load 300+
# the first render of the dashboard takes minutes.
WAIT_SERVER = 300
WAIT_PAGE = 600
WAIT_COMPOSER = 420
WAIT_REPLY = 180
WAIT_RUNNING = 180
REPLY_SETTLE = 5
SCREENSHOT_TIMEOUT_MS = 120_000


class Deadline(Exception):
    """The --timeout ran out, or the check was asked to stop."""


def default_tree() -> Path:
    return Path(__file__).resolve().parents[1]


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        prog="page_check.py",
        description="Real-page check of the dashboard's agent tab.")
    p.add_argument("--out", required=True, type=Path,
                   help="output directory for record.json, screenshots, logs")
    p.add_argument("--tree", type=Path, default=default_tree(),
                   help="DELFIN checkout the dashboard runs from")
    p.add_argument("--scenario", choices=SCENARIOS, default="composer")
    p.add_argument("--timeout", type=int, default=1800,
                   help="hard deadline for the whole check, seconds")
    p.add_argument("--server-python", type=Path,
                   default=Path(os.environ.get(SERVER_PYTHON_ENV)
                                or sys.executable),
                   help=f"interpreter for the dashboard (env {SERVER_PYTHON_ENV})")
    args = p.parse_args(argv)
    if args.timeout <= 0:
        p.error("--timeout must be positive")
    args.tree = args.tree.resolve()
    if not (args.tree / "delfin" / "cli_voila.py").is_file():
        p.error(f"--tree {args.tree} is not a DELFIN checkout")
    args.out = args.out.resolve()
    return args


def make_runtime_dir(base: str = "/tmp") -> Path:
    """A short, private DELFIN_RUNTIME_DIR; refused if the socket path
    inside it would not fit in an AF_UNIX address."""
    path = Path(tempfile.mkdtemp(prefix="dpc-", dir=base))
    os.chmod(path, 0o700)
    sock = service_socket(path)
    if len(str(sock).encode()) > MAX_SOCKET_PATH:
        shutil.rmtree(path, ignore_errors=True)
        raise ValueError(f"socket path too long ({len(str(sock))} bytes): {sock}")
    return path


def service_socket(runtime: Path) -> Path:
    """Where the agent service listens for this runtime dir
    (delfin/agent/service/rundir.py: socket_path)."""
    return Path(runtime) / f"delfin-{os.getuid()}" / "agent.sock"


def server_env(*, server_python: Path, tree: Path, home: Path, scratch: Path,
               runtime: Path, workspace: Path, model_port: int) -> dict:
    """The dashboard's whole environment, built from nothing.

    Nothing of the caller's environment is inherited: no VS Code or
    browser hooks, no loader path, no provider credentials."""
    return {
        "PATH": f"{Path(server_python).parent}:/usr/bin:/bin",
        "LANG": "C.UTF-8",
        "HOME": str(home),
        "PYTHONPATH": str(tree),
        "DELFIN_SCRATCH_STATE": str(scratch),
        "DELFIN_RUNTIME_DIR": str(runtime),
        "DELFIN_AGENT_WORKSPACE": str(workspace),
        "DELFIN_NO_BROWSER": "1",
        "DELFIN_CLASSIFIER": "off",
        "JUPYTER_TOKEN": TOKEN,
        # Sessions start in the workspace, not in the checkout the server
        # runs from: a second session there was given a worktree of the
        # checkout under test.
        "DELFIN_LAUNCH_CWD": str(workspace),
        "OLLAMA_HOST": f"http://127.0.0.1:{model_port}",
        "PYTHON_KEYRING_BACKEND": "keyring.backends.null.Keyring",
        "ANTHROPIC_API_KEY": PLACEHOLDER_KEY,
    }


def free_port() -> int:
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        return int(s.getsockname()[1])


def _pids_with_env(name: str, value: str) -> list[int]:
    """This user's processes whose environment has name=value."""
    needle = f"{name}={value}".encode()
    found = []
    for entry in os.listdir("/proc"):
        if not entry.isdigit() or int(entry) == os.getpid():
            continue
        try:
            if os.stat(f"/proc/{entry}").st_uid != os.getuid():
                continue
            with open(f"/proc/{entry}/environ", "rb") as fh:
                env = fh.read().split(b"\0")
        except OSError:
            continue
        if needle in env:
            found.append(int(entry))
    return found


def _in_main_thread() -> bool:
    import threading
    return threading.current_thread() is threading.main_thread()


def _signal_all(pids: list[int], sig: int) -> None:
    for pid in pids:
        try:
            os.kill(pid, sig)
        except ProcessLookupError:
            pass


class Cleanup:
    """Everything this check started, and how to end it. Idempotent."""

    def __init__(self, grace: float = 20.0) -> None:
        #: seconds between SIGTERM and SIGKILL
        self.grace = grace
        self.groups: list[subprocess.Popen] = []
        self.runtime: Path | None = None
        self.work: Path | None = None
        self.model_server = None
        self.tree: Path | None = None
        #: Where the agent service's own logs are copied before the work
        #: folder goes (they are the evidence when a step fails).
        self.out: Path | None = None
        self.report: dict = {}
        self._done = False

    def add_group(self, proc: subprocess.Popen) -> None:
        self.groups.append(proc)

    def _shutdown_service(self) -> str:
        if self.runtime is None:
            return "none"
        sock = service_socket(self.runtime)
        if not sock.exists():
            return "none"
        try:
            if self.tree is not None and str(self.tree) not in sys.path:
                sys.path.insert(0, str(self.tree))
            from delfin.agent.service.client import ServiceClient
            with ServiceClient(sock, timeout=5.0, client="page-check") as c:
                c.request("service.shutdown", timeout=20)
            return "shutdown"
        except Exception as exc:  # the sweep below still ends it
            return f"shutdown failed: {type(exc).__name__}"

    def _end_group(self, proc: subprocess.Popen) -> str:
        if proc.poll() is not None:
            return "exited"
        try:
            os.killpg(proc.pid, signal.SIGTERM)
        except ProcessLookupError:
            return "exited"
        try:
            proc.wait(timeout=self.grace)
            return "terminated"
        except subprocess.TimeoutExpired:
            try:
                os.killpg(proc.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            proc.wait(timeout=10)
            return "killed"

    def run(self) -> dict:
        if self._done:
            return self.report
        self._done = True
        signal.alarm(0)
        # A second Ctrl-C must not abandon the cleanup half way; it is
        # bounded (about a minute) and SIGKILL still ends this process.
        if _in_main_thread():
            for sig in (signal.SIGTERM, signal.SIGINT):
                signal.signal(sig, signal.SIG_IGN)
        rep = self.report
        rep["service"] = self._shutdown_service()
        rep["groups"] = [self._end_group(p) for p in self.groups]
        leftover: list[int] = []
        if self.runtime is not None:
            # Kernels and services leave the dashboard's process group;
            # they still carry this run's runtime dir in their environment.
            leftover = _pids_with_env("DELFIN_RUNTIME_DIR", str(self.runtime))
            _signal_all(leftover, signal.SIGTERM)
            deadline = time.time() + self.grace
            while time.time() < deadline and _pids_with_env(
                    "DELFIN_RUNTIME_DIR", str(self.runtime)):
                time.sleep(0.5)
            _signal_all(_pids_with_env("DELFIN_RUNTIME_DIR", str(self.runtime)),
                        signal.SIGKILL)
            shutil.rmtree(self.runtime, ignore_errors=True)
            rep["runtime_dir_removed"] = not self.runtime.exists()
        rep["leftovers_ended"] = len(leftover)
        if self.model_server is not None:
            self.model_server.shutdown()
        if self.work is not None:
            service = self.work / "home" / ".delfin" / "agent_service"
            if self.out is not None and service.is_dir():
                for part in ("logs", "run"):
                    try:
                        shutil.copytree(service / part,
                                        self.out / "logs" / "agent_service" / part,
                                        dirs_exist_ok=True)
                    except OSError:
                        pass
            shutil.rmtree(self.work, ignore_errors=True)
        return rep


_SIGNALS = (signal.SIGALRM, signal.SIGTERM, signal.SIGINT)


def install_deadline(seconds: int) -> dict:
    """SIGALRM after ``seconds``, SIGTERM and SIGINT: each raises Deadline
    in the main thread, so the ``finally`` with the cleanup runs. Returns
    the previous handlers for :func:`restore_signals`."""
    def _raise(signum, _frame):
        raise Deadline(f"stopped by signal {signal.Signals(signum).name}")
    previous = {sig: signal.getsignal(sig) for sig in _SIGNALS}
    for sig in _SIGNALS:
        signal.signal(sig, _raise)
    signal.alarm(seconds)
    return previous


def restore_signals(previous: dict) -> None:
    signal.alarm(0)
    for sig, handler in previous.items():
        signal.signal(sig, handler)


def _git_head(tree: Path) -> str:
    try:
        return subprocess.run(["git", "-C", str(tree), "rev-parse", "HEAD"],
                              capture_output=True, text=True,
                              timeout=30).stdout.strip()
    except Exception:
        return ""


def _start_service(args, env, work, cleanup: Cleanup, rec: dict, model_name: str,
                   *, extra: bool = False):
    """A private agent service with one session that ran a turn. ``extra``:
    also a background run (a session in a worktree folder) and a saved
    session that ended, for the sidebar's groups and the resume list."""
    from delfin.agent.service.client import ServiceClient
    logs = args.out / "logs"
    proc = subprocess.Popen(
        [str(args.server_python), "-m", "delfin.agent.service.supervisor",
         "--idle-exit", str(args.timeout)],
        cwd=str(work / "ws"), env=env, stdout=open(logs / "service.log", "wb"),
        stderr=subprocess.STDOUT, start_new_session=True)
    cleanup.add_group(proc)
    sock = service_socket(cleanup.runtime)
    t0 = time.time()
    while not sock.exists():
        if proc.poll() is not None:
            raise RuntimeError(f"agent service exited with {proc.returncode}")
        if time.time() - t0 > WAIT_SERVER:
            raise RuntimeError("agent service socket did not appear")
        time.sleep(0.5)
    with ServiceClient(sock, client="page-check", timeout=30.0) as c:
        sid = c.request("session.create", {
            "cwd": str(work / "ws"), "provider": "ollama", "model": model_name,
            "attach": True}, timeout=180)["sessionId"]
        start = len(c.events)
        c.request("session.prompt", {"sessionId": sid, "text": PROMPT})
        c.wait_for(lambda e: e.get("type") == "turn.ended"
                   and e.get("session") == sid, after=start, timeout=WAIT_REPLY)
        rec["service_session"] = sid
        if extra:
            background = work / "ws" / ".delfin" / "worktrees" / "delfin-wt-0a1b2c3d"
            background.mkdir(parents=True, exist_ok=True)
            for cwd, text, end in ((background, "background run: nightly check", False),
                                   (work / "ws", "saved session: earlier work", True)):
                other = c.request("session.create", {
                    "cwd": str(cwd), "provider": "ollama", "model": model_name,
                    "attach": True}, timeout=180)["sessionId"]
                start = len(c.events)
                c.request("session.prompt", {"sessionId": other, "text": text})
                c.wait_for(lambda e, _o=other: e.get("type") == "turn.ended"
                           and e.get("session") == _o, after=start, timeout=WAIT_REPLY)
                if end:
                    c.request("session.shutdown", {"sessionId": other}, timeout=60)
            time.sleep(3)
        rec["service_sessions"] = [s["sessionId"]
                                   for s in c.request("sessions.list")["sessions"]]
    rec["timings_s"]["service_turn"] = round(time.time() - t0, 1)


def _shot(page, args, name: str, rec: dict) -> None:
    path = args.out / f"{name}.png"
    try:
        page.screenshot(path=str(path), timeout=SCREENSHOT_TIMEOUT_MS)
        rec["screenshots"].append(path.name)
    except Exception as exc:
        rec.setdefault("screenshot_errors", []).append(f"{name}: {type(exc).__name__}")


def _visible(page, selector: str) -> int:
    return page.evaluate(
        "sel => Array.from(document.querySelectorAll(sel))"
        ".filter(e => e.offsetParent !== null).length", selector)


def _text(page, selector: str) -> str:
    return page.evaluate(
        "sel => Array.from(document.querySelectorAll(sel))"
        ".map(e => e.innerText).join(' | ')", selector)


def _open_agent_tab(browser, args, url: str, rec: dict, *, name: str = "",
                    viewport: tuple = (1400, 1000)):
    """A new page on the dashboard with its agent tab open and the composer
    shown. Each page is a kernel of its own. Returns (page, errors)."""
    t = rec["timings_s"]
    t0 = time.time()
    page = browser.new_page(viewport={"width": viewport[0], "height": viewport[1]})
    errors: list[str] = []
    page.on("pageerror", lambda e: errors.append(str(e)[:200]))
    # "commit", not "domcontentloaded": voila holds the document
    # open while the kernel renders, and a render that never ends
    # should still leave a screenshot of how far it came.
    page.goto(f"{url}/?token={TOKEN}", wait_until="commit",
              timeout=WAIT_PAGE * 1000)
    # Under a load of several hundred Voila sometimes sends a widget's view
    # before its model ("Error displaying widget: model not found", seen on
    # origin/main as on a branch): that page never renders, and a new one
    # (a new kernel) is the way on. Four times at most.
    deadline, reloads = time.time() + WAIT_PAGE, 0
    while True:
        if _visible(page, ".delfin-session-strip, .delfin-sessions"):
            break
        broken = "model not found" in (page.evaluate(
            "() => document.body ? document.body.innerText.slice(0, 2000) : ''") or "")
        if time.time() > deadline or (broken and reloads >= 4):
            _shot(page, args, f"not_rendered{name}", rec)
            rec["page_errors"] = errors[:10]
            raise RuntimeError("the dashboard did not render"
                               + (" (model not found)" if broken else ""))
        if broken:
            reloads += 1
            rec.setdefault("reloads", []).append(name or "page")
            time.sleep(5)
            page.goto(f"{url}/?token={TOKEN}", wait_until="commit",
                      timeout=WAIT_PAGE * 1000)
            continue
        time.sleep(3)
    t[f"page_loaded{name}"] = round(time.time() - t0, 1)
    tabs = page.evaluate("() => Array.from(document.querySelectorAll("
                         "'.lm-TabBar-tab')).map(t => t.innerText.trim())")
    rec["tabs"] = tabs
    target = next((x for x in tabs if "agent" in x.lower()), None)
    rec["agent_tab"] = target
    if target is None:
        _shot(page, args, f"no_agent_tab{name}", rec)
        raise RuntimeError("no agent tab on the page")
    # The tab is built on first open.
    page.locator(".lm-TabBar-tab").filter(has_text=target).first.click()
    # The agent tab's own composer, or a service session's view -- the one
    # on screen: several sessions share the page and the first match may be
    # a hidden one.
    if _until(lambda: _visible(page, ".delfin-agent-input textarea"),
              WAIT_COMPOSER, 2) is None:
        _shot(page, args, f"stuck{name}", rec)
        raise RuntimeError("no composer on screen")
    t[f"composer{name}"] = round(time.time() - t0, 1)
    time.sleep(3)
    return page, errors


def _drive_page(args, url: str, rec: dict, model_name: str, env: dict,
                cleanup: "Cleanup") -> None:
    from playwright.sync_api import sync_playwright
    t0 = time.time()
    with sync_playwright() as p:
        browser = p.chromium.launch(headless=True)
        try:
            if args.scenario == "keep":
                _keep_check(browser, args, url, rec, model_name, env, cleanup)
                return
            if args.scenario == "sync":
                _sync_check(browser, args, url, rec, model_name, env)
                return
            if args.scenario == "hosted":
                _hosted_check(browser, args, url, rec, model_name, env, cleanup)
                return
            viewport = VIEWPORTS[0] if args.scenario == "sidebar" else (1400, 1000)
            page, errors = _open_agent_tab(browser, args, url, rec, viewport=viewport)
            rec["composer_visible"] = _visible(page, ".delfin-agent-input textarea")
            _shot(page, args, "opened", rec)
            if args.scenario == "composer":
                _send_prompt(page, args, rec, model_name, t0)
            elif args.scenario == "sidebar":
                _photograph_sidebar(page, args, rec)
            else:
                _read_running(page, args, rec, t0)
            rec["page_errors"] = errors[:10]
        finally:
            browser.close()


#: The element a selector finds that is on screen (several sessions share
#: the page and only the active one is visible).
_VISIBLE_JS = """(sel) => Array.from(document.querySelectorAll(sel))
    .filter(e => e.offsetParent !== null && e.getBoundingClientRect().width > 0)"""


def _pick_visible_model(page, model_name: str) -> dict:
    """Select the scripted provider and model in the visible session's
    dropdowns; returns what was picked."""
    picked = {}
    for label, want in (("Provider:", "ollama"), ("Model:", model_name)):
        got = page.evaluate(
            "([label, want]) => {"
            " const boxes = Array.from(document.querySelectorAll('.widget-dropdown'))"
            "   .filter(b => b.offsetParent !== null && b.innerText.includes(label));"
            " for (const b of boxes) { const s = b.querySelector('select'); if (!s) continue;"
            "   const o = Array.from(s.options).find(o => o.text.toLowerCase().includes(want.toLowerCase()));"
            "   if (!o) return null;"
            "   if (s.value !== o.value) { s.value = o.value;"
            "     s.dispatchEvent(new Event('change', {bubbles: true})); }"
            "   return o.text; }"
            " return null; }", [label, want])
        picked[label.rstrip(":")] = got
        time.sleep(3)
    return picked


def _send_visible(page, text: str, *, wait_s: float = WAIT_REPLY) -> str:
    """Type *text* into the visible composer, send it, and return the
    visible chat's last agent reply once it has settled."""
    page.evaluate(
        "(text) => { const ta = (" + _VISIBLE_JS + ")('.delfin-agent-input textarea')[0];"
        " ta.focus(); ta.value = text;"
        " ta.dispatchEvent(new Event('input', {bubbles: true})); }", text)
    time.sleep(1)
    page.evaluate("() => { const b = (" + _VISIBLE_JS + ")('.delfin-agent-send-row button')[0];"
                  " b.click(); }")
    t_send = time.time()
    reply, settled_at = "", None
    while time.time() - t_send < wait_s:
        now = page.evaluate(
            "() => { const r = (" + _VISIBLE_JS + ")('.delfin-chat-agent');"
            " return r.length ? r[r.length - 1].innerText.trim() : ''; }")
        if now and now == reply and "received" in now:
            settled_at = settled_at or time.time()
            if time.time() - settled_at >= REPLY_SETTLE:
                break
        else:
            reply, settled_at = now, None
        time.sleep(1)
    return reply[:300]


def _sidebar_rows(page) -> list[dict]:
    """Every row of the session sidebar, in order: its text and classes."""
    return page.evaluate(
        "() => Array.from(document.querySelectorAll('.delfin-sessions "
        ".delfin-session-item, .delfin-sessions .delfin-running-item, "
        ".delfin-sessions .delfin-resume-row, .delfin-sessions .delfin-list-divider'))"
        ".filter(e => e.offsetParent !== null)"
        ".map(e => ({text: e.innerText.trim().replace(/\\s+/g, ' ').slice(0, 160),"
        " classes: Array.from(e.classList).filter(c => c.startsWith('delfin-'))}))")


def _switches(page) -> list[dict]:
    """The visible switches and toggles: header and control row."""
    return page.evaluate(
        "() => Array.from(document.querySelectorAll('.delfin-switch, "
        ".delfin-keep-session, .delfin-keep-dashboard'))"
        ".filter(e => e.offsetParent !== null)"
        ".map(e => ({text: e.innerText.trim(), title: e.title || '',"
        " on: e.classList.contains('mod-active'),"
        " classes: Array.from(e.classList).filter(c => c.startsWith('delfin-'))}))")


def _clip(page, args, name: str, rec: dict, selector: str) -> None:
    """A screenshot of the first visible element matching *selector*."""
    path = args.out / f"{name}.png"
    try:
        handle = page.evaluate_handle(
            "(sel) => (" + _VISIBLE_JS + ")(sel)[0] || null", selector)
        element = handle.as_element()
        if element is None:
            rec.setdefault("screenshot_errors", []).append(f"{name}: no {selector}")
            return
        element.screenshot(path=str(path), timeout=SCREENSHOT_TIMEOUT_MS)
        rec["screenshots"].append(path.name)
    except Exception as exc:
        rec.setdefault("screenshot_errors", []).append(f"{name}: {type(exc).__name__}")


def _photograph_sidebar(page, args, rec: dict) -> None:
    """The sidebar and the control row at both viewports, and the resume
    field with a filter typed into it."""
    shots = rec.setdefault("sidebar", {})
    for width, height in VIEWPORTS:
        tag = f"{width}x{height}"
        page.set_viewport_size({"width": width, "height": height})
        time.sleep(4)
        _shot(page, args, f"page_{tag}", rec)
        _clip(page, args, f"sidebar_{tag}", rec, ".delfin-sessions")
        _clip(page, args, f"controls_{tag}", rec, ".delfin-agent-root .widget-hbox")
        shots[tag] = {"rows": _sidebar_rows(page), "switches": _switches(page),
                      "layout": page.evaluate(_LAYOUT_JS)}
    page.set_viewport_size({"width": VIEWPORTS[0][0], "height": VIEWPORTS[0][1]})
    time.sleep(2)
    field = ".delfin-session-resume input"
    if _visible(page, field):
        page.locator(field).first.click()
        time.sleep(2)
        _shot(page, args, "resume_open", rec)
        page.locator(field).first.type("saved", delay=80)
        time.sleep(4)
        _shot(page, args, "resume_typed", rec)
        shots["resume_typed_rows"] = _sidebar_rows(page)
        shown = ("() => document.querySelectorAll('.delfin-resume-pop.delfin-resume-shown')"
                 ".length")
        shots["list_shown_typed"] = page.evaluate(shown)
        page.keyboard.press("ArrowDown")
        time.sleep(1)
        shots["active_after_arrow"] = page.evaluate(
            "() => Array.from(document.querySelectorAll('.delfin-resume-active'))"
            ".map(e => e.innerText.trim())")
        _shot(page, args, "resume_arrow", rec)
        page.keyboard.press("Escape")
        time.sleep(2)
        shots["list_shown_after_escape"] = page.evaluate(shown)
        shots["after_escape_rows"] = _sidebar_rows(page)
        # Enter opens the first offer, and the list closes.
        page.locator(field).first.click()
        page.locator(field).first.fill("")
        page.locator(field).first.type("saved", delay=80)
        time.sleep(4)
        page.keyboard.press("Enter")
        time.sleep(15)
        shots["list_shown_after_enter"] = page.evaluate(shown)
        shots["field_after_enter"] = page.locator(field).first.input_value()
        shots["rows_after_enter"] = _sidebar_rows(page)
        _shot(page, args, "resume_entered", rec)
    rec["sidebar_text"] = page.evaluate(
        "() => ((document.querySelector('.delfin-sessions')||{}).innerText||'')")[:1500]
    rec["ok"] = bool(shots.get(f"{VIEWPORTS[0][0]}x{VIEWPORTS[0][1]}", {}).get("rows"))


# -- the keep check ----------------------------------------------------------

def _kernel_pids(url: str, *, watched: bool = False) -> dict:
    """kernel id -> pid of the process running it (read from /proc by the
    connection file in its command line), for every kernel the server
    lists; ``watched``: only those a window is connected to (a page that
    did not render and was reloaded leaves one without)."""
    try:
        with urllib.request.urlopen(f"{url}/api/kernels?token={TOKEN}", timeout=10) as r:
            ids = [k["id"] for k in json.loads(r.read().decode())
                   if not watched or int(k.get("connections") or 0) > 0]
    except Exception:
        ids = []
    out = {}
    for kid in ids:
        out[kid] = _pid_of_kernel(kid)
    return out


def _pid_of_kernel(kid: str) -> int:
    needle = f"kernel-{kid}.json".encode()
    for entry in os.listdir("/proc"):
        if not entry.isdigit():
            continue
        try:
            with open(f"/proc/{entry}/cmdline", "rb") as fh:
                if needle in fh.read():
                    return int(entry)
        except OSError:
            continue
    return 0


def _pid_alive(pid: int) -> bool:
    if pid <= 0:
        return False
    try:
        with open(f"/proc/{pid}/stat", "rb") as fh:
            # A zombie has ended; only its parent has not read it yet.
            return fh.read().split(b") ", 1)[1][:1] != b"Z"
    except (OSError, IndexError):
        return False


def _saved_sessions(args, env: dict) -> list[dict]:
    """The session store of the dashboard's HOME, read by the dashboard's
    interpreter: id, title, workspace."""
    code = ("import json; from delfin.agent.session_store import list_sessions; "
            "print(json.dumps([{k: r.get(k) for k in ('session_id', 'title', 'workspace')}"
            " for r in list_sessions(50)]))")
    try:
        out = subprocess.run([str(args.server_python), "-c", code], env=env,
                             cwd=str(args.tree), capture_output=True, text=True,
                             timeout=120)
        return json.loads(out.stdout.strip().splitlines()[-1])
    except Exception:
        return []


def _service_sessions(runtime: Path, tree: Path) -> list[dict]:
    """The agent service's sessions (sessionId, state, keep), or [] when no
    service listens on this run's socket."""
    sock = service_socket(runtime)
    if not sock.exists():
        return []
    try:
        if str(tree) not in sys.path:
            sys.path.insert(0, str(tree))
        from delfin.agent.service.client import ServiceClient
        with ServiceClient(sock, timeout=10.0, client="page-check") as c:
            rows = c.request("sessions.list", timeout=30)["sessions"]
        return [{"sessionId": s.get("sessionId"), "state": s.get("state"),
                 "keep": s.get("keep"), "title": s.get("title")} for s in rows]
    except Exception as exc:
        return [{"error": f"{type(exc).__name__}: {exc}"[:200]}]


def _service_status(runtime: Path, tree: Path) -> dict:
    """service.status: its pid and the dormant sessions with why each one
    sleeps -- what tells a woken session from one a new service found."""
    sock = service_socket(runtime)
    if not sock.exists():
        return {}
    try:
        if str(tree) not in sys.path:
            sys.path.insert(0, str(tree))
        from delfin.agent.service.client import ServiceClient
        with ServiceClient(sock, timeout=10.0, client="page-check") as c:
            got = c.request("service.status", timeout=30)
        return {"pid": got.get("pid"), "startedAt": got.get("startedAt"),
                "dormant": [r.get("sessionId") for r in got.get("dormant") or []],
                "running": [r.get("sessionId") for r in got.get("sessions") or []]}
    except Exception as exc:
        return {"error": f"{type(exc).__name__}: {exc}"[:200]}


def _kept_records(env: dict) -> dict:
    """What the kept-session records and the hand-over log say (the
    dashboard's HOME and its scratch state): file name -> text."""
    out = {}
    for root in (env.get("HOME"), env.get("DELFIN_SCRATCH_STATE")):
        folder = Path(str(root or "")) / ".delfin" / "kept_agent_sessions"
        if not root or not folder.is_dir():
            continue
        for path in sorted(folder.iterdir()):
            try:
                out[str(path.relative_to(Path(root)))] = path.read_text(
                    encoding="utf-8", errors="replace")[-2000:]
            except OSError:
                continue
    return out


def _click_row(page, text: str) -> bool:
    """Click the sidebar row whose title contains *text*."""
    return bool(page.evaluate(
        "(text) => { const rows = Array.from(document.querySelectorAll("
        "'.delfin-sessions .delfin-session-title')).filter(e => e.offsetParent !== null"
        " && e.innerText.includes(text)); if (!rows.length) return false;"
        " rows[0].click(); return true; }", text))


def _toggle_keep(page) -> dict:
    """Click the visible "Keep session" switch; its state before and after,
    or {"present": False}."""
    sel = ".delfin-keep-session"
    if not _visible(page, sel):
        return {"present": False}
    before = page.evaluate("(sel) => (" + _VISIBLE_JS + ")(sel)[0].classList.contains('mod-active')", sel)
    page.evaluate("(sel) => (" + _VISIBLE_JS + ")(sel)[0].click()", sel)
    time.sleep(4)
    after = page.evaluate("(sel) => (" + _VISIBLE_JS + ")(sel)[0].classList.contains('mod-active')", sel)
    return {"present": True, "before": before, "after": after}


def _close_page(page) -> float:
    """Leave the page the way a closed browser tab does (pagehide, the
    page's close beacon), then close it. Returns when it was closed."""
    try:
        page.goto("about:blank", timeout=30_000)
    except Exception:
        pass
    page.close()
    return time.time()


def _wait_pid_gone(pid: int, timeout: float) -> Optional[float]:
    t0 = time.time()
    while time.time() - t0 < timeout:
        if not _pid_alive(pid):
            return round(time.time() - t0, 1)
        time.sleep(1)
    return None


def _type_and_send(page, text: str) -> None:
    """Type *text* into the visible composer and send it; no wait."""
    page.evaluate(
        "(text) => { const ta = (" + _VISIBLE_JS + ")('.delfin-agent-input textarea')[0];"
        " ta.focus(); ta.value = text;"
        " ta.dispatchEvent(new Event('input', {bubbles: true})); }", text)
    time.sleep(1)
    page.evaluate("() => { const b = (" + _VISIBLE_JS + ")('.delfin-agent-send-row button')[0];"
                  " b.click(); }")


def _new_session(page, env: dict, folder: str, text: str, model_name: str) -> str:
    """"+", a folder of its own (one folder, one live session), Start, one
    turn. Returns the reply."""
    page.locator(".delfin-session-add").first.click()
    time.sleep(2)
    where = Path(env["DELFIN_AGENT_WORKSPACE"]).parent / folder
    where.mkdir(exist_ok=True)
    page.locator(".delfin-path-input input").first.fill(str(where))
    time.sleep(3)
    page.locator(".delfin-session-start").first.click()
    time.sleep(8)
    _pick_visible_model(page, model_name)
    return _send_visible(page, text)


def _close_row(page, text: str) -> bool:
    """x on the sidebar row whose title contains *text*."""
    return bool(page.evaluate(
        "(text) => { const rows = Array.from(document.querySelectorAll("
        "'.delfin-sessions .delfin-session-item')).filter(e => e.offsetParent !== null"
        " && e.innerText.includes(text)); if (!rows.length) return false;"
        " const x = Array.from(rows[0].querySelectorAll('button'))"
        "   .find(b => b.innerText.trim() === '\u00d7'); if (!x) return false;"
        " x.click(); return true; }", text))


def _reopen(browser, args, url: str, rec: dict, env: dict, cleanup, keep: dict,
            name: str):
    """A new page; the dashboard server started again first if it stopped
    with its last window (resume_server), as a person would."""
    server = rec["_servers"][-1]
    time.sleep(5)
    keep[f"server_stopped_before{name}"] = server.poll() is not None
    if server.poll() is not None:
        url = start_dashboard(args, env, cleanup, rec, log=f"voila{name}.log")
    page, errors = _open_agent_tab(browser, args, url, rec, name=name)
    time.sleep(10)
    return page, errors, url


def _keep_check(browser, args, url: str, rec: dict, model_name: str, env: dict,
                cleanup: "Cleanup") -> None:
    """The keep scenario (module docstring). Every fact by process or by
    the service's own list, never by a widget's word."""
    keep = rec.setdefault("keep", {})
    runtime = Path(env["DELFIN_RUNTIME_DIR"])
    # -- page A: three sessions; the first kept, working when A closes
    page, errors = _open_agent_tab(browser, args, url, rec, name="_a")
    keep["picked_a"] = _pick_visible_model(page, model_name)
    keep["reply_keep"] = _send_visible(page, "keep-me: hello")
    keep["reply_end"] = _new_session(page, env, "ws2", "end-me: hello", model_name)
    keep["reply_third"] = _new_session(page, env, "ws3", "third-one: hello", model_name)
    keep["clicked_keep_row"] = _click_row(page, "keep-me")
    time.sleep(3)
    keep["switch_a"] = _toggle_keep(page)
    keep["switches_a"] = _switches(page)
    # Working when the page closes: a long scripted answer (do-slow).
    _type_and_send(page, "keep-me works on\ndo-slow")
    time.sleep(4)
    keep["rows_a"] = _sidebar_rows(page)
    _shot(page, args, "keep_page_a", rec)
    _clip(page, args, "keep_sidebar_a", rec, ".delfin-sessions")
    saved = _saved_sessions(args, env)
    keep["saved"] = saved
    ids = {}
    for s in saved:
        for word, tag in (("keep-me", "keep"), ("end-me", "end"), ("third-one", "third")):
            if word in str(s.get("title")):
                ids[tag] = s["session_id"]
    keep["ids"] = ids
    kernels = _kernel_pids(url, watched=True)
    keep["kernels_a"] = kernels
    pid_a = next(iter(kernels.values()), 0) if len(kernels) == 1 else 0
    keep["kernel_a_pid"] = pid_a
    keep["page_errors_a"] = errors[:10]
    # -- close A
    _close_page(page)
    keep["kernel_a_ended_after_s"] = _wait_pid_gone(pid_a, WAIT_KERNEL_END)
    t0 = time.time()
    service: list = []
    while time.time() - t0 < WAIT_HANDOVER:
        service = _service_sessions(runtime, args.tree)
        if any(s.get("sessionId") == ids.get("keep") for s in service):
            break
        time.sleep(3)
    keep["service_after_a"] = service
    keep["kept_records_after_a"] = _kept_records(env)
    keep["kept_runs_after_a"] = any(s.get("sessionId") == ids.get("keep") for s in service)
    keep["ended_is_gone_after_a"] = not any(
        s.get("sessionId") in (ids.get("end"), ids.get("third")) for s in service)
    # -- page B: the same three rows; the kept one running, in front
    page, errors, url = _reopen(browser, args, url, rec, env, cleanup, keep, "_b")
    keep["rows_b"] = rows = _sidebar_rows(page)
    keep["switches_b"] = _switches(page)
    _shot(page, args, "keep_page_b", rec)
    _clip(page, args, "keep_sidebar_b", rec, ".delfin-sessions")

    def state(rows, word):
        row = next((r for r in rows if word in r["text"]), None)
        if row is None:
            return "absent"
        return ("running" if "delfin-state-running" in row["classes"] else
                "not running" if "delfin-state-stopped" in row["classes"] else "?")

    keep["states_b"] = {w: state(rows, w) for w in ("keep-me", "end-me", "third-one")}
    keep["listed_running_in_b"] = keep["states_b"]["keep-me"] == "running"
    keep["three_back_in_b"] = keep["states_b"] == {
        "keep-me": "running", "end-me": "not running", "third-one": "not running"}
    keep["no_headers_b"] = not any("delfin-list-divider" in r["classes"] for r in rows)
    # -- x on one: it leaves the open set
    keep["closed_third"] = _close_row(page, "third-one")
    time.sleep(4)
    # -- B switches the kept one off and closes: it must end with B
    keep["opened_in_b"] = _click_row(page, "keep-me")
    time.sleep(6)
    keep["switch_b"] = _toggle_keep(page)
    keep["rows_b_after"] = _sidebar_rows(page)
    _shot(page, args, "keep_page_b_off", rec)
    kernels_b = {k: v for k, v in _kernel_pids(url, watched=True).items()
                 if k not in kernels}
    keep["kernels_b"] = kernels_b
    pid_b = next(iter(kernels_b.values()), 0)
    keep["page_errors_b"] = errors[:10]
    _close_page(page)
    keep["kernel_b_ended_after_s"] = _wait_pid_gone(pid_b, WAIT_KERNEL_END)
    time.sleep(20)
    service = _service_sessions(runtime, args.tree)
    keep["service_after_b"] = service
    keep["off_session_ended_with_b"] = not any(
        s.get("sessionId") == ids.get("keep") for s in service)
    # -- page C: two rows (x took one away), neither running now
    page, errors, url = _reopen(browser, args, url, rec, env, cleanup, keep, "_c")
    keep["rows_c"] = rows = _sidebar_rows(page)
    _shot(page, args, "keep_page_c", rec)
    keep["states_c"] = {w: state(rows, w) for w in ("keep-me", "end-me", "third-one")}
    keep["page_errors_c"] = errors[:10]
    keep["two_back_in_c"] = keep["states_c"]["third-one"] == "absent" and all(
        keep["states_c"][w] != "absent" for w in ("keep-me", "end-me"))
    rec["ok"] = bool(keep["kernel_a_ended_after_s"] is not None
                     and keep["kept_runs_after_a"] and keep["ended_is_gone_after_a"]
                     and keep["three_back_in_b"] and keep["no_headers_b"]
                     and keep.get("off_session_ended_with_b")
                     and keep["two_back_in_c"])


def _row_of(page, text: str) -> dict:
    """The visible sidebar row whose text contains *text*: its text and
    classes, or {}."""
    return next((r for r in _sidebar_rows(page) if text in r["text"]), {})


def _until(probe, timeout: float = 30.0, step: float = 1.0):
    t0 = time.time()
    while time.time() - t0 < timeout:
        got = probe()
        if got:
            return round(time.time() - t0, 1)
        time.sleep(step)
    return None


def _sync_check(browser, args, url: str, rec: dict, model_name: str, env: dict) -> None:
    """One source of truth: a window of the agent service as the TUI is
    one (its hello name, a connection held open) and the dashboard page
    see the same session, its name and its Keep session switch -- each
    change made in one is read back in the other."""
    from delfin.agent.service.client import ServiceClient
    sync = rec.setdefault("sync", {})
    runtime = Path(env["DELFIN_RUNTIME_DIR"])
    sock = service_socket(runtime)
    work = Path(env["DELFIN_AGENT_WORKSPACE"])
    proc = subprocess.Popen(
        [str(args.server_python), "-m", "delfin.agent.service.supervisor",
         "--idle-exit", str(args.timeout)],
        cwd=str(work), env=env, stdout=open(args.out / "logs" / "service.log", "wb"),
        stderr=subprocess.STDOUT, start_new_session=True)
    rec.setdefault("_servers", []).insert(0, proc)
    t0 = time.time()
    while not sock.exists() and time.time() - t0 < WAIT_SERVER:
        time.sleep(0.5)
    tui = ServiceClient(sock, client="delfin-tui", timeout=30.0)
    try:
        sid = tui.request("session.create", {
            "cwd": str(work), "provider": "ollama", "model": model_name,
            "title": "from-tui", "attach": True}, timeout=180)["sessionId"]
        start = len(tui.events)
        tui.request("session.prompt", {"sessionId": sid, "text": "started in the terminal"})
        tui.wait_for(lambda e: e.get("type") == "turn.ended" and e.get("session") == sid,
                     after=start, timeout=WAIT_REPLY)
        sync["sid"] = sid

        def summary() -> dict:
            rows = tui.request("sessions.list", timeout=30)["sessions"]
            return next((s for s in rows if s.get("sessionId") == sid), {})

        page, errors = _open_agent_tab(browser, args, url, rec, name="_sync")
        sync["tui_session_running_in_dashboard_s"] = _until(
            lambda: "delfin-state-running" in _row_of(page, "from-tui").get("classes", []), 60)
        sync["row"] = _row_of(page, "from-tui")
        _shot(page, args, "sync_listed", rec)
        # TUI -> dashboard: Keep session off and on, then a new name.
        tui.request("session.setKeep", {"sessionId": sid, "keep": True})
        sync["kept_shown_s"] = _until(lambda: "kept" in _row_of(page, "from-tui").get("text", ""))
        tui.request("session.setKeep", {"sessionId": sid, "keep": False})
        sync["unkept_shown_s"] = _until(
            lambda: "kept" not in _row_of(page, "from-tui").get("text", "kept"))
        tui.request("session.setTitle", {"sessionId": sid, "title": "renamed-in-tui"})
        sync["tui_rename_shown_s"] = _until(lambda: bool(_row_of(page, "renamed-in-tui")))
        _shot(page, args, "sync_from_tui", rec)
        # dashboard -> TUI: a new name typed in the row.
        renamed = page.evaluate(
            "() => { const row = Array.from(document.querySelectorAll('.delfin-sessions "
            ".delfin-session-item')).find(e => e.offsetParent !== null"
            " && e.innerText.includes('renamed-in-tui')); if (!row) return false;"
            " const pen = Array.from(row.querySelectorAll('button'))"
            "  .find(b => b.innerText.trim() === '\u270e'); if (!pen) return false;"
            " pen.click(); return true; }")
        time.sleep(2)
        if renamed:
            field = page.locator(".delfin-sessions .delfin-running-rename input").first
            field.fill("renamed-in-dashboard")
            field.press("Enter")
        sync["dashboard_rename_in_tui_s"] = _until(
            lambda: summary().get("title") == "renamed-in-dashboard")
        _shot(page, args, "sync_from_dashboard", rec)
        sync["tui_summary"] = {k: summary().get(k) for k in ("title", "name", "keep", "state")}
        sync["page_errors"] = errors[:10]
        rec["ok"] = all(sync.get(k) is not None for k in (
            "tui_session_running_in_dashboard_s", "kept_shown_s", "unkept_shown_s",
            "tui_rename_shown_s", "dashboard_rename_in_tui_s"))
    finally:
        tui.close()


# -- the hosted check --------------------------------------------------------

#: The chat on screen: the agent tab's own (an in-kernel session) or a
#: view's (a session another dashboard runs).
_CHAT_SEL = (".delfin-agent-root:not(.delfin-live-root) .delfin-agent-chat-host, "
             ".delfin-live-root .delfin-agent-chat-host")


def _chat_text(page) -> str:
    return page.evaluate("(sel) => ((" + _VISIBLE_JS + ")(sel)[0] || {}).innerText || ''",
                         _CHAT_SEL) or ""


def _chat_has(page, selector: str) -> int:
    """How many *selector* elements the visible chat holds."""
    return page.evaluate(
        "([chat, sel]) => { const c = (" + _VISIBLE_JS + ")(chat)[0];"
        " return c ? c.querySelectorAll(sel).length : 0; }", [_CHAT_SEL, selector])


def _chat_session_mark(page) -> str:
    """The data-delfin-session of the visible chat: which tab rendered it."""
    return page.evaluate(
        "(sel) => { const c = (" + _VISIBLE_JS + ")(sel)[0];"
        " const t = c && c.querySelector('.delfin-agent-chat');"
        " return t ? (t.getAttribute('data-delfin-session') || '') : ''; }", _CHAT_SEL) or ""


def _live_send(page, text: str) -> bool:
    """Type *text* into the visible view's composer and send it.

    The view is laid out as the full chat: its box is the full chat's
    ``.delfin-agent-input``, under the view's own ``.delfin-live-root``
    (the agent tab's chat on the same page has one too)."""
    return bool(page.evaluate(
        "(text) => { const ta = (" + _VISIBLE_JS + ")("
        "'.delfin-live-root .delfin-agent-input textarea')[0];"
        " if (!ta) return false; ta.focus(); ta.value = text;"
        " ta.dispatchEvent(new Event('input', {bubbles: true}));"
        " const b = (" + _VISIBLE_JS + ")('.delfin-live-root .delfin-live-send')[0];"
        " if (!b) return false; setTimeout(() => b.click(), 800); return true; }", text))


def _click_visible_button(page, root: str, words: tuple) -> str:
    """Click the first visible button under *root* whose text has one of
    *words*; its text, or ""."""
    return page.evaluate(
        "([root, words]) => { const bs = (" + _VISIBLE_JS + ")(root + ' button');"
        " const b = bs.find(b => words.some(w => b.innerText.includes(w)));"
        " if (!b) return ''; b.click(); return b.innerText.trim(); }",
        [root, list(words)]) or ""


def _layout_at_sizes(page, args, rec: dict, tag: str) -> dict:
    """The page at every viewport: whole-page scroll, overlaps."""
    out = {}
    for width, height in VIEWPORTS:
        page.set_viewport_size({"width": width, "height": height})
        time.sleep(3)
        _shot(page, args, f"hosted_{tag}_{width}x{height}", rec)
        out[f"{width}x{height}"] = page.evaluate(_LAYOUT_JS)
    page.set_viewport_size({"width": 1400, "height": 1000})
    time.sleep(2)
    return out


def _sizes_ok(sizes: dict) -> bool:
    return bool(sizes) and all(
        not s.get("page_scroll_y") and not s.get("page_scroll_x") and not s.get("overlaps")
        for s in sizes.values())


def _hosted_check(browser, args, url: str, rec: dict, model_name: str, env: dict,
                  cleanup: "Cleanup") -> None:
    """The hosted scenario (module docstring). What the service says is
    read from the service; what a page shows, from the page."""
    from delfin.agent.service.client import ServiceClient
    h = rec.setdefault("hosted", {})
    runtime = Path(env["DELFIN_RUNTIME_DIR"])
    sock = service_socket(runtime)

    # -- (a) a session started in dashboard A ---------------------------------
    page_a, errors_a = _open_agent_tab(browser, args, url, rec, name="_a")
    kernels_a = _kernel_pids(url, watched=True)
    h["picked_a"] = _pick_visible_model(page_a, model_name)
    # Code mode: under Ask All it asks before it writes a file.
    h["picked_a"]["Mode"] = page_a.evaluate(
        "() => { const b = Array.from(document.querySelectorAll('.widget-dropdown'))"
        " .find(b => b.offsetParent !== null && b.innerText.includes('Mode:'));"
        " const s = b && b.querySelector('select'); if (!s) return null;"
        " const o = Array.from(s.options).find(o => o.text.includes('Code'));"
        " if (!o) return null; s.value = o.value;"
        " s.dispatchEvent(new Event('change', {bubbles: true})); return o.text; }")
    time.sleep(3)
    h["reply_a"] = _send_visible(page_a, "hosted-one: hello")
    h["service_up_s"] = _until(sock.exists, 120)
    tui = ServiceClient(sock, client="delfin-tui", timeout=30.0) if sock.exists() else None
    # A watcher held open through every step: what the service says when
    # a session leaves it, and why it stops, if it does.
    watch = ServiceClient(sock, client="page-check-watch", timeout=30.0) \
        if sock.exists() else None

    def watched() -> list:
        if watch is None:
            return []
        return [{k: e.get(k) for k in ("type", "session", "reason", "restart")}
                for e in list(watch.events)
                if e.get("type") in ("session.removed", "service.stopping")]

    def summaries() -> list:
        if tui is None:
            return []
        return tui.request("sessions.list", timeout=30)["sessions"]

    sid = ""
    for s in _saved_sessions(args, env):
        if "hosted-one" in str(s.get("title")):
            sid = str(s["session_id"])
    h["sid"] = sid

    def summary(of: str = "") -> dict:
        of = of or sid
        return next((s for s in summaries() if s.get("sessionId") == of), {})

    h["tui_lists_it_s"] = _until(lambda: bool(summary()), 60)
    h["summary"] = {k: summary().get(k) for k in ("name", "state", "host", "keep")}
    h["elsewhere_rows"] = [e for e in ((tui.request("sessions.list")["elsewhere"]
                                        if tui else []))
                           if e.get("sessionId") == sid or not e.get("sessionId")]
    replay = []
    if tui is not None and summary():
        try:
            replay = tui.request("session.attach", {"sessionId": sid, "turns": 0},
                                 timeout=60)["events"]
        except Exception as exc:
            h["tui_attach_error"] = str(exc)[:200]
    h["tui_joined_with_turn"] = any(e.get("type") == "user.message"
                                    and "hosted-one" in str(e.get("text")) for e in replay) \
        and any(e.get("type") == "text.ended" for e in replay)
    _shot(page_a, args, "hosted_a", rec)

    # -- dashboard B lists it running and opens it with the chat --------------
    page_b, errors_b = _open_agent_tab(browser, args, url, rec, name="_b")
    kernels_b = {k: v for k, v in _kernel_pids(url, watched=True).items() if k not in kernels_a}
    h["b_lists_running_s"] = _until(
        lambda: "delfin-state-running" in _row_of(page_b, "hosted-one").get("classes", []), 60)
    h["b_row"] = _row_of(page_b, "hosted-one")
    h["b_opened"] = _click_row(page_b, "hosted-one")
    h["b_shows_chat_s"] = _until(lambda: "hosted-one: hello" in _chat_text(page_b), 60)
    h["b_view"] = _visible(page_b, ".delfin-live-root") > 0
    mark_a, mark_b = _chat_session_mark(page_a), _chat_session_mark(page_b)
    h["b_chat_is_as_rendered_by_a"] = bool(mark_a) and mark_a == mark_b
    _shot(page_b, args, "hosted_b_view", rec)
    h["still_hosted_by_a"] = summary().get("host") == "dashboard"

    # -- (b) a turn sent from B shows in A (and in the terminal) --------------
    start = len(tui.events) if tui else 0
    h["b_sent"] = _live_send(page_b, "from-B: hi")
    h["b_turn_in_a_s"] = _until(lambda: "from-B: hi" in _chat_text(page_a), 90)
    h["b_turn_answer_in_b_s"] = _until(
        lambda: _chat_text(page_b).count("received") >= 2, 120)
    h["b_turn_in_tui"] = bool(tui) and any(
        e.get("type") == "user.message" and e.get("text") == "from-B: hi"
        for e in tui.events[start:])
    # The terminal joins in: its message shows in both pages.
    if tui is not None and summary():
        tui.request("session.prompt", {"sessionId": sid, "text": "from-tui: hi"})
    h["tui_turn_in_a_s"] = _until(lambda: "from-tui: hi" in _chat_text(page_a), 90)
    h["tui_turn_in_b_s"] = _until(lambda: "from-tui: hi" in _chat_text(page_b), 90)
    time.sleep(5)

    # -- (e) streaming, Stop from B -------------------------------------------
    _live_send(page_b, "do-slow")
    lengths = []
    for _ in range(12):
        time.sleep(1)
        lengths.append(len(_chat_text(page_b)))
    h["b_stream_lengths"] = lengths
    h["b_streams"] = len(set(lengths)) >= 4 and lengths[-1] > lengths[0]
    h["b_stop"] = _click_visible_button(page_b, ".delfin-live-root .delfin-live-send-row",
                                        ("Stop",))
    h["a_turn_ended_after_b_stop_s"] = _until(
        lambda: summary().get("state") in ("idle", "needs_input"), 60)
    time.sleep(4)

    # -- (e) an approval answered in B, a tool row and a 3D card --------------
    _live_send(page_b, "do-xyz water.xyz")
    h["b_asked_s"] = _until(lambda: _visible(page_b, ".delfin-live-asked") > 0, 90)
    h["a_asked_buttons"] = page_a.evaluate(
        "() => (" + _VISIBLE_JS + ")('.delfin-agent-root button')"
        ".map(b => b.innerText.trim()).filter(t => /Allow|Approve|Grant|Deny/.test(t))")
    h["pending_in_service"] = summary().get("pending")
    _shot(page_b, args, "hosted_b_asked", rec)
    h["b_answered"] = _click_visible_button(page_b, ".delfin-live-asked",
                                            ("Allow", "Approve", "Grant"))
    h["a_card_s"] = _until(lambda: _chat_has(page_a, ".delfin-chat-mol3d") > 0, 120)
    h["b_card_s"] = _until(lambda: _chat_has(page_b, ".delfin-chat-mol3d") > 0, 60)
    h["a_tool_rows"] = _chat_has(page_a, ".delfin-chat-tool")
    h["b_tool_rows"] = _chat_has(page_b, ".delfin-chat-tool")
    time.sleep(5)
    h["b_card_drawn"] = _chat_has(page_b, ".delfin-mol3d-stage canvas") > 0
    h["a_card_drawn"] = _chat_has(page_a, ".delfin-mol3d-stage canvas") > 0
    _shot(page_a, args, "hosted_a_card", rec)
    _shot(page_b, args, "hosted_b_card", rec)

    # -- (e) a file attached in A shows in both -------------------------------
    note = Path(cleanup.work) / "attached-notes.txt"
    note.write_text("line one\nline two\n")
    try:
        # The browser's own file picker, opened by the tab's Files button.
        with page_a.expect_file_chooser(timeout=30_000) as chooser:
            page_a.evaluate("() => (" + _VISIBLE_JS + ")('.delfin-agent-upload')[0].click()")
        chooser.value.set_files(str(note))
        time.sleep(4)
        _send_visible(page_a, "see the attached notes")
        h["a_file_s"] = _until(lambda: "attached-notes" in _chat_text(page_a), 60)
        h["b_file_s"] = _until(lambda: "attached-notes" in _chat_text(page_b), 60)
    except Exception as exc:
        h["file_error"] = f"{type(exc).__name__}: {exc}"[:200]

    # -- (e) a slash command typed in B runs in A -----------------------------
    _live_send(page_b, "/cost")
    h["b_slash_in_a_s"] = _until(lambda: "/cost" in _chat_text(page_a), 60)
    h["b_slash_answer_in_b_s"] = _until(
        lambda: _chat_text(page_b).lower().count("cost") >= 2, 60)

    # -- (d) six sizes, A and B -----------------------------------------------
    h["sizes_a"] = _layout_at_sizes(page_a, args, rec, "a")
    h["sizes_b"] = _layout_at_sizes(page_b, args, rec, "b")
    h["page_errors_a"], h["page_errors_b"] = errors_a[:10], errors_b[:10]

    # -- (c) Keep session off: every window closes, it ends -------------------
    h["switch_a"] = _switches(page_a)
    if tui is not None:
        tui.close()
    _close_page(page_b)
    _close_page(page_a)
    pid_a = next(iter(kernels_a.values()), 0)
    pid_b = next(iter(kernels_b.values()), 0)
    h["kernel_a_ended_after_s"] = _wait_pid_gone(pid_a, WAIT_KERNEL_END)
    h["kernel_b_ended_after_s"] = _wait_pid_gone(pid_b, WAIT_KERNEL_END)
    h["off_ended_s"] = _until(lambda: not any(
        s.get("sessionId") == sid for s in _service_sessions(runtime, args.tree)), 120)
    h["status_after_off"] = _service_status(runtime, args.tree)

    # -- (c) Keep session on: it runs on, and is there in a new dashboard -----
    page_c, errors_c, url = _reopen(browser, args, url, rec, env, cleanup, h, "_c")
    kernels_c = {k: v for k, v in _kernel_pids(url, watched=True).items()
                 if k not in kernels_a and k not in kernels_b}
    h["reply_kept"] = _new_session(page_c, env, "wskept", "kept-two: hello", model_name)
    time.sleep(5)
    h["switch_c"] = _toggle_keep(page_c)
    kept_sid = ""
    for s in _saved_sessions(args, env):
        if "kept-two" in str(s.get("title")):
            kept_sid = str(s["session_id"])
    h["kept_sid"] = kept_sid
    h["kept_hosted_s"] = _until(lambda: any(
        s.get("sessionId") == kept_sid and s.get("keep") is True
        for s in _service_sessions(runtime, args.tree)), 60)
    _close_page(page_c)
    pid_c = next(iter(kernels_c.values()), 0)
    h["kernel_c_ended_after_s"] = _wait_pid_gone(pid_c, WAIT_KERNEL_END)
    h["kept_runs_after_close_s"] = _until(lambda: any(
        s.get("sessionId") == kept_sid for s in _service_sessions(runtime, args.tree)),
        WAIT_HANDOVER)
    h["service_after_c"] = _service_sessions(runtime, args.tree)
    h["status_after_c"] = _service_status(runtime, args.tree)
    h["watched_after_c"] = watched()
    page_d, errors_d, url = _reopen(browser, args, url, rec, env, cleanup, h, "_d")
    h["status_at_d"] = _service_status(runtime, args.tree)
    h["watched_at_d"] = watched()
    h["d_lists_running_s"] = _until(
        lambda: "delfin-state-running" in _row_of(page_d, "kept-two").get("classes", []), 60)
    h["d_rows"] = _sidebar_rows(page_d)
    _click_row(page_d, "kept-two")
    h["d_full_chat_s"] = _until(
        lambda: "kept-two" in _chat_text(page_d)
        and _visible(page_d, ".delfin-agent-input textarea") > 0, 120)
    h["d_notice"] = _text(page_d, ".delfin-session-notice")[:400]
    h["d_kept_in_service"] = [s for s in _service_sessions(runtime, args.tree)
                              if s.get("sessionId") == kept_sid]
    _shot(page_d, args, "hosted_d", rec)
    h["page_errors_c"], h["page_errors_d"] = errors_c[:10], errors_d[:10]
    h["watched"] = watched()
    if watch is not None:
        watch.close()

    def done(key):
        return h.get(key) is not None and h.get(key) is not False

    rec["ok"] = all(done(k) for k in (
        "tui_lists_it_s", "tui_joined_with_turn", "b_lists_running_s", "b_shows_chat_s",
        "b_chat_is_as_rendered_by_a", "still_hosted_by_a", "b_turn_in_a_s",
        "b_turn_in_tui", "tui_turn_in_a_s", "tui_turn_in_b_s", "b_streams",
        "b_asked_s", "a_card_s", "b_card_s", "a_file_s", "b_file_s",
        "b_slash_in_a_s", "off_ended_s", "kept_runs_after_close_s",
        "d_lists_running_s", "d_full_chat_s")) \
        and h["summary"].get("host") == "dashboard" and not h["elsewhere_rows"] \
        and _sizes_ok(h["sizes_a"]) and _sizes_ok(h["sizes_b"])


def _send_prompt(page, args, rec, model_name: str, t0: float) -> None:
    picked = rec.setdefault("picked", {})
    for label, want in (("Provider:", "ollama"), ("Model:", model_name)):
        sel = page.locator(".widget-dropdown", has_text=label).locator("select").first
        opts = sel.evaluate("s => Array.from(s.options).map(o => o.text)")
        choice = next((o for o in opts if want.lower() in o.lower()), None)
        picked[label.rstrip(":")] = choice
        if choice:
            sel.select_option(label=choice)
            time.sleep(3)
    page.locator(".delfin-agent-input textarea").first.fill(PROMPT)
    t_send = time.time()
    page.locator(".delfin-agent-send-row button").first.click()
    # The reply streams in: take it once it has not changed for
    # REPLY_SETTLE seconds, and time its first appearance separately.
    reply, first, settled_at = "", None, None
    while time.time() - t_send < WAIT_REPLY:
        now = _text(page, ".delfin-chat-agent").strip()
        if now and first is None:
            first = time.time()
        if now and now == reply:
            settled_at = settled_at or time.time()
            if time.time() - settled_at >= REPLY_SETTLE:
                break
        else:
            reply, settled_at = now, None
        time.sleep(1)
    rec["reply_text"] = reply[:400]
    if first is not None:
        rec["timings_s"]["first_reply_text"] = round(first - t_send, 1)
    rec["timings_s"]["reply_settled"] = round(time.time() - t_send, 1)
    rec["timings_s"]["total_page"] = round(time.time() - t0, 1)
    _shot(page, args, "answered", rec)
    rec["ok"] = bool(rec.get("composer_visible")) and "received" in reply


def _read_running(page, args, rec, t0: float) -> None:
    t_wait = time.time()
    try:
        page.wait_for_selector(".delfin-running-item", timeout=WAIT_RUNNING * 1000)
    except Exception:
        pass
    rec["timings_s"]["running_list"] = round(time.time() - t_wait, 1)
    rec["running_items"] = page.evaluate(
        "() => Array.from(document.querySelectorAll('.delfin-running-item'))"
        ".map(e => e.innerText.trim().slice(0, 200))")
    rec["sidebar_text"] = page.evaluate(
        "() => ((document.querySelector('.delfin-sessions')||{}).innerText||'')"
    )[:800]
    rec["timings_s"]["total_page"] = round(time.time() - t0, 1)
    _shot(page, args, "running", rec)
    rec["ok"] = len(rec["running_items"]) >= 1


def start_dashboard(args, env: dict, cleanup: "Cleanup", rec: dict, *,
                    log: str = "voila.log") -> str:
    """Start the dashboard server; return its URL once it answers."""
    port = free_port()
    dash = subprocess.Popen(
        [str(args.server_python), "-m", "delfin.cli_voila", "--port", str(port),
         "--ip", "127.0.0.1", "--token", TOKEN, "--no-browser"],
        cwd=str(args.tree), env=env,
        stdout=open(args.out / "logs" / log, "wb"),
        stderr=subprocess.STDOUT, start_new_session=True)
    cleanup.add_group(dash)
    url = f"http://127.0.0.1:{port}"
    t_srv = time.time()
    while True:
        if dash.poll() is not None:
            raise RuntimeError(f"dashboard exited with {dash.returncode}")
        try:
            urllib.request.urlopen(f"{url}/api/kernels?token={TOKEN}", timeout=5)
            break
        except Exception:
            if time.time() - t_srv > WAIT_SERVER:
                raise RuntimeError("dashboard server did not answer")
            time.sleep(2)
    rec["timings_s"].setdefault("server_ready", round(time.time() - t_srv, 1))
    rec.setdefault("_servers", []).append(dash)
    return url


def run_check(args: argparse.Namespace) -> dict:
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "logs").mkdir(exist_ok=True)
    rec: dict = {"scenario": args.scenario, "tree_head": _git_head(args.tree),
                 "started": time.strftime("%Y-%m-%dT%H:%M:%S"), "ok": False,
                 "timings_s": {}, "screenshots": []}
    cleanup = Cleanup()
    cleanup.tree = args.tree
    cleanup.out = args.out
    t0 = time.time()
    previous = install_deadline(args.timeout)
    try:
        # The scripted model is the harness's own, not the tree's under
        # test: a control run on an older tree answers the same markers.
        sys.path.insert(0, str(default_tree() / "tests"))
        sys.path.insert(1, str(args.tree))
        from agent_terminal_probes import fake_model
        work = Path(tempfile.mkdtemp(prefix="work-", dir=str(args.out)))
        cleanup.work = work
        cleanup.runtime = make_runtime_dir()
        home, scratch, ws = work / "home", work / "scratch", work / "ws"
        home.mkdir()
        (scratch / ".delfin").mkdir(parents=True)
        ws.mkdir()
        (home / ".delfin_settings.json").write_text(json.dumps({"agent": {
            "provider": "ollama", "model": fake_model.MODEL,
            # The hosted scenario answers an approval from another page:
            # its sessions ask before a file is written.
            "permission_profile": "ask_all" if args.scenario == "hosted" else "all_free",
            "probe_endpoint": False}}))
        srv, model_port = fake_model.serve(
            log_path=str(args.out / "logs" / "model.log"))
        cleanup.model_server = srv
        # Scratch state at the run's own HOME: a dashboard kernel reads
        # ~/.delfin and an agent worker honours DELFIN_SCRATCH_STATE, and two
        # different folders were two session stores -- a session saved in
        # the page was "not saved" for the service.
        env = server_env(server_python=args.server_python, tree=args.tree,
                         home=home, scratch=home, runtime=cleanup.runtime,
                         workspace=ws, model_port=model_port)
        if args.scenario in ("keep", "hosted"):
            env["DELFIN_SESSION_GRACE_SECONDS"] = str(KEEP_GRACE_S)
        if args.scenario == "service-session":
            _start_service(args, env, work, cleanup, rec, fake_model.MODEL)
        elif args.scenario == "sidebar":
            _start_service(args, env, work, cleanup, rec, fake_model.MODEL,
                           extra=True)
        url = start_dashboard(args, env, cleanup, rec)
        _drive_page(args, url, rec, fake_model.MODEL, env, cleanup)
    except BaseException as exc:  # noqa: BLE001 -- recorded, then cleaned up
        rec["error"] = f"{type(exc).__name__}: {exc}"[:500]
        rec["ok"] = False
    finally:
        rec.pop("_servers", None)
        rec["cleanup"] = cleanup.run()
        restore_signals(previous)
        rec["timings_s"]["wall"] = round(time.time() - t0, 1)
        (args.out / "record.json").write_text(json.dumps(rec, indent=1))
    return rec


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    rec = run_check(args)
    print(json.dumps(rec, indent=1))
    return 0 if rec.get("ok") else 1


if __name__ == "__main__":
    sys.exit(main())
