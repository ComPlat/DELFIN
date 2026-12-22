#!/usr/bin/env python3
"""What a deploy leaves to the admin: older code still running, a pending reboot, updates.

    delfin_deploy_report.py ROOT SWAPPED

The last step of a Pi deploy (delfin_deploy.sh, and pi_install.sh on a box
with one account). ROOT is the installation, SWAPPED the time (seconds since
1970) its source tree was swapped. Prints; it never stops, restarts, updates
or reboots anything, and it always exits 0: the deploy is done by then.

* Dashboards, agent services and messenger bridges that run from ROOT's venv
  and were started with another build. Taken from /proc, not from the records
  in the persons' homes: root reads no file a person controls. A dashboard's
  server carries its build in its environment (``DELFIN_VOILA_BUILD``) and is
  compared by ``build_marker.outdated``. One without it, and the services
  (whose build is only in their own run file), are judged by their start:
  before the swap means the previous tree, also after a rollback, where the
  time in the marker is older than everything that runs.
* /run/reboot-required: its time is when a package last asked for a reboot.
* The waiting package updates, from the package lists the box already has.

What cannot be read is said to be unknown, never "none".
"""

from __future__ import annotations

import os
import pwd
import subprocess
import sys
import time

# Beside this file: root's copies in /usr/local/lib/delfin. Else the tree.
_HERE = os.path.dirname(os.path.abspath(__file__))
for _folder in (_HERE, os.path.join(_HERE, "..", "..", "delfin")):
    if os.path.isfile(os.path.join(_folder, "build_marker.py")):
        sys.path.append(_folder)
        break
import build_marker  # noqa: E402

REBOOT = "/run/reboot-required"
BUILD_ENV = b"DELFIN_VOILA_BUILD="
SERVICES = {"delfin.agent.service.supervisor": "agent service",
            "delfin.agent.service.bridge": "messenger bridge"}
# The caches are switched off so that asking writes nothing.
APT = ("apt", "-o", "Dir::Cache::pkgcache=", "-o", "Dir::Cache::srcpkgcache=",
       "list", "--upgradable")


def when(stamp: float) -> str:
    return time.strftime("%Y-%m-%d %H:%M", time.localtime(stamp))


def kind(argv: list[str], root: str) -> str:
    """What a command line is, "" for everything this report is not about."""
    if len(argv) < 2 or not argv[0].startswith(os.path.join(root, ".venv", "bin", "")):
        return ""
    if os.path.basename(argv[1]) == "jupyter-server":
        return "dashboard" if any("voila" in arg for arg in argv[2:]) else ""
    # `python [-P] -m MODULE`: only options may stand before the module.
    for at, arg in enumerate(argv[1:-1], 1):
        if arg == "-m":
            return SERVICES.get(argv[at + 1], "")
        if not arg.startswith("-"):
            break
    return ""


def _read(path: str) -> bytes:
    with open(path, "rb") as handle:
        return handle.read()


def _started(pid: str) -> float:
    ticks = int(_read(f"/proc/{pid}/stat").rpartition(b")")[2].split()[19])
    uptime = float(_read("/proc/uptime").split()[0])
    return time.time() - uptime + ticks / os.sysconf("SC_CLK_TCK")


def _recorded(pid: str) -> str | None:
    """The build a dashboard's server was started with; None: not recorded."""
    try:
        for entry in _read(f"/proc/{pid}/environ").split(b"\0"):
            if entry.startswith(BUILD_ENV):
                return entry[len(BUILD_ENV):].decode("utf-8", "replace")
    except OSError:
        pass
    return None


def _person(uid: int) -> str:
    try:
        return pwd.getpwuid(uid).pw_name
    except KeyError:
        return f"uid {uid}"


def older(root: str, swapped: float) -> list[dict]:
    """Who still runs another build than the installed one, by person."""
    now = build_marker.installed(os.path.join(root, "src"))
    found = []
    for pid in filter(str.isdigit, os.listdir("/proc")):
        try:
            argv = _read(f"/proc/{pid}/cmdline").decode("utf-8", "replace").split("\0")
            what = kind(argv[:-1], root)
            if not what:
                continue
            started, uid = _started(pid), os.stat(f"/proc/{pid}").st_uid
        except (OSError, ValueError, IndexError):
            continue                                    # ended meanwhile
        build = _recorded(pid) if what == "dashboard" else None
        if started < swapped if build is None else build_marker.outdated(build, now):
            found.append({"person": _person(uid), "what": what, "pid": int(pid),
                          "started": started, "build": build})
    return sorted(found, key=lambda e: (e["person"], e["what"], e["started"]))


def code_lines(root: str, swapped: float) -> list[str]:
    found = older(root, swapped)
    # /proc mounted hidepid shows an account without root only its own.
    hidden = "" if os.path.isdir("/proc/1") else " (only this account's processes could be seen)"
    if not found:
        return [f"  Older code: no dashboard or agent service runs it{hidden}."]
    wide = max(len(e["person"]) for e in found)
    lines = [f"  Older code still runs in {len(found)}{hidden}:"]
    for e in found:
        build = f", {build_marker.words(e['build'])}" if e["build"] else ""
        lines.append(f"    {e['person']:<{wide}}  {e['what']:<16}  "
                     f"since {when(e['started'])}  (pid {e['pid']}{build})")
    return lines + ["    Nothing was stopped. Each person restarts their own when it suits them."]


def reboot_lines(path: str = REBOOT) -> list[str]:
    try:
        stamp = os.stat(path).st_mtime
    except FileNotFoundError:
        return ["  Reboot: not required."]
    try:
        asked = sorted({build_marker.clean(x) for x in
                        _read(path + ".pkgs").decode("utf-8", "replace").splitlines()} - {""})
    except OSError:
        asked = []
    names = f" ({', '.join(asked[:5])}{', ...' if len(asked) > 5 else ''})" if asked else ""
    return [f"  Reboot: required since {when(stamp)}{names}."]


def update_lines(command=APT) -> list[str]:
    done = subprocess.run(list(command), stdin=subprocess.DEVNULL, capture_output=True,
                          text=True, errors="replace", timeout=60,
                          env={"PATH": "/usr/sbin:/usr/bin:/sbin:/bin", "LC_ALL": "C.UTF-8"})
    if done.returncode != 0:
        raise OSError(f"apt ended with {done.returncode}")
    count = sum("[upgradable from:" in line for line in done.stdout.splitlines())
    return [f"  Package updates waiting: {count or 'none'}."]


def main(argv: list[str]) -> int:
    root, swapped = os.path.realpath(argv[0]), float(argv[1])
    print("==> after this deploy (a report: nothing was stopped, updated or rebooted)")
    for name, part in (("Older code", lambda: code_lines(root, swapped)),
                       ("Reboot", reboot_lines), ("Package updates waiting", update_lines)):
        try:
            lines = part()
        except Exception as exc:  # noqa: BLE001 - the other parts still report
            lines = [f"  {name}: unknown ({type(exc).__name__}: {build_marker.clean(exc)})."]
        print("\n".join(lines), flush=True)
    return 0


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit("usage: delfin_deploy_report.py ROOT SWAPPED")
    sys.exit(main(sys.argv[1:]))
