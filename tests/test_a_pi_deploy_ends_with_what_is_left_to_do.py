"""A Pi deploy ends with what it leaves to the admin.

Measured 2026-12-22: a day after a deploy several dashboards still ran the
code of weeks before, the box had asked for a reboot for twelve days and
many package updates waited, and the deploy had said none of it.

``scripts/pi/delfin_deploy_report.py`` is the last step of a deploy. Here:
real processes started from a scratch installation (stand-ins with the real
command lines), and the real case blocks of both deploy scripts with their
build steps stubbed.
"""
from __future__ import annotations

import importlib.util
import os
import pwd
import re
import subprocess
import sys
import time
from pathlib import Path

import pytest

from conftest import child_env

PI = Path(__file__).resolve().parents[1] / "scripts" / "pi"
SCRIPT = PI / "delfin_deploy_report.py"
OLD = "aaaa11111 deployed 2026-12-09T09:00:00+01:00"
NEW = "bbbb22222 deployed 2026-12-21T13:01:10+01:00"
ME = pwd.getpwuid(os.getuid()).pw_name


@pytest.fixture
def report():
    spec = importlib.util.spec_from_file_location("delfin_deploy_report", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture
def box(tmp_path):
    """An installation with NEW in it, and start(*argv) for what runs from it."""
    root = tmp_path / "inst"
    (root / ".venv/bin").mkdir(parents=True)
    (root / ".venv/bin/python").symlink_to(os.path.realpath(sys.executable))
    (root / "src").mkdir()
    (root / "src/DEPLOYED_VERSION").write_text(NEW + "\n")
    body = "import time\nprint('up', flush=True)\ntime.sleep(120)\n"
    (root / ".venv/bin/jupyter-server").write_text(body)
    service = tmp_path / "stub/delfin/agent/service"
    service.mkdir(parents=True)
    for folder in (service, service.parent, service.parent.parent):
        (folder / "__init__.py").write_text("")
    for name in ("supervisor", "bridge", "other"):
        (service / f"{name}.py").write_text(body)
    running = []

    def start(*args, build=None):
        env = dict(child_env(tmp_path), PYTHONPATH=str(tmp_path / "stub"))
        env.pop("DELFIN_VOILA_BUILD", None)
        if build is not None:
            env["DELFIN_VOILA_BUILD"] = build
        proc = subprocess.Popen([str(root / ".venv/bin/python"), *args], env=env, cwd=tmp_path,
                                stdout=subprocess.PIPE, text=True)
        running.append(proc)
        assert proc.stdout.readline() == "up\n"
        return proc

    start.root = root
    start.server = (str(root / ".venv/bin/jupyter-server"),
                    "--ServerApp.jpserver_extensions={'voila': True}")
    yield start
    for proc in running:
        proc.kill()
        proc.wait()
        proc.stdout.close()


def _pids(found):
    return {e["pid"]: e["what"] for e in found}


def test_what_was_running_before_the_deploy_is_named_and_the_rest_is_not(box, report):
    before = {box(*box.server).pid: "dashboard",                        # records no build
              box(*box.server, build=OLD).pid: "dashboard",
              box("-m", "delfin.agent.service.supervisor").pid: "agent service",
              box("-P", "-m", "delfin.agent.service.bridge").pid: "messenger bridge"}
    box("-m", "delfin.agent.service.other")
    time.sleep(0.1)
    swapped = time.time()
    time.sleep(0.1)
    box(*box.server, build=NEW)
    box("-m", "delfin.agent.service.supervisor")
    found = report.older(str(box.root), swapped)
    assert _pids(found) == before
    assert all(e["person"] == ME and abs(e["started"] - swapped) < 60 for e in found)


def test_the_recorded_build_wins_over_the_start_time(box, report):
    same, other = box(*box.server, build=NEW), box(*box.server, build=OLD)
    root = str(box.root)
    assert _pids(report.older(root, time.time() + 60)) == {other.pid: "dashboard"}
    assert _pids(report.older(root, 0.0)) == {other.pid: "dashboard"}
    assert same.poll() is None


def test_another_installation_is_not_this_deploys_business(box, report, tmp_path):
    box("-m", "delfin.agent.service.supervisor")
    assert report.older(str(tmp_path / "elsewhere"), time.time() + 60) == []


def test_the_whole_report_says_who_and_since_when_and_stops_nothing(box):
    dashboard = box(*box.server, build=OLD)
    service = box("-m", "delfin.agent.service.supervisor")
    time.sleep(0.1)
    done = subprocess.run([sys.executable, "-I", str(SCRIPT), str(box.root), str(time.time())],
                          capture_output=True, text=True, timeout=90)
    assert done.returncode == 0, done.stderr
    out = done.stdout
    line = next(x for x in out.splitlines() if f"pid {dashboard.pid}" in x)
    assert ME in line and "dashboard" in line and "aaaa11111, deployed 2026-12-09 09:00" in line
    assert re.search(r"since \d{4}-\d\d-\d\d \d\d:\d\d", line)
    assert f"pid {service.pid}" in out
    # apt may be missing where this runs: then it says unknown, not none.
    assert "  Reboot: " in out and "  Package updates waiting: " in out
    assert dashboard.poll() is None and service.poll() is None


def test_nothing_older_is_said_too(report, tmp_path):
    (line,) = report.code_lines(str(tmp_path), time.time())
    assert "no dashboard or agent service runs it" in line


def test_a_pending_reboot_names_its_time_and_packages(report, tmp_path):
    flag = tmp_path / "reboot-required"
    assert report.reboot_lines(str(flag)) == ["  Reboot: not required."]
    flag.write_text("")
    stamp = time.mktime((2026, 12, 10, 6, 35, 0, 0, 0, -1))
    os.utime(flag, (stamp, stamp))
    assert report.reboot_lines(str(flag)) == ["  Reboot: required since 2026-12-10 06:35."]
    (tmp_path / "reboot-required.pkgs").write_text("dbus\ndbus\n")
    assert report.reboot_lines(str(flag)) == ["  Reboot: required since 2026-12-10 06:35 (dbus)."]


def test_updates_are_counted_and_a_failed_question_is_not_none(report, monkeypatch, capsys, tmp_path):
    listing = ("Listing...\nliba/stable 2 arm64 [upgradable from: 1]\n"
               "libb/stable 3 arm64 [upgradable from: 2]\n")
    assert report.update_lines(("printf", "%s", listing)) == ["  Package updates waiting: 2."]
    assert report.update_lines(("printf", "Listing...\n")) == ["  Package updates waiting: none."]

    with pytest.raises(OSError):
        report.update_lines(("false",))

    monkeypatch.setattr(report, "update_lines", lambda: (_ for _ in ()).throw(OSError("apt ended with 100")))
    assert report.main([str(tmp_path), "0"]) == 0
    out = capsys.readouterr().out
    assert "Package updates waiting: unknown (OSError: apt ended with 100)" in out
    assert "Reboot: " in out


def test_the_report_has_no_command_that_changes_the_box():
    text = SCRIPT.read_text(encoding="utf-8")
    code = text[text.index("from __future__"):]
    for word in ("systemctl", "os.kill", "signal", "\"upgrade\"", "\"install\"", "shutdown"):
        assert word not in code, word
    assert code.count("subprocess.run(") == 1


# -- the deploy scripts call it last ---------------------------------------------------

def _deploy(tmp_path, *args, tests_rc=0, report_rc=0):
    """delfin_deploy.sh's own case block and report(), its steps stubbed."""
    text = (PI / "delfin_deploy.sh").read_text(encoding="utf-8")
    func = text[text.index("report() {"):]
    func = func[:func.index("\n}\n") + 3]
    tail = text[text.index("swapped=0\n"):]
    root, lib = tmp_path / "root", tmp_path / "lib"
    for folder in (root / "src", root / "src.prev", lib):
        folder.mkdir(parents=True)
    (lib / "delfin_deploy_report.py").write_text(
        f"import sys\nprint('REPORT', *sys.argv[1:])\nsys.exit({report_rc})\n")
    (tmp_path / "t.tgz").write_text("")
    stubs = (f"set -euo pipefail\nROOT='{root}'\nLIB='{lib}'\nINSTALLER=x\n"
             "die() { echo \"$*\" >&2; exit 1; }\n"
             "install() { mkdir -p \"${@: -1}\"; }\nas_installer() { :; }\n"
             f"build_and_finish() {{ echo BUILT; tests_rc={tests_rc}; }}\n")
    return root, subprocess.run(["bash", "-c", stubs + func + tail, "_",
                                 *[a.replace("TAR", str(tmp_path / "t.tgz")) for a in args]],
                                env=child_env(tmp_path), capture_output=True, text=True, timeout=30)


@pytest.mark.parametrize("args", [("install", "v1", "TAR"), ("rollback",)])
def test_the_shared_deploy_and_its_rollback_end_with_the_report(tmp_path, args):
    begun = time.time()
    root, done = _deploy(tmp_path, *args)
    assert done.returncode == 0, done.stderr
    last = done.stdout.splitlines()[-1].split()
    assert last[:2] == ["REPORT", str(root)] and "BUILT" in done.stdout
    assert begun - 1 < float(last[2]) < time.time() + 1


def test_failed_tests_still_report_and_a_failed_report_fails_no_deploy(tmp_path):
    _, done = _deploy(tmp_path / "a", "install", "v1", "TAR", tests_rc=3)
    assert done.returncode == 3 and "REPORT" in done.stdout.splitlines()[-1]
    _, done = _deploy(tmp_path / "b", "install", "v1", "TAR", report_rc=1)
    assert done.returncode == 0 and "no report" in done.stderr


def test_root_runs_its_own_copy_and_the_one_account_deploy_reports_too():
    deploy = (PI / "delfin_deploy.sh").read_text(encoding="utf-8")
    assert 'python3 -I "$LIB/delfin_deploy_report.py"' in deploy
    for name in ("scripts/pi/delfin_deploy_report.py", "delfin/build_marker.py"):
        assert re.search(rf'install -m 644 -o root -g root "\$ROOT/src/{re.escape(name)}" "\$LIB/', deploy)
    install = (PI / "pi_install.sh").read_text(encoding="utf-8")
    for case, end in (("\ninstall)\n", 'report "$swapped"\n    exit "$tests_rc"\n    ;;'),
                      ("\nrollback)\n", 'report "$swapped"\n    ;;')):
        block = install[install.index(case):]
        block = block[:block.index("    ;;\n") + 7]
        assert block.rstrip().endswith(end) and 'swapped="$(date +%s.%N)"' in block
