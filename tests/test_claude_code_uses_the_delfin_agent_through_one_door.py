"""Claude Code uses a person's DELFIN agent like a subagent, through one door.

The door (delfin.agent.remote_gate) is an MCP server that an SSH key may
start and nothing else. These checks hold it to that:

* closed unless the person switched it on (Settings > Claude Code access);
* the key line is restricted (no terminal, no forwarding) and forced to the
  door, one per person, replaced on re-connect, removed on revoke;
* files stay inside the working folder, both ways, size-limited;
* a task runs the DELFIN agent headless and supervised, in the working
  folder, capped at the person's mode -- bypassPermissions only where they
  allowed it, and then with --unattended as the CLI requires;
* the server answers MCP over stdin/stdout, as Claude Code speaks it.
"""

from __future__ import annotations

import base64
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest
from conftest import child_env

from delfin.agent import remote_gate as gate

KEY = "ssh-ed25519 AAAAC3NzaC1lZDI1NTE5AAAAIIzhRK9xGGrJU7ikv1IW8HfO/u0f4Kne7+aBd3BpZUMc pc"


@pytest.fixture
def home(tmp_path, monkeypatch):
    monkeypatch.setenv("HOME", str(tmp_path))
    for name in ("DELFIN_ACCOUNT_HOME", "DELFIN_PERSON", "DELFIN_SETTINGS_DEFAULTS"):
        monkeypatch.delenv(name, raising=False)
    return tmp_path


def _on(**kw):
    return gate.save_config(enabled=True, **kw)


# -- switched on or not ----------------------------------------------------------------------

def test_the_door_is_closed_until_the_person_opens_it(home):
    assert gate.load_config()["enabled"] is False
    for call in (lambda: gate.start_task("hello"), lambda: gate.list_files(),
                 lambda: gate.upload("a.txt", "aGk="), lambda: gate.download("a.txt"),
                 lambda: gate.enroll(KEY, "")):
        with pytest.raises(gate.Refused, match="switched off"):
            call()
    assert not (home / ".ssh" / "authorized_keys").exists()


def test_the_settings_file_is_the_persons_own(home):
    cfg = _on(max_mode="acceptEdits")
    assert cfg == {"enabled": True, "max_mode": "acceptEdits", "workspace": "claude_workspace"}
    path = home / gate.CONFIG_NAME
    assert oct(path.stat().st_mode & 0o777) == "0o600"
    assert (home / "claude_workspace").is_dir()
    with pytest.raises(gate.Refused):
        gate.save_config(enabled=True, max_mode="everything")


@pytest.mark.parametrize("folder", ["/etc", "../outside", ".", "~"])
def test_the_working_folder_stays_inside_the_home_and_is_not_the_home(home, folder):
    with pytest.raises(gate.Refused):
        gate.workspace_dir({"workspace": folder})


# -- keys ------------------------------------------------------------------------------------

def test_a_door_key_can_start_the_door_and_nothing_else(home):
    _on()
    who = gate.enroll(KEY, "anna")
    lines = (home / ".ssh" / "authorized_keys").read_text().splitlines()
    assert who == "anna" and len(lines) == 1
    line = lines[0]
    assert line.startswith('restrict,command="') and line.endswith(" delfin-claude-anna")
    options, _, rest = line.partition(" ssh-ed25519 ")
    quoted = options[len('restrict,command="'):-1]
    assert '"' not in quoted.replace('\\"', "")                     # every inner quote escaped
    command = quoted.replace('\\"', '"')
    assert "pty" not in options.split("command=")[0] and "forwarding" not in options.split("command=")[0]
    # What sshd hands the shell: the door's server, nothing else.
    import shlex
    words = shlex.split(command)
    assert words[1] == "-c" and "remote_gate" in words[2]
    assert words[-3:] == ["serve", "--person", "anna"]
    # Connecting again replaces it; another person's stays; revoke removes one.
    gate.enroll(KEY.replace("pc", "pc2"), "anna")
    gate.enroll(KEY, "bert")
    assert sorted(k["for"] for k in gate.list_keys()) == ["anna", "bert"]
    assert gate.revoke("anna") is True and [k["for"] for k in gate.list_keys()] == ["bert"]
    assert gate.revoke("anna") is False


@pytest.mark.parametrize("bad", [
    KEY + "\nssh-ed25519 AAAAC3NzaC1lZDI1NTE5AAAAIIzhRK9xGGrJU7ikv1IW8HfO/u0f4Kne7+aBd3BpZUMd x",
    "ssh-rsa AAAAB3NzaC1yc2EAAAADAQABAAABAQ x",
    'command="sh" ' + KEY,
    "",
])
def test_only_one_plain_ed25519_key_is_taken(home, bad):
    _on()
    with pytest.raises(gate.Refused):
        gate.enroll(bad, "anna")


def test_people_on_one_account_keep_their_keys_in_the_accounts_file(tmp_path, monkeypatch):
    shared = tmp_path / "delfin"
    (shared / ".config/delfin").mkdir(parents=True)
    (shared / ".config/delfin/launcher-people.conf").write_text("")
    (shared / "people/anna").mkdir(parents=True)
    monkeypatch.setenv("HOME", str(shared))
    for name in ("DELFIN_ACCOUNT_HOME", "DELFIN_PERSON", "DELFIN_RUNTIME_DIR", "DELFIN_SETTINGS_DEFAULTS"):
        monkeypatch.setenv(name, "")        # recorded, so enter_person's changes are undone
        monkeypatch.delenv(name)
    gate.enter_person("anna")
    assert Path(os.environ["HOME"]) == shared / "people/anna"
    assert gate.account_home() == shared
    _on()
    gate.enroll(KEY, "anna")
    assert (shared / ".ssh/authorized_keys").read_text().count("delfin-claude-anna") == 1
    assert (shared / "people/anna" / gate.CONFIG_NAME).is_file()     # the person's own switch


def test_a_person_is_refused_without_people_mode_or_a_home(tmp_path, monkeypatch):
    monkeypatch.setenv("HOME", str(tmp_path))
    with pytest.raises(gate.Refused, match="not shared by people"):
        gate.enter_person("anna")
    (tmp_path / ".config/delfin").mkdir(parents=True)
    (tmp_path / ".config/delfin/launcher-people.conf").write_text("")
    with pytest.raises(gate.Refused, match="connect once"):
        gate.enter_person("anna")
    with pytest.raises(gate.Refused, match="invalid person"):
        gate.enter_person("../root")


# -- files -----------------------------------------------------------------------------------

def test_files_move_in_and_out_of_the_working_folder_only(home):
    _on()
    data = base64.b64encode(b"C 0 0 0\n").decode()
    assert gate.upload("in/mol.xyz", data) == {"path": "in/mol.xyz", "bytes": 8}
    assert [f["name"] for f in gate.list_files()] == ["in"]
    assert base64.b64decode(gate.download("in/mol.xyz")["content_base64"]) == b"C 0 0 0\n"
    with pytest.raises(gate.Refused, match="exists"):
        gate.upload("in/mol.xyz", data)
    assert gate.upload("in/mol.xyz", data, overwrite=True)["bytes"] == 8
    for bad in ("../x", "/etc/passwd", "in/../../x", "C:/x"):
        with pytest.raises(gate.Refused):
            gate.upload(bad, data)
        with pytest.raises(gate.Refused):
            gate.download(bad)
    (home / "secret").write_text("no")
    (home / "claude_workspace" / "link").symlink_to(home / "secret")
    with pytest.raises(gate.Refused):
        gate.download("link")
    with pytest.raises(gate.Refused, match="base64"):
        gate.upload("x.bin", "not base64!")


def test_a_file_too_large_is_refused(home, monkeypatch):
    _on()
    monkeypatch.setattr(gate, "MAX_FILE_BYTES", 4)
    with pytest.raises(gate.Refused, match="larger"):
        gate.upload("big", base64.b64encode(b"12345").decode())


# -- tasks -----------------------------------------------------------------------------------

def test_the_agent_runs_headless_supervised_and_capped(home):
    argv = gate._agent_argv("-rm everything", "s1", "default")
    assert "--print=-rm everything" in argv and "--supervised" in argv
    assert argv[argv.index("--permission-mode") + 1] == "default"
    assert "--session=s1" in argv and "--unattended" not in argv
    assert "--unattended" in gate._agent_argv("x", "", "bypassPermissions")
    _on()                                                   # cap: default
    with pytest.raises(gate.Refused, match="above"):
        gate.start_task("x", mode="bypassPermissions")
    with pytest.raises(gate.Refused, match="above"):
        gate.start_task("x", mode="acceptEdits")
    with pytest.raises(gate.Refused, match="invalid session"):
        gate.start_task("x", session="a b")


def test_a_task_is_run_followed_and_answered(home, monkeypatch):
    _on(max_mode="bypassPermissions")
    seen = {}
    fake = ("import json,os,sys; open('cwd.txt','w').write(os.getcwd()); "
            "print(json.dumps({'type':'assistant_text','text':'working'}), flush=True); "
            "print(json.dumps({'type':'result','text':'done: 42','error':None,'session_id':'sess-1'}))")

    def argv(prompt, session, mode, choice=None):
        seen.update(prompt=prompt, mode=mode)
        return [sys.executable, "-c", fake]
    monkeypatch.setattr(gate, "_agent_argv", argv)
    job = gate.start_task("compute it", mode="bypassPermissions")["job_id"]
    status = gate.wait_for(job, 20)
    assert status["done"] is True and status["answer"] == "done: 42" and status["session_id"] == "sess-1"
    assert seen == {"prompt": "compute it", "mode": "bypassPermissions"}
    assert (home / "claude_workspace/cwd.txt").read_text() == str(home / "claude_workspace")
    assert [j["job_id"] for j in gate.list_jobs()] == [job]
    with pytest.raises(gate.Refused):
        gate.job_status("../../etc")


def test_a_running_task_can_be_stopped(home, monkeypatch):
    _on()
    monkeypatch.setattr(gate, "_agent_argv", lambda *a: [sys.executable, "-c", "import time; time.sleep(60)"])
    job = gate.start_task("wait")["job_id"]
    assert gate.job_status(job)["running"] is True
    assert gate.cancel(job)["stopped"] is True
    deadline = time.time() + 10
    while gate.job_status(job)["running"] and time.time() < deadline:
        time.sleep(0.2)
    assert gate.job_status(job)["done"] is True


# -- the MCP server, for real ----------------------------------------------------------------

def test_the_door_speaks_mcp_on_stdin_and_stdout(home):
    pytest.importorskip("mcp")
    _on()
    gate.upload("hello.txt", base64.b64encode(b"hi").decode())
    repo = str(Path(__file__).resolve().parents[1])
    # The suite's child environment (no credentials, private state), with
    # the door's own HOME: the test's, where its settings were written.
    env = {**child_env(home), "HOME": str(home), "PYTHONPATH": repo}
    proc = subprocess.Popen([sys.executable, "-c", gate.NO_CWD + "from delfin.agent.remote_gate import main; raise SystemExit(main())", "serve"],
                            stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                            env=env, cwd=str(home), text=True)

    def send(msg):
        proc.stdin.write(json.dumps(msg) + "\n")
        proc.stdin.flush()

    def recv(want_id):
        while True:
            line = proc.stdout.readline()
            assert line, proc.stderr.read()
            msg = json.loads(line)
            if msg.get("id") == want_id:
                return msg
    try:
        send({"jsonrpc": "2.0", "id": 1, "method": "initialize", "params": {
            "protocolVersion": "2025-06-18", "capabilities": {},
            "clientInfo": {"name": "test", "version": "0"}}})
        assert recv(1)["result"]["serverInfo"]["name"] == "delfin-agent"
        send({"jsonrpc": "2.0", "method": "notifications/initialized"})
        send({"jsonrpc": "2.0", "id": 2, "method": "tools/list"})
        names = sorted(t["name"] for t in recv(2)["result"]["tools"])
        assert names == ["delfin_cancel", "delfin_download", "delfin_files", "delfin_jobs",
                         "delfin_result", "delfin_task", "delfin_upload"]
        send({"jsonrpc": "2.0", "id": 3, "method": "tools/call",
              "params": {"name": "delfin_files", "arguments": {}}})
        text = recv(3)["result"]["content"][0]["text"]
        assert [f["name"] for f in json.loads(text)] == ["hello.txt"]
        send({"jsonrpc": "2.0", "id": 4, "method": "tools/call",
              "params": {"name": "delfin_download", "arguments": {"path": "../.bashrc"}}})
        assert "refused" in json.loads(recv(4)["result"]["content"][0]["text"])
    finally:
        proc.kill()
        proc.wait(5)


# -- the app's Update takes exactly the package's files ----------------------------------------

def test_the_apps_update_accepts_exactly_the_files_the_package_is_built_from():
    import re
    root = Path(__file__).resolve().parents[1] / "tools" / "windows-launcher"
    app = (root / "DELFIN.ps1").read_text(encoding="utf-8")
    listed = re.search(r"\$script:PackageFiles = @\(([^)]*)\)", app).group(1)
    accepted = sorted(re.findall(r"'([^']+)'", listed))
    build = (root / "build_package.py").read_text(encoding="utf-8")
    names = re.search(r"^NAMES = \[(.*?)\]", build, re.S | re.M).group(1)
    built = sorted(re.findall(r"'([^']+)'", names) + ["SHA256SUMS.txt"])
    assert accepted == built
    assert "invite_key" not in accepted and "invite.json" not in accepted


# -- a cluster login node -----------------------------------------------------------------------

def _fake_slurm(bin_dir: Path, log: Path) -> None:
    """sbatch runs the job script at once (as a node would), squeue says
    nothing is queued, scancel is logged."""
    bin_dir.mkdir()
    sbatch = (
        "#!/bin/bash",
        f'echo "sbatch $*" >> {log}',
        "for a in \"$@\"; do case $a in --output=*) out=${a#--output=};; "
        "--error=*) err=${a#--error=};; --chdir=*) dir=${a#--chdir=};; esac; script=$a; done",
        '(cd "$dir" && bash "$script" > "$out" 2> "$err")',
        "echo 4711",
    )
    (bin_dir / "sbatch").write_text("\n".join(sbatch) + "\n")
    (bin_dir / "squeue").write_text("#!/bin/bash\nexit 0\n")
    (bin_dir / "scancel").write_text(f'#!/bin/bash\necho "scancel $*" >> {log}\n')
    for name in ("sbatch", "squeue", "scancel"):
        (bin_dir / name).chmod(0o755)


def test_on_a_cluster_login_node_a_task_goes_to_a_compute_node(home, tmp_path, monkeypatch):
    """Issue #640: work nobody sits at does not run on a shared login node.
    There the door submits the task as a SLURM job; only the door waits."""
    _on()
    log = tmp_path / "slurm.log"
    _fake_slurm(tmp_path / "bin", log)
    monkeypatch.setenv("PATH", f"{tmp_path / 'bin'}:{os.environ['PATH']}")
    monkeypatch.setattr("delfin.hpc_guard.on_login_node", lambda env=None: True)
    fake = ("import json; print(json.dumps({'type':'result','text':'from the node',"
            "'error':None,'session_id':'s-node'}))")
    monkeypatch.setattr(gate, "_agent_argv", lambda *a: [sys.executable, "-c", fake, "it's; $(rm -rf ~)"])
    job = gate.start_task("compute it")
    assert job["slurm_job"] == "4711"
    assert not (gate.jobs_dir() / job["job_id"] / "pid").exists()   # nothing started here
    submitted = log.read_text()
    assert "--partition=" in submitted and "--job-name=delfin-claude" in submitted
    script = (gate.jobs_dir() / job["job_id"] / "job.sh").read_text()
    assert "'it'\"'\"'s; $(rm -rf ~)'" in script            # the text stays data
    status = gate.job_status(job["job_id"])
    assert status["done"] is True and status["answer"] == "from the node"
    assert status["slurm_job"] == "4711"


def test_without_sbatch_a_login_node_refuses_the_task(home, tmp_path, monkeypatch):
    _on()
    monkeypatch.setenv("PATH", str(tmp_path))               # no sbatch
    monkeypatch.setattr("delfin.hpc_guard.on_login_node", lambda env=None: True)
    with pytest.raises(gate.Refused, match="sbatch"):
        gate.start_task("compute it")
    assert gate.upload("a.txt", base64.b64encode(b"x").decode())["bytes"] == 1


# -- the shared installation's settings, without a login shell ---------------------------------

def _shared_root(tmp_path):
    root = tmp_path / "opt-delfin"
    root.mkdir()
    (root / "agent.env").write_text(
        "# root's\n"
        "export DELFIN_AGENT_SANDBOX=auto\n"
        "export DELFIN_MCP_ISOLATION=builtin\n"
        "export PLAYWRIGHT_BROWSERS_PATH=/opt/delfin/ms-playwright\n"
        "export LD_PRELOAD=/tmp/evil.so\n"
        "export DELFIN_AGENT_SANDBOX_NETWORK=$(id)\n", encoding="utf-8")
    (root / "settings-defaults.json").write_text("{}", encoding="utf-8")
    return root


def test_the_door_takes_the_cage_and_the_defaults_from_roots_files(tmp_path, monkeypatch):
    """sshd runs the door outside the person's interactive shell, where the
    box's agent.env and defaults are set: the door sets them itself, the
    listed keys only, a plain value only, and what is set already wins."""
    root = _shared_root(tmp_path)
    env = {k: v for k, v in os.environ.items() if k not in (
        "DELFIN_MCP_ISOLATION", "PLAYWRIGHT_BROWSERS_PATH", "LD_PRELOAD",
        "DELFIN_AGENT_SANDBOX_NETWORK", "DELFIN_SETTINGS_DEFAULTS")}
    env["DELFIN_AGENT_SANDBOX"] = "bwrap"
    monkeypatch.setattr(os, "environ", env)     # the door writes os.environ: a private copy
    monkeypatch.setattr("delfin.agent.install_env._root_file", lambda path: True)
    applied = gate.shared_install_env(root)
    assert applied == {"DELFIN_MCP_ISOLATION": "builtin",
                       "PLAYWRIGHT_BROWSERS_PATH": "/opt/delfin/ms-playwright",
                       "DELFIN_SETTINGS_DEFAULTS": str(root / "settings-defaults.json")}
    assert os.environ["DELFIN_AGENT_SANDBOX"] == "bwrap"
    assert "LD_PRELOAD" not in os.environ
    assert "DELFIN_AGENT_SANDBOX_NETWORK" not in os.environ


@pytest.mark.skipif(os.name == "nt" or getattr(os, "geteuid", lambda: 0)() == 0,
                    reason="needs POSIX ownership and a non-root user")
def test_files_that_are_not_roots_set_nothing(tmp_path, monkeypatch):
    """A venv of the person's own (their files, not root's) gives the door
    nothing: only a root-owned installation speaks for the box."""
    root = _shared_root(tmp_path)
    monkeypatch.setattr(os, "environ", {k: v for k, v in os.environ.items() if k not in (
        "DELFIN_MCP_ISOLATION", "DELFIN_SETTINGS_DEFAULTS", "PLAYWRIGHT_BROWSERS_PATH")})
    assert gate.shared_install_env(root) == {}
    assert "DELFIN_SETTINGS_DEFAULTS" not in os.environ
