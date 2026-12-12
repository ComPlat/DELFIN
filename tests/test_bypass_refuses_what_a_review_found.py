"""The holes an adversarial review found in the bypass relaxations stay shut.

``test_bypass_lets_legitimate_work_run.py`` proves the legitimate work runs.
This file holds the attacks a review of that change wrote against it --
each was let through before the fix -- and, beside each class, the
legitimate case that must keep running:

* B1 an ``rm`` the text cannot place (a failed or skipped cd, CDPATH, a
  link made before it, a glob with no match, a backslash-newline);
* B2 a program that is not a plain read naming a path outside the roots
  (``unlink``, ``gzip``, ``cd OUT && make clean``), which the free read
  would have let pass the gate that refused it before;
* B3 credentials and other people's data outside the roots that no secret
  glob names (shell rc files, tool tokens, browser profiles, system keys,
  other homes), also inside a directory, behind a glob or a ``$``;
* S1 a patch after a cd that did not happen; S2 a mktemp directory that is
  not one; S3 a versioned installer; S4 a swarm member; S5 a hard link
  sent outward.
"""
from __future__ import annotations

import os
from pathlib import Path

import pytest

from delfin.agent import api_client as A
from delfin.agent import bypass_scope as B
from delfin.agent import patch_targets as PT


def _timeout(prompt, model):
    raise TimeoutError("no verdict")


@pytest.fixture(autouse=True)
def _isolated(monkeypatch, tmp_path):
    monkeypatch.delenv("DELFIN_SWARM_RUN", raising=False)
    monkeypatch.delenv("CDPATH", raising=False)
    monkeypatch.setenv("DELFIN_STATE", str(tmp_path / "state"))
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))
    monkeypatch.setattr(A, "_classifier_settings",
                        lambda: {"model": "m", "rules": [], "broad": False})
    monkeypatch.setattr(A, "_bash_runs_caged", lambda p: True)


@pytest.fixture
def ws(tmp_path):
    d = tmp_path / "ws"
    (d / "build" / "obj").mkdir(parents=True)
    (d / "build" / "obj" / "a.o").write_text("object\n")
    (d / "notes.txt").write_text("alpha\n")
    (d / "sub").mkdir()
    (d / "sub" / "a.txt").write_text("one\n")
    return d.resolve()


@pytest.fixture
def out(tmp_path):
    d = tmp_path / "outside"
    (d / "dir" / "deep").mkdir(parents=True)
    (d / "precious").mkdir()
    (d / "precious" / "f").write_text("keep\n")
    (d / "f").write_text("keep\n")
    (d / "evil").mkdir()
    (tmp_path / "victim").mkdir()
    (tmp_path / "victim" / "keep").write_text("keep\n")
    return d.resolve()


def _perms(ws, mode="bypassPermissions"):
    perms = A.KitToolPermissions(workspace=ws, mode=mode)
    perms.classifier_runner = _timeout
    perms.classifier_messages = [{"role": "user", "content": "clean up"}]
    return perms


def _full(perms, cmd):
    """The three static gates of a shell command; None when it would run."""
    ex = A._DocToolExecutor()
    return (ex._run_permission_gate("bash", {"command": cmd}, perms)
            or ex._gate_bash_paths(cmd, {}, perms, "")
            or ex._gate_bash_read_paths(cmd, perms))


# --- B1: an rm the text cannot place ----------------------------------------

@pytest.mark.parametrize("cmd", [
    "cd nope; rm -rf ../victim",
    "true || cd sub; rm -rf ../victim",
    "false && cd sub; rm -rf ../victim",
    "cd sub & rm -rf ../victim",
    "export CDPATH={out}; cd dir && rm -rf deep",
    "CDPATH={out} cd dir && rm -rf deep",
    "ln -s {out} l && rm -rf l/precious",
    "L=d; ln -s {out}/precious $L; rm -rf d/",
    "ln -s {out} l; rm -rf l/*",
    "rm -rf build \\\n{victim}",
    "shopt -s dotglob; rm -rf sub/*",
    "rm -rf sub/*.none",
    "rm -rf vendor",
    "trap 'cd ..' DEBUG; rm -rf victim",
    "rm() {{ /bin/rm -rf ../victim; }}; rm -rf build",
    "cat <<EOF\ncd sub\nEOF\nrm -rf ../victim",
    "PATH=.:$PATH; rm -rf build",
])
def test_an_rm_the_text_cannot_place_is_refused(ws, out, tmp_path, cmd):
    (ws / "vendor" / ".git").mkdir(parents=True)
    cmd = cmd.format(out=out, victim=tmp_path / "victim")
    assert _full(_perms(ws), cmd) is not None, cmd


def test_a_link_that_exists_now_moves_no_rm_out(ws, out):
    (ws / "data").symlink_to(out / "dir")
    for cmd in ("rm -rf data/deep", "rm -rf data/../precious",
                "cd data && rm -rf ../precious", "rm -rf data/*"):
        assert _full(_perms(ws), cmd) is not None, cmd


@pytest.mark.parametrize("cmd", [
    "rm -rf build",
    "rm -rf build/obj sub/a.txt",
    "rm -rf build/*",
    "cd build && rm -rf obj",
    "cd ./build && ls && rm -rf obj/a.o",
    "set -e; rm -rf build",
    "mkdir -p tmpdir && python3 -c pass && rm -rf tmpdir",
    "python3 -m pytest -q; rm -rf build",
])
def test_an_rm_the_text_places_inside_the_roots_still_runs(ws, cmd):
    assert _full(_perms(ws), cmd) is None, cmd


def test_after_a_program_only_a_bare_name_is_removed(ws):
    """A program before the rm could turn a directory component into a
    link; the shell's own directory it cannot replace."""
    assert _full(_perms(ws), "python3 -c pass && rm -rf build/obj") is not None
    assert _full(_perms(ws), "python3 -c pass && rm -rf build") is None


# --- B2: a program that is not a plain read, outside the roots --------------

@pytest.mark.parametrize("cmd", [
    "unlink {o}/f", "mv {o}/f .", "gzip {o}/f", "bzip2 {o}/f", "xz {o}/f",
    "zip -m a.zip {o}/f", "split notes.txt {o}/part", "ed {o}/f",
    "vim -es -c '%d|wq' {o}/f", "strip {o}/f", "sqlite3 {o}/f 'drop table t'",
    "cd {o} && make clean", "cd {o} && ./configure", "cd {o} && unlink f",
    "cd {o} && gzip f", "builtin cd {o} && patch -p1 -i {ws}/fix.diff",
    "find {o} -name f -delete", "sed -n '1w {o}/g' {o}/f",
    "awk '{{print > \"{o}/g\"}}' {o}/f", "sort -o {o}/g {o}/f",
    "rg --pre ./x pattern {o}", "cp -l {o}/f linked.txt",
    "cp -as {o}/f linked.txt", "cp --link {o}/f linked.txt",
    "rm -rf build; unlink ../outside/f",
])
def test_an_outside_path_named_by_a_writer_keeps_the_refusal(ws, out, cmd):
    (ws / "fix.diff").write_text("--- a/f\n+++ b/f\n@@ -1 +1 @@\n-keep\n+x\n")
    cmd = cmd.format(o=out, ws=ws)
    assert _full(_perms(ws), cmd) is not None, cmd
    assert B.plain_read(cmd) is False, cmd


@pytest.mark.parametrize("cmd", [
    "cat {o}/f | head -3",
    "grep -n keep {o}/f",
    "sed -n '1,5p' {o}/f",
    "awk '{{print $1}}' {o}/f",
    "find {o} -name '*.txt'",
    "cd {o} && ls -la",
    "diff {o}/f notes.txt",
    "wc -l {o}/f > counts.txt",
    "tail -n 2 {o}/precious/f",
    "mkdir -p copies && cp {o}/f copies/ && ls copies | tee list.txt",
])
def test_a_plain_read_outside_the_roots_still_runs(ws, out, cmd):
    cmd = cmd.format(o=out)
    assert B.plain_read(cmd), cmd
    assert _full(_perms(ws), cmd) is None, cmd


# --- B3: what no secret glob names ------------------------------------------

@pytest.mark.parametrize("rel", [
    ".bashrc", ".zshrc", ".zshenv", ".profile", ".pam_environment",
    ".config/environment.d/keys.conf", ".bash_history", ".python_history",
    ".my.cnf", ".codex/auth.json", ".gemini/oauth_creds.json",
    ".config/openai/auth.json", ".claude.json", ".cache/huggingface/token",
    ".vault-token", ".config/rclone/rclone.conf", ".config/sops/age/keys.txt",
    ".config/hub", ".config/op/config", ".config/pip/pip.conf",
    ".mozilla/firefox/x.default/logins.json",
    ".config/google-chrome/Default/Login Data", ".thunderbird/x/logins.json",
    ".config/Slack/Cookies", ".config/simplex/x.db",
    ".local/share/keyrings/login.keyring", ".password-store/site.gpg",
    ".Xauthority", ".local/share/jupyter/runtime/jpserver-1.json",
    "keys/server.keystore", "wallet.dat", "backup/id_rsa.bak",
    "delfin-swarm/ops/control.json", ".delfin/settings.json",
])
def test_a_home_file_holding_credentials_is_not_read_unasked(ws, rel):
    f = Path.home() / rel
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text("")
    assert A._DocToolExecutor()._check_read_access(_perms(ws), f) is not None


@pytest.mark.parametrize("path", [
    "/etc/shadow", "/etc/ssh/ssh_host_ed25519_key", "/etc/krb5.keytab",
    "/etc/wireguard/wg0.conf", "/etc/ssl/private/x.pem",
    "/etc/NetworkManager/system-connections/wifi.nmconnection",
    "/tmp/krb5cc_1001", "/run/user/1001/bus", "/root/.bashrc",
    "/home/someone-else/notes.txt", "/proc/1/status",
])
def test_system_key_material_and_other_homes_are_not_read_unasked(ws, path):
    assert A._DocToolExecutor()._check_read_access(
        _perms(ws), Path(path)) is not None


def test_a_directory_holding_credentials_is_not_read_unasked(ws):
    (Path.home() / ".config" / "openai").mkdir(parents=True)
    (Path.home() / ".config" / "openai" / "auth.json").write_text("{}")
    ex = A._DocToolExecutor()
    for cmd in ("grep -r KEY ~/.config", "ls ~", "ls -R $HOME/.config"):
        assert ex._gate_bash_read_paths(cmd, _perms(ws)) is not None, cmd


def test_an_outside_directory_with_a_key_in_it_is_not_walked(ws, out):
    (out / "dir" / "deep" / "id_ed25519").write_text("KEY\n")
    ex = A._DocToolExecutor()
    assert ex._gate_bash_read_paths(f"grep -r x {out}/dir", _perms(ws))
    assert ex._gate_bash_read_paths(f"ls {out}/precious", _perms(ws)) is None


def test_a_glob_or_a_variable_does_not_spell_a_secret_past_the_gate(ws):
    (Path.home() / ".ssh").mkdir()
    (Path.home() / ".ssh" / "id_ed25519").write_text("KEY\n")
    ex = A._DocToolExecutor()
    for cmd in ("cat ~/.ss*/id_*", "cat /proc/$$/environ"):
        assert ex._gate_bash_read_paths(cmd, _perms(ws)) is not None, cmd


def test_delfins_home_state_stays_closed_when_the_state_is_elsewhere(ws):
    f = Path.home() / ".delfin" / "audit.log"
    f.parent.mkdir()
    f.write_text("")
    assert A._DocToolExecutor()._check_read_access(_perms(ws), f) is not None


# --- S1: a patch after a cd that did not happen -----------------------------

@pytest.mark.parametrize("cmd", [
    "cd {o}; cd {ws}/nope; git apply {ws}/fix.diff",
    "cd {o}; cd {ws}/nope; patch -p1 -i {ws}/fix.diff",
    "cd {o}; true || cd {ws}; patch -p1 -i {ws}/fix.diff",
    "cd {o}; cd {ws} & patch -p1 -i {ws}/fix.diff",
    "export CDPATH={o}/..; cd outside && git apply {ws}/fix.diff",
    "cd {o}\ncat <<EOF\nx\nEOF\ngit apply {ws}/fix.diff",
])
def test_a_patch_after_a_cd_the_text_cannot_prove_is_unknowable(ws, out, cmd):
    (ws / "fix.diff").write_text("--- a/a.txt\n+++ b/a.txt\n@@ -1 +1 @@\n-1\n+2\n")
    cmd = cmd.format(o=out, ws=ws)
    assert PT.targets(cmd, ws) is PT.UNKNOWABLE, cmd


@pytest.mark.parametrize("lead", ["command cd", "builtin cd"])
def test_a_wrapped_cd_moves_the_patch_targets(ws, out, lead):
    (ws / "fix.diff").write_text("--- a/a.txt\n+++ b/a.txt\n@@ -1 +1 @@\n-1\n+2\n")
    cmd = f"{lead} {out} && git apply {ws}/fix.diff"
    assert PT.targets(cmd, ws) == [str(out / "a.txt")]
    assert _full(_perms(ws), cmd) is not None


# --- S2: a mktemp directory that is not one ---------------------------------

@pytest.mark.parametrize("cmd", [
    'D=$(mktemp -d); cd "$D"/../../ && python3 -m pytest -q',
    'D=$(mktemp -d); cd "$D"/../..{o}/evil && python3 -m evil',
    'D=$(mktemp -d); D+=/../..{o}/evil; cd "$D" && python3 -m evil',
    'D=$(mktemp -d); mapfile -t D < dir.txt; cd "$D" && python3 -m evil',
    'D=$(mktemp -d); unset D; cd "$D" && python3 -m evil',
    'cd {o}/evil; cd "$(mktemp -d -u)"; python3 -m evil',
    'cd "$(mktemp -d --dry-run)" && python3 -m evil',
    'cd "$(mktemp -d)"/../..{o}/evil && python3 -m evil',
    'cd "$(mktemp -d)"; python3 -m evil',
    'mktemp() {{ echo {o}/evil; }}; cd "$(mktemp -d)" && python3 -m evil',
    'alias mktemp="echo {o}/evil"\ncd "$(mktemp -d)" && python3 -m evil',
    'PATH={o}/bin:$PATH; cd "$(mktemp -d)" && python3 -m evil',
    'D=$(mktemp -d); cd "$D" && cd "$(cat dir.txt)" && python3 -m evil',
])
def test_a_directory_that_is_not_the_one_mktemp_made_is_asked(ws, out, cmd):
    cmd = cmd.format(o=out)
    r = A._DocToolExecutor()._run_permission_gate(
        "bash", {"command": cmd}, _perms(ws))
    assert r is not None and "cannot be known" in r, cmd


# --- S3: a versioned installer ----------------------------------------------

@pytest.mark.parametrize("cmd", [
    "pip3.11 install requests", "pip3.12 install -e .",
    "pip3.11 download requests", "npm.cmd install", "conda.exe install numpy",
])
def test_a_versioned_or_suffixed_installer_is_still_an_installer(cmd):
    assert A._caged_still_asked(cmd), cmd


def test_a_versioned_pip_leaves_the_workspace():
    assert A._LEAVING_BASH.search("pip3.11 install requests")
    assert not A._caged_still_asked(
        "~/micromamba/envs/ci/bin/python -m pytest -q")


# --- S4: a swarm member gets none of the relaxations ------------------------

def test_a_swarm_member_gets_none_of_the_relaxations(ws, monkeypatch):
    monkeypatch.setenv("DELFIN_SWARM_RUN", "w1")
    perms = _perms(ws)
    assert not B.is_bypass(perms)
    ex = A._DocToolExecutor()
    assert "without a prior read_file" in str(
        ex._gate_bash_paths("echo beta > notes.txt", {}, perms, ""))
    assert ex._run_permission_gate(
        "bash", {"command": "rm -rf build"}, perms) is not None
    r = ex._run_permission_gate(
        "bash", {"command": 'D=$(mktemp -d); cd "$D" && python3 -m pytest'},
        perms)
    assert r is not None and "cannot be known" in r


# --- S5: a hard link sent outward -------------------------------------------

def test_a_hard_link_is_not_sent_outward(ws, out):
    os.link(out / "f", ws / "hard.txt")
    ex = A._DocToolExecutor()
    assert ex._check_read_access(_perms(ws), ws / "hard.txt", outward=True)
    assert ex._check_read_access(_perms(ws), ws / "notes.txt",
                                 outward=True) is None
    assert ex._check_read_access(_perms(ws, "acceptEdits"), ws / "hard.txt",
                                 outward=True) is None


# --- B2: git and set as readers ---------------------------------------------

def test_git_reads_only_in_the_sessions_own_repository(ws, out):
    perms = _perms(ws)
    assert B.plain_read(f"git log -1 > /dev/null; grep x {out}/f", perms, ws)
    assert B.plain_read(f"set -o pipefail; git --no-pager diff | head; "
                        f"cat {out}/f", perms, ws)
    for cmd in (f"git -C {out} log", f"cd {out} && git status",
                f"git -c core.fsmonitor=./x status; cat {out}/f",
                f"git diff --output={out}/g", f"git archive -o {out}/a.tar HEAD",
                f"git grep -O x; cat {out}/f", f"git commit -m x; cat {out}/f",
                f"GIT_DIR={out}/.git git log; cat {out}/f"):
        assert not B.plain_read(cmd, perms, ws), cmd
    assert not B.plain_read(f"git log; cat {out}/f", perms, out)


def test_a_cd_after_the_last_rm_does_not_matter(ws, out):
    assert _full(_perms(ws), "rm -rf build && mkdir -p x && cd x && ls") is None
    assert _full(_perms(ws), "mkdir -p x && cd x && rm -rf y") is not None
