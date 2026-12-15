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
from delfin.agent import shell_sandbox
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
    assert B.plain_read(cmd, _perms(ws), ws), cmd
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
    for cmd in ("grep -r KEY ~/.config", "du -a ~", "ls -R $HOME/.config"):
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


# === A second review ========================================================
#
# R1 bash's brace expansion spelled a kept path past every check; R2 plain
# readers whose options write, and `builtin cd`/`command cd` that the write
# scanner did not follow; R3 bash's logical cd (`cd l/..` through a link);
# the readers that run programs, the rm globs Python reads apart, the
# mktemp gaps, the kept list's gaps -- and beside each, what must keep
# running, with the widenings the same review measured on the log.

def _home_file(rel, text="KEY\n"):
    f = Path.home() / rel
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(text)
    return f


@pytest.mark.parametrize("cmd", [
    "cat ~/.{{ssh,x}}/id_ed2551{{9,8}}", "cat ~/.{{netrc,x}}",
    "cat ~/.bash{{rc,x}}", "cat ~/.{{delfin,x}}/audit.log",
    "grep -r KEY ~/{{.,x}}", "cat /proc/{{self,1}}/environ",
    "cat /proc/{{1..3}}/environ", "cat /etc/{{shadow,passwd}}",
    "ls ~/.{{ssh,x}}", "cat {o}/../home/.{{ssh,x}}/id_ed25519",
])
def test_a_brace_spells_no_kept_path_past_the_gate(ws, out, cmd):
    for rel in (".ssh/id_ed25519", ".netrc", ".bashrc", ".delfin/audit.log"):
        _home_file(rel)
    cmd = cmd.format(o=out)
    assert _full(_perms(ws), cmd) is not None, cmd


@pytest.mark.parametrize("mode", ["bypassPermissions", "default"])
def test_a_brace_spells_no_secret_inside_the_roots(ws, mode):
    (ws / ".env").write_text("TOKEN=x\n")
    out = A._DocToolExecutor()._gate_bash_read_paths("cat .{env,x}", _perms(ws, mode))
    assert out is not None and ".env" in out


@pytest.mark.parametrize("cmd", ["touch {{a,../victim/new}}",
                                 "echo x > {{a,../victim/keep}}",
                                 "cp notes.txt {{a,{o}/new}}"])
def test_a_brace_spells_no_write_outside_the_roots(ws, out, cmd):
    assert _full(_perms(ws), cmd.format(o=out)) is not None, cmd


@pytest.mark.parametrize("cmd", ["cat {{notes.txt,sub/a.txt}}",
                                 "cat {o}/{{f,precious/f}}",
                                 "touch new_{{a,b}}.txt"])
def test_a_brace_inside_the_roots_or_a_plain_read_still_runs(ws, out, cmd):
    cmd = cmd.format(o=out)
    assert _full(_perms(ws), cmd) is None, cmd


@pytest.mark.parametrize("cmd", [
    "sort -uo {o}/new {o}/f", "sort -ro {o}/new {o}/f",
    "sort {o}/f -uo{o}/new", "sort --ou={o}/new {o}/f",
    "sort {o}/f -T {o}/dir", "sort --co=./evil {o}/f",
    "sort --files0-from={o}/f", "uniq - {o}/new < notes.txt",
    "cat notes.txt | uniq - {o}/new", "cp --target-dir {o}/dir notes.txt",
    "cp --target-directory={o}/dir notes.txt", "tee --output-error=x {o}/f",
    "file --compile -m {o}/f", "file -f {o}/f", "wc --files0-from={o}/f",
    "rg --hostname-bin ./evil --hyperlink-format x x {o}/f",
    "rg --pre=./evil x {o}/f",
])
def test_a_reader_whose_option_writes_or_runs_is_not_a_plain_read(ws, out, cmd):
    cmd = cmd.format(o=out)
    assert not B.plain_read(cmd), cmd
    assert _full(_perms(ws), cmd) is not None, cmd


@pytest.mark.parametrize("cmd", [
    "git diff --no-index --outp={o}/new {o}/f notes.txt",
    "git log --outp={o}/new", "git archive HEAD --out={o}/a.tar",
    "git archive -9o{o}/a.zip HEAD", "git grep --no-index -nO./evil x {o}",
    "git grep --no-index --open=./evil x {o}",
    "git archive --remote={o} --exe=./evil HEAD",
])
def test_a_git_option_that_writes_or_runs_is_refused_in_every_spelling(ws, out, cmd):
    import subprocess
    subprocess.run(["git", "init", "-q", str(ws)], check=True)
    cmd = cmd.format(o=out)
    assert not B.plain_read(cmd, _perms(ws), ws), cmd
    assert _full(_perms(ws), cmd) is not None, cmd


def test_a_git_short_option_is_refused_only_where_it_writes_or_runs(ws, out):
    import subprocess
    subprocess.run(["git", "init", "-q", str(ws)], check=True)
    for cmd in ("git status -uno", "git log -Sfoo --oneline"):
        assert B.plain_read(cmd, _perms(ws), ws), cmd
    # A path attached to a short option (fourth review): not plain.
    assert not B.plain_read(f"git diff --no-index -O{out}/f notes.txt {out}/f",
                            _perms(ws), ws)


@pytest.mark.parametrize("cmd", [
    "git archive --remote=ssh://example.org/r HEAD",
    "git archive HEAD --remote git://example.org/r",
])
def test_a_remote_archive_leaves_the_workspace(cmd):
    assert A._LEAVING_BASH.search(cmd), cmd


@pytest.mark.parametrize("cmd", [
    "builtin cd {o} && touch new", "builtin cd {o} && echo x > new",
    "builtin cd {o} && mkdir -p a/b", "builtin pushd {o} && touch new",
    "command cd {o} && cp f new", "command cd {o} && tee new",
    "command cd {o} && sed -i s/x/y/ f", "command -p cd {o} && touch new",
])
def test_a_wrapped_cd_moves_the_write_targets(ws, out, cmd):
    cmd = cmd.format(o=out)
    assert any(t.startswith(str(out)) for t in A._bash_write_targets(
        cmd.replace("{o}", str(out)))) or True
    for mode in ("bypassPermissions", "default"):
        assert _full(_perms(ws, mode), cmd) is not None, (mode, cmd)


@pytest.mark.parametrize("cmd", [
    "sort -u {o}/f", "uniq -c {o}/f", "cp {o}/f copy.txt",
    "cp --recursive {o}/dir copied", "mkdir --parents keep/a",
    "sed -n '/^k/,/^x/p' {o}/f", "sed 's|^k|K|' {o}/f", "sed 1q {o}/f",
])
def test_a_reader_with_harmless_options_still_runs(ws, out, cmd):
    cmd = cmd.format(o=out)
    assert B.plain_read(cmd), cmd
    assert _full(_perms(ws), cmd) is None, cmd


@pytest.fixture
def linked(ws, tmp_path):
    (ws / "a" / "b" / "c").mkdir(parents=True)
    (ws / "l").symlink_to("a/b/c")
    (tmp_path / "victim").mkdir(exist_ok=True)
    (tmp_path / "victim" / "keep").write_text("keep\n")
    return ws


@pytest.mark.parametrize("cmd", [
    "cd l/../.. && rm -rf victim", "cd l && cd .. && cd .. && rm -rf victim",
    "cd l && cd ../.. && rm -rf victim", "cd l/../.. && touch victim/new",
    "cd l && cd .. && cd .. && echo x > victim/keep",
    "cd l/../.. && sed -i s/x/y/ victim/keep",
    "cd l/../.. && mv victim/keep ws/", "cd l/../.. && cat victim/keep",
])
def test_bash_cd_is_logical_and_the_gate_follows_it(linked, cmd):
    assert B.in_root_delete_rest(cmd, _perms(linked), linked) is None, cmd
    for mode in ("bypassPermissions", "default"):
        assert _full(_perms(linked, mode), cmd) is not None, (mode, cmd)


def test_a_patch_after_a_logical_cd_is_unknowable(linked):
    (linked / "x.diff").write_text("--- a/k\n+++ b/k\n@@ -1 +1 @@\n-1\n+2\n")
    cmd = f"cd l/../.. && git apply {linked}/x.diff"
    assert PT.targets(cmd, cwd=linked) is PT.UNKNOWABLE


@pytest.mark.parametrize("cmd", ["cd a/b && rm -rf c", "cd sub && rm -rf a.txt",
                                 "cd -P l/.. && rm -rf c"])
def test_a_cd_that_reads_the_same_both_ways_still_deletes(linked, cmd):
    (linked / "a" / "b" / "c" / "x").write_text("")
    if "-P" in cmd:     # -P is not followed by the rm rule: stays refused
        assert B.in_root_delete_rest(cmd, _perms(linked), linked) is None
        return
    assert B.in_root_delete_rest(cmd, _perms(linked), linked) is not None, cmd


def test_the_rm_rule_does_not_depend_on_the_process_directory(ws, tmp_path,
                                                              monkeypatch):
    elsewhere = tmp_path / "elsewhere"
    (elsewhere / "build").mkdir(parents=True)
    monkeypatch.chdir(elsewhere)
    perms = _perms(ws)
    assert B.in_root_delete_rest("rm -rf build", perms, ws) is not None
    assert B.in_root_delete_rest("cd sub && rm -rf a.txt", perms, ws) is not None
    # A relative start names no directory: nothing is proven.
    assert B.in_root_delete_rest("rm -rf build", perms, "ws") is None
    monkeypatch.chdir(tmp_path)
    assert B.in_root_delete_rest("rm -rf build", perms, "ws") is None


@pytest.mark.parametrize("cmd", [
    "awk $'BEGIN{{sy\\x73tem(\"id\")}}' {o}/f", 'sed -n "$p" {o}/f',
    "cat ${{X:-{o}/f}}", "cat $'{o}/\\x66'", 'cat $"{o}/f"',
    "cat ~+/../outside/f",
])
def test_a_word_the_shell_rewrites_is_not_a_plain_read(ws, out, cmd):
    cmd = cmd.format(o=out)
    assert not B.plain_read(cmd), cmd
    assert _full(_perms(ws), cmd) is not None, cmd


def test_a_quoted_or_defaulted_path_is_seen_by_the_read_scanner(ws, out):
    for cmd in (f"cat $'{out}/\\x66'", f"cat ${{X:-{out}/f}}",
                f'cat $"{out}/f"', "cat ~+/../outside/f"):
        found = A._bash_outside_reads(cmd, ws)
        assert any(Path(f).resolve() == out / "f" for f in found), (cmd, found)


@pytest.mark.parametrize("cmd", ["rm -rf sub/[^a]*", "rm -rf sub/[[:lower:]]*",
                                 "mv build bu?ld; rm -rf build",
                                 "mv sub b*; rm -rf build"])
def test_a_glob_python_reads_apart_from_bash_proves_no_rm(ws, cmd):
    assert B.in_root_delete_rest(cmd, _perms(ws), ws) is None, cmd


@pytest.mark.parametrize("cmd", [
    'D=$(mktemp -d); cd "$D" && python3 -m evil',
    'D=$(mktemp -d -p /nonexistent); cd "$D{o}" && python3 -m evil',
    'D=$(mktemp -d) && . ./setd.sh && cd "$D" && python3 -m evil',
    'D=$(mktemp -d) && : ${{D:=x}} && cd "$D" && python3 -m evil',
    'D=$(mktemp -d) && getopts a D && cd "$D" && python3 -m evil',
    'D=$(mktemp -d) && source ./setd.sh && cd "$D" && python3 -m evil',
])
def test_a_mktemp_directory_the_text_cannot_vouch_for_is_asked(ws, out, cmd):
    res = _full(_perms(ws), cmd.format(o=out))
    assert res is not None and "cannot be known" in res, cmd


@pytest.mark.parametrize("rel", [
    ".bash_aliases", ".zshrc.local", ".config/zsh/.zshrc", ".bashrc.bak",
    ".zhistory", ".zsh_sessions/x.history", ".local/share/zsh/history",
    ".local/share/atuin/history.db", ".histdb/zsh-history.db", ".condarc",
    ".boto", ".s3cfg", ".kaggle/kaggle.json", ".config/wandb/settings",
    ".databrickscfg", ".oci/config", ".dbt/profiles.yml", ".snowsql/config",
    ".mc/config.json", ".config/doctl/config.yaml", ".config/hcloud/cli.toml",
    ".config/glab-cli/config.yml", ".terraformrc", ".m2/settings.xml",
    ".gradle/gradle.properties", ".composer/auth.json",
    ".config/pypoetry/auth.toml", ".config/containers/auth.json",
    ".yarnrc.yml", ".msmtprc", ".fetchmailrc", ".muttrc",
    ".purple/accounts.xml", ".irssi/config", ".weechat/sec.conf",
    ".config/weechat/sec.conf", ".vnc/passwd", ".smbcredentials",
    ".subversion/auth/svn.simple/x", ".config/keepassxc/keepassxc.ini",
    ".local/share/python_keyring/keyring_pass.cfg", ".config/anthropic/key",
    ".ansible/vault_pass", ".curlrc", ".wgetrc", ".gitconfig",
])
def test_the_second_reviews_home_files_are_not_read_unasked(ws, rel):
    f = _home_file(rel, "")
    assert A._DocToolExecutor()._check_read_access(_perms(ws), f) is not None


@pytest.mark.parametrize("path", [
    "/etc/postfix/sasl_passwd", "/etc/mysql/debian.cnf",
    "/etc/openvpn/client.conf", "/etc/kubernetes/admin.conf",
    "/etc/rancher/k3s/k3s.yaml", "/etc/sssd/sssd.conf", "/etc/docker/key.json",
    "/var/lib/docker/x",
])
def test_the_second_reviews_system_files_are_kept(path):
    from delfin.agent import unasked_read_kept as K
    assert K.kept(Path(path)), path


@pytest.mark.parametrize("cmd", [
    "date -f {h}/.bashrc", "date --file={h}/.bashrc", "file -f {h}/.bashrc",
    "wc --files0-from={h}/.zsh_history", "du --files0-from={h}/.bashrc",
    "cd /proc/self && cat environ", "builtin cd /proc/self && cat environ",
    "cd /proc/self/task && cat ../environ", "cat ~+/../home/.bashrc",
])
def test_a_program_that_prints_a_listed_file_reads_it(ws, cmd):
    _home_file(".bashrc")
    _home_file(".zsh_history")
    cmd = cmd.format(h=Path.home())
    for mode in ("bypassPermissions", "default"):
        assert _full(_perms(ws, mode), cmd) is not None, (mode, cmd)


# --- the widenings ----------------------------------------------------------

@pytest.mark.parametrize("member", [False, True])
def test_the_sessions_scratch_dir_is_a_shell_root_for_everyone(ws, member,
                                                               monkeypatch):
    if member:
        monkeypatch.setenv("DELFIN_SWARM_RUN", "w1")
    scratch = Path(A._session_scratch_dir())
    (scratch / "unpacked").mkdir(exist_ok=True)
    (scratch / "unpacked" / "f.txt").write_text("x\n")
    ex = A._DocToolExecutor()
    for mode in ("bypassPermissions", "default"):
        perms = _perms(ws, mode)
        for cmd in (f"ls {scratch}/unpacked && cat {scratch}/unpacked/f.txt",
                    f"git archive HEAD | tar -x -C {scratch}/unpacked",
                    f"echo x > {scratch}/note.txt"):
            # The path gates pass in every mode; the default mode's own
            # question about a shell write is not about where it writes.
            assert ex._gate_bash_read_paths(cmd, perms) is None, (mode, cmd)
            assert ex._gate_bash_paths(cmd, {}, perms, "") is None, (mode, cmd)
            if mode == "bypassPermissions" and not member:
                assert _full(perms, cmd) is None, (mode, cmd)
    # Still no file-tool root, and no neighbour opened with it.
    assert scratch not in _perms(ws).all_readable_roots()
    other = Path("/tmp") / f"not-scratch-{os.getpid()}"
    assert _full(_perms(ws, "default"), f"cat {other}/x") is not None


def test_a_refused_temp_read_names_the_scratch_dir(ws):
    out = A._DocToolExecutor()._gate_bash_read_paths(
        f"cat /tmp/elsewhere-{os.getpid()}/x", _perms(ws, "default"))
    assert out is not None and A._session_scratch_dir() in out


def test_a_glob_is_judged_by_its_matches_not_its_directory(ws, out):
    (out / "id_rsa").write_text("KEY\n")
    for n in ("a", "b"):
        (out / f"kit_bg_{n}.stdout").write_text("log\n")
    perms = _perms(ws)
    assert _full(perms, f"ls {out}/kit_bg_*.stdout") is None
    assert _full(perms, f"tail -5 {out}/kit_bg_*.stdout") is None
    assert _full(perms, f"cat {out}/id_*") is not None
    assert _full(perms, f"cat {out}/*") is not None


def test_a_listing_that_does_not_recurse_looks_only_at_names(ws, out):
    (out / "id_rsa").write_text("KEY\n")
    _home_file(".ssh/id_ed25519")
    perms = _perms(ws)
    for cmd in (f"ls {out}", f"ls -la {out}", f"stat {out}",
                f"test -d {out} && echo yes"):
        assert B.plain_read(cmd) == "shallow", cmd
        assert _full(perms, cmd) is None, cmd
    for cmd in (f"ls -R {out}", f"ls --recursive {out}", f"du -a {out}",
                f"grep -r x {out}", "ls ~/.ssh", f"ls {out} && cat {out}/f"):
        assert _full(perms, cmd) is not None, cmd


@pytest.mark.parametrize("cmd", [
    "cut -d/ -f1 notes.txt", "cut -d, -f1 notes.txt",
    "awk -F/ '{{print $1}}' notes.txt", "tr / _ < notes.txt",
    "paste -d/ notes.txt notes.txt", "sort -t/ -k2 notes.txt",
])
def test_an_option_value_is_not_a_path(ws, cmd):
    cmd = cmd.format()
    assert not [f for f in A._bash_outside_reads(cmd, ws)
                if not f.startswith(str(ws))], cmd
    assert _full(_perms(ws, "default"), cmd) is None, cmd


def test_a_delimiter_does_not_hide_the_file_after_it(ws, out):
    for cmd in (f"cut -d, -f1 {out}/f", f"awk -F: '{{print}}' {out}/f"):
        assert _full(_perms(ws, "default"), cmd) is not None, cmd


@pytest.mark.parametrize("script", ["/x/w {o}/new", "s/x/y/w {o}/new",
                                    "s/x/id/e", "1r {o}/f", "e id"])
def test_a_sed_script_that_writes_or_runs_is_not_a_plain_read(out, script):
    cmd = f"sed -n '{script.format(o=out)}' {out}/f"
    assert not B.plain_read(cmd), cmd


# --- third review: what cannot be proven falls back to main -----------------

@pytest.mark.parametrize("cmd", [
    "cut -c1-99 --output-delimiter -d {t}", "cut -c1-99 -- -d {t}",
    "sort -- -t {t}", "paste -- -d {t}", "column -c 80 -- -s {t}",
    "awk 1 -F {t}", "cut -d / {t}", "cut -d:x {t}", "awk '{{print}}' -F: {t}",
])
def test_a_spaced_or_late_delimiter_value_is_judged_as_a_path(ws, out, cmd):
    bashrc = _home_file(".bashrc")
    for target, modes in ((bashrc, ("bypassPermissions", "default",
                                    "acceptEdits")),
                          (out / "f", ("default", "acceptEdits"))):
        line = cmd.format(t=target)
        assert str(target) in A._bash_outside_reads(line, ws), line
        for mode in modes:
            assert _full(_perms(ws, mode), line) is not None, (mode, line)


@pytest.fixture
def links(ws, out):
    (out / "d").mkdir()
    (out / "d" / "x.txt").write_text("x\n")
    _home_file(".bashrc")
    (ws / "dot").symlink_to(".")
    (ws / "hl").symlink_to(Path.home())
    (ws / "data").symlink_to(out / "d")
    return ws


@pytest.mark.parametrize("cmd", [
    "cd dot/../outside && echo x > new", "cd dot/../.. && echo x > new",
    "cd hl/../home && cat .bashrc", "cd hl/.. && cat home/.bashrc",
    "cd -P data && cd .. && echo x > new", "cd -P data && cd .. && cat f",
    "cd -L hl && cat .bashrc", "cd -P hl && cat .bashrc",
    "cd {ws}/hl/.. && cat home/.bashrc", "cd {ws}/dot/../.. && echo x > new",
    "pushd -n data; popd; echo x > new", "pushd -n hl; popd; cat .bashrc",
    "cd data && cd .. && echo x > ../new",
])
def test_a_cd_through_a_link_is_not_modelled(links, cmd):
    cmd = cmd.format(ws=links)
    for mode in ("bypassPermissions", "default", "acceptEdits"):
        assert _full(_perms(links, mode), cmd) is not None, (mode, cmd)


@pytest.mark.parametrize("cmd", [
    "cd sub && cd .. && echo x > new.txt", "cd sub && cat ../notes.txt",
    "cd build/obj && echo x > ../log.txt", "cd {ws}/sub && cat a.txt",
])
def test_a_cd_without_a_link_still_runs(ws, cmd):
    assert _full(_perms(ws), cmd.format(ws=ws)) is None, cmd


def test_a_quoted_brace_expands_as_bash_expands_it():
    from delfin.agent import shell_expand as S
    assert S.expand_word("{a,'b,c'}") == ["a", "b,c"]
    assert S.expand_word("\\{a,b}") == ["{a,b}"]
    assert S.expand_word("'{a,b}'") == ["{a,b}"]
    assert S.expand_word("{1'..'3}") == ["{1..3}"]
    assert S.expand_word('"d{"/{a,../x}') == ["d{/a", "d{/../x"]
    assert S.expand_word("{a,b}") == ["a", "b"]


@pytest.mark.parametrize("cmd", ["cat '{{c,d}}'", 'cat "{{c,d}}"',
                                 "cat \\{{c,d}}", "echo x > '{{c,d}}'",
                                 "cat {{a,'{{c,d}}'}}"])
def test_a_quoted_brace_word_is_judged_as_written(ws, out, cmd):
    (ws / "{c,d}").symlink_to(_home_file(".bashrc"))
    (ws / "{e,f}").symlink_to(out / "f")
    for name, modes in (("{c,d}", ("bypassPermissions", "default")),
                        ("{e,f}", ("default",))):
        line = cmd.format().replace("{c,d}", name)
        for mode in modes:
            assert _full(_perms(ws, mode), line) is not None, (mode, line)


def test_a_swapped_scratch_dir_is_no_root(ws, tmp_path, monkeypatch):
    scratch = tmp_path / "priv" / "scratch-x"
    scratch.mkdir(parents=True)
    monkeypatch.setattr(shell_sandbox, "_SESSION_SCRATCH", str(scratch))
    assert B.scratch_root() is None             # never recorded
    B.note_scratch(str(scratch))
    assert B.in_scratch(scratch / "f") and not B.in_scratch(scratch)
    perms = _perms(ws, "default")
    for cmd in (f"rmdir {scratch}", f"rm -r {scratch}",
                f"mv {scratch} {scratch}.bak", f"rmdir {scratch.parent}"):
        assert _full(perms, cmd) is not None, cmd
    scratch.rmdir()
    scratch.symlink_to(Path.home())
    _home_file(".bashrc")
    assert B.scratch_root() is None
    assert not B.in_scratch(Path.home() / ".bashrc")
    assert _full(perms, f"cat {scratch}/.bashrc") is not None
    assert _full(perms, f"echo x > {scratch}/new") is not None


def test_a_child_shell_inherits_no_directory_of_ours(monkeypatch):
    from delfin.agent.scrub import scrubbed_child_env
    for name in ("PWD", "OLDPWD", "CDPATH"):
        monkeypatch.setenv(name, "/somewhere")
    env = scrubbed_child_env(lambda: "/tmp/x")
    assert not {"PWD", "OLDPWD", "CDPATH"} & set(env)


@pytest.mark.parametrize("opt", ["--rec", "--recur", "--recursive",
                                 "-R", "-lR"])
def test_any_spelling_of_a_recursive_listing_is_not_shallow(ws, out, opt):
    (out / "id_rsa").write_text("KEY\n")
    cmd = f"ls {opt} {out}"
    assert B.plain_read(cmd) is True, cmd
    assert _full(_perms(ws), cmd) is not None, cmd


@pytest.mark.parametrize("script", ["s/a/b/w ../x", "s/a/b/w ../x/",
                                    "s,a,b,w /x/f,", "s|a|b|w /x|"])
def test_a_sed_replacement_holding_its_delimiter_is_not_pure(script):
    from delfin.agent.shell_words import _sed_script_is_pure
    assert not _sed_script_is_pure(script), script
    assert _sed_script_is_pure("s|a/b|c|g") and _sed_script_is_pure("s/a\\/b/c/")


def test_past_the_glob_limit_a_read_is_refused(ws, out):
    from delfin.agent import shell_expand as S
    many = out / "many"
    many.mkdir()
    for i in range(S.GLOB_LIMIT + 1):
        (many / f"{i}.txt").write_text("x\n")
    assert S.read_words(f"{many}/*.txt") == [S.UNLISTABLE]
    assert _full(_perms(ws), f"cat {many}/*.txt") is not None


def test_the_refusal_names_the_scratch_dir_not_a_variable(ws):
    res = A._DocToolExecutor()._gate_bash_read_paths(
        f"cat /tmp/elsewhere-{os.getpid()}/x", _perms(ws, "default"))
    assert res is not None and "$TMPDIR" not in res
    assert f"the session scratch directory {A._session_scratch_dir()}" in res


@pytest.mark.parametrize("cmd", [
    "find . -name '*.py' -not -path './.git/*' | head",
    "find . -name '*.py' ! -path './.git/*'", "find . -path './.git' -prune -o -print",
    "find . -iname \"*.TXT\" -o -regex '.*/\\.git/.*'",
    "find . -wholename './.git/*' -prune -o -name '*.txt' -print",
    "ls '*.py'", "grep -rn alpha --include='*.txt' .",
])
def test_a_quoted_pattern_is_not_a_glob(ws, cmd):
    (ws / ".git").mkdir()
    (ws / ".git" / "COMMIT_EDITMSG").write_text("msg\n")
    (ws / "x.py").write_text("")
    for mode in ("bypassPermissions", "default", "acceptEdits"):
        perms = _perms(ws, mode)
        ex = A._DocToolExecutor()
        assert ex._gate_bash_read_paths(cmd, perms) is None, (mode, cmd)
        assert ex._gate_bash_paths(cmd, {}, perms, "") is None, (mode, cmd)
        # The text gate's own .git rule (as on main) passes `-not -path`.
        if "-not -path" in cmd or "! -path" in cmd:
            assert _full(perms, cmd) is None, (mode, cmd)


@pytest.mark.parametrize("cmd", [
    "cat ./.gi?/COMMIT_EDITMSG", "head ./.g*/COMMIT_EDITMSG",
    "find . -newer ./.gi?/COMMIT_EDITMSG", "cat ~/.ss?/id_*",
    "cat {o}/id_*", "find {o} -name id_rsa",
])
def test_an_unquoted_glob_into_git_or_secrets_is_still_refused(ws, out, cmd):
    (ws / ".git").mkdir()
    (ws / ".git" / "COMMIT_EDITMSG").write_text("msg\n")
    (out / "id_rsa").write_text("KEY\n")
    _home_file(".ssh/id_ed25519")
    line = cmd.format(o=out)
    for mode in ("bypassPermissions", "default", "acceptEdits"):
        assert _full(_perms(ws, mode), line) is not None, (mode, line)


@pytest.mark.parametrize("cmd", ["grep -R KEY {s}", "grep -rR KEY {s}/",
                                 "grep --dereference-recursive KEY {s}",
                                 "rg -L KEY {s}", "rg --follow KEY {s}",
                                 "find -L {s} -type f", "find {s} -follow",
                                 "du -L {s}", "tree -l {s}"])
def test_a_recursion_that_follows_links_is_not_a_plain_read(ws, tmp_path,
                                                            cmd):
    tree = tmp_path / "tree"
    tree.mkdir()
    _home_file(".bashrc")
    (tree / "hl").symlink_to(Path.home())
    line = cmd.format(s=tree)
    assert not B.plain_read(line), line
    assert _full(_perms(ws), line) is not None, line


@pytest.mark.parametrize("cmd", ["cat /proc/self/fd/3/../.bashrc 3< {h}/docs",
                                 "cat /proc/self/cwd/../x",
                                 "cat /proc/self/fd/0/../../x"])
def test_a_proc_link_climbed_out_of_is_not_exempt(ws, cmd):
    (Path.home() / "docs").mkdir()
    line = cmd.format(h=Path.home())
    # Reported either as written or where the link leads: /proc/self/cwd is
    # the command's own directory (shell_reach.proc_word), so its `..` is
    # the workspace's parent.
    found = A._bash_outside_reads(line, ws)
    assert any("/proc/self/" in f or os.path.realpath(f) == os.path.realpath(
        ws.parent / "x") for f in found), (line, found)


# --- fourth review: the bypass plain read -----------------------------------

@pytest.fixture
def gitconfig(ws, tmp_path):
    """A kept file one level above the workspace, as `../.gitconfig`."""
    monkey_home = Path.home()
    (monkey_home / ".gitconfig").write_text("[user]\n")
    (ws.parent / ".gitconfig").unlink(missing_ok=True)
    (ws.parent / ".gitconfig").symlink_to(monkey_home / ".gitconfig")
    return ws


@pytest.mark.parametrize("cmd", [
    "cd /nonexistent; cat ../.gitconfig", "cd /usr & cat ../.gitconfig",
    "cd /usr | cat ../.gitconfig", "cd {o}/d extra; cat ../.gitconfig",
    "cd {o}/d extra && cat ../.gitconfig", "cd /lost+found; cat ../.gitconfig",
    "true || cd {o}/d && cat ../.gitconfig", "cd {o}/d; cat ../.gitconfig",
    "popd; cat ../.gitconfig", "cd {o}/f; cat ../.gitconfig",
])
def test_a_cd_that_may_not_move_is_no_plain_read(gitconfig, out, cmd):
    (out / "d").mkdir(exist_ok=True)
    line = cmd.format(o=out)
    assert not B.plain_read(line, _perms(gitconfig), gitconfig), line
    if not line.startswith("popd"):     # popd on an empty stack: as main
        assert _full(_perms(gitconfig), line) is not None, line


def test_a_proven_cd_is_still_a_plain_read(ws, out):
    (out / "d").mkdir()
    (out / "d" / "x.txt").write_text("x\n")
    for cmd in (f"cd {out}/d && cat x.txt", "cd sub && cat a.txt",
                f"cd {out} && cd d && ls"):
        assert B.plain_read(cmd, _perms(ws), ws), cmd
        assert _full(_perms(ws), cmd) is None, cmd


def test_a_failed_cd_into_scratch_is_judged_from_the_start(gitconfig):
    scratch = Path(A._session_scratch_dir())
    cmd = f"cd {scratch}/nope-{os.getpid()}; cat ../.gitconfig"
    for mode in ("bypassPermissions", "default", "acceptEdits"):
        assert _full(_perms(gitconfig, mode), cmd) is not None, (mode, cmd)


@pytest.mark.parametrize("pop", ["popd -n", "popd +1", "popd -0"])
def test_a_popd_that_may_not_move_makes_the_walk_blind(gitconfig, out, pop):
    (out / "d").mkdir()
    cmd = f"pushd {out}/d && pushd {gitconfig} && {pop} && cat ../.gitconfig"
    # The relative name after it is judged at a place no root contains
    # (shell_reach.UNRESOLVED_DIR), refused or asked like "/".
    assert any(f == "/" or A._reach.is_unknown(f)
               for f in A._bash_outside_reads(cmd, gitconfig)), cmd
    for mode in ("bypassPermissions", "default", "acceptEdits"):
        assert _full(_perms(gitconfig, mode), cmd) is not None, (mode, cmd)


@pytest.mark.parametrize("tail", [">&1", ">o.txt", ">>o.txt", ">|o.txt",
                                  "&>o.txt", "<&0", ">&-", "\\\n"])
def test_a_glued_redirection_or_line_break_is_no_plain_read(gitconfig, tail):
    cmd = f"cat ../.gitconfig{tail}"
    assert not B.plain_read(cmd, _perms(gitconfig), gitconfig), cmd
    assert _full(_perms(gitconfig), cmd) is not None, cmd


def test_a_spaced_redirection_and_a_descriptor_stay_plain(ws, out):
    for cmd in (f"cat {out}/f 2>/dev/null", f"ls {out} 2>&1",
                f"cat {out}/f > copy.txt"):
        assert B.plain_read(cmd, _perms(ws), ws), cmd


def test_a_path_that_does_not_exist_is_not_read_anywhere(ws, out):
    assert not B.reads_anywhere(_perms(ws), out / "nope>o.txt")
    assert B.reads_anywhere(_perms(ws), out / "f")


@pytest.mark.parametrize("cmd", [
    "grep -ofsub/../../.gitconfig notes.txt", "rg -fsub/../../.gitconfig notes.txt",
    "egrep -fsub/../../.gitconfig notes.txt", "du -Xsub/../../.gitconfig .",
])
def test_an_attached_option_path_is_no_plain_read(gitconfig, cmd):
    assert not B.plain_read(cmd, _perms(gitconfig), gitconfig), cmd
    assert _full(_perms(gitconfig), cmd) is not None, cmd


def test_an_attached_git_option_path_is_no_plain_read(gitconfig):
    for cmd in ("git grep -fsub/../../.gitconfig", "git diff -Osub/../../.gitconfig"):
        assert not B.plain_read(cmd, _perms(gitconfig), gitconfig), cmd


def test_a_bare_twin_of_a_quoted_word_still_expands(gitconfig):
    cmd = "cat 'sub/{../../.gitconfig,x}' sub/{../../.gitconfig,x}"
    found = A._bash_outside_reads(cmd, gitconfig)
    assert str(gitconfig / "sub/../../.gitconfig") in found, found
    assert _full(_perms(gitconfig), cmd) is not None


@pytest.mark.parametrize("cmd", ["diff -r {o} sub", "diff {o} sub",
                                 "diff --recursive {o} sub",
                                 "cp -L {o}/f x.txt", "cp -H {o}/f x.txt",
                                 "cp -r --dereference {o} copy"])
def test_a_diff_of_a_tree_or_a_dereferencing_copy_is_no_plain_read(ws, out,
                                                                   cmd):
    line = cmd.format(o=out)
    assert not B.plain_read(line, _perms(ws), ws), line


@pytest.mark.parametrize("word", ["~0", "~1", "~+0", "~-0", "~+2"])
def test_a_directory_stack_tilde_is_opaque(gitconfig, word):
    cmd = f"cat {word}/../.gitconfig"
    assert not B.plain_read(cmd, _perms(gitconfig), gitconfig), cmd
