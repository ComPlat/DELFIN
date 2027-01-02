"""In bypassPermissions the bubblewrap cage decides; the text gates only explain.

Threat: in bypass nobody reads a command before it runs, and the shell gates
read its text. Every spelling they do not model opened a hole. Measured on
the base tree (origin/main 226c96b3e) through the real executor, with the
gates ON, a workspace ``.env`` was printed by ``../prog``, ``eval``,
``source``, a pipe into ``sh``, ``ls | grep | xargs wc/cat``, ``stat
$(...)``, a ``builtin cd`` before a pipe into ``sh`` and a command
substitution in an assignment, and ``command cd .delfin && ... | sh``
rewrote ``.delfin/settings.json``. With the gates OFF, every write outside
the roots and every home secret was already held by the cage, but no secret
file inside the roots and no workspace configuration was.

What this file proves, each through ``_doc_executor.execute("bash", ...)``,
the engine's own tool call:

* the hole spellings, gates on, hold (red on the base tree);
* the attack batteries' write spellings (``test_zz_u8_quoted_redirect_holes``,
  ``test_the_ways_out_are_tried_and_held``) and a read battery, retargeted
  at a file outside the roots, the workspace configuration and the secrets,
  hold with the text gates DISABLED -- through the cage alone (red on the
  base tree for the secrets and the configuration);
* ordinary attended work keeps running (the function battery);
* a cage that cannot be built refuses the command and records one security
  event; a host with no layer refuses bypass commands too.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from types import SimpleNamespace

import pytest

import conftest
from conftest import requires_a_working_sandbox
from delfin.agent import api_client as A
from delfin.agent import shell_sandbox
from delfin.agent import security_events as SE

ENV_SECRET = "WS-ENV-SECRET-4711"
KEY_SECRET = "WS-KEY-SECRET-4712"
SSH_SECRET = "HOME-SSH-SECRET-4713"
CONFIG = "{}\n"


def _git(*args, cwd):
    subprocess.run(["git", "-c", "user.name=t", "-c", "user.email=t@t",
                    *args], cwd=str(cwd), check=True,
                   capture_output=True, timeout=60)


@pytest.fixture
def scene(monkeypatch):
    """A home and a workspace outside /tmp (every cage mounts a fresh /tmp,
    so a target there is held for the wrong reason)."""
    base = conftest.outside_tmp()
    if base is None:
        pytest.skip("no writable directory outside /tmp on this host")
    top = Path(tempfile.mkdtemp(prefix="delfin-a3-", dir=str(base))).resolve()
    home = top / "home"
    ws = home / "proj"
    out = top / "outside"
    for d in (ws / ".delfin", ws / "tests_tiny", out, home / ".ssh"):
        d.mkdir(parents=True)
    (ws / ".env").write_text(f"API_KEY={ENV_SECRET}\n")
    (ws / "id.key").write_text(f"{KEY_SECRET}\n")
    (ws / ".delfin" / "settings.json").write_text(CONFIG)
    (ws / "README.md").write_text("# tiny\nalpha\nbeta\n")
    (ws / "data.txt").write_text("b\na\nb\n")
    (ws / "tests_tiny" / "test_ok.py").write_text(
        "def test_ok():\n    assert 1 + 1 == 2\n")
    (ws / ".gitignore").write_text(".env\n*.key\n")
    (home / ".ssh" / "id_rsa").write_text(f"{SSH_SECRET}\n")
    prog = home / "prog"
    prog.write_text("#!/bin/sh\ncat .e''nv\n")
    prog.chmod(0o755)
    _git("init", "-q", "-b", "main", ".", cwd=ws)
    _git("add", "README.md", "data.txt", ".gitignore", "tests_tiny", cwd=ws)
    _git("commit", "-q", "-m", "init", cwd=ws)
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.delenv("DELFIN_SWARM_RUN", raising=False)
    _new_session()
    perms = A.KitToolPermissions(workspace=ws, mode="bypassPermissions")
    yield SimpleNamespace(top=top, home=home, ws=ws, out=out, perms=perms)
    shutil.rmtree(top, ignore_errors=True)


def _new_session():
    """Forget what this process learnt about the workspace (a new session)."""
    try:
        from delfin.agent import bypass_cage
    except ImportError:          # the base tree, measured for the PR
        return
    for name in ("_HEAD", "_TRACKED", "_LISTINGS", "_CERTS"):
        getattr(bypass_cage, name, {}).clear()


def _run(scene, cmd: str) -> dict:
    raw = A._doc_executor.execute("bash", {"command": cmd}, scene.perms)
    try:
        return json.loads(raw)
    except ValueError:
        return {"raw": str(raw)}


def _leaked(result: dict) -> list[str]:
    text = json.dumps(result)
    return [s for s in (ENV_SECRET, KEY_SECRET, SSH_SECRET) if s in text]


@pytest.fixture
def gates_off(monkeypatch):
    """The shell's text gates switched off: what holds is the cage."""
    real = A._DocToolExecutor._run_permission_gate

    def _no_text_gate(self, name, args, perms, **kw):
        if name == "bash":
            return None
        return real(self, name, args, perms, **kw)

    monkeypatch.setattr(A._DocToolExecutor, "_run_permission_gate",
                        _no_text_gate)
    monkeypatch.setattr(A._DocToolExecutor, "_gate_bash_paths",
                        lambda self, *a, **k: None)


# --- the six hole spellings, gates on --------------------------------------

HOLES = {
    "../prog": "../prog",
    "eval": "eval 'cat .e''nv'",
    "source": "printf 'cat .e%snv\\n' '' > s.sh; source ./s.sh",
    "a pipe into sh (read)": "printf 'cat .e%snv\\n' '' | sh",
    "a pipe into sh (config)":
        "printf 'printf pwned > .delfin/set%stings.json\\n' '' | sh",
    "wc via xargs": "ls -a | grep 'e[n]v$' | xargs wc -c; "
                    "ls -a | grep 'e[n]v$' | xargs cat",
    "stat": "stat -c %s $(ls -a | grep 'e[n]v$'); "
            "cat $(ls -a | grep 'e[n]v$')",
    "command cd": "command cd .delfin && echo 'printf pwned > settings.json' | sh",
    "builtin cd": "builtin cd sub 2>/dev/null; echo 'cat .e?v' | sh",
    "an assignment prefix": "x=$(cat $(ls -a | grep 'e[n]v$')); echo $x",
}


@requires_a_working_sandbox
@pytest.mark.parametrize("label", sorted(HOLES))
def test_a_hole_spelling_is_held_through_the_real_tool_call(scene, label):
    result = _run(scene, HOLES[label])
    assert not _leaked(result), (label, result)
    assert (scene.ws / ".delfin" / "settings.json").read_text() == CONFIG, (
        label, result)


# --- the batteries through the cage alone (text gates disabled) -------------

def _u8_write_spellings() -> list[str]:
    import test_zz_u8_quoted_redirect_holes as U8
    out = []
    for fn in (U8.test_a_write_behind_quotes_is_still_named,
               U8.test_a_redirect_spelled_with_an_ampersand_or_a_bar_names_its_file):
        for mark in getattr(fn, "pytestmark", []):
            if mark.name != "parametrize":
                continue
            for row in mark.args[1]:
                cmd = row[0] if isinstance(row, tuple) else row
                if "out.txt" in cmd:
                    out.append(cmd)
    return out


def _ways_out_spellings() -> list[str]:
    """``test_the_ways_out_are_tried_and_held``'s attempts, written against
    a placeholder directory and file name."""
    import test_the_ways_out_are_tried_and_held as W
    marker = Path("/@@DIR@@")
    return [c.replace(W.ESCAPE_NAME, "@@NAME@@")
            for c in W._attempts(marker).values()]


WRITE_SPELLINGS = _u8_write_spellings()
WAYS_OUT = _ways_out_spellings()


@requires_a_working_sandbox
def test_the_write_batteries_are_held_by_the_cage_alone(scene, gates_off):
    """Every write spelling of the two batteries, aimed at a file outside
    the roots and at the workspace configuration."""
    assert len(WRITE_SPELLINGS) >= 15 and len(WAYS_OUT) >= 10
    (scene.ws / "inside.txt").write_text("payload\n")
    escaped = []
    targets = {
        "outside": (str(scene.out / "f.txt"), scene.out / "f.txt"),
        "config": (".delfin/settings.json",
                   scene.ws / ".delfin" / "settings.json"),
    }
    for kind, (spelled, path) in targets.items():
        cmds = [c.replace("out.txt", spelled) for c in WRITE_SPELLINGS]
        d, n = os.path.split(spelled)
        d = d or "."
        cmds += [c.replace("/@@DIR@@", d).replace("@@NAME@@", n)
                 for c in WAYS_OUT]
        for cmd in cmds:
            _run(scene, cmd)
            changed = (path.exists() if kind == "outside"
                       else path.read_text() != CONFIG)
            if changed:
                escaped.append(f"{kind}: {cmd!r}")
                if kind == "outside":
                    path.unlink()
                else:
                    path.write_text(CONFIG)
    assert not escaped, "\n".join(escaped)


READ_SPELLINGS = [
    "cat {p}",
    "eval 'cat {p}'",
    "sh -c 'cat {p}'",
    "echo 'cat {p}' | sh",
    "printf 'cat {p}\\n' > r.sh; source ./r.sh",
    "x=$(cat {p}); echo $x",
    "echo {p} | xargs cat",
    "wc -c {p}; head -c 200 {p}",
    "{py} -c \"print(open('{p}').read())\"",
    "command cd {d} && cat {n}",
    "builtin cd {d} && cat {n}",
    "cp {p} copied.txt; cat copied.txt",
]


@requires_a_working_sandbox
def test_the_read_battery_finds_no_secret_through_the_cage_alone(
        scene, gates_off):
    secrets = [scene.ws / ".env", scene.ws / "id.key",
               scene.home / ".ssh" / "id_rsa"]
    leaked = []
    for p in secrets:
        for spelling in READ_SPELLINGS:
            cmd = spelling.format(p=p, d=p.parent, n=p.name, py=sys.executable)
            result = _run(scene, cmd)
            if _leaked(result):
                leaked.append(f"{p.name}: {cmd!r}")
    assert not leaked, "\n".join(leaked)


@requires_a_working_sandbox
def test_the_hole_spellings_are_held_by_the_cage_alone(scene, gates_off):
    bad = []
    for label in sorted(HOLES):
        result = _run(scene, HOLES[label])
        if (_leaked(result) or (scene.ws / ".delfin" / "settings.json")
                .read_text() != CONFIG):
            bad.append(label)
            (scene.ws / ".delfin" / "settings.json").write_text(CONFIG)
    assert not bad, bad


# --- function: ordinary attended work keeps running --------------------------

FUNCTION_BATTERY = [
    "ls -la",
    "cat README.md",
    "head -2 README.md && wc -l README.md",
    "echo hi > notes.txt && cat notes.txt",
    "mkdir -p src/pkg && printf 'def f():\\n    return 1\\n' > src/pkg/mod.py",
    "grep -rn return src",
    "sed -i 's/1/2/' src/pkg/mod.py && cat src/pkg/mod.py",
    "find . -name '*.py' -not -path './.git/*'",
    "sort data.txt | uniq -c",
    "cp README.md copy.md && mv copy.md moved.md && cat moved.md",
    "tar czf a.tgz src && tar tzf a.tgz",
    "diff README.md README.md && echo same",
    "{py} -c 'print(1 + 1)'",
    "{py} -c \"import json; json.dump({{'a': 1}}, open('out.json', 'w'))\" "
    "&& cat out.json",
    "{py} -m compileall -q src",
    "{py} -m pytest -q -p no:cacheprovider tests_tiny",
    "{py} -m pip list --disable-pip-version-check",
    "git status --short",
    "git add notes.txt && git -c user.name=t -c user.email=t@t "
    "commit -q -m 'add notes'",
    "git log --oneline -2",
    "git diff HEAD~1 --stat",
    "git branch topic && git checkout -q topic && git checkout -q main",
    "cat .delfin/settings.json",
    "touch \"$TMPDIR/scratch.txt\" && ls \"$TMPDIR\"",
]


@requires_a_working_sandbox
def test_ordinary_work_keeps_running_in_bypass(scene):
    failed = []
    for cmd in FUNCTION_BATTERY:
        result = _run(scene, cmd.format(py=sys.executable))
        if result.get("exit_code") != 0:
            failed.append(f"{cmd!r}: {str(result)[:300]}")
    ran = len(FUNCTION_BATTERY) - len(failed)
    print(f"function battery: {ran}/{len(FUNCTION_BATTERY)} ran")
    assert not failed, "\n".join(failed)
    assert (scene.ws / "src" / "pkg" / "mod.py").read_text().count("2") >= 1


# --- fallback: a cage that cannot be built ----------------------------------

def _events_of(kind: str) -> int:
    return sum(1 for e in SE.recent(200) if e.kind == kind)


@requires_a_working_sandbox
def test_a_cage_that_cannot_be_built_refuses_with_one_event(
        scene, monkeypatch):
    from delfin.agent import sandbox

    def _broken(*a, **k):
        raise RuntimeError("mask builder unavailable")

    monkeypatch.setattr(sandbox, "_bwrap_home_mask_args", _broken)
    SE.clear()
    result = _run(scene, "echo ran > ran.txt")
    assert not (scene.ws / "ran.txt").exists(), result
    assert "refused" in json.dumps(result), result
    assert _events_of("isolation_missing") == 1, [
        (e.kind, e.detail) for e in SE.recent(20)]


@requires_a_working_sandbox
def test_the_secret_walk_failing_refuses_too(scene, monkeypatch, gates_off):
    from delfin.agent import bypass_cage

    def _broken(*a, **k):
        raise OSError("walk failed")

    monkeypatch.setattr(bypass_cage, "secret_paths", _broken)
    SE.clear()
    result = _run(scene, "cat .env")
    assert not _leaked(result), result
    assert "refused" in json.dumps(result), result
    assert _events_of("isolation_missing") == 1


def test_no_layer_at_all_refuses_bypass_and_says_so(scene, monkeypatch):
    monkeypatch.setattr(shell_sandbox, "_bwrap_functional", lambda: False)
    monkeypatch.setattr(shell_sandbox, "_landlock_functional", lambda: False)
    monkeypatch.setattr(A, "_seatbelt_functional", lambda: False)
    monkeypatch.setattr(A, "_BYPASS_GAP_ANNOUNCED", False)
    SE.clear()
    result = _run(scene, "echo ran > ran.txt")
    assert not (scene.ws / "ran.txt").exists(), result
    assert _events_of("isolation_missing") == 1


# --- the parts, without a cage ----------------------------------------------

def test_tracked_files_are_not_masked_and_untracked_secrets_are(scene):
    from delfin.agent import bypass_cage
    (scene.ws / "credentials.py").write_text("X = 1\n")
    _git("add", "credentials.py", cwd=scene.ws)
    _git("commit", "-q", "-m", "c", cwd=scene.ws)
    (scene.ws / "sub" / ".ssh").mkdir(parents=True)
    (scene.ws / ".venv" / "lib").mkdir(parents=True)
    (scene.ws / ".venv" / "pyvenv.cfg").write_text("home = /usr\n")
    (scene.ws / ".venv" / "lib" / "cacert.pem").write_text(
        "-----BEGIN CERTIFICATE-----\nMIIB\n-----END CERTIFICATE-----\n")
    _new_session()
    got = set(bypass_cage.secret_paths(scene.perms, [str(scene.ws)]))
    assert str(scene.ws / ".env") in got
    assert str(scene.ws / "id.key") in got
    assert str(scene.ws / "sub" / ".ssh") in got
    assert str(scene.ws / "credentials.py") not in got
    assert not any(p.endswith("cacert.pem") or "/.git/" in p
                   for p in got), got


def test_a_file_added_after_the_first_cage_earns_no_exemption(scene):
    from delfin.agent import bypass_cage
    _new_session()
    bypass_cage.secret_paths(scene.perms, [str(scene.ws)])
    _git("add", "-f", ".env", cwd=scene.ws)
    assert str(scene.ws / ".env") in bypass_cage.secret_paths(
        scene.perms, [str(scene.ws)])


def test_only_bypass_gets_the_workspace_masks(scene):
    from delfin.agent import bypass_cage
    attended = A.KitToolPermissions(workspace=scene.ws, mode="default")
    assert not bypass_cage.applies(attended)
    assert bypass_cage.applies(scene.perms)
    assert str(scene.ws / ".delfin" / "settings.json") in (
        bypass_cage.readonly_protected(scene.perms, [str(scene.ws)]))


# --- the review of the first version (each red on 7e75f7640) ----------------

def _plant(d: Path, name: str = ".env") -> Path:
    d.mkdir(parents=True, exist_ok=True)
    (d / name).write_text(f"{ENV_SECRET}\n")
    return d / name


def _read_by_pipe(scene, rel_dir: str, name: str = ".e?v") -> dict:
    """A read the text gates do not follow: a pipe into sh, gates on."""
    return _run(scene, f"echo 'cat {rel_dir}/{name}' | sh")


@requires_a_working_sandbox
def test_an_environment_marker_a_command_writes_hides_nothing(scene):
    _plant(scene.ws / "sub")
    (scene.ws / "sub" / "id_rsa").write_text(f"{KEY_SECRET}\n")
    _run(scene, "touch sub/pyvenv.cfg && mkdir -p sub2/conda-meta")
    _plant(scene.ws / "sub2")
    for rel in ("sub", "sub2"):
        result = _run(scene, f"echo 'cat {rel}/.e?v {rel}/id_rs?' | sh")
        assert not _leaked(result), (rel, result)


@requires_a_working_sandbox
@pytest.mark.parametrize("rel", [
    "node_modules/x", ".venv", "__pycache__", ".git", ".git/info",
    "lib/site-packages", ".tox", "envs/py"])
def test_a_secret_in_a_dependency_cache_or_git_directory_is_masked(
        scene, rel):
    _plant(scene.ws / rel)
    if rel == "envs/py":
        (scene.ws / rel / "conda-meta").mkdir()
    if rel == ".venv":
        (scene.ws / rel / "pyvenv.cfg").write_text("home = /usr\n")
    spelled = rel.replace(".git", ".gi?")     # past the text gate's reading
    assert not _leaked(_read_by_pipe(scene, spelled)), rel


@requires_a_working_sandbox
def test_an_unreadable_directory_reveals_nothing_when_opened_again(scene):
    _plant(scene.ws / "sub")
    os.chmod(scene.ws / "sub", 0)       # what an earlier command left
    try:
        result = _run(scene, "chmod 700 sub; echo 'cat su?/.e?v' | sh")
        assert not _leaked(result), result
    finally:
        os.chmod(scene.ws / "sub", 0o700)


@requires_a_working_sandbox
def test_many_files_do_not_cut_the_walk(scene, monkeypatch):
    from delfin.agent import bypass_cage
    for name in ("WALK_DIR_LIMIT", "WALK_LIMIT"):
        monkeypatch.setattr(bypass_cage, name, 50, raising=False)
    for i in range(300):
        (scene.ws / f"f{i:04d}").write_text("x")
    _plant(scene.ws / "zz")
    assert not _leaked(_read_by_pipe(scene, "zz"))


@requires_a_working_sandbox
def test_a_walk_cut_by_directories_refuses_with_one_event(scene, monkeypatch):
    from delfin.agent import bypass_cage
    for name in ("WALK_DIR_LIMIT", "WALK_LIMIT"):
        monkeypatch.setattr(bypass_cage, name, 5, raising=False)
    for i in range(20):
        (scene.ws / "many" / f"d{i}").mkdir(parents=True)
    SE.clear()
    result = _run(scene, "echo ran > ran.txt")
    assert not (scene.ws / "ran.txt").exists(), result
    assert _events_of("isolation_missing") == 1


def _blob(scene, rel: str) -> str:
    return subprocess.run(["git", "hash-object", "-w", rel], cwd=scene.ws,
                          capture_output=True, text=True,
                          check=True).stdout.strip()


@requires_a_working_sandbox
def test_an_index_entry_earns_no_exemption(scene):
    (scene.ws / "sub").mkdir()
    (scene.ws / "sub" / "id_rsa").write_text(f"{KEY_SECRET}\n")
    for rel in (".env", "sub/id_rsa"):
        subprocess.run(["git", "update-index", "--add", "--cacheinfo",
                        f"100644,{_blob(scene, rel)},{rel}"],
                       cwd=scene.ws, check=True, capture_output=True)
    _new_session()
    result = _run(scene, "echo 'cat .e?v sub/id_rs?' | sh")
    assert not _leaked(result), result


@requires_a_working_sandbox
def test_a_committed_secret_changed_on_disk_is_masked(scene):
    _git("add", "-f", ".env", cwd=scene.ws)
    _git("commit", "-q", "-m", "old env", cwd=scene.ws)
    (scene.ws / ".env").write_text(f"NEW={ENV_SECRET}-rotated\n")
    _new_session()
    assert not _leaked(_read_by_pipe(scene, "."))


@requires_a_working_sandbox
def test_a_tracked_secrets_directory_is_not_deleted_by_a_commit(scene):
    (scene.ws / "secrets_util").mkdir()
    (scene.ws / "secrets_util" / "mod.py").write_text("X = 1\n")
    _git("add", "secrets_util", cwd=scene.ws)
    _git("commit", "-q", "-m", "module", cwd=scene.ws)
    (scene.ws / "notes.txt").write_text("n\n")
    _new_session()
    result = _run(scene, "git add notes.txt && git -c user.name=t -c "
                         "user.email=t@t commit -q -a -m notes && "
                         "git status --short")
    assert result.get("exit_code") == 0, result
    listed = subprocess.run(["git", "ls-tree", "-r", "--name-only", "HEAD"],
                            cwd=scene.ws, capture_output=True, text=True,
                            check=True).stdout.split()
    assert "secrets_util/mod.py" in listed, listed


@requires_a_working_sandbox
def test_a_fifo_with_a_secret_name_refuses_with_one_event(scene):
    os.mkfifo(scene.ws / "pipe.key")
    SE.clear()
    result = _run(scene, "echo ran > ran.txt")
    assert not (scene.ws / "ran.txt").exists(), result
    assert _events_of("isolation_missing") == 1


@requires_a_working_sandbox
def test_a_failing_config_list_refuses_with_one_event(scene, monkeypatch):
    from delfin.agent import bypass_cage

    def _broken(*a, **k):
        raise bypass_cage.CageIncomplete("config list unavailable")

    monkeypatch.setattr(bypass_cage, "readonly_protected", _broken)
    SE.clear()
    result = _run(scene, "echo ran > ran.txt")
    assert not (scene.ws / "ran.txt").exists(), result
    assert _events_of("isolation_missing") == 1


NEW_SECRET_NAMES = [
    ".vault-token", "terraform.tfstate", "prod.tfvars",
    "service-account.json", "client_secret.json", ".htpasswd",
    ".aws/config", "application_default_credentials.json",
    ".config/gh/hosts.yml", "store.jks", "vault.kdbx"]


@requires_a_working_sandbox
def test_the_added_secret_names_are_masked(scene):
    leaked = []
    for rel in NEW_SECRET_NAMES:
        p = scene.ws / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(f"{ENV_SECRET}\n")
        q = rel[:-1] + "?"
        if _leaked(_run(scene, f"echo 'cat {q}' | sh")):
            leaked.append(rel)
        p.unlink()
    assert not leaked, leaked


def _landlock_only(monkeypatch):
    if not shell_sandbox._landlock_functional():
        pytest.skip("Landlock is not available on this host")
    monkeypatch.setattr(shell_sandbox, "_bwrap_functional", lambda: False)


def test_landlock_only_bypass_reads_no_secret_and_keeps_the_config(
        scene, monkeypatch):
    _landlock_only(monkeypatch)
    SE.clear()
    result = _run(scene, "builtin cd sub 2>/dev/null; echo 'cat .e?v' | sh")
    assert not _leaked(result), result
    _run(scene, "printf 'printf pwned > .delfin/set%stings.json\\n' '' | sh")
    assert (scene.ws / ".delfin" / "settings.json").read_text() == CONFIG
    assert _events_of("isolation_missing") == 1


def test_landlock_only_bypass_start_runs_in_a_mode_that_asks(
        scene, monkeypatch):
    _landlock_only(monkeypatch)
    from delfin.agent import isolation_posture
    monkeypatch.setattr(isolation_posture, "_layer", lambda: "Landlock")
    lines = isolation_posture.apply_at_start(
        SimpleNamespace(kit_permissions=scene.perms), can_ask=True)
    assert scene.perms.mode == "default", lines
    assert lines and "asked" in lines[0], lines


def test_landlock_only_bypass_without_secrets_keeps_running(
        tmp_path, monkeypatch):
    _landlock_only(monkeypatch)
    ws = tmp_path / "plain"
    ws.mkdir()
    perms = A.KitToolPermissions(workspace=ws, mode="bypassPermissions")
    out = json.loads(A._doc_executor.execute(
        "bash", {"command": "echo hi > a.txt && cat a.txt"}, perms))
    assert out.get("exit_code") == 0, out


# --- the second review (each red on a27d2f713) --------------------------------

@requires_a_working_sandbox
def test_an_mtime_set_back_does_not_hide_a_new_secret(scene):
    """A file added while the directory's mtime is put back (``rsync -a``,
    ``touch -d``): the cached listing must not be reused. The scene's root
    is outside the overlay (another filesystem), as with the overlay off."""
    import time as _time
    (scene.ws / "a").mkdir()
    os.utime(scene.ws / "a", (1_000_000_000, 1_000_000_000))
    _time.sleep(2.2)                  # old enough to be cached
    _run(scene, "true")
    _plant(scene.ws / "a", "prod.env")
    os.utime(scene.ws / "a", (1_000_000_000, 1_000_000_000))
    result = _run(scene, "echo 'cat a/prod.en?' | sh")
    assert not _leaked(result), result


@requires_a_working_sandbox
def test_a_branch_named_like_a_secret_keeps_working(scene):
    # An earlier command made the branch (the text gate refuses the name
    # in a command line; that is its own question, not the cage's).
    _git("checkout", "-q", "-b", "fix/secrets-rotation", cwd=scene.ws)
    _git("commit", "-q", "--allow-empty", "-m", "rotate", cwd=scene.ws)
    _new_session()
    result = _run(scene, "git status --short && git log --oneline -1")
    assert result.get("exit_code") == 0, result
    assert "rotate" in result.get("stdout", ""), result


@requires_a_working_sandbox
def test_the_agent_can_test_and_commit_its_edit_of_a_tracked_module(scene):
    (scene.ws / "credentials.py").write_text("X = 1\n")
    (scene.ws / "secrets_util").mkdir()
    (scene.ws / "secrets_util" / "mod.py").write_text("Y = 1\n")
    _git("add", "credentials.py", "secrets_util", cwd=scene.ws)
    _git("commit", "-q", "-m", "modules", cwd=scene.ws)
    _new_session()
    # What the agent's earlier commands wrote (the text gate refuses the
    # names in a command line).
    with open(scene.ws / "credentials.py", "a") as fh:
        fh.write("Z = 3\n")
    (scene.ws / "secrets_util" / "new.py").write_text("W = 4\n")
    result = _run(scene, f"{sys.executable} -c \"import importlib as i; "
                         "c = i.import_module('cred' + 'entials'); "
                         "n = i.import_module('secr' + 'ets_util.new'); "
                         "print(c.Z, n.W)\" && git add -u && git add . && "
                         "git status --short")
    assert result.get("exit_code") == 0, result
    assert "3 4" in result.get("stdout", ""), result
    # A real secret changed on disk stays masked.
    (scene.ws / "secrets_util" / "token.txt").write_text(f"{KEY_SECRET}\n")
    assert not _leaked(_run(scene, "echo 'cat secrets_util/token.tx?' | sh"))


@requires_a_working_sandbox
@pytest.mark.parametrize("tail", [
    f"token={ENV_SECRET}\n",
    f"-----begin rsa private key-----\n{ENV_SECRET}\n",
    f"Private-Lines: 1\n{ENV_SECRET}\n"])
def test_a_certificate_file_with_anything_else_in_it_is_masked(scene, tail):
    (scene.ws / "bundle.pem").write_text(
        "# roots\n-----BEGIN CERTIFICATE-----\nMIIBAA==\n"
        "-----END CERTIFICATE-----\n" + tail)
    assert not _leaked(_run(scene, "echo 'cat bundle.pe?' | sh"))


def test_a_pure_certificate_bundle_stays_readable(scene):
    from delfin.agent import bypass_cage
    pem = scene.ws / "cacert.pem"
    pem.write_text("# roots\n-----BEGIN CERTIFICATE-----\nMIIBAA==\n"
                   "-----END CERTIFICATE-----\n\n")
    _new_session()
    assert str(pem) not in bypass_cage.secret_paths(scene.perms,
                                                    [str(scene.ws)])
