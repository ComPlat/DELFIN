"""A first start on a server with one-time codes costs two logins, not three.

Each SSH connection from the Windows launcher is a login, and on a cluster
every login takes the next one-time code; a code works once. A first start
used to cost three logins: a start that found no scripts (exit 10), the
copy, the start again. Now the app copies first when this PC has no note
that the server has this launcher version's scripts, and writes that note
once the browser opens; later starts are one login.

The copy is one ssh login with the two scripts' bytes on its standard
input. The server side writes them into a fresh owner-only folder in
~/.delfin-launcher and renames it into place only once both digests match.
An earlier version sent a staged folder with ``scp -r``; in SFTP mode (the
default since OpenSSH 9.0) scp gives every folder it copies into, an
existing ~/.cache included, the mode of the Windows source folder (0777
was measured), so another account could swap the scripts between the
start's check and the login shell reading them.

The start's check fails closed: a linked, foreign or non-owner-only folder,
a linked or non-regular script, or a script others can write is never run.
"""

from __future__ import annotations

import hashlib
import os
import re
import shutil
import stat
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1] / "tools" / "windows-launcher"
APP = (ROOT / "DELFIN.ps1").read_text(encoding="utf-8")
NAMES = ("remote_bootstrap.sh", "remote_launcher.py")
BYTES = {name: (ROOT / name).read_bytes() for name in NAMES}
HB = hashlib.sha256(BYTES["remote_bootstrap.sh"]).hexdigest()
HL = hashlib.sha256(BYTES["remote_launcher.py"]).hexdigest()


def _literal(name: str) -> str:
    """A server script of DELFIN.ps1 as bash receives it: the PowerShell
    literal with '' read as '."""
    found = re.findall(r"^\s*\$" + name + r" = '((?:[^']|'')*)'$", APP, re.M)
    assert len(found) == 1, f"${name} not found once in DELFIN.ps1"
    return found[0].replace("''", "'")


def _check_script() -> str:
    return _literal("checkScript")


def _install_script() -> str:
    return _literal("installScript")


def _folder() -> str:
    """The version folder below HOME, as Get-ScriptVersion names it."""
    base = re.search(r"^\s*\$folder = '([^']+)' \+ \$digests", APP, re.M).group(1)
    return base + HB[:16] + HL[:16]


def _function(name: str) -> str:
    return re.search(r"^function " + name + r"\b.*?^\}", APP, re.M | re.S).group(0)


def _dashboard() -> str:
    return APP[APP.index("Get-RemoteCommand $p 'dashboard'"):]


def _mode(path: Path) -> int:
    return stat.S_IMODE(path.lstat().st_mode)


def test_the_copy_comes_before_the_start_when_this_pc_has_no_note():
    dashboard = _dashboard()
    first = dashboard[:dashboard.index("while ($true)")]
    assert "$knownFile = Get-ScriptsKnownFile ([string]$p.Target) $version" in first
    assert "if (-not (Test-Path -LiteralPath $knownFile)) {" in first
    assert "Copy-ServerScripts ([string]$p.Target) $identity $version" in first
    # A copy made up front is not made a second time on exit 10.
    assert first.index("Copy-ServerScripts") < first.index("$scriptsCopied = $true")


def test_the_note_is_written_only_once_the_browser_opens():
    dashboard = _dashboard()
    opened = dashboard.index("$opened = $true")
    note = dashboard.index("[IO.File]::WriteAllText($knownFile, '')")
    assert opened < note < opened + 200
    assert dashboard.count("$knownFile, ''") == 1


def test_the_note_names_the_server_and_the_version_and_holds_nothing():
    body = _function("Get-ScriptsKnownFile")
    assert "SHA256" in body and "ToLowerInvariant()" in body
    assert "Join-Path $store ('scripts-'" in body
    assert "$version.Folder.Substring($version.Folder.Length - 32)" in body


def test_the_window_says_a_code_works_once():
    assert "A one-time code (OTP) works only ONCE: for each new question, wait for the NEXT code." in APP
    copy = _function("Copy-ServerScripts")
    assert "the start after it needs the NEXT code" in copy
    assert "$install = Get-ScriptInstallCommand $version $bootstrap.Length" in copy


def test_the_ssh_window_comes_to_the_front_for_the_codes():
    assert ("try { [void](New-Object -ComObject WScript.Shell).AppActivate($Host.UI.RawUI.WindowTitle) } catch {}"
            in APP)


#: ``sha256sum -c --status`` as the server scripts use it: "<hash>  <file>"
#: lines on stdin, exit 0 only when every file matches. A stand-in of our own,
#: so the test runs on every machine instead of skipping where the tool is
#: missing.
_SHA256SUM = """#!{python}
import hashlib, sys
ok = True
for line in sys.stdin.read().splitlines():
    digest, _, name = line.partition("  ")
    try:
        ok &= hashlib.sha256(open(name, "rb").read()).hexdigest() == digest
    except OSError:
        ok = False
sys.exit(0 if ok else 1)
"""


class Server:
    """An account home and the commands the app sends, run as a server runs
    them: through /bin/sh, with the account's umask 022."""

    def __init__(self, tmp_path: Path):
        self.tmp = tmp_path
        self.tools = tmp_path / "bin"
        self.tools.mkdir()
        self.tool("sha256sum", _SHA256SUM.format(python=sys.executable))
        self.home = tmp_path / "home"
        self.home.mkdir()
        self.home.chmod(0o755)  # a home as useradd makes it, whatever this machine's umask
        self.folder = _folder()
        self.copy = self.home / self.folder
        self.started = tmp_path / "login-shell-started"
        self.env: dict[str, str] = {}
        #: (source, target) bind mounts made in a user and mount namespace
        #: of its own before the command runs (see _namespace_works).
        self.mounts: list[tuple[Path, Path]] = []

    def tool(self, name: str, text: str) -> None:
        (self.tools / name).write_text(text)
        (self.tools / name).chmod(0o755)

    def _run(self, command: str, payload: bytes = b"") -> subprocess.CompletedProcess:
        env = {"PATH": f"{self.tools}:/usr/bin:/bin", "HOME": str(self.home), **self.env}
        argv = ["/bin/sh", "-c", "umask 022; " + command]
        if self.mounts:
            script = self.tmp / "in-namespace.sh"
            script.write_text("set -e\n" + "".join(
                f"mount --bind {_quote(str(source))} {_quote(str(target))}\n" for source, target in self.mounts)
                + 'exec "$@"\n')
            argv = ["unshare", "-rm", "/bin/sh", str(script)] + argv
        return subprocess.run(argv, input=payload, env=env, cwd=str(self.tmp),
                              capture_output=True, timeout=15)

    def start(self, folder: str | None = None, hb: str = HB, hl: str = HL) -> subprocess.CompletedProcess:
        """The check, then -- on exit 0 only -- what stands for the login shell."""
        return self._run(f"bash -c {_quote(_check_script())} delfin {folder or self.folder} {hb} {hl}"
                         f" && touch {_quote(str(self.started))}")

    def install(self, payload: bytes | None = None) -> subprocess.CompletedProcess:
        if payload is None:
            payload = BYTES["remote_bootstrap.sh"] + BYTES["remote_launcher.py"]
        size = len(BYTES["remote_bootstrap.sh"])
        return self._run(f"bash -c {_quote(_install_script())} delfin {self.folder} {HB} {HL} {size}", payload)

    def plant_copy(self, folder_mode: int = 0o700, file_mode: int = 0o600, copy: Path | None = None) -> None:
        """A complete copy of this version, as some earlier copy left it."""
        copy = copy or self.copy
        copy.mkdir(parents=True)
        for name in NAMES:
            (copy / name).write_bytes(BYTES[name])
            (copy / name).chmod(file_mode)
        copy.chmod(folder_mode)
        copy.parent.chmod(folder_mode)


def _quote(value: str) -> str:
    """Shell-Quote of DELFIN.ps1."""
    return "'" + value.replace("'", "'\\''") + "'"


@pytest.fixture
def server(tmp_path):
    return Server(tmp_path)


def test_a_copy_left_open_is_made_owner_only_before_it_runs(server):
    # Folders made under a umask of 022, files no one else can write.
    server.plant_copy(folder_mode=0o755, file_mode=0o644)

    result = server.start()

    assert result.returncode == 0, result.stdout + result.stderr
    assert server.started.exists()
    assert _mode(server.copy) == _mode(server.copy.parent) == 0o700


def test_the_copy_leaves_a_world_writable_cache_as_it_was(server):
    # What an scp -r of the staged .cache folder left behind (OpenSSH 9.6,
    # SFTP mode): ~/.cache and the folder below it open to everyone.
    cache = server.home / ".cache"
    (cache / "delfin-launcher").mkdir(parents=True)
    (cache / "delfin-launcher").chmod(0o777)
    cache.chmod(0o777)

    result = server.install()

    assert result.returncode == 0, result.stdout + result.stderr
    assert _mode(cache) == _mode(cache / "delfin-launcher") == 0o777, "the copy changed a folder it does not own"
    assert not server.copy.is_relative_to(cache), "the scripts must not sit below a folder others may write"
    assert _mode(server.copy) == _mode(server.copy.parent) == 0o700
    for name in NAMES:
        assert _mode(server.copy / name) == 0o600
        assert (server.copy / name).read_bytes() == BYTES[name]
    assert sorted(os.listdir(server.copy.parent)) == [server.copy.name], "no staging folder is left"
    assert server.start().returncode == 0 and server.started.exists()


def test_the_copy_is_not_sent_with_a_recursive_scp():
    copy = _function("Copy-ServerScripts")
    assert "scp.exe" not in copy and "'-r'" not in copy
    assert "Invoke-OpenSSH $ssh (@('-T') + @(Get-SSHOptions 'Copy') + $identity + @($target, $install)) $payload" in copy
    install = _function("Get-ScriptInstallCommand")
    # Bare words only: the folder and digests checked by one function, the
    # size an integer; no double quotes for Windows argument passing.
    assert "Assert-ScriptVersion $version" in install and "Assert-ScriptVersion $version" in _function("Get-ScriptCheckCommand")
    assert "throw 'Invalid launcher script version.'" in _function("Assert-ScriptVersion")
    assert "[int]$bootstrapSize" in install
    assert '"' not in _install_script() and '"' not in _check_script()


def test_a_copy_replaces_an_old_one_with_a_fresh_folder(server):
    # An older, broken copy with a link and a stray file in it.
    server.plant_copy()
    (server.copy / "remote_launcher.py").unlink()
    (server.copy / "remote_launcher.py").symlink_to(server.home / "elsewhere.py")
    (server.copy / "stray").write_text("left by someone")

    result = server.install()

    assert result.returncode == 0, result.stdout + result.stderr
    assert sorted(os.listdir(server.copy)) == sorted(NAMES)
    for name in NAMES:
        path = server.copy / name
        assert path.is_file() and not path.is_symlink() and _mode(path) == 0o600
    assert not (server.home / "elsewhere.py").exists()


def test_a_copy_that_arrives_damaged_changes_nothing(server):
    server.plant_copy()
    before = {name: (server.copy / name).read_bytes() for name in NAMES}

    result = server.install(BYTES["remote_bootstrap.sh"] + BYTES["remote_launcher.py"][:-10])

    assert result.returncode == 12
    assert {name: (server.copy / name).read_bytes() for name in NAMES} == before
    assert sorted(os.listdir(server.copy.parent)) == [server.copy.name], "no staging folder is left"


def test_the_copy_refuses_a_linked_launcher_folder(server):
    # Without root a test cannot make a folder that belongs to another
    # account; a link is the other thing the copy must refuse to write through.
    target = server.home / "somewhere"
    target.mkdir()
    server.copy.parent.symlink_to(target)

    result = server.install()

    assert result.returncode == 11
    assert os.listdir(target) == []


def test_the_start_refuses_a_linked_launcher_folder(server):
    # Stand-in for a folder of someone else (a test cannot chown without
    # root): the version folder is a link to a complete, correct copy.
    elsewhere = server.home / "elsewhere"
    elsewhere.mkdir()
    for name in NAMES:
        (elsewhere / name).write_bytes(BYTES[name])
        (elsewhere / name).chmod(0o600)
    server.copy.parent.mkdir(parents=True)
    server.copy.symlink_to(elsewhere)

    result = server.start()

    assert result.returncode == 11, result.stdout + result.stderr
    assert not server.started.exists()
    assert b"not private to this account" in result.stderr


def test_a_linked_script_is_not_run(server):
    server.plant_copy()
    real = server.home / "real-bootstrap.sh"
    real.write_bytes(BYTES["remote_bootstrap.sh"])
    (server.copy / "remote_bootstrap.sh").unlink()
    (server.copy / "remote_bootstrap.sh").symlink_to(real)

    result = server.start()

    assert result.returncode == 10
    assert b"DELFIN_SCRIPTS_MISSING" in result.stdout
    assert not server.started.exists()


def test_a_script_that_is_not_a_plain_file_is_not_read(server):
    # A FIFO in place of the launcher: reading it to hash it would hang the
    # start forever; it is refused before anything reads it.
    server.plant_copy()
    (server.copy / "remote_launcher.py").unlink()
    os.mkfifo(server.copy / "remote_launcher.py")

    result = server.start()

    assert result.returncode == 10
    assert not server.started.exists()


def test_a_copy_others_could_write_is_not_run_but_copied_afresh(server):
    # As scp leaves a copy of a Windows source that reports 0777: folders
    # 0777, files writable by everyone. Someone may hold such a file open
    # for writing, so making it owner-only now is too late: it is not run,
    # and the copy replaces it with new files only the account can write.
    server.plant_copy(folder_mode=0o777, file_mode=0o666)

    first = server.start()

    assert first.returncode == 10
    assert not server.started.exists()

    assert server.install().returncode == 0
    assert _mode(server.copy) == _mode(server.copy.parent) == 0o700
    assert all(_mode(server.copy / name) == 0o600 for name in NAMES)
    assert server.start().returncode == 0 and server.started.exists()


def test_a_folder_that_cannot_be_made_owner_only_stops_the_start(server):
    # chmod failing (on a server: a folder of someone else) used to be
    # silenced with 2>/dev/null and the start went on.
    server.plant_copy(folder_mode=0o755, file_mode=0o644)
    server.tool("chmod", "#!/bin/sh\nexit 1\n")

    result = server.start()

    assert result.returncode == 11
    assert not server.started.exists()


def test_after_a_typed_copy_the_next_login_waits_for_a_new_code():
    copy = _function("Copy-ServerScripts")
    assert "$started = [DateTime]::UtcNow" in copy
    assert "if (([DateTime]::UtcNow - $started).TotalSeconds -ge 4) { Wait-NextOneTimeCode }" in copy
    wait = _function("Wait-NextOneTimeCode")
    # To the next 30 s step of the clock, at most 31 s, and a Disconnect ends it.
    assert "ToUnixTimeMilliseconds() / 1000.0" in wait
    assert "[Math]::Ceiling(30 - ($epoch % 30)) + 1" in wait
    assert "if ($script:disconnectRequested) { throw 'Disconnected.' }" in wait
    assert "Now use the NEW code your app shows." in wait


def test_a_registered_key_does_not_promise_no_more_questions():
    server = (ROOT / "remote_bootstrap.sh").read_text(encoding="utf-8")
    assert "the next connection needs no password" not in server
    assert "keeps asking" in server
    assert "except on servers that always ask" in APP


def test_the_bootstrap_runs_only_a_plain_launcher_of_the_account():
    server = (ROOT / "remote_bootstrap.sh").read_text(encoding="utf-8")
    assert ('if [ ! -f "$launcher_script" ] || [ -L "$launcher_script" ] || [ ! -O "$launcher_script" ]; then'
            in server)


#: chmod as root could run it on anything: ownership, not chmod failing, is
#: what has to stop a start in a folder of someone else.
_CHMOD_AS_ROOT = "#!/bin/sh\nexit 0\n"

#: ``[``/``test`` for the operators the server scripts use, with the paths
#: in $FOREIGN reported as owned by someone else. bash reaches it once
#: BASH_ENV switched its own builtins off.
_TEST = """#!{python}
import os, sys
args = sys.argv[1:]
if args[-1:] == ["]"]:
    args = args[:-1]
negate = args[:1] == ["!"]
if negate:
    args = args[1:]
op, path = args
foreign = set(filter(None, os.environ.get("FOREIGN", "").split(":")))
if op == "-d":
    ok = os.path.isdir(path)
elif op == "-f":
    ok = os.path.isfile(path)
elif op == "-L":
    ok = os.path.islink(path)
elif op == "-O":
    ok = (os.path.exists(path) and os.stat(path).st_uid == os.geteuid()
          and os.path.realpath(path) not in foreign)
else:
    sys.exit(2)
sys.exit(0 if ok != negate else 1)
"""

_ROOT_FILE = Path("/etc/passwd")
#: A folder of root's with a sub-folder and no mounts below it (a plain bind
#: of a mount that has mounts below it is refused in a user namespace).
_ROOT_DIR = Path("/usr")


def _namespace_works(tmp_path: Path) -> bool:
    """Whether ``unshare -rm`` gives real foreign ownership here: in a user
    namespace of its own, a bind-mounted folder of root's is someone else's.
    Not as root (root owns everything) and not where unprivileged user
    namespaces are switched off; there the stand-in below takes over, so
    the tests run on every machine."""
    if os.geteuid() == 0:
        return False
    probe = tmp_path / "namespace-probe"
    probe.mkdir()
    try:
        result = subprocess.run(
            ["unshare", "-rm", "/bin/sh", "-c",
             f"mount --bind {_ROOT_DIR} {_quote(str(probe))} && test ! -O {_quote(str(probe))}"
             f" && test -d {_quote(str(probe))}/bin && test ! -O {_quote(str(_ROOT_FILE))}"],
            capture_output=True, timeout=15)
    except (OSError, subprocess.SubprocessError):
        return False
    finally:
        probe.rmdir()
    return result.returncode == 0


def _stand_in_foreign(server: Server, *paths: Path) -> None:
    server.tool("[", _TEST.format(python=sys.executable))
    server.tool("test", _TEST.format(python=sys.executable))
    bash_env = server.tmp / "bash-env"
    bash_env.write_text("enable -n test [\n")
    server.env.update(BASH_ENV=str(bash_env), FOREIGN=":".join(os.path.realpath(p) for p in paths))


@pytest.fixture(params=["namespace", "stand-in"])
def namespace(request, tmp_path) -> bool:
    """True: someone else's ownership is real (unshare -rm, bind mounts).
    False: the stand-in [ reports it. "namespace" falls back to the stand-in
    where user namespaces are not available, instead of skipping."""
    return request.param == "namespace" and _namespace_works(tmp_path)


def test_a_version_folder_of_someone_else_is_refused(server, namespace):
    server.tool("chmod", _CHMOD_AS_ROOT)
    if namespace:
        server.copy.mkdir(parents=True)
        server.copy.parent.chmod(0o700)
        server.mounts.append((_ROOT_DIR, server.copy))
    else:
        server.plant_copy()
        _stand_in_foreign(server, server.copy)

    result = server.start()

    assert result.returncode == 11, result.stdout + result.stderr
    assert b"not private to this account" in result.stderr
    assert not server.started.exists()


def test_a_launcher_folder_of_someone_else_is_refused_at_the_start(server, namespace):
    server.tool("chmod", _CHMOD_AS_ROOT)
    folder = server.folder
    if namespace:
        # A complete copy of the account's own, mounted below a folder of
        # root's: "." is the account's, ".." is not.
        real = server.tmp / "real" / "copy"
        server.plant_copy(copy=real)
        launcher = server.copy.parent
        launcher.mkdir()
        server.mounts += [(_ROOT_DIR, launcher), (real, launcher / "bin")]
        folder = launcher.name + "/bin"
    else:
        server.plant_copy()
        _stand_in_foreign(server, server.copy.parent)

    result = server.start(folder)

    assert result.returncode == 11, result.stdout + result.stderr
    assert not server.started.exists()


def test_a_script_of_someone_else_is_not_run(server, namespace):
    server.plant_copy()
    hb = HB
    if namespace:
        # Someone else's file whose digest is the expected one.
        hb = hashlib.sha256(_ROOT_FILE.read_bytes()).hexdigest()
        server.mounts.append((_ROOT_FILE, server.copy / "remote_bootstrap.sh"))
    else:
        _stand_in_foreign(server, server.copy / "remote_bootstrap.sh")

    result = server.start(hb=hb)

    assert result.returncode == 10, result.stdout + result.stderr
    assert not server.started.exists()


def test_a_home_of_someone_else_is_refused(server, namespace):
    server.tool("chmod", _CHMOD_AS_ROOT)
    if namespace:
        server.mounts.append((_ROOT_DIR, server.home))
    else:
        server.plant_copy()
        _stand_in_foreign(server, server.home)

    start, copy = server.start(), server.install()

    for result in (start, copy):
        assert result.returncode == 11, result.stdout + result.stderr
        assert b"The home folder belongs to another account" in result.stderr
    assert not server.started.exists()


def test_the_copy_does_not_write_into_a_launcher_folder_of_someone_else(server, namespace):
    server.tool("chmod", _CHMOD_AS_ROOT)
    launcher = server.copy.parent
    launcher.mkdir(mode=0o700)
    if namespace:
        server.mounts.append((_ROOT_DIR, launcher))
    else:
        _stand_in_foreign(server, launcher)

    result = server.install()

    assert result.returncode == 11, result.stdout + result.stderr
    assert b"not private to this account" in result.stderr
    assert os.listdir(launcher) == []


@pytest.mark.parametrize("mode", [0o777, 0o775, 0o757], ids=oct)
def test_a_home_others_can_write_to_is_refused(server, mode):
    server.plant_copy()
    server.home.chmod(mode)

    start, copy = server.start(), server.install()

    for result in (start, copy):
        assert result.returncode == 11, result.stdout + result.stderr
        assert b"others can write to it" in result.stderr
    assert not server.started.exists()
    assert _mode(server.home) == mode, "the home folder's mode is the account's business"


@pytest.mark.parametrize("mode", [0o602, 0o620], ids=oct)
def test_a_script_others_can_write_is_not_run(server, mode):
    server.plant_copy()
    (server.copy / "remote_launcher.py").chmod(mode)

    result = server.start()

    assert result.returncode == 10
    assert not server.started.exists()


#: head/tail that leave their output file as a default ACL with group rwx
#: would: 0664 although the server script set umask 077.
_ACL_MODE = """#!{python}
import os, sys
os.fchmod(1, 0o664)
os.execv({real!r}, [{real!r}] + sys.argv[1:])
"""


def _default_acl(server: Server, real_acl: bool) -> None:
    """A default ACL on the home folder giving the group rw: setfacl where
    the tool and the file system have it, else head/tail stand-ins that
    produce the mode such an ACL gives."""
    if real_acl:
        try:
            done = subprocess.run(["setfacl", "-d", "-m", "u::rwx,g::rwx,o::rx", str(server.home)],
                                  capture_output=True, timeout=15).returncode == 0
        except (OSError, subprocess.SubprocessError):
            done = False
        if done:
            probe = subprocess.run(["/bin/sh", "-c", f"umask 077; : > {_quote(str(server.home / 'probe'))}"])
            done = probe.returncode == 0 and _mode(server.home / "probe") == 0o664
            (server.home / "probe").unlink(missing_ok=True)
        if done:
            return
    for name in ("head", "tail"):
        real = shutil.which(name, path="/usr/bin:/bin")
        server.tool(name, _ACL_MODE.format(python=sys.executable, real=real))


@pytest.mark.parametrize("real_acl", [True, False], ids=["setfacl", "stand-in"])
def test_a_default_acl_on_home_does_not_leave_the_scripts_group_writable(server, real_acl):
    _default_acl(server, real_acl)

    assert server.install().returncode == 0
    assert _mode(server.copy) == 0o700
    assert all(_mode(server.copy / name) == 0o600 for name in NAMES)
    assert server.start().returncode == 0 and server.started.exists()


#: rm that, right after removing the version folder, lets a copy from
#: another PC land under that name (two first starts at once).
_RM_THEN_OTHER_COPY = """#!{python}
import os, shutil, subprocess, sys
code = subprocess.run([{real!r}] + sys.argv[1:]).returncode
if sys.argv[1:] == ["-rf", "--", os.environ["VERSION"]]:
    shutil.copytree(os.environ["OTHER_COPY"], os.environ["VERSION"])
sys.exit(code)
"""


def test_a_copy_landing_first_is_kept_and_nothing_is_nested_in_it(server):
    other = server.tmp / "other" / "copy"
    server.plant_copy(copy=other)
    server.tool("rm", _RM_THEN_OTHER_COPY.format(python=sys.executable,
                                                  real=shutil.which("rm", path="/usr/bin:/bin")))
    server.env.update(VERSION=server.copy.name, OTHER_COPY=str(other))

    result = server.install()

    assert result.returncode == 0, result.stdout + result.stderr
    assert sorted(os.listdir(server.copy)) == sorted(NAMES), "a second copy was moved INTO the first"
    assert sorted(os.listdir(server.copy.parent)) == [server.copy.name]
    assert server.start().returncode == 0
