"""A first start on a server with one-time codes costs two logins, not three.

Each SSH connection from the Windows launcher is a login, and on a cluster
every login takes the next one-time code; a code works once. A first start
used to cost three logins: a start that found no scripts (exit 10), the scp
copy, the start again. Now the app copies first when this PC has no note
that the server has this launcher version's scripts, and writes that note
once the browser opens; later starts are one login.

The copy is staged as .cache/delfin-launcher/<version>/ and sent with
scp -r into the home folder, so it works before that folder exists on the
server. Folders scp creates there get the account's usual mode; the start's
check makes the copy owner-only before anything runs from it.
"""

from __future__ import annotations

import hashlib
import re
import shutil
import stat
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1] / "tools" / "windows-launcher"
APP = (ROOT / "DELFIN.ps1").read_text(encoding="utf-8")


def _check_script() -> str:
    found = re.findall(r"^\s*\$checkScript = '((?:[^']|'')*)'$", APP, re.M)
    assert len(found) == 1
    return found[0].replace("''", "'")


def _dashboard() -> str:
    return APP[APP.index("Get-RemoteCommand $p 'dashboard'"):]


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
    body = re.search(r"^function Get-ScriptsKnownFile\b.*?^\}", APP, re.M | re.S).group(0)
    assert "SHA256" in body and "ToLowerInvariant()" in body
    assert "Join-Path $store ('scripts-'" in body
    assert "$version.Folder.Substring($version.Folder.Length - 32)" in body


def test_the_window_says_a_code_works_once():
    assert "A one-time code (OTP) works only ONCE: for each new question, wait for the NEXT code." in APP
    copy = re.search(r"^function Copy-ServerScripts\b.*?^\}", APP, re.M | re.S).group(0)
    assert "the start after it needs the NEXT code" in copy
    assert "throw 'Invalid launcher script version.'" in copy


def test_the_ssh_window_comes_to_the_front_for_the_codes():
    assert ("try { [void](New-Object -ComObject WScript.Shell).AppActivate($Host.UI.RawUI.WindowTitle) } catch {}"
            in APP)


#: ``sha256sum -c --status`` as the check script uses it: "<hash>  <file>"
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


def test_a_copy_scp_left_open_is_made_owner_only_before_it_runs(tmp_path):
    tools = tmp_path / "bin"
    tools.mkdir()
    (tools / "sha256sum").write_text(_SHA256SUM.format(python=sys.executable))
    (tools / "sha256sum").chmod(0o755)
    home = tmp_path / "home"
    home.mkdir()
    hb = hashlib.sha256((ROOT / "remote_bootstrap.sh").read_bytes()).hexdigest()
    hl = hashlib.sha256((ROOT / "remote_launcher.py").read_bytes()).hexdigest()
    folder = ".cache/delfin-launcher/" + hb[:16] + hl[:16]
    copy = home / folder
    # As scp -r leaves it under a umask of 022.
    copy.mkdir(parents=True)
    for name in ("remote_bootstrap.sh", "remote_launcher.py"):
        shutil.copyfile(ROOT / name, copy / name)
    copy.chmod(0o755)
    copy.parent.chmod(0o755)
    result = subprocess.run(["bash", "-c", _check_script(), "delfin", folder, hb, hl],
                            env={"PATH": f"{tools}:/usr/bin:/bin", "HOME": str(home)},
                            capture_output=True, text=True, timeout=15)
    assert result.returncode == 0, result.stdout + result.stderr
    assert stat.S_IMODE(copy.stat().st_mode) == 0o700
    assert stat.S_IMODE(copy.parent.stat().st_mode) == 0o700


def test_after_a_typed_copy_the_next_login_waits_for_a_new_code():
    copy = re.search(r"^function Copy-ServerScripts\b.*?^\}", APP, re.M | re.S).group(0)
    assert "$started = [DateTime]::UtcNow" in copy
    assert "if (([DateTime]::UtcNow - $started).TotalSeconds -ge 4) { Wait-NextOneTimeCode }" in copy
    wait = re.search(r"^function Wait-NextOneTimeCode\b.*?^\}", APP, re.M | re.S).group(0)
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
