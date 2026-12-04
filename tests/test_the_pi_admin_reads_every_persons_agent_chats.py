"""The Pi's admin keeps a redacted copy of every account's agent chats and
reads it through a logged command, in both Pi layouts.

The box is run to learn from its agent, so delfin-review copies the chats
(and only them) to one place. Held here: what is copied and where; that
root takes only plain names it listed as the account; that an unchanged
file is not read again and a deleted chat stays; that every file is
redacted by the account's own process with its own credentials (a KIT key
has no shape a pattern finds) and a file whose redaction is not certain is
not copied; that the copy is root's alone and every --list and --show is
logged with the admin's login; that the one-account layout (people mode)
is covered as well as one account per person; the setup in both layouts;
and the notice every person sees.
"""
from __future__ import annotations

import importlib.util
import json
import os
import pwd
import stat
import subprocess
import sys
from pathlib import Path

import pytest

from conftest import child_env

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("delfin_review", ROOT / "scripts/pi/delfin_review.py")
review = importlib.util.module_from_spec(spec)
spec.loader.exec_module(review)


@pytest.fixture(autouse=True)
def _no_chown(monkeypatch):
    monkeypatch.setattr(review.os, "chown", lambda *a: None)
    monkeypatch.setattr(review.os, "fchown", lambda *a: None)


def _fs(homes: dict):
    """A lister and reader over plain dicts {user: {folder: {name: bytes}}},
    recording every read, standing in for runuser find and the account's
    redacting reader."""
    reads = []

    def lister(user, folder, pattern):
        suffix = pattern.lstrip("*")
        files = homes.get(user, {}).get(folder, {})
        return [(n, len(d), 1000.0 + len(d)) for n, d in files.items() if n.endswith(suffix) or suffix == ".json*"]

    def dir_lister(user, folder):
        prefix = folder + "/"
        return sorted({k[len(prefix):].split("/")[0] for k in homes.get(user, {}) if k.startswith(prefix)})

    def reader(user, folder, name):
        reads.append((user, folder, name))
        data = homes[user][folder][name]
        if data == b"UNCERTIFIED":
            raise review.NotCertified(name)
        return data
    return lister, dir_lister, reader, reads


def _refresh(root, homes, users):
    lister, dir_lister, reader, reads = _fs(homes)
    summary = review.refresh(root, users=users, lister=lister, dir_lister=dir_lister, reader=reader)
    return summary, reads


def test_every_kind_of_chat_lands_under_its_account_and_only_root_reads_it(tmp_path):
    homes = {
        "silvia": {".delfin/agent_service/sessions": {"a1.jsonl": b'{"t":1}\n'},
                   ".delfin/agent_sessions": {"s1.json": b"{}"},
                   ".delfin/claude_jobs/0123abcd": {"request.json": b"{}", "out.jsonl": b"x\n"}},
        "delfin": {"people/sx4535/.delfin/agent_service/sessions": {"old.jsonl": b"old\n"}},
    }
    root = tmp_path / "review"
    summary, _ = _refresh(root, homes, ["silvia", "delfin"])
    assert summary == {"silvia": 4, "delfin": 1}
    assert (root / "silvia/service/a1.jsonl").read_bytes() == b'{"t":1}\n'
    assert (root / "silvia/sessions/s1.json").exists()
    assert (root / "silvia/claude/0123abcd/out.jsonl").exists()
    assert (root / "delfin/people-sx4535-service/old.jsonl").read_bytes() == b"old\n"
    assert stat.S_IMODE((root / "silvia/service/a1.jsonl").stat().st_mode) == 0o600
    assert stat.S_IMODE((root / "silvia/service").stat().st_mode) == 0o700
    assert stat.S_IMODE(root.stat().st_mode) == 0o700


def test_only_plain_names_are_read_and_unchanged_files_are_not_read_again(tmp_path):
    homes = {"jan": {".delfin/agent_service/sessions": {
        "ok.jsonl": b"1\n", "../escape.jsonl": b"no", ".hidden.jsonl": b"no", "a b.jsonl": b"no"}}}
    root = tmp_path / "review"
    _, reads = _refresh(root, homes, ["jan"])
    assert [r[2] for r in reads] == ["ok.jsonl"]
    assert sorted(p.name for p in (root / "jan/service").iterdir()) == ["ok.jsonl"]
    _, reads = _refresh(root, homes, ["jan"])
    assert reads == []                                   # nothing changed: nothing read
    del homes["jan"][".delfin/agent_service/sessions"]["ok.jsonl"]
    _refresh(root, homes, ["jan"])
    assert (root / "jan/service/ok.jsonl").exists()      # a deleted chat stays in the copy


def test_a_file_over_the_limit_is_skipped(tmp_path, monkeypatch):
    monkeypatch.setattr(review, "MAX_BYTES", 4)
    homes = {"jan": {".delfin/agent_service/sessions": {"big.jsonl": b"12345", "s.jsonl": b"1"}}}
    _refresh(tmp_path / "r", homes, ["jan"])
    assert sorted(p.name for p in (tmp_path / "r/jan/service").iterdir()) == ["s.jsonl"]


def test_the_copy_is_never_written_through_a_link(tmp_path):
    root = tmp_path / "r"
    (root / "jan").mkdir(parents=True)
    target = tmp_path / "elsewhere"
    target.mkdir()
    (root / "jan" / "service").symlink_to(target)
    homes = {"jan": {".delfin/agent_service/sessions": {"s.jsonl": b"1"}}}
    with pytest.raises(RuntimeError, match="link"):
        _refresh(root, homes, ["jan"])
    assert list(target.iterdir()) == []


def test_a_file_whose_redaction_is_not_certain_is_not_copied(tmp_path):
    homes = {"jan": {".delfin/agent_sessions": {"s.json": b"UNCERTIFIED"}}}
    _refresh(tmp_path / "r", homes, ["jan"])
    assert (tmp_path / "r/jan/sessions/s.json").read_bytes() == review.WITHHELD_NOTE


def _scrub(tmp_path, home, chat):
    env = {**child_env(tmp_path), "HOME": str(home), "PYTHONPATH": str(ROOT)}
    return subprocess.run([sys.executable, "-c", review.SCRUB, str(chat)], env=env,
                          capture_output=True, text=True, timeout=120)


def test_the_account_redacts_its_own_keys_before_root_sees_a_byte(tmp_path):
    """SCRUB, as the account runs it: its own stored key (no recognisable
    shape) and a shaped key are gone from what it prints."""
    home = tmp_path / "jan"
    (home / ".delfin").mkdir(parents=True)
    kit_key = "Zq8mXw3pLr7tNv2bKc9dHs4fJy6g"       # a KIT key: no prefix, no separator
    (home / ".delfin" / "credentials.json").write_text(json.dumps({"KIT_API_KEY": kit_key}))
    os.chmod(home / ".delfin" / "credentials.json", 0o600)
    chat = home / "chat.jsonl"
    shaped = "sk-ant-api03-" + "A" * 40
    chat.write_text(json.dumps({"role": "user", "text": f"my key is {kit_key} and {shaped}, thanks"}) + "\n")
    done = _scrub(tmp_path, home, chat)
    assert done.returncode == 0, done.stderr
    assert kit_key not in done.stdout and shaped not in done.stdout
    assert "thanks" in done.stdout and "[redacted" in done.stdout


def test_a_persons_own_key_in_the_one_account_layout_is_redacted_too(tmp_path):
    """People mode: the account's HOME names only the shared store, but a
    person who set a key has their own store in people/<name>/.delfin.
    read_file hands SCRUB that store as well, so neither key reaches root."""
    home = tmp_path / "delfin"
    (home / ".delfin").mkdir(parents=True)
    shared_key = "Zq8mXw3pLr7tNv2bKc9dHs4fJy6g"
    (home / ".delfin" / "credentials.json").write_text(json.dumps({"KIT_API_KEY": shared_key}))
    person = home / "people" / "silvia"
    (person / ".delfin" / "agent_sessions").mkdir(parents=True)
    own_key = "Pw4nRt8vLx2cQm6jHk9sDf3gBy7z"
    (person / ".delfin" / "credentials.json").write_text(json.dumps({"BLABLADOR_API_KEY": own_key}))
    for store in (home / ".delfin" / "credentials.json", person / ".delfin" / "credentials.json"):
        os.chmod(store, 0o600)
    chat = person / ".delfin" / "agent_sessions" / "s.json"
    chat.write_text(json.dumps({"text": f"keys {shared_key} and {own_key}, thanks"}) + "\n")
    stores = review.person_stores(str(home), "people/silvia/.delfin/agent_sessions")
    assert stores and str(person / ".delfin" / "credentials.json") in stores
    env = {**child_env(tmp_path), "HOME": str(home), "PYTHONPATH": str(ROOT)}
    done = subprocess.run([sys.executable, "-c", review.SCRUB, str(chat), *stores], env=env,
                          capture_output=True, text=True, timeout=120)
    assert done.returncode == 0, done.stderr
    assert shared_key not in done.stdout and own_key not in done.stdout
    assert "thanks" in done.stdout
    assert review.person_stores(str(home), ".delfin/agent_sessions") == []
    assert review.person_stores(str(home), "people/../etc") == []


def test_an_unreadable_key_store_withholds_the_file(tmp_path):
    if os.geteuid() == 0:
        pytest.skip("root reads a 000 file")  # pragma: no cover
    home = tmp_path / "jan"
    (home / ".delfin").mkdir(parents=True)
    store = home / ".delfin" / "credentials.json"
    store.write_text(json.dumps({"KIT_API_KEY": "Zq8mXw3pLr7tNv2bKc9dHs4fJy6g"}))
    os.chmod(store, 0)
    chat = home / "chat.jsonl"
    chat.write_text("my key is Zq8mXw3pLr7tNv2bKc9dHs4fJy6g\n")
    try:
        done = _scrub(tmp_path, home, chat)
    finally:
        os.chmod(store, 0o600)
    assert done.returncode == 3 and "Zq8mXw3p" not in done.stdout


def test_reading_happens_as_the_account_and_never_raw():
    src = (ROOT / "scripts/pi/delfin_review.py").read_text()
    assert '[_RUNUSER, "-u", user, "--", *argv]' in src
    # By its full path: the child's PATH has no sbin (Debian keeps runuser there).
    assert review._RUNUSER.startswith("/") and review._RUNUSER.endswith("/runuser")
    assert '"-type", "f"' in src and "os.O_NOFOLLOW" in src
    assert '"cat"' not in src, "a chat is never read without the account's redaction"
    assert "scrub_secrets_certified" in src


def test_every_read_of_the_copy_is_logged_with_the_admins_login(tmp_path, monkeypatch, capsysbinary):
    root, log = tmp_path / "review", tmp_path / "access.log"
    _refresh(root, {"jan": {".delfin/agent_sessions": {"s.json": b'{"a":1}'}}}, ["jan"])
    monkeypatch.setattr(review, "REVIEW_ROOT", root)
    monkeypatch.setattr(review, "ACCESS_LOG", log)
    monkeypatch.setattr(review.os, "geteuid", lambda: 0)
    monkeypatch.setenv("SUDO_USER", "max")
    real_show, real_listing, real_log = review.show, review.listing, review.log_access
    monkeypatch.setattr(review, "show", lambda rel: real_show(rel, root))
    monkeypatch.setattr(review, "listing", lambda: real_listing(root))
    monkeypatch.setattr(review, "log_access", lambda action, target: real_log(action, target, log))
    assert review.main(["--list"]) == 0
    assert review.main(["--show", "jan/sessions/s.json"]) == 0
    assert capsysbinary.readouterr().out.endswith(b'{"a":1}')
    assert review.main(["--show", "../etc/passwd"]) == 2
    lines = log.read_text().splitlines()
    assert len(lines) == 3
    assert lines[0].split()[1:] == ["max", "list", "-"]
    assert lines[1].split()[1:] == ["max", "show", "jan/sessions/s.json"]
    assert lines[2].split()[1:] == ["max", "show-refused", "../etc/passwd"]
    assert stat.S_IMODE(log.stat().st_mode) == 0o600


def test_show_follows_no_link_in_the_copy(tmp_path):
    root = tmp_path / "review"
    (root / "jan").mkdir(parents=True)
    secret = tmp_path / "secret"
    secret.write_text("x")
    (root / "jan" / "s.json").symlink_to(secret)
    with pytest.raises(ValueError):
        review.show("jan/s.json", root)


def test_the_one_account_layout_is_reviewed_too(tmp_path, monkeypatch):
    """People mode: no accounts.conf, no delfin-people group; review.conf
    names the agent account and its people/ folders are copied."""
    me = pwd.getpwuid(os.getuid()).pw_name
    conf = tmp_path / "review.conf"
    conf.write_text(f"notice=x\nagent={me}\npython=/opt/x/.venv/bin/python\n")
    monkeypatch.setattr(review, "REVIEW_CONF", conf)
    monkeypatch.setattr(review, "ACCOUNTS_CONF", tmp_path / "absent.conf")
    monkeypatch.setattr(review, "PEOPLE_GROUP", "no-such-group-here")
    monkeypatch.setattr(review, "conf_value", lambda key, path=conf, _c=review.conf_value: _c(key, path))
    assert review.accounts() == [me]
    assert review.python() == "/opt/x/.venv/bin/python"
    homes = {me: {"people/anna/.delfin/agent_sessions": {"s.json": b"{}"},
                  "people/ben/.delfin/agent_service/sessions": {"a.jsonl": b"1\n"}}}
    summary, _ = _refresh(tmp_path / "r", homes, review.accounts())
    assert summary == {me: 2}
    assert (tmp_path / f"r/{me}/people-anna-sessions/s.json").exists()
    assert (tmp_path / f"r/{me}/people-ben-service/a.jsonl").exists()


def test_both_layouts_set_it_up():
    boot = (ROOT / "scripts/pi/pi_bootstrap.sh").read_text()
    assert 'review_python="$SHARED_ROOT/.venv/bin/python"' in boot
    assert 'review_python="$AGENT_HOME/delfin/.venv/bin/python"' in boot
    call = 'bash "$HERE/delfin_review_setup.sh" "$AGENT_USER" "$review_python"'
    assert call in boot
    # After the accounts-only block closes: both layouts reach it.
    assert boot.index(call) > boot.index('install_uv "$(dirname "$UV_SHARED")"')
    deploy = (ROOT / "scripts/pi/delfin_deploy.sh").read_text()
    assert 'bash "$LIB/delfin-review-setup" "$AGENT" "$ROOT/.venv/bin/python"' in deploy
    setup = (ROOT / "scripts/pi/delfin_review_setup.sh").read_text()
    assert "usermod" not in setup and "2750" not in setup


def test_the_setup_runs_and_writes_what_it_promises(tmp_path):
    """The setup script for real, its system paths moved into tmp_path."""
    text = (ROOT / "scripts/pi/delfin_review_setup.sh").read_text()
    for old in ("/usr/local/sbin", "/etc/delfin", "/var/lib/delfin-review", "/var/log/delfin-review.log",
                "/etc/systemd/system"):
        text = text.replace(old, str(tmp_path) + old)
    text = text.replace("[[ $EUID -eq 0 ]] ||", ": ||").replace("-o root -g root ", "")
    text = text.replace("chown -R -P root:root", ": ").replace("chown root:root", ": ")
    text = text.replace("systemctl", ": systemctl")
    for d in ("usr/local/sbin", "etc/systemd/system", "var/lib", "var/log"):
        (tmp_path / d).mkdir(parents=True, exist_ok=True)
    script = tmp_path / "setup.sh"
    script.write_text(text)
    (tmp_path / "delfin_review.py").write_text((ROOT / "scripts/pi/delfin_review.py").read_text())
    done = subprocess.run(["bash", str(script), "delfin", "/opt/delfin/.venv/bin/python"],
                          capture_output=True, text=True, timeout=60, cwd=tmp_path)
    assert done.returncode == 0, done.stderr
    conf = (tmp_path / "etc/delfin/review.conf").read_text()
    assert "agent=delfin\n" in conf and "python=/opt/delfin/.venv/bin/python\n" in conf
    assert "every read of it is logged" in conf
    assert stat.S_IMODE((tmp_path / "var/lib/delfin-review").stat().st_mode) == 0o700
    assert stat.S_IMODE((tmp_path / "var/log/delfin-review.log").stat().st_mode) == 0o600
    assert (tmp_path / "usr/local/sbin/delfin-review").is_file()
    bad = subprocess.run(["bash", str(script), "delfin", "python; rm -rf /"],
                         capture_output=True, text=True, timeout=60, cwd=tmp_path)
    assert bad.returncode != 0


def test_every_person_is_shown_the_notice(tmp_path):
    from delfin.dashboard import tab_settings
    conf = tmp_path / "review.conf"
    assert tab_settings.review_notice(str(conf)) == ""
    assert tab_settings._review_notice_html(str(conf)) == ""
    conf.write_text("# comment\nnotice=Admins read the <agent> chats.\nagent=delfin\n")
    assert tab_settings.review_notice(str(conf)) == "Admins read the <agent> chats."
    shown = tab_settings._review_notice_html(str(conf))
    assert "Admins read the &lt;agent&gt; chats." in shown


def test_the_files_of_one_folder_are_listed_as_show_takes_them(tmp_path, monkeypatch, capsys):
    """--list names only how many files an account holds; a reviewer needs
    their names to open one with --show."""
    root, log = tmp_path / "review", tmp_path / "access.log"
    _refresh(root, {"jan": {".delfin/agent_sessions": {"a.json": b"{}", "b.json": b'{"x":2}'}}}, ["jan"])
    monkeypatch.setattr(review, "REVIEW_ROOT", root)
    monkeypatch.setattr(review.os, "geteuid", lambda: 0)
    monkeypatch.setenv("SUDO_USER", "max")
    real_files, real_log = review.files_of, review.log_access
    monkeypatch.setattr(review, "files_of", lambda rel: real_files(rel, root))
    monkeypatch.setattr(review, "log_access", lambda action, target: real_log(action, target, log))
    assert review.main(["--list", "jan/sessions"]) == 0
    out = capsys.readouterr().out
    named = [line.split()[-1] for line in out.splitlines()]
    assert sorted(named) == ["jan/sessions/a.json", "jan/sessions/b.json"]
    for rel in named:
        review.show(rel, root)                      # each opens as listed
    assert review.main(["--list", "../etc"]) == 2
    assert review.main(["--list", "jan/sessions", "extra"]) == 2
    lines = log.read_text().splitlines()
    assert [ln.split()[1:] for ln in lines] == [["max", "list", "jan/sessions"],
                                               ["max", "list-refused", "../etc"]]


def test_listing_a_folder_follows_no_link(tmp_path):
    root = tmp_path / "review"
    (root / "jan").mkdir(parents=True)
    outside = tmp_path / "outside"
    outside.mkdir()
    (outside / "s.json").write_text("x")
    (root / "jan" / "sessions").symlink_to(outside)
    with pytest.raises(ValueError):
        review.files_of("jan/sessions", root)


def _setup_text(tmp_path) -> str:
    text = (ROOT / "scripts/pi/delfin_review_setup.sh").read_text()
    for old in ("/usr/local/sbin", "/etc/delfin", "/var/lib/delfin-review", "/var/log/delfin-review.log",
                "/etc/systemd/system", "/etc/sudoers.d"):
        text = text.replace(old, str(tmp_path) + old)
    text = text.replace("[[ $EUID -eq 0 ]] ||", ": ||").replace("-o root -g root ", "")
    text = text.replace("chown -R -P root:root", ": ").replace("chown root:root", ": ")
    text = text.replace("systemctl", ": systemctl").replace("visudo -cf", "test -f")
    for d in ("usr/local/sbin", "etc/systemd/system", "var/lib", "var/log"):
        (tmp_path / d).mkdir(parents=True, exist_ok=True)
    (tmp_path / "delfin_review.py").write_text((ROOT / "scripts/pi/delfin_review.py").read_text())
    return text


def test_the_admin_reads_without_its_password_and_nothing_else(tmp_path):
    """The rule names delfin-review's read verbs only, for the admin given,
    and sorts after the hardening's password rule: sudo takes the last
    match, and a reader rule before it never applied (the Pi, 2026-12-01)."""
    me = pwd.getpwuid(os.getuid()).pw_name
    script = tmp_path / "setup.sh"
    script.write_text(_setup_text(tmp_path))
    (tmp_path / "etc/sudoers.d").mkdir(parents=True)
    (tmp_path / "etc/sudoers.d/40-delfin-review-reader").write_text("old\n")
    done = subprocess.run(["bash", str(script), "delfin", "/opt/delfin/.venv/bin/python", me],
                          capture_output=True, text=True, timeout=60, cwd=tmp_path)
    assert done.returncode == 0, done.stderr
    rules = sorted(p.name for p in (tmp_path / "etc/sudoers.d").iterdir())
    assert rules == ["97-delfin-review-reader"], rules
    assert "97-delfin-review-reader" > "95-delfin-login-password"
    # The test moved the system paths into tmp_path; the rule names the real ones.
    rule = (tmp_path / "etc/sudoers.d/97-delfin-review-reader").read_text().replace(str(tmp_path), "")
    granted = [ln for ln in rule.splitlines() if ln and not ln.startswith("#")]
    assert granted == [
        "Cmnd_Alias DELFIN_REVIEW_READ = /usr/local/sbin/delfin-review --list, "
        "/usr/local/sbin/delfin-review --list *, /usr/local/sbin/delfin-review --show *, "
        '/usr/local/sbin/delfin-review ""',
        f"{me} ALL=(root) NOPASSWD: DELFIN_REVIEW_READ"]
    assert stat.S_IMODE((tmp_path / "etc/sudoers.d/97-delfin-review-reader").stat().st_mode) == 0o440


def test_without_an_admin_no_rule_is_written(tmp_path):
    script = tmp_path / "setup.sh"
    script.write_text(_setup_text(tmp_path))
    for admin in ([], ["root"]):
        done = subprocess.run(["bash", str(script), "delfin", "/opt/delfin/.venv/bin/python", *admin],
                              capture_output=True, text=True, timeout=60, cwd=tmp_path)
        assert done.returncode == 0, done.stderr
        assert not (tmp_path / "etc/sudoers.d/97-delfin-review-reader").exists()
    bad = subprocess.run(["bash", str(script), "delfin", "/opt/delfin/.venv/bin/python", "pi; id"],
                         capture_output=True, text=True, timeout=60, cwd=tmp_path)
    assert bad.returncode != 0


def test_the_deploy_and_the_bootstrap_name_the_admin():
    deploy = (ROOT / "scripts/pi/delfin_deploy.sh").read_text()
    assert 'bash "$LIB/delfin-review-setup" "$AGENT" "$ROOT/.venv/bin/python" "${SUDO_USER:-}"' in deploy
    boot = (ROOT / "scripts/pi/pi_bootstrap.sh").read_text()
    assert 'bash "$HERE/delfin_review_setup.sh" "$AGENT_USER" "$review_python" "$LOGIN_USER"' in boot
