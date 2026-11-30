"""The Pi's admin keeps a read-only copy of every person's agent chats.

With an account per person, homes are closed; the box is run to learn from
its agent, so delfin-review copies the chats (and only them) to one place
the admin's group reads. Held here: what is copied and where, that root
takes only plain names it listed as the account, that an unchanged file is
not read again, that a deleted chat stays in the copy, the permissions of
the copy, the deploy's setup, and the notice every person sees.
"""
from __future__ import annotations

import importlib.util
import os
import stat
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("delfin_review", ROOT / "scripts/pi/delfin_review.py")
review = importlib.util.module_from_spec(spec)
spec.loader.exec_module(review)


def _fs(homes: dict):
    """A lister and reader over plain dicts {user: {folder: {name: bytes}}},
    recording every read, standing in for runuser find/cat."""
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
        return homes[user][folder][name]
    return lister, dir_lister, reader, reads


def _refresh(root, homes, users):
    lister, dir_lister, reader, reads = _fs(homes)
    summary = review.refresh(root, users=users, lister=lister, dir_lister=dir_lister,
                             reader=reader, gid=os.getgid())
    return summary, reads


def test_every_kind_of_chat_lands_under_its_account(tmp_path, monkeypatch):
    monkeypatch.setattr(review.os, "chown", lambda *a: None)
    monkeypatch.setattr(review.os, "fchown", lambda *a: None)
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
    # Root's copy: files 0640, directories 2750 (the review group reads).
    assert stat.S_IMODE((root / "silvia/service/a1.jsonl").stat().st_mode) == 0o640
    assert stat.S_IMODE((root / "silvia/service").stat().st_mode) == 0o2750


def test_only_plain_names_are_read_and_unchanged_files_are_not_read_again(tmp_path, monkeypatch):
    monkeypatch.setattr(review.os, "chown", lambda *a: None)
    monkeypatch.setattr(review.os, "fchown", lambda *a: None)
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
    monkeypatch.setattr(review.os, "chown", lambda *a: None)
    monkeypatch.setattr(review.os, "fchown", lambda *a: None)
    monkeypatch.setattr(review, "MAX_BYTES", 4)
    homes = {"jan": {".delfin/agent_service/sessions": {"big.jsonl": b"12345", "s.jsonl": b"1"}}}
    _refresh(tmp_path / "r", homes, ["jan"])
    assert sorted(p.name for p in (tmp_path / "r/jan/service").iterdir()) == ["s.jsonl"]


def test_the_copy_is_never_written_through_a_link(tmp_path, monkeypatch):
    monkeypatch.setattr(review.os, "chown", lambda *a: None)
    monkeypatch.setattr(review.os, "fchown", lambda *a: None)
    root = tmp_path / "r"
    (root / "jan").mkdir(parents=True)
    target = tmp_path / "elsewhere"
    target.mkdir()
    (root / "jan" / "service").symlink_to(target)
    homes = {"jan": {".delfin/agent_service/sessions": {"s.jsonl": b"1"}}}
    with pytest.raises(RuntimeError, match="link"):
        _refresh(root, homes, ["jan"])
    assert list(target.iterdir()) == []


def test_reading_happens_as_the_account_with_find_and_cat():
    src = (ROOT / "scripts/pi/delfin_review.py").read_text()
    assert '["runuser", "-u", user, "--", *argv]' in src
    assert '"-type", "f"' in src and '"cat", "--"' in src
    assert "os.O_NOFOLLOW" in src


def test_the_deploy_sets_it_up_for_the_admin():
    deploy = (ROOT / "scripts/pi/delfin_deploy.sh").read_text()
    assert "review_setup" in deploy
    assert "install -d -m 2750 -o root -g delfin-review /var/lib/delfin-review" in deploy
    assert 'usermod -aG delfin-review "$admin"' in deploy
    assert "OnUnitActiveSec=1h" in deploy and "enable --now delfin-review.timer" in deploy
    assert "notice=" in deploy


def test_every_person_is_shown_the_notice(tmp_path):
    from delfin.dashboard import tab_settings
    conf = tmp_path / "review.conf"
    assert tab_settings.review_notice(str(conf)) == ""
    assert tab_settings._review_notice_html(str(conf)) == ""
    conf.write_text("# comment\nnotice=Admins read the <agent> chats.\n")
    assert tab_settings.review_notice(str(conf)) == "Admins read the <agent> chats."
    shown = tab_settings._review_notice_html(str(conf))
    assert "Admins read the &lt;agent&gt; chats." in shown
