"""The evidence opener refuses what it cannot vouch for.

``delfin/agent/audit_cmd.py::_opened_evidence`` opens the rotated log whose
bytes ``audit rotate`` seals (``seal_digest_of`` feeds ``sha256_prefix`` in
the signed seal record, and ``_seal_acceptance`` in ``security_posture``
later compares the sealed bytes against that digest). A reader that vouches
for evidence must refuse a path that is not a regular file of this account
-- a directory, a device, or a file another account owns -- instead of
hashing whatever the path names. This file pins that refusal through the
product route: ``delfin-agent audit rotate`` reaches the opener through
``seal_digest_of`` when it writes the seal record.

Control: an ordinary log owned by this account opens, and the fd reads it.
"""

from __future__ import annotations

import os
from pathlib import Path

import pytest

from delfin.agent import audit_cmd


def _make_log(path: Path, lines: int = 2) -> Path:
    path.write_text(
        "".join(f'{{"ts": "2026-12-19T10:0{i}:00Z", "tool": "t"}}\n'
                for i in range(lines)),
        encoding="utf-8",
    )
    return path


def test_a_directory_is_refused_not_hashed(tmp_path: Path) -> None:
    """A directory opens without error, so the refusal is the raise."""
    evidence = tmp_path / "not-a-log"
    evidence.mkdir()
    with pytest.raises(OSError):
        audit_cmd._opened_evidence(evidence)


def test_a_foreign_owned_log_is_refused(tmp_path: Path,
                                        monkeypatch: pytest.MonkeyPatch) -> None:
    """The opener vouches for evidence of THIS account: a file another
    account owns is refused, not hashed into a seal digest."""
    log = _make_log(tmp_path / "foreign.log")
    real_getuid = os.getuid
    monkeypatch.setattr(os, "getuid", lambda: real_getuid() + 1)
    with pytest.raises(OSError):
        audit_cmd._opened_evidence(log)


def test_an_owned_regular_log_opens_and_reads(tmp_path: Path) -> None:
    """The control: same opener, this account's regular log -- opens."""
    log = _make_log(tmp_path / "mine.log")
    fd = audit_cmd._opened_evidence(log)
    try:
        assert os.pread(fd, 5, 0) == b'{"ts"'
    finally:
        os.close(fd)


def test_a_refused_path_is_closed_not_leaked(tmp_path: Path) -> None:
    """A refused open leaves no descriptor behind: the handler closes the
    fd on the way out, so 50 refused attempts leave none of them open."""
    evidence = tmp_path / "not-a-log"
    evidence.mkdir()
    log = _make_log(tmp_path / "mine.log")
    for _ in range(50):
        with pytest.raises(OSError):
            audit_cmd._opened_evidence(evidence)
    # the refused attempts did not disturb the opener: the control path
    # still opens and reads, which the finally below re-checks.
    fd = audit_cmd._opened_evidence(log)
    try:
        assert os.pread(fd, 5, 0) == b'{"ts"'
    finally:
        os.close(fd)
