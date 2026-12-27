"""A user-wide kill is refused in every spelling the kill programs accept.

``killall -u NAME`` and ``pkill -u NAME`` end every process a person owns;
the shell deny list refuses them before any approval is asked. Only the short
spellings were covered: ``killall --user me`` (psmisc) and ``pkill --euid me``
(procps) matched no pattern and fell through to the ordinary gate (measured on
origin/main 892d55cc1: ``matches_bash_deny`` returned None for both while
``killall -u me`` was refused). getopt also takes an unambiguous prefix of a
long option (``--us``, ``--eu``) and a short option inside a cluster or with
its value attached (``-qu me``, ``-uroot``): each was checked on this host's
binaries with a user that does not exist, which both programs looked up.
"""
from __future__ import annotations

import pytest

from delfin.agent.api_client import KitToolPermissions


@pytest.fixture
def perms(tmp_path):
    return KitToolPermissions(workspace=str(tmp_path))


#: Refused before this change: a new pattern must keep refusing all of them.
ALREADY_REFUSED = [
    "killall -u me",
    "killall -q -u me firefox",
    "pkill -u me",
    "pkill -U me",
    "pkill --uid me",
    "pkill -KILL -u me",
]

#: Allowed through the deny tier before this change, each a user-wide kill.
LONG_AND_CLUSTERED = [
    "killall --user me",
    "killall --user=me",
    "killall --us me",
    "killall --u me",
    "killall -qu me",
    "killall -ume",
    "pkill --euid me",
    "pkill --euid=me",
    "pkill --eu me",
    "pkill --ui me",
    "pkill -fu me",
    "pkill -uroot",
    "pkill -fUroot python",
    "cd /tmp && pkill --euid me",
]

#: Not user-wide: a signal name or a process name. The deny tier leaves them
#: to the ordinary gate, before and after.
NOT_USER_WIDE = [
    "pkill -HUP nginx",
    "pkill -USR1 worker",
    "pkill -f uvicorn",
    "pkill -x python3",
    "pkill --signal HUP nginx",
    "pkill --exact worker",
    "killall -HUP nginx",
    "killall -USR1 worker",
    "killall --quiet worker",
]


@pytest.mark.parametrize("cmd", ALREADY_REFUSED)
def test_the_short_spellings_stay_refused(perms, cmd):
    assert perms.matches_bash_deny(cmd) is not None, cmd


@pytest.mark.parametrize("cmd", LONG_AND_CLUSTERED)
def test_a_long_prefixed_or_clustered_user_option_is_refused(perms, cmd):
    assert perms.matches_bash_deny(cmd) is not None, cmd


@pytest.mark.parametrize("cmd", NOT_USER_WIDE)
def test_a_signal_or_process_name_is_left_to_the_ordinary_gate(perms, cmd):
    assert perms.matches_bash_deny(cmd) is None, cmd
