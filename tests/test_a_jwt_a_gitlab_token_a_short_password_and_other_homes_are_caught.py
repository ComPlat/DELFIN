"""Six shapes the shared scrubber and home-path reader let through.

Measured on origin/main (b4221fd62), each one came back untouched:

* ``output_guard.scrub_secrets`` (the one shape scan every kept or passed-on
  text goes through): a bare JSON Web Token (``Authorization eyJ...``, no
  ``Bearer``), a GitLab token (``glpat-...``), and a password shorter than
  the assignment rule's 16 characters (``password=hunter2x``,
  ``passwd: S3cr3t!``, ``pwd=Tr0ub4dor&3``);
* ``output_guard.home_paths_in`` (the identity reader of the commit and PR
  texts, the search query, the knowledge check and the bundle redactor): a
  Windows home ``C:\\Users\\<name>``, the shell's ``~<name>/`` and a home
  path percent-encoded in a URL (``%2Fhome%2F<name>``).

Precision, measured over the repository's own tracked text (7,925 files,
line by line, origin/main b4221fd62): the new password rule fires 14 times,
every one a planted test secret, 0 on code or prose; the JWT and GitLab
rules fire 0 times; the new home shapes find 21 named ``~<name>/`` paths
(Pi account docs and test samples), 0 on prose. The 514 ``/home/`` hits and
every earlier kind's counts are unchanged. The controls below are the
shapes that tuned it.

Samples are assembled from parts so this file carries none of the shapes
``scripts/secret_guard.py`` guards.
"""
from __future__ import annotations

import pytest

from delfin.agent import output_guard as OG

_JWT = ("eyJ" + "hbGciOiJIUzI1NiIsInR5cCI6IkpXVCJ9" + "."
        + "eyJ" + "zdWIiOiIxMjM0NTY3ODkwIn0" + "." + "SflKxwRJSMeKKF2QT4fwpMeJf36")
_GLPAT = "gl" + "pat-" + "Ab1Cd2Ef3Gh4Ij5Kl6Mn"


def _scrub(text: str) -> str:
    return OG.scrub_secrets(text, exact_values=())


@pytest.mark.parametrize("text,secret,kind", [
    (f"Authorization {_JWT}", _JWT, "jwt"),
    (f"cookie session={_JWT[:40]}", None, None),            # one part: not a token
    (f"set-cookie: id={_JWT}; Path=/", _JWT, "jwt"),
    # Caught on main already, by the URL-password and assignment rules:
    (f"remote https://oauth2:{_GLPAT}@gitlab.example.org/x.git", _GLPAT, None),
    (f"export CI_TOKEN={_GLPAT}", _GLPAT, None),
    (f"the token {_GLPAT} leaked", _GLPAT, "gitlab-token"),
    ("password=hunter2x", "hunter2x", "password"),
    ("passwd: S3cr3t!", "S3cr3t!", "password"),
    ("pwd=Tr0ub4dor&3", "Tr0ub4dor&3", "password"),
    ("db password = 'p4ssW0rd9'", "p4ssW0rd9", "password"),
    ('{"user": "edge", "password": "s3cr3t"}', "s3cr3t", "password"),
    ("password: Hunter2", "Hunter2", "password"),
    ("password=!Hunter", "!Hunter", "password"),
])
def test_each_shape_is_redacted(text, secret, kind):
    out = _scrub(text)
    if secret is None:
        assert out == text, out
        return
    assert secret not in out, out
    if kind:
        assert f"[redacted:{kind}]" in out, out


@pytest.mark.parametrize("text", [
    "PWD=/work/run3",
    "pwd: ~/project",
    "password=args.password",
    "password=self._password",
    "requires_password=requires_password,",
    '"password": OTHER_SECRET',
    '"password": "string?"',
    "password: ${DB_PASSWORD}",
    "password=$PGPASS",
    "password: <your password>",
    "password=None",
    "password = getpass.getpass()",
    "password: ********",
    "password=changeme",
    "password: required",
    "password: Optional[str] = None",
    "password: Example",
    # Identifiers and type names in code a tool result shows (measured on
    # pydantic, SQLAlchemy, jupyter_server and a notebook bundle: 16 of
    # the 17 hits of the first version of the rule there were these).
    "    password: SecretStr = Field(...)",
    "password: Defaults = None",
    "password = Unicode(config=True)",
    "  password: newPassword,",
    "const user = { password: hashedPw };",
    "login(username=name, password=userInput)",
    "q.password=escapeHtml(pw)",
    "PWD=Documents",
    "password: !vault |",
    "the pwd command prints the directory",
    "the eyJ prefix marks base64 JSON",
])
def test_what_names_a_password_is_left_alone(text):
    assert _scrub(text) == text


def test_the_earlier_kinds_keep_their_names():
    """The new rules run after the old ones: a ``Bearer eyJ...`` stays a
    bearer-token and ``token=eyJ...`` a credential assignment."""
    assert "Bearer [redacted:bearer-token]" in _scrub(f"Authorization: Bearer {_JWT}")
    assert "[redacted:credential-assignment]" in _scrub(f"token: {_JWT}")
    findings = []
    OG._redact_secrets("password=hunter2-hunter2-hunter2", findings)
    assert [f["detail"] for f in findings] == ["credential-assignment"]


@pytest.mark.parametrize("text,hit", [
    (r"C:\Users\alice\project\x.py", r"C:\Users\alice\project\x.py"),
    ("C:\\\\Users\\\\alice\\\\x.py", "C:\\\\Users\\\\alice\\\\x.py"),
    ("d:/Users/alice/x", "d:/Users/alice/x"),
    ("cd ~alice/project/run", "~alice/project/run"),
    ("https://x.example/?p=%2Fhome%2Falice%2Frun", "%2Fhome%2Falice%2Frun"),
    ("u=%2fUsers%2falice", "%2fUsers%2falice"),
])
def test_other_home_spellings_are_found(text, hit):
    assert OG.home_paths_in(text) == [hit]


@pytest.mark.parametrize("text", [
    "cd ~/project",
    "costs ~chars/4. per token",
    "a ~5/10 score",
    r"C:\Users\... is the Windows profile folder",
    "path%2Fto%2Ffile",
    "approx~alice",
    "name~bob/x",
])
def test_what_names_nobody_is_not_a_home(text):
    assert OG.home_paths_in(text) == []


def test_the_bundle_redactor_removes_them(monkeypatch):
    """The redactor the bundles use, end to end (identity lookup stubbed)."""
    from delfin import repro_bundle
    from delfin.agent import api_client
    monkeypatch.setattr(api_client, "_identity_for_commit_texts",
                        lambda: {"home": "", "account": "", "host": ""})
    out = repro_bundle.redact_for_bundle(
        f"ran in C:\\Users\\alice\\w with password=hunter2x and {_JWT}")
    for leaked in ("alice", "hunter2x", _JWT):
        assert leaked not in out, out
