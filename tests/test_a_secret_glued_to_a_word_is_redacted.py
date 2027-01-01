"""A credential glued to a word is redacted like a free-standing one.

Measured on the base of this branch (f2394b4b4): ``tool_ghp_<36>`` came
back from ``scrub_secrets`` unchanged. The GitHub, AWS, Slack and provider
rules asked for ``\\b`` on both sides, and a word character on both sides
(``_ghp``, ``cAKIA``, ``éghp``, ``..._x``) is no word boundary; the JWT and
GitLab rules started only where a base64url run starts, so ``x_eyJ...`` and
``a-glpat-...`` were missed; the URL-password rule wanted the scheme to
start at a word boundary, so ``x_https://u:pw@h`` was missed; and a Slack
or LiteLLM token followed by a word character was cut at its last inner
``-``, the rest left in the text. ASIA (the temporary AWS key id) had no
rule. On the base 143 of the cases below fail: 127 glued tokens, 12 glued
URL passwords, 4 token tails.

``sk-``, ``AIza`` and ``hf_`` behind a LETTER stay unmatched, on purpose:
``task-``, ``disk-``, ``risk-`` end in ``sk-`` and a kebab-case run behind
them is ordinary text. The limit rests on such text, not on a count: the
repository's own files give no new hit with or without it.

Every token here is assembled from pieces so this file holds no literal
credential shape.
"""
from __future__ import annotations

import random
import re
import time

import pytest

from delfin.agent import output_guard as og

_B62 = "aB3dE5fG7hJ9kL1mN2pQ4rS6tU8vW0xY1zA3"   # 36 characters, mixed

TOKENS = {
    "ghp": "gh" + "p_" + _B62, "gho": "gh" + "o_" + _B62,
    "ghs": "gh" + "s_" + _B62, "ghu": "gh" + "u_" + _B62,
    "ghr": "gh" + "r_" + _B62,
    "github_pat": "github" + "_pat_11ABCDEFG0aB3dE5fG7h_" + _B62,
    "akia": "AK" + "IAIOSFODNN7EXAMPL3", "asia": "AS" + "IAIOSFODNN7EXAMPL3",
    "sk-ant": "sk" + "-ant-api03-" + _B62, "sk-proj": "sk" + "-proj-" + _B62,
    "sk": "sk" + "-" + _B62 + "QwErTy12", "sk-litellm": "sk" + "-aB3dE5fG7hJ9kL1mN2pQ4",
    "aiza": "AI" + "zaSyD3fG7hJ9kL1mN2pQ4rS6tU8vW0xY1zA3b",
    "hf": "hf" + "_" + _B62,
    "xoxb": "xo" + "xb-1234567890-0987654321-aB3dE5fG7hJ9kL1mN2pQ4rS6",
    "jwt": ("ey" + "JhbGciOiJIUzI1NiJ9.ey" + "JzdWIiOiIxMjM0NTY3ODkwIn0."
            "dBjftJeZ4CVPmB92K27uhbUJU1p1r_wW1gFWFOEjXk"),
    "glpat": "gl" + "pat-aB3dE5fG7hJ9kL1mN2pQ4r",
}
#: Shapes that may not follow a letter (see the module docstring).
_NOT_BEHIND_A_LETTER = {"sk", "sk-litellm", "aiza", "hf"}

PREFIXES = {"x_": "x_", "tool_": "tool_", "abc": "abc", "digit": "9",
            "quoted": '"x"', "eq": "=", "slash": "/", "e-acute": "é",
            "cyrillic": "ключ", "cjk": "鍵", "dot": "a.", "dash": "a-"}
SUFFIXES = {"_x": "_x", "abc": "abc", "e-acute": "é", "-x": "-x", "dot": ".",
            "quote": '"'}
_LETTERS = {"abc", "e-acute", "cyrillic", "cjk"}


def _leaked(token: str, out: str) -> bool:
    return any(token[i:i + 16] in out for i in range(len(token) - 15))


def _cases():
    for shape, token in TOKENS.items():
        yield shape, "", "", token
        for name, pre in PREFIXES.items():
            if shape in _NOT_BEHIND_A_LETTER and name in _LETTERS:
                continue
            yield shape, pre, "", token
        for name, suf in SUFFIXES.items():
            yield shape, "", suf, token


@pytest.mark.parametrize("shape,pre,suf,token", list(_cases()))
def test_a_glued_token_is_redacted(shape, pre, suf, token):
    out = og.scrub_secrets(f"out: {pre}{token}{suf} end", exact_values=())
    assert not _leaked(token, out), out


@pytest.mark.parametrize("pre", ["x_", "tool_", "9", "é", "abc", "=", '"'])
@pytest.mark.parametrize("suf", ["", "_x", "é"])
def test_a_glued_url_password_is_redacted(pre, suf):
    out = og.scrub_secrets(f"clone {pre}https://alice:pa55Word9@example.org{suf}/ ok",
                           exact_values=())
    assert "pa55Word9" not in out and "[redacted:url-password]" in out, out


@pytest.mark.parametrize("letters", ["abc", "é", "ключ", "鍵", "Gdańsk"])
@pytest.mark.parametrize("shape", sorted(_NOT_BEHIND_A_LETTER))
def test_a_provider_key_behind_a_letter_is_left(shape, letters):
    """The deliberate limit: a letter, of any script, before
    ``sk-``/``AIza``/``hf_``."""
    token = TOKENS[shape]
    assert og._PROVIDER_API_KEY.search(letters + token) is None


@pytest.mark.parametrize("letters", ["abc", "é", "ключ", "Gdańsk", "task", "disk"])
@pytest.mark.parametrize("shape", ["sk-ant", "sk-proj"])
def test_an_anthropic_or_project_key_behind_a_letter_is_redacted(shape, letters):
    """The limit is for the bare ``sk-``: ``task-``/``disk-`` + a kebab run is
    prose, ``sk-ant-``/``sk-proj-`` + 16 is not (no hit behind a letter in the
    repository's files or in 6476 member logs). RED with the lookbehind over
    every alternative: ``mykeysk-ant-...`` came back whole."""
    token = TOKENS[shape]
    out = og.scrub_secrets(f"out: {letters}{token} end", exact_values=())
    assert not _leaked(token, out), out


@pytest.mark.parametrize("pre", ["", "x", "ab", "é", "7", "_"])
@pytest.mark.parametrize("shape", ["sk-ant", "sk-proj", "sk", "sk-litellm", "aiza", "hf"])
def test_the_branch_gate_finds_a_provider_key_decoded_behind_a_letter(shape, pre):
    """``land._shape_kind`` searches DECODED blobs with the leading word
    boundary dropped, because the encoder decides what sits in front of the
    key. The not-after-a-letter lookbehind is a leading anchor of the same
    kind and must be dropped there too. RED without that: base64 of
    ``"x" + sk-...`` was refused on the base and passed on this branch."""
    import base64
    from delfin.agent.swarm import land
    blob = base64.b64encode((pre + TOKENS[shape] + " ").encode()).decode()
    assert land._shape_kind("note " + blob + " end") == "provider-api-key"


@pytest.mark.parametrize("text", [
    "the task-queue-for-the-worker-pool-name runs",
    "see disk-usage-of-the-scratch-volume-today",
    "a risk-assessment-for-the-new-reactor-design",
    "ASIA PACIFIC REGIONAL OFFICE",
    "ASIAPACIFICREGIONALOFFICES",          # 26 upper-case letters: too long
    "the highs_and_lows of it",
    "laughs_" + "aloud",
    "path/to/thighs_x.png",
    "xoxo- hugs",
    "eyJhbGciOiJIUzI1NiJ9 alone",           # a header with no payload
    "c://no-password-here@host",
    "10://u:pa55word9@h",                   # a scheme with no letter
    "x_ey" + "Jab.ey" + "JzdWIiOiIxMjM0.sig",   # a header of two characters
])
def test_prose_near_a_shape_is_left(text):
    assert og.scrub_secrets(text, exact_values=()) == text


# -- linear in the text -------------------------------------------------------

def _best_of(fn, n=3) -> float:
    best = float("inf")
    for _ in range(n):
        t = time.perf_counter()
        fn()
        best = min(best, time.perf_counter() - t)
    return best


_LINEAR = {
    "_AWS_ACCESS_KEY": ["AKIA", "ASIA", "AKIA0", "A"],
    "_GITHUB_TOKEN": ["gh" + "p_", "github" + "_pat_", "gh" + "p_a", "g"],
    "_SLACK_TOKEN": ["xo" + "xb-", "xo" + "xb-1"],
    "_GITLAB_TOKEN": ["gl" + "pat-", "gl" + "pat-a", "gl"],
    "_JWT": ["ey" + "J-", "ey" + "J_", "x_ey" + "J", "ey" + "Jaaaaaaaa.", "e"],
    "_PROVIDER_API_KEY": ["sk" + "-", "sk" + "-ant-", "_sk" + "-a", "AI" + "za",
                          "hf" + "_", "9sk" + "-aaaaaaaaaaaaaaaaaaaa"],
    "_URL_PASSWORD": ["a.", "_a", "1a", "a1://u:", "é1", "a://u:[redacted:",
                      "a:\\/\\/u:", "a://u:p@", "@", "@a", "@a\""],
    "_URL_USER_TOKEN": ["a.", "a1", "a://", "a:\\/\\/", "a://aB3dE5fG7hJ9kL1m"],
    "_SCHEMELESS_PASSWORD": ["a:", "a=", " a:b@", "@", "@x", "=a", "a.", "u:p@[:",
                             "u:p@h;", "a:=b"],
    "_REST_OF_A_TOKEN:url-password": ["[redacted:url-password]@a",
                                      "[redacted:url-password]@"],
    "_REST_OF_A_TOKEN:slack-token": ["[redacted:slack-token]", "[redacted:slack-token]-"],
    "_REST_OF_A_TOKEN:provider-api-key": ["[redacted:provider-api-key]_"],
}


def _pattern(name):
    name, _, key = name.partition(":")
    found = getattr(og, name)
    return found[key] if key else found


@pytest.mark.parametrize("name,motif", [(n, m) for n, ms in _LINEAR.items()
                                        for m in ms])
def test_every_changed_rule_is_linear_at_400_kb(name, motif):
    pattern = _pattern(name)
    small = (motif * (100 * 1024 // len(motif) + 1))[:100 * 1024]
    large = (motif * (400 * 1024 // len(motif) + 1))[:400 * 1024]
    t_small = _best_of(lambda: sum(1 for _ in pattern.finditer(small)))
    t_large = _best_of(lambda: sum(1 for _ in pattern.finditer(large)))
    assert t_large < 2.0, f"400 KB of {motif!r}: {t_large:.2f} s"
    assert t_large < 10 * max(t_small, 2e-3), (t_small, t_large)


# -- a superset of the base's matches -----------------------------------------

#: The base's spellings (f2394b4b4), kept here to prove that nothing they
#: matched is lost.
_BASE = {
    "_AWS_ACCESS_KEY": r"\bAKIA[0-9A-Z]{16}\b",
    "_GITHUB_TOKEN": r"\b(?:gh[pousr]_[A-Za-z0-9]{20,}|github_pat_[A-Za-z0-9_]{20,})\b",
    "_SLACK_TOKEN": r"\bxox[bpars]-[A-Za-z0-9\-]{10,}\b",
    "_GITLAB_TOKEN": r"(?<![A-Za-z0-9_\-])gl(?:pat|dt|rt|ptt|soat|ft|cbt|imt)-[A-Za-z0-9_\-]{20,}",
    "_JWT": r"(?<![A-Za-z0-9_\-])eyJ[A-Za-z0-9_\-]{8,}\.eyJ[A-Za-z0-9_\-]{8,}\.[A-Za-z0-9_\-]*",
    "_PROVIDER_API_KEY": (r"\b(?:sk-ant-[A-Za-z0-9\-_]{16,}|sk-proj-[A-Za-z0-9\-_]{16,}"
                          r"|sk-[A-Za-z0-9]{32,}|sk-[A-Za-z0-9_\-]{20,31}"
                          r"|AIza[0-9A-Za-z\-_]{30,}|hf_[A-Za-z0-9]{20,})\b"),
    "_URL_PASSWORD": (r"(?i)(?<![a-z0-9+.\-])(?=\b[a-z]|[a-z0-9+.\-]*?[+.\-][a-z])"
                      r"[a-z0-9+.\-]*://[^/\s:@]+:([^@\s/]{3,})@"),
}
_PIECES = ["gh" + "p_", "gh" + "s_", "github" + "_pat_", "AK" + "IA", "xo" + "xb-",
           "gl" + "pat-", "ey" + "J", ".ey" + "J", "sk" + "-", "sk" + "-ant-",
           "sk" + "-proj-", "AI" + "za", "hf" + "_", "https", "://", "u:pw", "@h",
           "_", "-", ".", "/", " ", "\n", "é", "=", ":", "@", "x", "Q", "7", "Ab9",
           "aB3dE5fG7hJ9", "ZZZZ0000", "kL1mN2pQ4rS6tU8v"]


def _covered(pattern, text, group):
    out = set()
    for m in pattern.finditer(text):
        out.update(range(*m.span(group)))
    return out


@pytest.mark.parametrize("name", sorted(_BASE))
def test_the_new_rule_matches_everything_the_base_matched(name):
    """Seeded differential fuzz, 4000 texts per rule; the PR ran 200,000."""
    rng = random.Random(name)
    new, old = getattr(og, name), re.compile(_BASE[name])
    group = 1 if name == "_URL_PASSWORD" else 0
    for _ in range(4000):
        text = "".join(rng.choice(_PIECES) for _ in range(rng.randint(1, 24)))
        lost = _covered(old, text, group) - _covered(new, text, group)
        assert not lost, (text, sorted(lost))


def _masked(checks, text):
    """The redacted positions of ``text`` under ``checks``: each redaction
    is NULs of the matched length, so positions stay comparable."""
    for pattern, _kind, group, validate in checks:
        def repl(m, group=group, validate=validate):
            whole = m.group(0)
            if group == 0:
                return "\0" * len(whole)
            value = m.group(group)
            if validate == "password":
                if not og._plausible_password(value):
                    return whole
            elif validate and not og._plausible_secret(value):
                return whole
            s, e = m.span(group)
            b = m.start(0)
            return whole[:s - b] + "\0" * (e - s) + whole[e - b:]
        text = pattern.sub(repl, text)
    return {i for i, ch in enumerate(text) if ch == "\0"}


def _base_checks():
    """The base's pipeline: its 13 passes, the seven changed shapes in their
    base spelling."""
    by_kind = {"aws-access-key": "_AWS_ACCESS_KEY", "github-token": "_GITHUB_TOKEN",
               "slack-token": "_SLACK_TOKEN", "provider-api-key": "_PROVIDER_API_KEY",
               "url-password": "_URL_PASSWORD", "gitlab-token": "_GITLAB_TOKEN",
               "jwt": "_JWT"}
    out = []
    for pattern, kind, group, validate in og._SECRET_CHECKS[:13]:
        if kind in by_kind:
            pattern = re.compile(_BASE[by_kind[kind]])
        out.append((pattern, kind, group, validate))
    assert [k for _, k, _, _ in out] == [
        "private-key", "private-key", "aws-access-key", "github-token",
        "slack-token", "provider-api-key", "bearer-token",
        "credential-assignment", "url-password", "netrc-password",
        "gitlab-token", "jwt", "password"]
    return out


def test_the_scan_redacts_everything_the_base_scan_redacted():
    """The whole pipeline, not one rule: a glued match taken in an early
    pass must not cut a wider match of a later one. RED with the in-a-word
    forms in the base's places (``token=abcxoxp-...`` kept ``abc``)."""
    rng = random.Random(1708)
    base = _base_checks()
    # Found by the fuzz with the in-a-word forms in the base's places.
    for text in ["token=abcxo" + "xp-1234567890abcdef", "pwd:gh" + "p_" + _B62 + "_rest9",
                 "Bearer abc" + "AKIA" + "IOSFODNN7EXAMPL3" + "xyz123"]:
        lost = _masked(base, text) - _masked(og._SECRET_CHECKS, text)
        assert not lost, (text, sorted(lost))
    pieces = _PIECES + ["token=", "password=", "Bearer ", "pwd:", "\"", "+",
                        "a1B2c3D4e5F6g7H8i9J0"]
    for _ in range(4000):
        text = "".join(rng.choice(pieces) if rng.random() < .8
                       else chr(rng.randint(32, 0x450))
                       for _ in range(rng.randint(1, 30)))
        lost = _masked(base, text) - _masked(og._SECRET_CHECKS, text)
        assert not lost, (text, sorted(lost))


def test_a_word_start_token_keeps_its_kind():
    """A token at a word start is taken by the pass that took it before."""
    findings: list = []
    og._redact_secrets("Bearer " + TOKENS["jwt"] + " and token=" + TOKENS["ghp"]
                       + " at https://alice:pa55Word9@example.org/", findings)
    # Once each: the in-a-word forms that run after them take nothing twice.
    assert [f["detail"] for f in findings] == ["github-token", "bearer-token",
                                               "url-password"]


@pytest.mark.parametrize("shape,tail,gone", [
    ("xoxb", "_x", "rS6"), ("xoxb", "é", "rS6"),
    ("sk-litellm", "-abcdefghij_klé", "_kl"),
    ("sk-litellm", "-abcdefghij_x", "abcdefghij")])
def test_the_rest_of_a_token_cut_at_an_inner_dash_is_redacted(shape, tail, gone):
    """RED on the base: the old ``\\b`` at the end backed up to the last
    inner ``-`` and left the rest of the token behind."""
    out = og.scrub_secrets(f"out: {TOKENS[shape]}{tail} end", exact_values=())
    assert out.count("[redacted:") == 1 and gone not in out, out


def test_the_first_passes_are_the_base_spellings():
    """What makes the whole-pipeline superset hold by construction: the
    passes in the base's places are the base's rules, character for
    character; only the passes after them are new."""
    names = {"aws-access-key": "_AWS_ACCESS_KEY", "github-token": "_GITHUB_TOKEN",
             "slack-token": "_SLACK_TOKEN", "provider-api-key": "_PROVIDER_API_KEY",
             "url-password": "_URL_PASSWORD", "gitlab-token": "_GITLAB_TOKEN",
             "jwt": "_JWT"}
    assert {k: p.pattern for k, p in og._AT_A_BOUNDARY.items()} == {
        k: _BASE[n] for k, n in names.items()}
