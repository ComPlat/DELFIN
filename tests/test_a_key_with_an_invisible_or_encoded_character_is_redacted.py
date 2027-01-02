"""A key with an invisible, a compatibility or an encoded character inside
it is redacted like the plain key.

Measured on the base of this branch (sec/scrub-glued): ``scrub_secrets``
returned ``gh<U+200B>p_<36>`` and ``ghp_<12><U+200B><24>`` unchanged, and
cut ``ghp_<25><U+200B><11>`` after the 25, leaving the last eleven
characters; the same for U+2060, U+FEFF and every other format character
(category Cf), the soft hyphen U+00AD (also Cf), a key written in fullwidth
letters (``ｇｈｐ＿...``, which NFKC folds to the key) and a key whose ``_`` or
``-`` is URL-encoded (``ghp%5F...``, ``sk%2Dant%2D...``). Every shape rule
stops at the first character outside its alphabet, and none of these is in
one. A person, a terminal or a URL decoder reads each of them as the key.

The folded passes match the shapes on a view of the text with format
characters dropped, every other character in its NFKC form and ``%5F`` /
``%2D`` decoded beside a token character, and redact the ORIGINAL span.

Every token here is assembled from pieces so this file holds no literal
credential shape.
"""
from __future__ import annotations

import base64
import random
import time
import unicodedata

import pytest

from delfin.agent import output_guard as og
from delfin.agent import secret_fold as sf

_B62 = "aB3dE5fG7hJ9kL1mN2pQ4rS6tU8vW0xY1zA3"   # 36 characters, mixed

TOKENS = {
    "ghp": "gh" + "p_" + _B62,
    "github_pat": "github" + "_pat_11ABCDEFG0aB3dE5fG7h_" + _B62,
    "akia": "AK" + "IAIOSFODNN7EXAMPL3",
    "sk-ant": "sk" + "-ant-api03-" + _B62, "sk-proj": "sk" + "-proj-" + _B62,
    "sk": "sk" + "-" + _B62 + "QwErTy12", "sk-litellm": "sk" + "-aB3dE5fG7hJ9kL1mN2pQ4",
    "aiza": "AI" + "zaSyD3fG7hJ9kL1mN2pQ4rS6tU8vW0xY1zA3b",
    "hf": "hf" + "_" + _B62,
    "xoxb": "xo" + "xb-1234567890-0987654321-aB3dE5fG7hJ9kL1mN2pQ4rS6",
    "jwt": ("ey" + "JhbGciOiJIUzI1NiJ9.ey" + "JzdWIiOiIxMjM0NTY3ODkwIn0."
            "dBjftJeZ4CVPmB92K27uhbUJU1p1r_wW1gFWFOEjXk"),
    "glpat": "gl" + "pat-aB3dE5fG7hJ9kL1mN2pQ4r",
}
#: The shapes with a ``_`` or ``-`` a URL encoder writes as ``%5F``/``%2D``.
_ENCODABLE = ["ghp", "github_pat", "sk-ant", "sk-proj", "sk-litellm", "hf",
              "xoxb", "glpat"]
_INVISIBLE = {"zwsp": "\u200b", "word-joiner": "\u2060", "bom": "\ufeff",
              "zwj": "\u200d", "lrm": "\u200e", "soft-hyphen": "\u00ad",
              "tag-space": "\U000e0020"}


def _fullwidth(s: str) -> str:
    return "".join(chr(ord(c) + 0xFEE0) if "!" <= c <= "~" else c for c in s)


def _fold(s: str) -> str:
    """An independent fold of the output, to see what a reader sees."""
    s = "".join(c for c in s if unicodedata.category(c) != "Cf")
    s = unicodedata.normalize("NFKC", s)
    for esc, ch in (("%5F", "_"), ("%5f", "_"), ("%2D", "-"), ("%2d", "-")):
        s = s.replace(esc, ch)
    return s


def _leaked(token: str, out: str) -> str:
    """A 10-character piece of the token a reader of ``out`` still sees."""
    seen = _fold(out)
    for i in range(len(token) - 9):
        if token[i:i + 10] in seen:
            return token[i:i + 10]
    return ""


def _variants(token: str):
    third, end = len(token) // 3, len(token) - 6
    for name, ch in _INVISIBLE.items():
        for where in (2, third, end):
            yield f"{name}@{where}", token[:where] + ch + token[where:]
        yield f"{name}-every-4", ch.join(token[i:i + 4] for i in range(0, len(token), 4))
    yield "fullwidth", _fullwidth(token)
    yield "fullwidth-prefix", _fullwidth(token[:4]) + token[4:]
    yield "fullwidth-tail", token[:-8] + _fullwidth(token[-8:])


@pytest.mark.parametrize("shape", sorted(TOKENS))
def test_an_invisible_or_fullwidth_character_inside_a_key_is_redacted(shape):
    """RED on the base: 308 of these 372 variants came back readable."""
    token = TOKENS[shape]
    for name, spelled in _variants(token):
        out = og.scrub_secrets(f"log: {spelled} end", exact_values=())
        assert not _leaked(token, out), (name, out)


@pytest.mark.parametrize("upper", [True, False])
@pytest.mark.parametrize("shape", _ENCODABLE)
def test_a_url_encoded_separator_inside_a_key_is_redacted(shape, upper):
    """RED on the base: all 16 came back readable."""
    token = TOKENS[shape]
    under, dash = ("%5F", "%2D") if upper else ("%5f", "%2d")
    spelled = token.replace("_", under).replace("-", dash)
    assert spelled != token
    out = og.scrub_secrets(f"GET /cb?k={spelled}&x=1", exact_values=())
    assert not _leaked(token, out), out
    assert out.startswith("GET /cb?k=") and out.endswith("&x=1"), out


@pytest.mark.parametrize("shape", ["ghp", "sk-ant", "xoxb", "jwt", "akia"])
def test_the_text_around_the_key_stays_byte_for_byte(shape):
    """Only the key's ORIGINAL span is replaced: the fold of the rest of the
    text (a ligature, a fullwidth digit, a soft hyphen, ``%5F`` in a word)
    does not reach the output."""
    head = "Gr\u00fc\u00dfe \ufb01le \uff11\u00ad2 a%5Fb \u200b| "
    tail = " | \u2460 caf\u0065\u0301 x%2Dy\u2060z"
    out = og.scrub_secrets(head + TOKENS[shape][:6] + "\u200b" + TOKENS[shape][6:] + tail,
                           exact_values=())
    assert out == head + f"[redacted:{out.split('[redacted:')[1].split(']')[0]}]" + tail
    assert out.count("[redacted:") == 1


def test_a_fullwidth_key_is_cut_where_the_key_ends():
    """A run of fullwidth characters folds one for one: the key's span ends
    where the key does, not where the run does."""
    token = TOKENS["ghp"]
    out = og.scrub_secrets("x " + _fullwidth(token) + "\u3000\uff41\uff42\uff43 y",
                           exact_values=())
    assert out == "x [redacted:github-token]\u3000\uff41\uff42\uff43 y", out


def test_a_key_that_ends_inside_a_widened_run_keeps_what_follows():
    """``\ufb00`` folds to ``ff`` and ``\u2488`` to ``1.``: one run of width
    two. The key's folded end falls on the second character's ``1``; its
    original span ends behind that character, not one further."""
    token = TOKENS["ghp"]
    out = og.scrub_secrets("x " + token + "\ufb00\u2488 y", exact_values=())
    assert out == "x [redacted:github-token] y", out


def test_a_key_behind_a_cut_rest_is_one_span():
    """A rest behind a marker and a key glued to it overlap on the folded
    view: they are replaced once, not twice."""
    token = TOKENS["ghp"]
    text = "k " + token[:29] + "\u200bgh\u200b" + token[2:] + " z"
    out = og.scrub_secrets(text, exact_values=())
    assert out == "k [redacted:github-token] z", out


@pytest.mark.parametrize("text", [
    "Gr\u00fc\u00dfe aus Karlsruhe, \ufb01le \uff11\uff12\uff13 und ein wei\u00adches Trenn\u00adzeichen",
    "the task\u00ad-queue-for-the-worker-pool-name runs \u200b today",
    "see disk\u200b-usage-of-the-scratch-volume-today and 50%2D60 %5F",
    "\ufeffcolumn_a,column_b\r\n\u202aRTL\u202c \u2066x\u2069 \U0001F469\u200d\U0001F52C",
    "a%5Fb%5Fc%2Dd url?q=one%2Dtwo%2Dthree%2Dfour%2Dfive%2Dsix%2Dseven",
    "\uff21\uff22\uff23 \u2160\u2161 \u33a1 \u2122 \u00bd \u2026",
])
def test_text_without_a_key_is_left_as_it_was(text):
    assert og.scrub_secrets(text, exact_values=()) == text


def test_a_rest_cut_by_an_earlier_pass_is_taken_with_one_marker():
    """``ghp_<25><U+200B><11>``: the plain pass takes the 25 and its marker
    is followed by the folded rest. RED on the base: the 11 stayed."""
    token = TOKENS["ghp"]
    findings: list = []
    out = og._redact_secrets("k " + token[:29] + "\u200b" + token[29:] + " z", findings)
    assert out == "k [redacted:github-token] z", out


def test_the_folded_passes_add_nothing_to_unfolded_text():
    """A text the fold does not change gets no folded pass at all; a fold
    elsewhere in a text does not make an unchanged span a hit."""
    every = " ".join(TOKENS.values())
    for shape in og._FOLDED_SHAPES:
        assert shape.spans("plain ascii " + every) == []
        # The fold changes the text, not these spans: they are the earlier
        # passes' to take (or, behind a letter, to leave).
        assert shape.spans(every + " \u200b \uff41 a%5Fb") == [], shape.kind
        assert shape.spans("abc" + "sk" + "-" + _B62 + "QwErTy12 \u200b") == []


def test_the_branch_gate_refuses_a_folded_key_in_prose_and_decoded():
    from delfin.agent.swarm import land
    token = TOKENS["ghp"]
    spelled = token[:6] + "\u200b" + token[6:]
    assert land._shape_kind("PR body: " + spelled) == "github-token"
    assert land._shape_kind("PR body: " + _fullwidth(token)) == "github-token"
    assert land._shape_kind("url k=" + token.replace("_", "%5F")) == "github-token"
    blob = base64.b64encode(("x" + spelled + " ").encode()).decode()
    assert land._shape_kind("note " + blob + " end") == "github-token"
    assert land._shape_kind("Gr\u00fc\u00dfe \u200b wei\u00adch a%5Fb") == ""


@pytest.mark.parametrize("motif", [
    "\u200b", "\u00ad", "\uff47", "\uff47\uff48\uff50\uff3f", "a%5F", "%2D-",
    "gh\u200bp_", "sk\u200b-", "x\u200bAKIA", "e\u0301", "\ufb01", "ab\u200bcd%5F\uff41",
    "ey\u200bJ" + "a" * 8 + ".", "[redacted:github-token]\u200b",
])
def test_the_folded_passes_are_linear(motif):
    """1 MB of each motif within seconds, and no worse than linear against
    100 KB (the PR measured 4 MB of each: at most 7.6 s against 3.3 s on
    the base, on a host at load 300)."""
    def run(n, repeats):
        text = (motif * (n // len(motif) + 1))[:n]
        best = float("inf")
        for _ in range(repeats):
            sf._LAST_FOLD = (None, None)    # each repeat folds the text again
            t0 = time.perf_counter()
            for shape in og._FOLDED_SHAPES:
                shape.sub(lambda m: "[r]", text)
            best = min(best, time.perf_counter() - t0)
        return best
    # Best of several: one run on a loaded host measured noise, not growth.
    small, large = run(100 * 1024, 3), run(1 << 20, 2)
    assert large < 15.0, f"1 MB of {motif!r}: {large:.2f} s"
    # Ten times the text: linear is about 10, quadratic 100.
    assert large < 40 * max(small, 5e-3), (small, large)


def _masked(checks, text):
    """Redacted positions of ``text`` under ``checks`` (NULs of the matched
    length, so positions stay comparable)."""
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


_PIECES = ["gh" + "p_", "github" + "_pat_", "AK" + "IA", "xo" + "xb-", "gl" + "pat-",
           "ey" + "J", ".ey" + "J", "sk" + "-", "sk" + "-ant-", "sk" + "-proj-",
           "AI" + "za", "hf" + "_", "https", "://", "u:pw", "@h", "token=", "pwd:",
           "Bearer ", "_", "-", ".", "/", " ", "\n", "é", "=", ":", "@", "x", "Q", "7",
           "Ab9", "aB3dE5fG7hJ9", "ZZZZ0000", "kL1mN2pQ4rS6tU8v", "\u200b", "\u00ad",
           "\ufeff", "%5F", "%2d", "%", "\uff47\uff48\uff50\uff3f", "\uff53\uff4b\uff0d",
           "\ufb01", "\u2460", "[redacted:github-token]"]


def test_the_scan_redacts_everything_the_scan_without_the_fold_redacted():
    """Seeded differential fuzz, 4000 texts; the PR ran 200,000."""
    rng = random.Random(1740)
    n = len(og._FOLDED_SHAPES)
    assert all(isinstance(p, og._FoldedShape) for p, *_ in og._SECRET_CHECKS[-n:])
    base = og._SECRET_CHECKS[:-n]
    for _ in range(4000):
        text = "".join(rng.choice(_PIECES) if rng.random() < .85
                       else chr(rng.randint(32, 0x450))
                       for _ in range(rng.randint(1, 30)))
        lost = _masked(base, text) - _masked(og._SECRET_CHECKS, text)
        assert not lost, (text, sorted(lost))


def test_a_fold_that_raises_in_the_branch_gate_is_unscanned(monkeypatch):
    """A pass that did not run is not a pass that found nothing."""
    from delfin.agent.swarm import land

    def boom(*_a, **_k):
        raise MemoryError("fold")
    monkeypatch.setattr(og, "folded_shape_hit", boom)
    assert land._shape_kind("Gr\u00fc\u00dfe aus Karlsruhe") == "unscanned"


def test_a_text_the_fold_leaves_alone_is_decided_on_its_non_ascii_runs(monkeypatch):
    """The fast path looks up only the non-ASCII characters: a result with
    an umlaut, an Angstrom or a degree sign (NFKC leaves them as they are)
    is the common case of a chemistry tool result, and its ASCII bulk folds
    to itself by definition. RED on the first version of this pass: one
    lookup per character of the whole text (about 13 % on a typical 12 kB
    result, measured against the scan without the fold)."""
    lookups = []

    class Spy(sf._FoldedChar):
        def __getitem__(self, ch):
            lookups.append(ch)
            return super().__getitem__(ch)

    monkeypatch.setattr(sf, "_FOLDED_CHAR", Spy())
    text = ("Bond length 1.42 \u00c5 at 298 \u00b0C, Gr\u00fc\u00dfe. " + "x" * 400 + "\n") * 50
    assert sf._fold_view(text) is None
    assert len(lookups) < 50 * 8, len(lookups)


#: Invisible characters outside category Cf: the rest of Unicode's
#: Default_Ignorable_Code_Point (variation selectors, the combining grapheme
#: joiner, the Mongolian free variation selectors, the Khmer inherent vowels,
#: the Hangul fillers). A terminal draws none of them, so a reader sees the key.
_IGNORABLE_NOT_CF = {"vs1": "\ufe00", "vs16": "\ufe0f", "vs17": "\U000e0100",
                     "vs256": "\U000e01ef", "cgj": "\u034f", "mongolian-fvs1": "\u180b",
                     "mongolian-fvs4": "\u180f", "khmer-aq": "\u17b4",
                     "hangul-choseong-filler": "\u115f", "hangul-jungseong-filler": "\u1160",
                     "hangul-filler": "\u3164", "halfwidth-hangul-filler": "\uffa0"}


@pytest.mark.parametrize("name", sorted(_IGNORABLE_NOT_CF))
def test_an_ignorable_mark_inside_a_key_is_redacted(name):
    """RED on the first version of this pass, which dropped category Cf only:
    ``gh<U+FE0F>p_<36>`` came back unchanged, prefix and all."""
    ch = _IGNORABLE_NOT_CF[name]
    drop = set(_IGNORABLE_NOT_CF.values())
    for shape, token in sorted(TOKENS.items()):
        for where in (2, len(token) // 3, len(token) - 6):
            out = og.scrub_secrets(f"log: {token[:where]}{ch}{token[where:]} end",
                                   exact_values=())
            assert not _leaked(token, "".join(c for c in out if c not in drop)), (
                shape, where, ascii(out))
