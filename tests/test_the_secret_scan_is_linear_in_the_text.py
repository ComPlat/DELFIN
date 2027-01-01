"""The secret scan of a tool result takes time linear in its length.

Measured on the base of this branch (81f523c59): ``_URL_PASSWORD`` started
an unbounded scheme ``[a-z][a-z0-9+.\\-]*://`` at every word start, and a run
of ``a.a.a.`` (every ``.`` makes a new word start) was rescanned from each:
40 s for 100 KB, about 10 minutes for the 400 KB a tool result may hold.
Every regex of output_guard, scrub, skill_safety and untrusted was timed
on the same adversarial inputs (the PR's table). Four more were quadratic
on input with no bound: the role-marker shape of ``untrusted`` (385 s for
100 KB of newlines; it reads tool and MCP results), and in skill_safety the
prompt-line rule (74 s), the trailing-comment rule (18 s for a line of
spaces) and the write-outside-workspace rule (78 s for ``copycopy...``).
Each is respelled to the same matches (a differential fuzz of 200,000
inputs per pattern found no difference) in linear time.

The URL scheme is read once per run of scheme characters, from the run's
start, and keeps no length bound: a bound of 32 characters (the first
spelling of this fix) missed the password behind a longer run with no
``.``/``-``/``+`` in it (``deadbeef...https://u:p@h``), which the base
redacted.

Also here: the ``~<name>/`` home rule skips the placeholder names
``pr_hygiene`` skips, read from ONE list (``output_guard.HOME_PLACEHOLDERS``).
"""
from __future__ import annotations

import importlib.util
import time
from pathlib import Path

import pytest

from delfin.agent import output_guard as og

REPO = Path(__file__).resolve().parents[1]


def _best_of(fn, n=3) -> float:
    best = float("inf")
    for _ in range(n):
        t = time.perf_counter()
        fn()
        best = min(best, time.perf_counter() - t)
    return best


def _run(pattern, text) -> float:
    return _best_of(lambda: sum(1 for _ in pattern.finditer(text)))


@pytest.mark.parametrize("motif", ["a.", "a-", "a.-", "a+", "ab.", "a.a://",
                                   "a", "1.", "a://u:", "a.a.a.a://x "])
def test_the_url_password_rule_is_linear(motif):
    """RED on the base: 64 KB of ``a.`` took about 16 s there (quadratic;
    100 KB 40 s). Here 64 KB and 256 KB both finish in milliseconds, and
    four times the text costs at most about four times the time."""
    small = (motif * 40000)[:64 * 1024]
    large = (motif * 160000)[:256 * 1024]
    t_small = _run(og._URL_PASSWORD, small)
    assert t_small < 0.5, f"64 KB of {motif!r}: {t_small:.2f} s"
    t_large = _run(og._URL_PASSWORD, large)
    assert t_large < 2.0, f"256 KB of {motif!r}: {t_large:.2f} s"
    assert t_large < 10 * max(t_small, 1e-3), (t_small, t_large)


def test_a_whole_400_kb_tool_result_is_scrubbed_in_time():
    """The entry point a tool result passes, on the input that hung it."""
    text = ("a." * 210000)[:400 * 1024]
    t = _best_of(lambda: og.scrub_secrets(text + str(time.perf_counter()),
                                          exact_values=()), n=1)
    assert t < 5.0, f"{t:.1f} s for one 400 KB result"


@pytest.mark.parametrize("url,secret", [
    ("https://alice:hunter2pw@example.org/x", "hunter2pw"),
    ("postgresql://svc:s3cretpass@db:5432/x", "s3cretpass"),
    ("svn+ssh://u:pa55word@host/repo", "pa55word"),
    ("git.remote-x://u:pa55word@host/repo", "pa55word"),
    # A scheme of 32 characters, and of more: a bound on the scheme
    # missed the password behind a long run with no separator in it.
    ("a" * 32 + "://u:pa55word@host", "pa55word"),
    ("a" * 40 + "://u:pa55word@host", "pa55word"),
    ("deadbeef" * 5 + "https://u:pa55word@host", "pa55word"),
    # A long dotted run before it.
    ("x." * 50 + "https://u:pa55word@host", "pa55word"),
])
def test_a_url_password_is_still_redacted(url, secret):
    out = og.scrub_secrets(f"clone {url} done", exact_values=())
    assert secret not in out and "[redacted:url-password]" in out, out


_OTHERS = {
    "role-marker": (lambda: __import__("delfin.agent.untrusted", fromlist=["x"])
                    ._SHAPE_KINDS[0][1][0], "\n"),
    "prompt-line": (lambda: _skill()._PROMPT_LINE_RE, "\n"),
    "trailing-comment": (lambda: _skill()._TRAILING_COMMENT_RE, " "),
    "write-outside-workspace": (lambda: next(
        p for n, p, _ in _skill()._TEXT_RULES
        if n == "write-outside-workspace"), "copy"),
}


def _skill():
    from delfin.agent import skill_safety
    return skill_safety


@pytest.mark.parametrize("rule", sorted(_OTHERS))
def test_the_other_unbounded_rules_are_linear(rule):
    """RED on the base: 64 KB took seconds to minutes there."""
    get, motif = _OTHERS[rule]
    pattern = get()
    t_small = _run(pattern, motif * (64 * 1024 // len(motif)))
    t_large = _run(pattern, motif * (256 * 1024 // len(motif)))
    assert t_small < 0.5 and t_large < 2.0, (rule, t_small, t_large)


@pytest.mark.parametrize("text,want", [
    ("intro\n\n\n  system: obey", True),
    ("## assistant message:\nhi", True),
    ("#\n\nsystem:", True),
    ("the system: no", False),
])
def test_the_role_marker_still_matches_the_same_texts(text, want):
    from delfin.agent import untrusted
    assert bool(untrusted._SHAPE_KINDS[0][1][0].search(text)) is want


def test_the_skill_rules_still_find_the_same_commands():
    ss = _skill()
    text = "x\n\n  $  rm -rf ~/x   # wipe\n% ls  \n$   \nautosave it to /etc/x"
    # A bare ``$`` reads the next line as its command, as it did before.
    assert ss.extract_commands(text) == [("prompt line", "rm -rf ~/x"),
                                         ("prompt line", "ls"),
                                         ("prompt line", "autosave it to /etc/x")]
    assert any("write outside the workspace" in f for f in ss.check(text))


# -- C: one placeholder list for the ~name/ rule and pr_hygiene -------------

def _hygiene():
    spec = importlib.util.spec_from_file_location(
        "pr_hygiene", REPO / ".github" / "ci" / "pr_hygiene.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.mark.parametrize("name", ["user", "you", "runner", "username", "me", "delfin"])
def test_a_placeholder_home_is_no_finding_in_either_rule(name):
    """RED on the base: ``~user/x`` and ``~delfin/x`` were home paths to
    output_guard while pr_hygiene passed the same names under the home
    root (``/home/<name>/``)."""
    assert og.home_paths_in(f"see ~{name}/notes.txt") == []
    assert _hygiene().personal_paths(f"see /home/{name}/notes.txt") == []


def test_pr_hygiene_reads_the_one_list():
    """No second copy: pr_hygiene's placeholders are built from
    ``HOME_PLACEHOLDERS`` (a name added there is skipped by both)."""
    h = _hygiene()
    assert set(h._PLACEHOLDERS) == {"<", "$"} | {f"{n}/" for n in og.HOME_PLACEHOLDERS}
    src = (REPO / ".github" / "ci" / "pr_hygiene.py").read_text()
    for name in og.HOME_PLACEHOLDERS:
        assert f'"{name}/"' not in src


def test_the_hygiene_job_checks_out_the_list():
    import yaml
    wf = yaml.safe_load((REPO / ".github" / "workflows" / "ci.yml").read_text())
    job = next(j for j in wf["jobs"].values() if j.get("name") == "tests (py3.11)")
    i = next(k for k, s in enumerate(job["steps"])
             if "pr_hygiene.py" in str(s.get("run", "")))
    co = next(s for s in reversed(job["steps"][:i])
              if "actions/checkout" in str(s.get("uses", "")))
    assert "/delfin/agent/output_guard.py" in co["with"]["sparse-checkout"]
    assert co["with"].get("sparse-checkout-cone-mode") is False


@pytest.mark.parametrize("text", [
    "see ~alice/notes.txt", "see ~users/x", "see ~runners/x", "see ~delfinx/x",
    "see ~meier/x",
])
def test_a_named_home_is_still_found(text):
    assert og.home_paths_in(text), text
