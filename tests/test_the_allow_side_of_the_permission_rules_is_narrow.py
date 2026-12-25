"""The allow side of ``permission_rules`` matches narrowly, and the deny side
keeps the two promises its docstring makes.

Input: rules parsed by ``permission_rules.parse_rule`` into a ``RuleSet``,
asked through the public questions ``allows``, ``denies_path`` and
``friction`` -- the ones the gate (``api_client``) asks.

Pinned (each case fails under one hand-applied fault in the matcher):

* ``web_fetch(domain:example.com)`` answers ``example.com`` and its
  subdomains, never a host that only ends in the same letters
  (``evilexample.com``) -- ``_host_matches`` compares at a dot.
* ``read(<dir>)`` without a wildcard, as an allow, covers that path only;
  the subtree below it stays asked (module docstring: "a path rule covers
  a path only when the path itself matches the glob"). As a deny it does
  cover the subtree.
* ``bash(python3)`` does not answer a bare ``python3`` (or ``python3 -``):
  the interpreter then reads its program from stdin, text the rule never
  named (``carries_a_program``).
* a ``read`` deny covers writes to the same path (``denies_path``
  docstring: "A read rule covers writes too").
* a managed rule whose evaluation raises holds -- the deny refuses, the
  ask asks -- instead of being skipped (``friction``).
"""

from __future__ import annotations

import pytest

from delfin.agent import permission_rules as PR


def _rule(text, list_name, *, managed=False):
    r = PR.parse_rule(text)
    assert isinstance(r, PR.Rule), r
    return PR.Rule(r.text, r.kind, r.value, r.wildcard, list=list_name,
                   managed=managed)


def _allow(*texts):
    return PR.RuleSet(allow=tuple(_rule(t, "allow") for t in texts))


# ---------------------------------------------------------------------------
# web_fetch(domain:...) compares hosts at a dot
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("url, answered", [
    ("https://example.com/x", True),
    ("https://docs.example.com/x", True),
    ("https://evilexample.com/x", False),
    ("https://notexample.com/", False),
    ("https://example.com.evil.net/", False),
    ("https://example.co/", False),
])
def test_a_domain_allow_answers_the_host_and_its_subdomains_only(
        tmp_path, url, answered):
    rs = _allow("web_fetch(domain:example.com)")
    got = PR.allows(rs, "tool", "web_fetch", {"url": url}, tmp_path)
    assert (got is not None) is answered, url


def test_a_subdomain_only_allow_does_not_answer_a_suffix_sibling(tmp_path):
    rs = _allow("web_fetch(domain:*.example.com)")
    for url, answered in (("https://a.example.com/", True),
                          ("https://example.com/", False),
                          ("https://evilexample.com/", False),
                          ("https://a.evilexample.com/", False)):
        got = PR.allows(rs, "tool", "web_fetch", {"url": url}, tmp_path)
        assert (got is not None) is answered, url


# ---------------------------------------------------------------------------
# A path allow without a wildcard is the path itself
# ---------------------------------------------------------------------------

def test_a_read_allow_without_a_wildcard_does_not_cover_the_subtree(
        tmp_path):
    data = tmp_path / "data"
    (data / "deep").mkdir(parents=True)
    rs = _allow(f"read({data})")
    assert PR.allows(rs, "read", "read_file", {"path": str(data)},
                     tmp_path, target=data) is not None
    for below in (data / "x.txt", data / "deep" / "y.txt"):
        assert PR.allows(rs, "read", "read_file", {"path": str(below)},
                         tmp_path, target=below) is None, below


def test_a_relative_read_allow_without_a_wildcard_is_the_path_itself(
        tmp_path):
    (tmp_path / "data").mkdir()
    rs = _allow("read(data)")
    assert PR.allows(rs, "read", "read_file", {"path": "data"}, tmp_path,
                     target=tmp_path / "data") is not None
    assert PR.allows(rs, "read", "read_file", {"path": "data/x"}, tmp_path,
                     target=tmp_path / "data" / "x") is None


def test_the_same_rule_as_a_deny_covers_the_subtree(tmp_path):
    """The narrow allow is not bought by narrowing the deny."""
    data = tmp_path / "data"
    rs = PR.RuleSet(deny=(_rule(f"read({data})", "deny"),))
    assert PR.denies_path(rs, "read", data / "deep" / "y.txt",
                          tmp_path) is not None


# ---------------------------------------------------------------------------
# An interpreter reading its program from stdin carries a program
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("command", ["python3", "python3 -", "  python3  "])
def test_bash_python3_does_not_answer_an_interpreter_fed_on_stdin(
        tmp_path, command):
    rs = _allow("bash(python3)")
    assert PR.allows(rs, "bash", "bash", {"command": command},
                     tmp_path) is None


def test_a_wildcard_interpreter_allow_still_answers_a_named_script(tmp_path):
    rs = _allow("bash(python3:*)")
    assert PR.allows(rs, "bash", "bash", {"command": "python3 run.py"},
                     tmp_path) is not None
    assert PR.allows(rs, "bash", "bash", {"command": "python3"},
                     tmp_path) is None


# ---------------------------------------------------------------------------
# A read deny covers writes
# ---------------------------------------------------------------------------

def test_a_read_deny_covers_a_write_to_the_same_path(tmp_path):
    secret = tmp_path / "secret"
    rs = PR.RuleSet(deny=(_rule(f"read({secret})", "deny"),))
    for p in (secret, secret / "key.pem"):
        assert PR.denies_path(rs, "read", p, tmp_path) is not None
        assert PR.denies_path(rs, "write", p, tmp_path) is not None, p


def test_a_write_deny_does_not_cover_a_read(tmp_path):
    """The other direction stays as documented: write rules bind writes."""
    out = tmp_path / "out"
    rs = PR.RuleSet(deny=(_rule(f"write({out})", "deny"),))
    assert PR.denies_path(rs, "write", out / "x", tmp_path) is not None
    assert PR.denies_path(rs, "read", out / "x", tmp_path) is None


# ---------------------------------------------------------------------------
# A managed rule that cannot be evaluated holds
# ---------------------------------------------------------------------------

def _unevaluable(list_name, managed):
    # A bash rule with no words: ``_bash_rule_hits`` raises on it. Built
    # directly -- ``parse_rule`` never returns one -- to stand for any
    # managed rule the matcher cannot evaluate.
    return PR.Rule("bash()", "bash", (), list=list_name, managed=managed)


@pytest.mark.parametrize("which", ["deny", "ask"])
def test_a_managed_rule_that_raises_holds(tmp_path, which):
    rule = _unevaluable(which, managed=True)
    rs = PR.RuleSet(**{which: (rule,)})
    with pytest.raises(Exception):
        PR._bash_rule_hits(rule, "ls")
    assert PR.friction(rs, "bash", {"command": "ls"}, tmp_path) == (
        which, rule)
    assert PR.friction(rs, "bash", {"command": "ls"}, tmp_path,
                       managed_only=True) == (which, rule)


def test_a_managed_deny_that_raises_outranks_a_later_ask(tmp_path):
    bad = _unevaluable("deny", managed=True)
    ask = _rule("bash(ls)", "ask")
    rs = PR.RuleSet(deny=(bad,), ask=(ask,))
    assert PR.friction(rs, "bash", {"command": "ls"}, tmp_path) == (
        "deny", bad)
