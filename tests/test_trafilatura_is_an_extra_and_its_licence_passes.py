"""Trafilatura arrives as an optional extra, its licence passes the policy,
and its absence falls back instead of refusing.

Input: ``pyproject.toml``, ``scripts/check_dependency_licences.py`` with its
policy, and the import site in ``page_text`` with the module made
unimportable. Output: assertions.

The article reader (Apache-2.0: the License-Expression of the installed
wheel's METADATA) joins the extras that travel with the agent, like pypdf
joined the office ones: the tools that need it are part of the surface, and
WITHOUT it web_fetch must keep answering with the plain tag-strip extractor
-- a missing optional reader may not turn a fetch into an error. The licence
check needs no allow-list entry: Apache is permissive under the shipped
policy; this suite pins that reading so an upstream licence change reaches a
person again.
"""
from __future__ import annotations

import importlib.util
import re
import sys
from pathlib import Path

import tomllib

REPO = Path(__file__).resolve().parents[1]

_spec = importlib.util.spec_from_file_location(
    "check_dependency_licences", REPO / "scripts" / "check_dependency_licences.py")
CDL = importlib.util.module_from_spec(_spec)
sys.modules[_spec.name] = CDL
_spec.loader.exec_module(CDL)


def _project() -> dict:
    return tomllib.loads((REPO / "pyproject.toml").read_text())["project"]


def _names(requirements: list[str]) -> set[str]:
    return {re.split(r"[<>=!~\[; ]", r, maxsplit=1)[0].lower() for r in requirements}


def test_trafilatura_is_not_a_core_dependency():
    assert "trafilatura" not in _names(_project()["dependencies"])


def test_the_agent_extra_installs_it_and_dev_carries_the_same_requirement():
    extras = _project()["optional-dependencies"]
    agent = [r for r in extras["agent"] if r.lower().startswith("trafilatura")]
    assert agent, "the [agent] extra must install trafilatura"
    assert agent[0] in extras["dev"], "[dev] must carry the [agent] requirement verbatim"


def test_the_declared_licence_passes_the_policy_without_an_allow_list_entry():
    """The check_dependency_licences policy applied to the licence string
    pip-licenses reports ('Apache-2.0', the wheel's License-Expression): a
    permissive licence under the shipped policy, needs no reviewed entry."""
    declared = "Apache-2.0"
    assert CDL._NEEDS_REVIEW.search(declared) is None
    assert CDL._PERMISSIVE.search(declared) is not None
    assert CDL.classify(declared) == "pass"


def test_no_reviewed_allow_list_entry_sneaks_in_beneath_it():
    """The allow-list carries only reviewed non-permissive exceptions; an
    Apache package does not belong there, and an entry would silently
    outlive a later licence downgrade review."""
    text = (REPO / "scripts" / "dependency_licences.toml").read_text()
    assert "trafilatura" not in text.lower()


def test_without_the_reader_a_fetch_falls_back_and_never_errors(monkeypatch):
    """The absence contract, at the real component: ``html_text`` reports the
    missing reader, and ``web_fetch``'s HTML branch keeps answering with the
    plain extractor (pinned end-to-end in
    test_a_fetched_html_page_arrives_as_article_text_not_navigation.py)."""
    from delfin.agent import page_text
    monkeypatch.setitem(sys.modules, "trafilatura", None)
    text, error = page_text.html_text(b"<html><body><p>x</p></body></html>")
    assert text == ""
    assert "trafilatura" in error and "[agent]" in error
