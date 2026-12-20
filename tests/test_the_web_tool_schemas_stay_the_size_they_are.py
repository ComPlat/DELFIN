"""The web tools' model-visible schemas stay the size they are.

wsearch2's rule for item 3: deeper search is an EXECUTOR option under the
person's existing setting -- the tool-schema budget is paid, not raised.
This test pins the two web tools' parameter sets, their descriptions, and
their wire cost exactly: a future "deep: bool" parameter (or any other
addition, or grown prose) fails here with the reason, because the model
pays for every schema token on every request.

This is a PIN, not a change claim: it passes on the base and on the branch
(the package's acceptance (e) is that nothing moved), which is what makes
it a control against later regressions rather than a red-on-base test.
"""
from __future__ import annotations

from delfin.agent import tool_catalog as tc


def _tool(name):
    for entry in tc._DOC_TOOLS_OPENAI:
        if entry.get("function", {}).get("name") == name:
            return entry["function"]
    raise AssertionError(f"{name} is not in the advertised tool catalogue")


def test_web_search_offers_exactly_the_parameters_it_always_did():
    fn = _tool("web_search")
    assert set(fn["parameters"]["properties"]) == {
        "query", "max_results", "allowed_domains", "blocked_domains"}
    assert fn["parameters"]["required"] == ["query"]


def test_web_fetch_offers_exactly_the_parameters_it_always_did():
    fn = _tool("web_fetch")
    assert set(fn["parameters"]["properties"]) == {"url", "timeout_s"}
    assert fn["parameters"]["required"] == ["url"]


def test_the_descriptions_did_not_grow_with_the_new_behaviour():
    """Prompt budget: a behaviour change that is invisible to the model must
    stay invisible in the description too -- deeper search and the article
    reader are executor behaviour, not offered options."""
    assert _tool("web_search")["description"] == (
        "Web search for facts not in the codebase or indexed docs.")
    assert _tool("web_fetch")["description"] == (
        "One URL as text (HTML stripped, PDFs read); localhost, "
        "RFC1918, *.internal blocked.")


def test_the_two_web_tools_wire_cost_is_a_frozen_number():
    """The estimate the schema-token report itself uses, at its base value
    (measured on origin/main with the same function): a parameter or a grown
    sentence raises the number and this fails by name."""
    assert tc.estimate_schema_tokens(_tool("web_search")) == 92
    assert tc.estimate_schema_tokens(_tool("web_fetch")) == 63


def test_no_deeper_search_flag_leaks_into_the_surface():
    """No parameter of any advertised tool is named after the executor
    option or its output: a deep/passage-shaped parameter would move the
    behaviour into the model-visible surface, which this package refused."""
    for entry in tc._DOC_TOOLS_OPENAI:
        params = entry["function"]["parameters"]["properties"]
        assert not any("deep" in p or "passage" in p for p in params), \
            entry["function"]["name"]
