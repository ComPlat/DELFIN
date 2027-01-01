"""The dashboard's ChemDarwin tab ships the curated rules as its defaults.

The claim the real-run probe ``rules-default-in-dashboard`` makes -- a person
opens the ChemDarwin tab and the boxes already hold the shipped text -- is
proved here by the page's own widgets: the real ``create_tab`` of the real
``delfin.dashboard.tab_chemdarwin``, with ``ipywidgets``, no fake. A probe
log records what a person saw; this test makes the same claim fail on the
base, where ``delfin.chemdarwin.rules`` does not exist and the boxes carry
nothing.

RED ON THE BASE for the reason it names: ``from delfin.chemdarwin import
rules as _rule_data`` inside ``tab_chemdarwin`` raises ``ModuleNotFoundError``
there, so ``create_tab`` itself cannot build and this test fails at its
product call -- not at a helper.

The render is NOT compared against the base side byte for byte: the tab is
meant to change (that is the package), so a render-equality proof is the
wrong instrument here. What is asserted is the shipped default itself, in
the widget state the page builds.
"""

from __future__ import annotations

import tempfile


def _tab():
    """The real tab, built exactly as tests/test_a_drawn_pattern... does."""
    from delfin.dashboard import tab_chemdarwin as cd

    class Ctx:
        def __init__(self):
            self.calc_dir = tempfile.mkdtemp()
            self.init_js_parts = []

        def run_js(self, script):
            pass

        def add_init_js(self, script):
            self.init_js_parts.append(script)

    body, refs = cd.create_tab(Ctx())
    return refs


def test_the_smarts_box_ships_the_curated_rules():
    """The Reaction SMARTS textarea is pre-filled with the shipped 18 rules."""
    from delfin.chemdarwin.rules import SHIPPED_ORGANIC_RULES, rules_default_text

    refs = _tab()
    expected = rules_default_text()
    assert refs['custom_smarts'].value == expected
    # The first rule a person reads is the first rule in the shipped file --
    # file order, not a sorted or sampled order.
    assert refs['custom_smarts'].value.splitlines()[0].startswith(
        SHIPPED_ORGANIC_RULES[0].smarts)


def test_the_forbidden_box_ships_the_two_patterns():
    """The Forbidden patterns textarea holds the shipped two, joined for the box."""
    from delfin.chemdarwin.rules import SHIPPED_FORBIDDEN_PATTERNS

    refs = _tab()
    assert refs['custom_forbidden'].value == ';'.join(SHIPPED_FORBIDDEN_PATTERNS)
    assert SHIPPED_FORBIDDEN_PATTERNS == ['[#8]~c~[#8]', '[#8]~c~[#16]']


def test_the_protected_box_starts_empty_on_purpose():
    """protected.txt ships empty on purpose, so the box holds no placeholder text."""
    from delfin.chemdarwin.rules import SHIPPED_PROTECTED_PATTERNS

    refs = _tab()
    assert SHIPPED_PROTECTED_PATTERNS == []
    assert refs['custom_protected'].value == ''
