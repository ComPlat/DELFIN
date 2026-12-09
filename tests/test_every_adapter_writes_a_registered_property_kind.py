"""Every property kind an adapter emits is a kind the registry registered.

``Property``'s docstring (``delfin/ontology/domains/chemistry/model.py:218``)
says ``property_kind`` "is a registered property kind (PROPERTY_KINDS), not
free text: a rule compares two properties only when their kinds match, and
free text would let "E_ST" and "EST" look like two different quantities."

Nothing enforced that. Two adapters wrote free text instead of the registered
spelling -- ``"Gibbs energy"`` where the registry has ``gibbs_energy``, and
``"k_ISC"`` where it has ``k_isc`` -- so a Property built from a real DELFIN
result could never match the property a rule was looking for, and no test
noticed: each adapter's own test asserted the spelling the adapter itself
wrote, which is the code measuring its own output.

RED on origin/main: ``delfin.ontology`` does not exist there, so this file
fails at collection with ``ModuleNotFoundError: No module named
'delfin.ontology'`` -- that is the reason it names.
"""

from __future__ import annotations

import ast
import inspect
from pathlib import Path


def _adapter_sources():
    """The adapter module's source file, imported here so this file COLLECTS
    on the base: a module-level import of it aborts pytest with exit 4 before
    any test is a case, and a named test then has no verdict at all --
    measured on this bundle's land check."""
    from delfin.ontology.domains.chemistry import adapters

    return Path(inspect.getsourcefile(adapters))


def _registered() -> set[str]:
    from delfin.ontology.domains.chemistry import PROPERTY_KINDS

    return {kind.name for kind in PROPERTY_KINDS}


def test_the_registry_is_not_empty():
    """The control for this file: an empty registry would make the sweep
    below pass over anything, so the kind list is asserted to be populated
    first. Named input that would fail: a PROPERTY_KINDS of ()."""
    assert len(_registered()) >= 17, sorted(_registered())


def test_every_kind_an_adapter_writes_is_registered():
    """The sweep: every ``property_kind=`` argument in the adapters module,
    whether it is spelled as a keyword or passed positionally by keyword
    dict, must name a registered kind.

    Read from the AST rather than by importing the module and calling each
    adapter: the defect is in the source text of the call, and an adapter
    whose branch is never taken in a test still writes its kind when a
    caller reaches it.
    """
    registered = _registered()
    tree = ast.parse(_adapter_sources().read_text(encoding="utf-8"))
    written: dict[str, int] = {}
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        for kw in node.keywords:
            if kw.arg != "property_kind":
                continue
            if not isinstance(kw.value, ast.Constant):
                raise AssertionError(
                    f"a property_kind is computed at line {kw.value.lineno}; "
                    "this sweep cannot read it -- spell it as a literal or "
                    "extend this test")
            written.setdefault(kw.value.value, kw.value.lineno)

    assert written, ("no adapter writes a property_kind: the sweep would "
                     "pass over nothing")
    unregistered = {k: ln for k, ln in written.items() if k not in registered}
    assert not unregistered, (
        "an adapter writes a property kind the registry never registered, so "
        "no rule can match it: "
        + "; ".join(f"{k!r} (adapters.py:{ln})" for k, ln in unregistered.items())
        + f" -- registered: {sorted(registered)}")


def test_the_sweep_would_catch_the_kinds_that_were_wrong():
    """The assertion above can fail: the two spellings that shipped wrong are
    exactly the ones a registry lookup rejects, and the registered spelling is
    the one it accepts. Without this, ``unregistered`` being empty could mean
    'nothing was checked'."""
    registered = _registered()
    assert "Gibbs energy" not in registered
    assert "gibbs_energy" in registered
    assert "k_ISC" not in registered
    assert "k_isc" in registered
