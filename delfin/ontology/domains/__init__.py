"""Domain packs: declared packs, and the registry that lists them.

Chemistry was the first pack, the lab (``delfin/ontology/domains/lab``) the
second; adding one must need no change to :mod:`delfin.ontology.core`, and
one line here -- :data:`PACKAGES` is the listing, and the acceptance the lab
pack is measured against is that ``registered()`` names ``"lab"`` without
importing it.

The listing is by module PATH, resolved lazily
==============================================
A pack's import registers its units and identifier schemes into the core's
one tables -- load-bearing for the pack itself, but a side effect a caller
who only wants the LIST should not pay for. So :data:`PACKAGES` maps the
domain NAME to its module path as a string, :func:`registered` answers the
list with no imports at all, and :func:`load` / :func:`registry` do the
import when a caller actually wants the pack's registry. A name in
:data:`PACKAGES` whose module is missing is not a half-registered domain:
:func:`load` raises naming the path, and the listing test imports every
listed module to prove the listing is not fictional.

A domain's registry() is a call, not an import side effect, for the reason
each pack's docstring gives: two callers get two registries and neither can
change the other; and importing a pack must not quietly mutate global state
for a caller that only listed it.
"""

from __future__ import annotations

import importlib
from typing import Dict, List

#: domain name -> the module that declares it. The name is what a report and
#: ``Registry.name`` carry; the module's ``registry()`` builds the registry.
PACKAGES: Dict[str, str] = {
    "chemistry": "delfin.ontology.domains.chemistry",
    "lab": "delfin.ontology.domains.lab",
}


def registered() -> List[str]:
    """Every declared domain name, sorted. Imports nothing."""
    return sorted(PACKAGES)


def load(name: str):
    """The module declaring ``name``; ``KeyError``/``ImportError`` when the
    listing does not match the tree (which the listing test runs as a failure,
    not a skip)."""
    try:
        path = PACKAGES[name]
    except KeyError:
        raise KeyError(
            f"no domain {name!r} is declared; declared: "
            f"{', '.join(registered())}") from None
    return importlib.import_module(path)


def registry(name: str):
    """The sealed :class:`~delfin.ontology.core.registry.Registry` of ``name``.

    Fresh per call, through the pack's own ``registry()`` -- this function
    adds nothing to it, which is what lets a test build two and compare.
    """
    module = load(name)
    build = getattr(module, "registry", None)
    if build is None:
        raise AttributeError(
            f"the {name!r} pack module declares no registry(); a declared "
            "domain must seal its own")
    return build()
