"""A listing that vouches for every alias of the family table, for tests.

An ``alias-*`` id has its table family only while a provider endpoint's
fresh ``/v1/models`` answer names that family in a machine field
(``model_families.checked_family``). Tests whose subject is something
else -- the review gate's prompt, its verdict, its record -- but whose
authors are alias models need that listing; this seeds it the way the
product does, through ``model_capabilities._remember_served``, with no
network and no credential read.
"""
from __future__ import annotations


def vouch_for_aliases(monkeypatch) -> None:
    from delfin.agent import model_capabilities as MC
    from delfin.agent import model_families as F
    from delfin.agent.swarm import roster

    monkeypatch.setattr(F, "_alias_seen", {})
    monkeypatch.setattr(MC, "_SERVED_CACHE", {})
    monkeypatch.setattr(roster, "_listing", lambda provider, fetched: {"listed"})
    entries = [{"id": a, "root": f"{fam}/{fam}-served"}
               for a, fam in F.MODEL_FAMILY.items()
               if a.lower().startswith(F._ALIAS_PREFIXES)]
    MC._remember_served(roster.endpoint_for("blablador"), entries)
