"""The one place the ORCA builder's view groups bind the tab's own names.

``create_tab`` is a single long function: its widgets, its patchable helper
names and its state live in one scope, and everything it defines closes over
them. The groups extracted from it (``GoatBlocks``, ``Templates``) receive the
part of that scope they need as keyword arguments and keep it as attributes, so
a write to ``self.state['last_auto_method']`` lands in the tab's state exactly
as the closed-over name did.

The keyword names are the TAB's -- ``_argparse`` stays the constructor's
keyword, because that is what ``create_tab`` passes -- and an attribute is
spelled as the tab's own name for it even where the two differ, which is what
:attr:`aliases` is for: the bodies moved out of the tab still call
``self._mlip_paths`` and ``self._TEMPLATE_FIELDS``.

That binding is one implementation (:meth:`BuilderView._keep_scope`), not a
copy per group. The duplication census (``tests/fixtures/duplication_census.txt``,
rule 2026-12-05) measured the ``GoatBlocks`` and ``Templates`` constructors as
one 105-token clone; 96 of those tokens were a ``self.<name> = <name>`` run
each, which is the mechanism this module builds once.
"""
from __future__ import annotations

from collections.abc import Iterable, Mapping
from typing import Any


class BuilderView:
    """A group of a builder tab's names, held as attributes of one object.

    Subclasses declare the names they take in their own signature -- that
    signature is the record of what the group depends on -- and hand it here
    in one call. See ``structure_editor.Editor`` and ``ketcher_panel.Panel``
    for the same idea where the whole scope is handed over at once.
    """

    #: Constructor keyword -> attribute name, for the names the tab spells
    #: differently from the attribute its moved bodies read. Empty here; a
    #: subclass overrides it beside the methods that need it.
    aliases: Mapping[str, str] = {}

    def _keep_scope(self, scope: Mapping[str, Any], *,
                    drop: Iterable[str] = ()) -> None:
        """Keep every name in *scope* as an attribute of the same name.

        *scope* is the calling constructor's ``locals()``. ``self`` is not
        kept (it is a local there too), and *drop* names the parameters that
        are not the group's to keep: an object it reads one or two methods
        from, which the constructor takes apart before this call rather than
        storing whole. Those are the only two exceptions -- every other name is
        stored under its own spelling, or under the one :attr:`aliases` gives
        it, in the order the signature lists them.
        """
        skip = set(drop)
        for name, value in scope.items():
            if name == 'self' or name in skip:
                continue
            setattr(self, self.aliases.get(name, name), value)
