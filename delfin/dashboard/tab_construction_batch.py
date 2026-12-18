"""Batch builds: the construction batch in a tab of its own, off by default.

Building a list of complexes (``ID;SMILES`` lines) with MANTA, Architector,
molSimplify, epic-MACE, rxembed, Molassembler, MetalloGen or MeCoBi as a
sharded, resumable cluster run (``delfin cluster``, docs/CONSTRUCTION_BATCH.md)
is specialised work: it used to sit in the Submit tab under every single-
molecule control. It is a tab of its own now, switched on in Settings >
Dashboard Tabs; the panel is :func:`delfin.dashboard.construction_batch.
create_construction_batch_panel`, unchanged, with this tab's own list field.

It is also where every polyhedron of rxembed / Molassembler is built for many
molecules: a dashboard build on a login node builds less (rxembed its default
polyhedron, Molassembler one conformer per isomer; structure_editor.
LOGIN_NODE_SHAPES).
"""

from __future__ import annotations

import ipywidgets as widgets

TAB_ID = "construction_batch"
TAB_TITLE = "Batch builds"


def create_tab(ctx):
    from delfin.dashboard.construction_batch import create_construction_batch_panel

    intro = widgets.HTML(
        "<b>Batch builds</b> -- build a list of structures on the cluster "
        "(one <code>ID;SMILES</code> per line, or a list file below).")
    batch_list = widgets.Textarea(
        value="", placeholder="Fe_1;[Fe+2](<-[OH2])(<-[OH2])(<-[OH2])(<-[OH2])(<-[OH2])<-[OH2]\n"
                              "Cu_1;[Cu+2](<-[NH3])(<-[NH3])(<-[NH3])<-[NH3]",
        layout=widgets.Layout(width="100%", height="180px"))
    batch_list.add_class("delfin-nospell")
    panel = create_construction_batch_panel(ctx, batch_list)
    box = widgets.VBox([intro, batch_list, panel],
                       layout=widgets.Layout(width="100%", padding="10px", gap="8px"))
    return box, {"batch_list": batch_list, "construction_batch_panel": panel}


try:                                                 # pragma: no cover
    from delfin.dashboard.tab_registry import register_tab
    register_tab(TAB_ID, TAB_TITLE, create_tab, order=8160, visible=False)
except Exception:                                    # pragma: no cover
    pass
