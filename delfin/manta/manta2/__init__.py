"""MANTA2: the distance-geometry rebuild of MANTA's frames (the "MANTA2 rebuild" option, on by default).

MANTA builds the isomer-conformer ensemble as usual; with the option on (the default of ``delfin-manta``,
the dashboard's MANTA button and CONTROL runs; ``DELFIN_MANTA2=1`` in the build environment) every frame's
metal coordination shell is kept and the whole molecule is rebuilt around it by distance geometry
(``proto_dg``), with own shells for systems MANTA gives none, and emitted in a crystal-free order
(``transinf``: the trans-influence score).  Entry points: ``proto_dg.manta2_rebuild_gate`` (what
``delfin.smiles_converter`` calls; never raises, keeps the MANTA frames when the rebuild fails),
``proto_dg.rebuild_ensemble`` and ``proto_dg.rebuild``.  The shipped configuration is fixed in the module
(the 23 round-34 switches on); it reads no environment variable of its own and is deterministic (counted
work budgets instead of wall-clock budgets)."""
