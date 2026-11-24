"""Weddell -- the crystal-anchored judge of built molecular structures.

Weddell decides, atom by atom, whether a built structure (or a whole
isomer/conformer manifold) is chemically realistic, and whether a manifold is
complete.  Two axes:

* **geometric** -- bond lengths, angles, hybridisation, aromatic planarity,
  coordination polyhedron, metal-donor distances, clashes, torn ligands,
  explosion/decoordination; both extrema (too close and too far);
* **group-theoretic** -- are all coordination isomers that the point group of
  the polyhedron allows present (Polya/Burnside counting), and is a given
  reference isomer among them.

The reference-free core needs only coordinates (plus the SMILES for the
SMILES-exact layer).  Crystal-anchored checks and locally generated calibration
tables are optional; see :mod:`delfin.weddell._config` for how they are configured.

Entry points: ``delfin weddell <command> ...``, ``delfin-weddell``,
``python -m delfin.weddell``; the library API is :func:`delfin.weddell.eye.full`,
:func:`delfin.weddell.eye.measure`, :func:`delfin.weddell.eye.coverage` and
:func:`delfin.weddell.detectors.full_verdict.run_full`.
"""

__all__: list = []
