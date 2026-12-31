"""The WEDDELL check of the structure editor, without any widget.

What the WEDDELL CHECK button under the MANTA row does, as functions a test
can call: pick what is judged (the structure on screen, and the ensemble the
isomer stepper walks when it belongs to that structure), pick the SMILES
(the one the structure was built from when it matches the structure; the
editor asks for one beside the button only when there is none), run the judge
(:func:`delfin.common.weddell_judge.judge_xyz`, in a child process) and turn
the answer into the HTML the panel shows; put the frames of an ensemble in
order, most realistic first (SORT FRAMES).

The editor only reads its widgets, calls :func:`run_check` on a background
thread and writes :func:`check_html` into the panel.
"""

from __future__ import annotations

import html
import math
import re
from collections import Counter
from typing import Any, Dict, List, Optional, Sequence, Tuple

from delfin.common import weddell_judge as _wj

#: The judge configuration the dashboard always runs: the best one DELFIN ships,
#: named in ONE place (delfin.common.weddell_judge.best_config), so a better
#: judge reaches the CHECK and SORT buttons without anything here changing.
JUDGE_CONFIG = "best"
#: How the panel names a configuration (the last, small line).
_CONFIG_WORDS = {"default": "as installed",
                 "paper_2026": "the settings validated in the MANTA/WEDDELL paper",
                 "best_2026_12": "the settings validated in the MANTA/WEDDELL paper "
                                 "and the checks measured better since"}


def _symbols_of(xyz_text: str) -> List[str]:
    frames = _wj.xyz_frames(xyz_text)
    return [row.split()[0] for row in frames[0][1]] if frames else []


def ensemble_text(shown_xyz: str, isomers: Sequence[Sequence[Any]]) -> Optional[str]:
    """The stepper's frames as one multi-frame xyz text, or ``None``.

    Only when there is more than one frame and the structure on screen has
    the same atoms in the same order as the first of them: an ensemble left
    over from an earlier build is not the ensemble of a structure pasted
    since. *isomers* is the editor's list of ``(xyz, atom_count, label)``.
    """
    if not isomers or len(isomers) < 2:
        return None
    blocks = []
    for k, item in enumerate(isomers):
        rows = [r for _c, rs in _wj.xyz_frames(str(item[0]))[:1] for r in rs]
        if not rows:
            return None
        label = str(item[2]) if len(item) > 2 and item[2] else f"frame {k + 1}"
        blocks.append(f"{len(rows)}\n{label}\n" + "\n".join(rows))
    first = _symbols_of(blocks[0])
    if not first or _symbols_of(shown_xyz) != first:
        return None
    return "\n".join(blocks) + "\n"


def _rounded_rows(xyz_text: str) -> List[Tuple[str, float, float, float]]:
    frames = _wj.xyz_frames(xyz_text)
    if not frames:
        return []
    out = []
    for row in frames[0][1]:
        sym, x, y, z = row.split()[:4]
        out.append((sym, round(float(x), 3), round(float(y), 3), round(float(z), 3)))
    return out


def shown_index(shown_xyz: str, isomers: Sequence[Sequence[Any]]) -> Optional[int]:
    """Which of *isomers* is the structure on screen, or ``None``.

    Compared by element and coordinates (to 0.001 A), so a header, a comment
    or the spacing of the columns does not matter.
    """
    shown = _rounded_rows(shown_xyz)
    if not shown:
        return None
    for k, item in enumerate(isomers or ()):
        if _rounded_rows(str(item[0])) == shown:
            return k
    return None


def _heavy_formula_of_smiles(smiles: str) -> Optional[Counter]:
    try:
        from rdkit import Chem
        mol = Chem.MolFromSmiles(smiles, sanitize=False)
    except Exception:                                   # noqa: BLE001
        return None
    if mol is None:
        return None
    return Counter(a.GetSymbol() for a in mol.GetAtoms() if a.GetSymbol() != "H")


def smiles_fits(smiles: str, xyz_text: str) -> Optional[bool]:
    """Whether the SMILES has the heavy atoms of the structure; ``None`` if unknown."""
    formula = _heavy_formula_of_smiles(smiles)
    symbols = _symbols_of(xyz_text)
    if formula is None or not symbols:
        return None
    return formula == Counter(s for s in symbols if s != "H")


def choose_smiles(typed: str, built_from: Optional[str],
                  shown_xyz: str) -> Tuple[Optional[str], List[str]]:
    """The SMILES the judge gets, and what the panel should say about it.

    A typed SMILES is used as typed (with a warning when its heavy atoms are
    not the structure's). The SMILES of the last build is used only when it
    fits the structure on screen; otherwise the check runs without one.
    """
    typed = (typed or "").strip()
    notes: List[str] = []
    if typed:
        if smiles_fits(typed, shown_xyz) is False:
            notes.append("the typed SMILES does not have the heavy atoms of the "
                         "structure on screen")
        return typed, notes
    built_from = (built_from or "").strip()
    if built_from:
        if smiles_fits(built_from, shown_xyz) is False:
            notes.append("the SMILES of the last build does not fit the structure "
                         "on screen, so it was not used")
            return None, notes
        return built_from, notes
    return None, notes


def own_frames_text(shown_xyz: str) -> Optional[str]:
    """The text itself as an ensemble when it holds more than one frame, else ``None``.

    A multi-frame xyz file pasted or loaded into the box (a trajectory, a
    conformer set, a builder's output) is judged frame by frame, like the
    ensemble of the isomer stepper.
    """
    frames = _wj.xyz_frames(shown_xyz)
    if len(frames) < 2:
        return None
    return "".join(f"{len(rows)}\n{comment}\n" + "\n".join(rows) + "\n"
                   for comment, rows in frames)


#: Said when the structure is judged without a SMILES.
NO_SMILES_NOTE = ("judged on the geometry alone: no SMILES of this structure is known. "
                  "The checks that need its bonds as written (bonds missing or added, "
                  "stereo, metal-donor bonds lost) and the isomer count of an ensemble "
                  "need one: type it beside WEDDELL CHECK.")


#: Frames above which a login node is told that a job judges them better.
LOGIN_NODE_LARGE = 500


def _what_is_judged(shown_xyz: str, isomers: Sequence[Sequence[Any]],
                    scope: str) -> Tuple[Optional[str], str]:
    """The ensemble (or ``None``) and the scope that really applies to it."""
    ensemble = ensemble_text(shown_xyz, isomers)
    if ensemble is None:
        ensemble = own_frames_text(shown_xyz)
        if ensemble is not None:
            scope = "all"
    return ensemble, scope


def login_node_advice(n_frames: int) -> Optional[str]:
    """One plain sentence when *n_frames* is a lot for a shared login node, else ``None``."""
    if int(n_frames or 0) <= LOGIN_NODE_LARGE or not _wj._on_login_node():
        return None
    return (f"This is a shared login node, so WEDDELL judges these {n_frames} frames with "
            f"at most {_wj.LOGIN_NODE_WORKERS} workers and it takes a while: an ensemble "
            "this large is better judged in a job (start the dashboard with delfin-voila "
            "--job), or press Stop and check only the frame on screen with WEDDELL CHECK.")


def plan(shown_xyz: str, *, isomers: Sequence[Sequence[Any]] = (), scope: str = "shown",
         workers: Optional[int] = None) -> Dict[str, Any]:
    """What :func:`run_check` will judge: ``{n_frames, workers, advice}``.

    ``n_frames`` are the frames judged one by one, ``workers`` the children
    that judge them side by side, ``advice`` the login-node sentence or
    ``None``.
    """
    ensemble, scope = _what_is_judged(shown_xyz, isomers, scope)
    n = len(_wj.xyz_frames(ensemble)) if (scope == "all" and ensemble) else 1
    return {"n_frames": n, "workers": _wj.worker_policy(n, requested=workers)["workers"],
            "advice": login_node_advice(n)}


def progress_html(done: int, total: int, *, workers: int = 1,
                  advice: Optional[str] = None) -> str:
    """The panel while WEDDELL judges: how many frames of how many, by how many workers."""
    worker_words = f"{workers} worker{'s' if workers != 1 else ''}"
    line = (f"<i style='color:#888'>WEDDELL is judging {total} frame"
            f"{'s' if total != 1 else ''}: {done}/{total} ({worker_words})</i>")
    if advice:
        line += f"<div style='color:#ef6c00;font-size:12px;margin-top:4px'>{_esc(advice)}</div>"
    return line


def run_check(shown_xyz: str, *, isomers: Sequence[Sequence[Any]] = (),
              typed_smiles: str = "", built_from: Optional[str] = None,
              scope: str = "shown", config: str = JUDGE_CONFIG,
              timeout: Optional[float] = None, workers: Optional[int] = None,
              progress=None, cancel=None, cache=None,
              on_workers=None, energy: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
    """The whole check, widget-free: ``{smiles, notes, full, coverage}``.

    ``full`` is the judge record of the shown frame (*scope* ``shown``) or of
    every frame of the ensemble (``all``); ``coverage`` is the isomer axis of
    the ensemble when there is one and a SMILES is known, else ``None``. The
    ensemble is the stepper's (*isomers*) when it belongs to the structure on
    screen, else the frames of the text itself when it holds more than one --
    those are always all judged. *config* ``best`` is the best judge
    configuration DELFIN ships (``weddell_judge.best_config``).

    The frames are judged by *workers* children side by side
    (``weddell_judge.worker_policy`` when not given); the isomer count, which
    needs every frame at once, runs after them in one child. *timeout*
    is one child's whole limit (none: a frame without an answer for
    ``weddell_judge.frame_timeout()`` is stopped and the rest go on);
    *progress* hears ``(frames judged, frames)``, *on_workers* how many
    children were started, *cancel* (an event) stops it all, and *cache* (a
    ``weddell_judge.JudgeCache``) spares what was judged before.

    *energy* (SORT FRAMES' energy choice, :func:`sort_energies`) adds
    ``energy``: the energies of the first clean frames of the ensemble, for
    :func:`order_by_realism`.  ``None`` or method none: no key, as before.
    """
    smiles, notes = choose_smiles(typed_smiles, built_from, shown_xyz)
    ensemble, scope = _what_is_judged(shown_xyz, isomers, scope)
    common = dict(mode="full", config=config, timeout=timeout, workers=workers,
                  progress=progress, cancel=cancel, cache=cache, on_workers=on_workers)
    if scope == "all" and ensemble:
        full = _wj.judge_xyz(ensemble, smiles, frames="all", **common)
    else:
        full = _wj.judge_xyz(shown_xyz, smiles, **common)
    coverage = None
    if ensemble and smiles:
        # One child over every frame (the count needs them together); it reads
        # the isomers of the first frames only and takes about a second.
        coverage = _wj.judge_xyz(ensemble, smiles, mode="coverage", config=config,
                                 timeout=timeout, cancel=cancel, cache=cache)
    if not smiles:
        # One plain sentence instead of the judge's own notes about it.
        full = dict(full, notes=[n for n in (full.get("notes") or [])
                                 if not str(n).startswith("no SMILES given")])
        notes.append(NO_SMILES_NOTE)
    out = {"smiles": smiles, "notes": notes, "full": full, "coverage": coverage}
    if energy and str(energy.get("method") or "none").lower() != "none" and scope == "all" \
            and ensemble:
        out["energy"] = sort_energies(full.get("frames") or [],
                                      [rows for _c, rows in _wj.xyz_frames(ensemble)],
                                      energy, cancel=cancel)
    return out


def _esc(value: Any) -> str:
    return html.escape("" if value is None else str(value))


#: How many frames the all-frames table lists before it says how many more.
TABLE_ROWS = 40


def _score(frame: Dict[str, Any]) -> Optional[float]:
    """The frame's WEDDELL score: the gate score (everything the judge sees),
    else the realism score. Lower is better."""
    for key in ("gate_score", "realism_score"):
        value = frame.get(key)
        try:
            return float(value)
        except (TypeError, ValueError):
            continue
    return None


def order_by_realism(frames: Sequence[Dict[str, Any]],
                     energy: Optional[Dict[str, Any]] = None) -> List[int]:
    """The frame indices, most realistic first.

    Frames the judge could not read go last; then fewer hard findings first,
    then the lower score, then the order they were built in. When the judge
    that read the frames had ``WEDDELL2_COD_LIKELIHOOD=1`` (the frames carry
    ``cod_coord_score``: the surprise beyond the calibrated p99.9 line, 0 for
    a frame within it), that likelihood comes between the hard findings and
    the score; a frame without a value counts as 0, so without a table the
    order is today's. The order follows the readings, not this process's
    environment: it is the order of the configuration the judge ran with.

    When the judge had ``WEDDELL2_FINE_ORDER=1`` (the frames carry
    ``cod_fine``), a score up to the dead zone counts as 0
    (:func:`delfin.weddell.detectors.cod_fine.dead_zone`) and the fine key
    (scored first, then the lower F, F at the metal, the worst coordinate)
    comes after the score and before the build order.  Not for an ensemble
    whose every frame carries the energy of the program that made it (a
    relaxed ensemble, :func:`file_energies`) while no energy is chosen: it is
    ordered as with the switch off, F has no effect (user decision 27.12. and 31.12.;
    :func:`reorder` says so).

    *energy* (``run_check(energy=...)``'s ``result["energy"]``) puts the clean
    frames it has energies for in energy order, the realism order breaking
    ties; a head frame without an energy keeps its place, every other frame
    its realism place behind them.  ``None``, or no frame got an energy: the
    realism order.
    """
    applied = _energy_applied(energy)
    order = _realism_order(frames, _fine_sort_keys(frames, relaxed_stays=not applied))
    if not applied:
        return order
    from delfin.workflows.selection_energy import selection_energy_order
    head = [row["index"] for row in energy["frames"] if row["index"] in order]
    energies = {(row["index"], int(m)): value for row in energy["frames"]
                for m, value in (row.get("energy_kcal") or {}).items()}
    moved = selection_energy_order(head, energies, energy["multiplicities"],
                                   energy["first_multiplicity"], energy.get("tie_kcal") or 0.0)
    first = set(moved)
    return moved + [k for k in order if k not in first]


def _energy_applied(energy: Optional[Dict[str, Any]]) -> bool:
    return bool(energy and energy.get("frames") and energy.get("applied", True))


def _realism_order(frames: Sequence[Dict[str, Any]], fine_keys=None) -> List[int]:
    """:func:`order_by_realism` without the energy; *fine_keys* from :func:`_fine_sort_keys`
    (None: today's key)."""
    codlik_value = _codlik_order_value(frames)

    def key(k: int):
        frame = frames[k]
        score = _score(frame)
        head = (bool(frame.get("error")) or score is None, int(frame.get("n_hard") or 0))
        if codlik_value is not None:
            head += (codlik_value(frame.get("cod_coord_score")),)
        if fine_keys is None:
            return head + (score if score is not None else float("inf"), k)
        dead_zone, fine_key = fine_keys
        return (head + (dead_zone(score) if score is not None else float("inf"),)
                + fine_key(frame) + (k,))
    return sorted(range(len(frames)), key=key)


def _fine_sort_keys(frames: Sequence[Dict[str, Any]], relaxed_stays: bool = False):
    """``(dead_zone, fine_key)`` when the judge scored the frames with F (a frame carries
    ``cod_fine``: the judge ran with WEDDELL2_FINE_ORDER=1), else None (today's order).
    *relaxed_stays*: None as well for an ensemble that carries file energies
    (:func:`file_energies`), so F does not reorder it."""
    from delfin.weddell.detectors.cod_fine import dead_zone, fine_key, fine_scored
    if not fine_scored(frames) or (relaxed_stays and file_energies(frames)):
        return None
    return dead_zone, fine_key


def file_energies(frames: Sequence[Dict[str, Any]]) -> bool:
    """Whether every frame (at least two) carries in its label (the xyz comment line) a total
    energy as a conformer program writes it: a finite negative number
    (:func:`delfin.dashboard.energy_labels.extract_comment_energy`: the first decimal number of
    the line, or an Epreopt value).  Such an ensemble is taken as relaxed.  Limits: relative
    energies (the first frame 0.0) read as a builder ensemble, and a builder whose every label
    carries a negative decimal number reads as relaxed."""
    if len(frames) < 2:
        return False
    from delfin.dashboard.energy_labels import extract_comment_energy
    for frame in frames:
        value = extract_comment_energy(frame.get("label")) if isinstance(frame, dict) else None
        if value is None or not math.isfinite(value) or value >= 0.0:
            return False
    return True


#: What SORT FRAMES says when F stays out of a relaxed ensemble (user decision 27.12.).
FILE_ENERGY_NOTE = ("Every frame carries the energy of the program that made it (xyz comment "
                    "line). With no energy chosen, the fine number F does not reorder these "
                    "frames: WEDDELL's verdict orders them as without F, and the file's order "
                    "decides among equals. Choose an energy to order them by energy, F breaking "
                    "ties.")


def fine_note(result: Dict[str, Any]) -> Optional[str]:
    """:data:`FILE_ENERGY_NOTE` when the frames carry ``cod_fine`` and file energies and no energy
    ordered them, else None."""
    frames = list((result.get("full") or {}).get("frames") or [])
    if _energy_applied(result.get("energy")) or _fine_sort_keys(frames) is None:
        return None
    return FILE_ENERGY_NOTE if file_energies(frames) else None


def _clean_frame(frame: Dict[str, Any]) -> bool:
    return not frame.get("error") and _score(frame) is not None and not frame.get("n_hard")


def sort_energies(frames: Sequence[Dict[str, Any]], rows: Sequence[Sequence[str]],
                  energy: Dict[str, Any], cancel=None) -> Dict[str, Any]:
    """Energies of the first K clean frames in realism order, for SORT FRAMES.

    *energy* is the panel's choice: ``method`` (gfnff, gfn2, gxtb), ``mode``
    (sp, opt), ``charge`` and ``multiplicity`` (the submit form's q and M:
    stated, never chosen here) and optionally ``k`` (10).  The energies come
    from the funnel's energy head (:mod:`delfin.workflows.selection_energy`),
    with its per-frame g-xTB -> GFN2 fallback.
    """
    from delfin.workflows import selection_energy as se
    import time
    request = se.EnergyRequest(
        method=se.energy_method_of(energy.get("method")),
        mode=se.energy_mode_of(energy.get("mode")), k=int(energy.get("k") or 10),
        context=se.stated_energy_context(energy.get("charge") or 0,
                                         energy.get("multiplicity") or 1,
                                         "the submit form's q and M"),
        workers=max(1, min(8, int(energy.get("workers") or 4))))
    if not request.on or len(rows) != len(frames):
        return {}
    started = time.monotonic()
    # an energy is being chosen: its head is taken from the realism order with F (if scored)
    realism = _realism_order(frames, _fine_sort_keys(frames))
    head = [k for k in realism if _clean_frame(frames[k])][:request.k]
    found, per_frame, ranked_by, notes = se.compute_selection_energies(
        {k: rows[k] for k in head}, request, cancel=cancel)
    return se.energy_record(request, head, found, per_frame, ranked_by, notes,
                            time.monotonic() - started)


def _codlik_order_value(frames: Sequence[Dict[str, Any]]):
    """The likelihood's sort number when the judge scored the frames with it (a frame carries
    ``cod_coord_score``: the judge ran with WEDDELL2_COD_LIKELIHOOD=1), else None (today's order)."""
    if not any(isinstance(f, dict) and "cod_coord_score" in f for f in frames):
        return None
    from delfin.weddell.detectors.cod_coord_likelihood import order_value
    return order_value


def reorder(result: Dict[str, Any], order: Sequence[int]) -> Dict[str, Any]:
    """*result* with its frames in *order*, numbered as they now stand."""
    full = dict(result.get("full") or {})
    frames = list(full.get("frames") or [])
    full["frames"] = [dict(frames[k], index=new) for new, k in enumerate(order)]
    note = fine_note(result)
    if note is None:
        return dict(result, full=full, sorted_by_realism=True)
    return dict(result, full=full, sorted_by_realism=True,
                notes=list(result.get("notes") or []) + [note])


#: What a finding means, in words a chemist reads at a glance. The judge's
#: own name for it stays beside the words (small, grey) for whoever wants to
#: look it up; a kind not listed here shows that name alone.
_PLAIN = {
    "missing": "Bond from the SMILES is missing",
    "topology": "Bonding differs from the SMILES",
    "topoloss": "Bonding differs from the SMILES",
    "hyb-angle": "Angle does not fit the atom's hybridisation",
    "aromatic_bla": "Aromatic ring with alternating bond lengths",
    "equiv_bond_alternance": "Equivalent bonds with alternating lengths",
    "aromatic_homa_loss": "Aromatic ring has lost its aromatic shape",
    "aromatic-nonplanar": "Aromatic ring is not flat",
    "non-planar": "Group that should be flat is bent",
    "severe_overlap": "Atoms overlap",
    "intclash_pair": "Atoms too close together",
    "h-nonbonded-crush": "Hydrogen pressed against another atom",
    "ml-nonbonded-collapse": "Atom pressed against the metal",
    "metal_overlap": "Atom too close to the metal",
    "stretched": "Bond stretched too far",
    "org-too-long": "Bond stretched too far",
    "geomfault_overstretch": "Bond stretched too far",
    "compressed": "Bond too short",
    "bond_too_short": "Bond too short",
    "ml-too-long": "Metal-ligand bond too long",
    "ml-donor-uncoordinated": "Donor atom not bound to the metal",
    "coordgeom_decoord": "Donor atom not bound to the metal",
    "metal_decoord": "Donor atom not bound to the metal",
    "mdbreak": "Donor atom not bound to the metal",
    "hapto_decoord": "η-ligand has come off the metal",
    "hapto_slip": "η-ligand slipped sideways on the metal",
    "pi_face_slip": "η-ligand slipped sideways on the metal",
    "hapto_nonplanar": "η-ring is not flat",
    "coord-angle-off": "Angles at the metal are off",
    "coordangle_rmsd": "Angles at the metal are off",
    "donor-angle-off": "Donor points away from the metal",
    "mer_fac_mismatch": "Wrong mer/fac arrangement",
    "cis_trans_mismatch": "Ligands in the wrong cis/trans arrangement",
    "arrangement-swap": "Ligands in swapped positions",
    "stereo_cip_inverted": "Stereocentre inverted (R/S)",
    "stereo_rs_inverted": "Stereocentre inverted (R/S)",
    "rs_inverted": "Stereocentre inverted (R/S)",
    "chirality_mismatch": "Wrong chirality",
    "ez_half_rotated": "Double bond twisted out of E/Z",
    "ez_swapped": "Double bond has the wrong E/Z geometry",
    "atropisomer_sign_mismatch": "Wrong atropisomer",
    "helical_mismatch": "Wrong helicity",
    "ring_pierced": "A ring is pierced by another part of the molecule",
    "mechanical_interlock": "Parts interlocked like chain links",
    "ring_high_energy_pucker": "Ring in a strained conformation",
    "macrocycle_broken": "Macrocycle broken open",
    "geomfault_fragmented": "Molecule has fallen apart",
    "geomfault_isolated": "Atom stranded away from the molecule",
    "h-missing": "Hydrogen missing",
    "h-dissociated": "Hydrogen has come off",
    "h-misparented": "Hydrogen sits on the wrong atom",
    "h-impossible": "Hydrogen with impossible bonding",
    "proton_valence_impossible": "Hydrogen with impossible bonding",
    "metal_hydride_too_short": "Metal-hydride bond too short",
    "hydride-too-long": "Metal-hydride bond too long",
    "mm_distance": "Unusual metal-metal distance",
    "methyl_broken": "Methyl group distorted",
    "nitrate_broken": "Nitrate group distorted",
    "sp-not-linear": "Linear group is bent",
    "linear-centre-bent": "Linear group is bent",
    "graph-linear-bent": "Linear group is bent",
    "torsion-band": "Unusual twist around a bond",
    "torsion-wrong-fold": "Unusual twist around a bond",
    # the core detector's kinds, read past their core_ prefix
    "bond": "Bond length outside the usual range",
    "torn": "Bond torn apart",
    "angle": "Bond angle outside the usual range",
    "clash": "Atoms too close together",
    "hclash": "Hydrogen too close to another atom",
    "hhclash": "Hydrogens too close together",
    "md": "Metal-donor distance off",
    "coord": "Coordination geometry off",
    "planar": "Group that should be flat is bent",
    "decoord": "Donor atom not bound to the metal",
    "explode": "Structure blown apart",
    "geom": "Geometry distorted",
    "geomfault_collision": "Atoms collide",
    "xh_stretch": "Bond to hydrogen stretched",
    "xh_collision": "Hydrogen too close to another atom",
    "xh_orphan": "Hydrogen bound to nothing",
    "pyramidal_sp2": "Flat (sp2) atom is pyramidal",
    # what the best judge configuration adds most often (a survey of the shipped examples)
    "linkage_mode_realized": "Ligand that can bind two ways: bound through this atom",
    "donor_local_geom_linear": "Donor atom linear at the metal (should be bent)",
    "mddir_donor_linearized": "Donor atom linear at the metal",
    "twocoord_linearized": "Two-coordinate atom forced linear",
    "mddir_aromatic_face": "Ring donor not pointing at the metal",
    "chelate_oop_mer": "Metal out of the plane of its donors",
    "chelate_oop_planarset": "Metal out of the plane of its donors",
    "cyclometal": "Chelate ring not closed at the metal",
    "stereo_geom_flat_stereocenter": "Stereocentre flattened",
    "xh-angle": "Angle at a hydrogen does not fit the atom's hybridisation",
    "h-contact": "Hydrogen too close to a non-bonded atom",
    "ml_asym_radial_outlier": "One metal-ligand bond much longer than the others",
}


def _humane(kind: Any) -> str:
    return str(kind or "finding").replace("_", " ")


def plain_words(kind: Any) -> str:
    """The finding *kind* in plain words; the judge's name when none are known.

    A detector prefix (``smiles_``, ``topodiag_``, ``core_``) is read past, so
    ``smiles_hyb-angle`` reads as ``hyb-angle`` does.
    """
    name = str(kind or "")
    if name in _PLAIN:
        return _PLAIN[name]
    for prefix in ("smiles_", "topodiag_", "core_"):
        if name.startswith(prefix) and name[len(prefix):] in _PLAIN:
            return _PLAIN[name[len(prefix):]]
    words = _humane(name)
    return words[:1].upper() + words[1:]


def mark_js() -> str:
    """What a finding calls on the pointer: mark its atoms, unmark, keep.

    Pointing at a finding draws a red sphere on each of its atoms, its atom
    names beside them and, for two atoms, the bond between them, in the
    viewer of the editor whose scope is given (looked up the way the editor
    looks it up). Moving away clears it; a click keeps it until clicked
    again, so the structure can be turned with the atoms still marked.
    """
    return (
        "(function(){"
        "var W=window;"
        "W.__delfinWeddellMarks=W.__delfinWeddellMarks||{};"
        "W.__delfinWeddellPins=W.__delfinWeddellPins||{};"
        "function viewer(scope){return (W._submitMolViewerByScope||{})[scope];}"
        "function clear(scope){var v=viewer(scope),m=W.__delfinWeddellMarks[scope]||[];"
        "m.forEach(function(s){try{if(s.label){v&&v.removeLabel(s.label);}"
        "else{v&&v.removeShape(s.shape);}}catch(e){}});"
        "W.__delfinWeddellMarks[scope]=[];try{v&&v.render();}catch(e){}}"
        "function draw(scope,atoms,names){clear(scope);var v=viewer(scope);if(!v)return;"
        "var model=v.getModel&&v.getModel();if(!model)return;"
        "var all=model.selectedAtoms({}),m=W.__delfinWeddellMarks[scope],at=[];"
        "(atoms||[]).forEach(function(i,k){var a=all[i];if(!a)return;at.push(a);"
        "try{m.push({shape:v.addSphere({center:{x:a.x,y:a.y,z:a.z},radius:0.7,"
        "color:'#e53935',opacity:0.5})});}catch(e){}"
        "var name=(names||[])[k];if(name){try{m.push({label:v.addLabel(String(name),"
        "{position:{x:a.x,y:a.y,z:a.z},fontSize:13,fontColor:'white',"
        "backgroundColor:'#c62828',backgroundOpacity:0.9,inFront:true,"
        "screenOffset:{x:14,y:-14}})});}catch(e){}}});"
        "if(at.length===2){try{m.push({shape:v.addCylinder({"
        "start:{x:at[0].x,y:at[0].y,z:at[0].z},end:{x:at[1].x,y:at[1].y,z:at[1].z},"
        "radius:0.2,color:'#e53935',dashed:true,fromCap:1,toCap:1})});}catch(e){}}"
        "try{v.render();}catch(e){}}"
        "W.__delfinWeddellMark=function(scope,atoms,names){draw(scope,atoms,names);};"
        "W.__delfinWeddellUnmark=function(scope){var p=W.__delfinWeddellPins[scope];"
        "if(p){draw(scope,p.atoms,p.names);}else{clear(scope);}};"
        "W.__delfinWeddellPin=function(scope,atoms,names,el){"
        "var p=W.__delfinWeddellPins[scope],key=JSON.stringify(atoms);"
        "var box=el&&el.closest?el.closest('.delfin-weddell'):null;"
        "if(box){box.querySelectorAll('.delfin-weddell-finding.kept').forEach("
        "function(r){r.classList.remove('kept');});}"
        "if(p&&p.key===key){W.__delfinWeddellPins[scope]=null;clear(scope);return;}"
        "W.__delfinWeddellPins[scope]={key:key,atoms:atoms,names:names};"
        "if(el&&el.classList){el.classList.add('kept');}draw(scope,atoms,names);};"
        "})();"
    )


def _hover(scope_id: Optional[str], atoms: Sequence[int], names: Sequence[str]) -> str:
    if not scope_id or not atoms:
        return ""
    import json
    scope = html.escape(json.dumps(str(scope_id)), quote=True)
    marked = html.escape(json.dumps([int(a) for a in atoms]), quote=True)
    named = html.escape(json.dumps([str(n) for n in names]), quote=True)
    return (f" onmouseenter=\"window.__delfinWeddellMark&amp;&amp;"
            f"window.__delfinWeddellMark({scope},{marked},{named})\""
            f" onmouseleave=\"window.__delfinWeddellUnmark&amp;&amp;"
            f"window.__delfinWeddellUnmark({scope})\""
            f" onclick=\"window.__delfinWeddellPin&amp;&amp;"
            f"window.__delfinWeddellPin({scope},{marked},{named},this)\"")


#: The panel's look, in the dashboard's own: status colours as everywhere,
#: greys #6b7280 / #9ca3af, borders #e5e7eb, group labels as the agent
#: activity's, a finding as a skill proposal's card (3px edge). A finding
#: lights up under the pointer, a kept one stays lit.
_STYLE = (
    "<style>"
    ".delfin-weddell{font-size:13px;line-height:1.4;max-width:760px;"
    # A long report scrolls in its own box instead of making the page long
    # (user, 21.12.2026); the verdict line stays on top while it scrolls.
    "max-height:420px;overflow-y:auto;overscroll-behavior:contain;padding-right:4px}"
    ".delfin-weddell .wd-head{position:sticky;top:0;background:#fff;z-index:1}"
    ".delfin-weddell .wd-head{display:flex;align-items:baseline;gap:8px;flex-wrap:wrap}"
    ".delfin-weddell .wd-verdict{font-size:15px;font-weight:bold;margin:4px 0 6px}"
    ".delfin-weddell .wd-group{font-size:10px;font-weight:600;text-transform:uppercase;"
    "letter-spacing:0.4px;color:#6b7280;margin:8px 0 2px}"
    ".delfin-weddell-finding{padding:6px 10px;margin:3px 0;border-left:3px solid #e5e7eb}"
    ".delfin-weddell-finding.hard{border-left-color:#c62828}"
    ".delfin-weddell-finding.soft{border-left-color:#ef6c00}"
    ".delfin-weddell-finding.marks{cursor:pointer}"
    ".delfin-weddell-finding.marks:hover{background:#fdecea}"
    ".delfin-weddell-finding.kept{background:#fdecea;box-shadow:inset 0 0 0 1px #e57373}"
    ".delfin-weddell .wd-atoms{font-family:monospace;background:#f3f4f6;padding:0 4px;"
    "border-radius:3px}"
    ".delfin-weddell .wd-detail{color:#6b7280;font-size:12px}"
    ".delfin-weddell .wd-code{color:#9ca3af;font-size:11px}"
    ".delfin-weddell .wd-quiet{color:#6b7280;font-size:12px}"
    ".delfin-weddell table{border-collapse:collapse;font-size:12px;margin:4px 0}"
    ".delfin-weddell td,.delfin-weddell th{padding:2px 8px 2px 0;text-align:left}"
    "</style>"
)

_SCORE_HELP = ("WEDDELL score: how far the structure lies from what real (crystal) "
               "structures look like. 0 is as realistic as it gets; lower is better.")


def _finding_row(f: Dict[str, Any], scope_id: Optional[str]) -> str:
    hard = bool(f.get("hard"))
    names = [str(n) for n in (f.get("atom_names") or [])]
    atoms = ", ".join(names) or str(f.get("where") or "")
    severity = f.get("severity")
    try:
        severity = round(float(severity), 3)
    except (TypeError, ValueError):
        pass
    title = html.escape(
        f"{'must be fixed' if hard else 'worth a look'} · severity {severity} "
        "(how far outside the usual range)", quote=True)
    hover = _hover(scope_id, f.get("atoms") or [], names)
    classes = "delfin-weddell-finding " + ("hard" if hard else "soft")
    if hover:
        classes += " marks"
    plain = _plain_sentence(f)
    return (f"<div class='{classes}' title='{title}'{hover}>"
            f"<span style='color:{'#c62828' if hard else '#ef6c00'};font-weight:bold'>"
            f"{'✗' if hard else '⚠'}</span> "
            f"<b>{_esc(plain_words(f.get('type')))}</b>"
            + (f" <span class='wd-atoms'>{_esc(atoms)}</span>" if atoms else "")
            + (f"<div class='wd-plain'>{_esc(plain)}</div>" if plain else "")
            + (f"<details><summary style='cursor:pointer;color:#6b7280;"
               f"font-size:12px'>details</summary>"
               f"<span class='wd-code'>{_esc(_humane(f.get('type')))}</span>"
               f"<div class='wd-detail'>{_esc(f.get('detail'))}</div></details>"
               if f.get("detail") else "")
            + "</div>")


def _findings_list(findings: Sequence[Dict[str, Any]], scope_id: Optional[str]) -> str:
    if not findings:
        return ""
    hard = [f for f in findings if f.get("hard")]
    soft = [f for f in findings if not f.get("hard")]
    parts = []
    if hard:
        parts.append("<div class='wd-group'>Must be fixed</div>"
                     + "".join(_finding_row(f, scope_id) for f in hard))
    if soft:
        parts.append("<div class='wd-group'>Worth a look</div>"
                     + "".join(_finding_row(f, scope_id) for f in soft))
    if scope_id and any(f.get("atoms") for f in findings):
        parts.append("<div class='wd-quiet' style='margin-top:4px'>Point at a line to "
                     "mark its atoms in the 3D view; click it to keep them marked.</div>")
    return "".join(parts)


def _verdict(frame: Dict[str, Any]) -> Tuple[str, str]:
    """(icon and words, colour) for one frame."""
    if frame.get("error"):
        return "✗ not judged", "#c62828"
    hard = int(frame.get("n_hard") or 0)
    total = int(frame.get("n_findings") or 0)
    advisories = max(0, total - hard)
    check = f"{advisories} point{'s' if advisories != 1 else ''} to check"
    if hard:
        words = f"{hard} problem{'s' if hard != 1 else ''} to fix"
        return "✗ " + words + (f", {check}" if advisories else ""), "#c62828"
    if advisories:
        return "⚠ " + check, "#ef6c00"
    return "✓ looks realistic", "#2e7d32"


def _headline(frame: Dict[str, Any]) -> Tuple[str, str]:
    """The one sentence a single structure is summed up in."""
    words, colour = _verdict(frame)
    if frame.get("error"):
        return "✗ WEDDELL could not judge this structure", colour
    if int(frame.get("n_hard") or 0):
        return "✗ Not realistic yet: " + words[2:], colour
    if int(frame.get("n_findings") or 0):
        return "⚠ Realistic, with " + words[2:], colour
    return "✓ Looks realistic: no problems found", colour


def _score_text(frame: Dict[str, Any]) -> str:
    score = _score(frame)
    return "" if score is None else f"score {round(score, 2)}"


def _score_badge(frame: Dict[str, Any]) -> str:
    text = _score_text(frame)
    if not text:
        return ""
    return (f"<span class='wd-quiet' title='{html.escape(_SCORE_HELP, quote=True)}' "
            f"style='cursor:help;border-bottom:1px dotted #9ca3af'>{_esc(text)}</span>")


# ----------------------------------------------------------------------
# Reading the panel aloud: grouping, chemical row names and plain
# sentences. Nothing here changes a verdict, a threshold or a ranking --
# only what the panel shows about them.

#: The coordination geometries the builder names (the vocabulary of the
#: judge's isomer labels and of the coordangle reference, which writes it
#: with an underscore: ``square_planar``).
_GEOMETRY_WORDS = ("square-planar", "see-saw", "tetrahedral", "octahedral",
                   "trigonal-pyramidal", "square-pyramidal", "linear")

_CONF_RE = re.compile(r"\bconf[- ]?(\d+)\b", re.IGNORECASE)
_ISOMER_RE = re.compile(r"\bisomer[- ]?(\d+)\b", re.IGNORECASE)

#: The coordangle detail line the detector writes (full_verdict.py:418):
#: ``donor-M-donor angle-RMSD 29.0deg > CCDC-p95 18.5deg for square_planar``
#: -- no "coordangle" token in it, that word lives in the finding type. The
#: plain sentence reads these; nothing is invented.
_COORDANGLE_RE = re.compile(
    r"angle-RMSD\s+([0-9.]+)\s*deg\s*>\s*"
    r"CCDC-p95\s+([0-9.]+)\s*deg\s+for\s+([a-z_]+)", re.IGNORECASE)

#: The ``where`` line: ``metal Cd7 square_planar CN4`` -- the metal atom
#: with its index, for the plain sentence's subject.
_WHERE_METAL_RE = re.compile(r"metal\s+([A-Za-z]+)(\d+)")

#: Older detail lines lead with the atom: ``Cd7 coordangle rmsd / ...``.
_DETAIL_ATOM_RE = re.compile(r"^\s*([A-Z][a-z]+\d+)")


def _metal_of(frame: Dict[str, Any]) -> Optional[str]:
    """The metal, when the finding's own data names it: from ``where``
    (``metal Cd7 ...``), the atoms the finding marks, or the atom that
    leads an older detail line (``Cd7 ...`` -> ``Cd``)."""
    for f in frame.get("findings") or []:
        if f.get("type") not in ("coordangle_rmsd", "coordangle"):
            continue
        m = _WHERE_METAL_RE.search(str(f.get("where") or ""))
        if m:
            return m.group(1)
        for name in f.get("atom_names") or []:
            element = re.match(r"[A-Z][a-z]*", str(name))
            if element:
                return element.group(0)
        d = _DETAIL_ATOM_RE.match(str(f.get("detail") or ""))
        if d:
            return re.match(r"[A-Z][a-z]*", d.group(1)).group(0)
    return None


def _geometry_of(frame: Dict[str, Any]) -> str:
    """The polyhedron at the metal: from the builder's label prefix when it
    writes one, else from the reference geometry in the finding's detail
    or its ``where`` line."""
    label = str(frame.get("label") or "").replace("_", "-").lower()
    for geometry in _GEOMETRY_WORDS:
        if label.startswith(geometry):
            return geometry
    for f in frame.get("findings") or []:
        if f.get("type") not in ("coordangle_rmsd", "coordangle"):
            continue
        m = _COORDANGLE_RE.search(str(f.get("detail") or ""))
        if m:
            return m.group(3).replace("_", "-")
        m = _WHERE_METAL_RE.search(str(f.get("where") or ""))
        if m:
            where_shape = str(f.get("where") or "").split()
            if len(where_shape) >= 3:
                return where_shape[2].replace("_", "-")
    return ""


def _chemical_name(frame: Dict[str, Any], metal: Optional[str] = None) -> str:
    """The row's chemical name: the polyhedron at the metal plus the
    conformer or isomer number WEDDELL's own isomer key gives (``-confN``,
    ``Isomer N``). The builder's label stays in the tooltip; when nothing
    parses, the label stays as the name."""
    label = str(frame.get("label") or "")
    conf = _CONF_RE.search(label)
    isomer = _ISOMER_RE.search(label)
    if conf:
        phrase = f"conformer {int(conf.group(1))}"
    elif isomer:
        phrase = f"isomer {int(isomer.group(1))}"
    else:
        phrase = ""
    geometry = _geometry_of(frame)
    if geometry:
        who = metal or _metal_of(frame)
        name = geometry + (f" {who}" if who else "")
        return name + (f", {phrase}" if phrase else "")
    return phrase or label


def _plain_sentence(f: Dict[str, Any]) -> Optional[str]:
    """One plain sentence for a finding, read from its own detail line --
    ``None`` when the detail carries nothing the sentence can say."""
    if f.get("type") not in ("coordangle_rmsd", "coordangle"):
        return None
    m = _COORDANGLE_RE.search(str(f.get("detail") or ""))
    if not m:
        return None
    metal = None
    w = _WHERE_METAL_RE.search(str(f.get("where") or ""))
    if w:
        metal = w.group(1)
    else:
        for name in f.get("atom_names") or []:
            element = re.match(r"[A-Z][a-z]*", str(name))
            if element:
                metal = element.group(0)
                break
        d = _DETAIL_ATOM_RE.match(str(f.get("detail") or ""))
        if d:
            metal = re.match(r"[A-Z][a-z]*", d.group(1)).group(0)
    measured = int(round(float(m.group(1))))
    crystal = int(round(float(m.group(2))))
    geometry = m.group(3).replace("_", "-")
    who = metal or "metal"
    return (f"The angles at the {who} are {measured}\u00b0 away from a "
            f"{geometry} arrangement; in crystals this is at most about "
            f"{crystal}\u00b0")


def _frame_signature(frame: Dict[str, Any]) -> tuple:
    """What makes two frames the same structure judged the same way: the
    builder repeats frames *under the same label*, and their score and
    findings read identically. The label is part of the identity -- two
    different conformers never share a row, whatever their scores say.
    A finding can be partial (the detector writes only what it knows);
    its fields are read with ``or ""`` so the sort never compares None
    against a string."""
    findings = tuple(sorted((f.get("type") or "", f.get("where") or "",
                             f.get("detail") or "", f.get("severity") or 0.0,
                             bool(f.get("hard")),
                             tuple(f.get("atoms") or []))
                            for f in (frame.get("findings") or [])))
    return (str(frame.get("label") or ""), frame.get("error"),
            int(frame.get("n_hard") or 0),
            int(frame.get("n_findings") or 0), _score(frame), findings)


def _groups(frames: Sequence[Dict[str, Any]]) -> List[List[Any]]:
    """Consecutive identical frames as ``[signature, [frames]]`` runs.
    Grouping never reorders: the offered order stays as it was."""
    groups: List[List[Any]] = []
    for frame in frames:
        sig = _frame_signature(frame)
        if groups and groups[-1][0] == sig:
            groups[-1][1].append(frame)
        else:
            groups.append([sig, [frame]])
    return groups


#: The isomer-count verdicts of the judge, in words.
_ISOMER_WORDS = {"complete": "complete",
                 "INCOMPLETE-MANIFOLD": "incomplete: some are missing",
                 "single-structure": "a single structure, nothing to count",
                 "no-theory": "no count of the possible isomers for this case"}


#: How the judge tells built isomers apart when MolBar barcodes are missing:
#: by geometry, which can count conformers of one isomer as several.
_GEOMETRY_DEDUP = ("kabsch_fallback", "none")


def _isomer_line(iso: Dict[str, Any], n_ensemble: Optional[int] = None) -> str:
    """The built isomers against the count of the possible ones, said honestly.

    The judge counts the built isomers by their MolBar barcode, which tells a
    mirror-image pair (Delta/Lambda) apart, and the possible ones by a Pólya
    count that takes a mirror-image pair as one (achiral). So more can be
    built than "possible": then the line says how many are extra and why
    that can be, never "7 of 5", never a negative number missing and never
    "complete". Without barcodes (``dedup_method`` ``kabsch_fallback`` or
    ``none``) the built isomers were told apart by geometry: the number is an
    upper bound (conformers may count as isomers), and the line says so
    instead of calling them isomers. The judge's own verdict and numbers are
    not changed.
    """
    if not iso:
        return ""
    if iso.get("error"):
        return f"isomer count: {_esc(iso['error'])}"
    built, theory = iso.get("n_built_distinct"), iso.get("n_theory")
    verdict = iso.get("verdict")
    try:
        n_built, n_theory = int(built), int(theory)
    except (TypeError, ValueError):
        n_built = n_theory = None
    by_geometry = iso.get("dedup_method") in _GEOMETRY_DEDUP
    counted = n_built is not None and n_theory is not None
    if by_geometry and counted:
        caveat = ("Without barcodes the built isomers could not be told apart reliably: "
                  "they were counted by geometry, so the number is an upper bound "
                  "(conformers of one isomer may count as several)")
        if n_built >= n_theory:
            plain = (f"{n_built} different structures built, counted by geometry; WEDDELL's "
                     f"enumeration counts {n_theory} isomers for this SMILES. {caveat}, and "
                     "whether every isomer is there is not known.")
        else:
            plain = (f"at most {n_built} of {n_theory} possible isomers built, so at least "
                     f"{n_theory - n_built} missing. {caveat}.")
    elif counted and n_built > n_theory:
        extra = n_built - n_theory
        plain = (f"{n_built} distinct isomers built; WEDDELL's enumeration counts "
                 f"{n_theory} for this SMILES, so {extra} "
                 f"{'are' if extra != 1 else 'is'} extra (possibly mirror images, "
                 "which the enumeration counts as one, or conformers the barcode "
                 "keeps apart)")
    else:
        plain = f"{_esc(built)} of {_esc(theory)} possible isomers built"
        if counted and n_theory > n_built:
            plain += f", {n_theory - n_built} missing"
        plain += f" (<b>{_esc(_ISOMER_WORDS.get(verdict, verdict))}</b>)"
    try:
        read = int(iso.get("n_frames"))
    except (TypeError, ValueError):
        read = None
    sample = (f"; isomers read from the first {read} of {int(n_ensemble)} frames"
              if read is not None and n_ensemble and read < int(n_ensemble) else "")
    return (plain
            + "<details><summary style='cursor:pointer;color:#6b7280;"
              "font-size:12px'>details</summary>"
              f"<span class='wd-quiet'>Pólya count for {_esc(iso.get('metal'))}, "
              f"CN {_esc(iso.get('cn'))} (a mirror-image pair counted once); built "
              f"structures told apart by {_esc(iso.get('dedup_method'))}"
              + (" (a mirror-image pair counted twice)"
                 if iso.get("dedup_method") == "molbar" else "")
              + f"; gap {_esc(iso.get('gap'))}{_esc(sample)}</span></details>")


def _frames_table(frames: Sequence[Dict[str, Any]], shown_index: Optional[int],
                  metal: Optional[str] = None,
                  sorted_by_realism: bool = False) -> str:
    """The frame table, said plainly: one row per different structure -- the
    builder's repeated frames share one row with a count (×N) -- each row
    named chemically with the builder's label kept in the tooltip, and a
    header that says which order is active. The judgement and the 3D view
    stay per frame. The score column is dropped when it carries no
    information (the same number on every row) and names itself when it
    does."""
    groups = _groups(frames)
    n_frames = len(frames)
    # the signature is (label, error, n_hard, n_findings, score, findings)
    realistic = sum(1 for sig, _group in groups
                    if not sig[1] and not sig[3])
    broken = sum(1 for sig, _group in groups if sig[1])
    to_fix = sum(1 for sig, _group in groups if not sig[1] and sig[2])
    to_check = len(groups) - realistic - broken - to_fix
    order_note = ("most realistic first (SORT FRAMES)" if sorted_by_realism
                  else "problems first while checking")
    n_struct = len(groups)
    struct_word = "structure" if n_struct == 1 else "structures"
    frame_word = "frame" if n_frames == 1 else "frames"
    summary = (f"<div class='wd-verdict' style='font-size:14px'>{n_struct} different "
               f"{struct_word} ({n_frames} {frame_word}): "
               f"<span style='color:#2e7d32'>{realistic} realistic</span> · "
               f"<span style='color:#ef6c00'>{to_check} to check</span> · "
               f"<span style='color:#c62828'>{to_fix} to fix</span>"
               + (f" · {broken} not judged" if broken else "") + "</div>"
               f"<div class='wd-quiet'>Order: {order_note}.</div>")
    head_scores = [_score(group[0]) for _sig, group in groups]
    show_score = (len(groups) > 1 and None not in head_scores
                  and len(set(head_scores)) > 1)
    # the header names the field that actually backs the column: the gate
    # score when every frame carries one, the realism score when the gate
    # score is absent everywhere, "score" when the mix is unclear.
    gates = [g[0].get("gate_score") for _s, g in groups]
    if all(g is None for g in gates):
        score_field = "score (realism)"
    elif any(g is None for g in gates):
        score_field = "score"
    else:
        score_field = "gate score"
    score_head = f"<th>{score_field}</th>" if show_score else ""
    rows = []
    for _sig, group in groups[:TABLE_ROWS]:
        frame = group[0]
        index = frame.get("index")
        index = int(index) if index is not None else 0
        words, colour = _verdict(frame)
        here = any(f.get("index") is not None
                   and int(f["index"]) == shown_index for f in group)
        label = frame.get("label") or f"frame {index + 1}"
        name = _chemical_name(frame, metal) or label
        count = f"<span class='wd-quiet'>×{len(group)}</span>" if len(group) > 1 else ""
        rows.append(
            f"<tr style='{'background:#e3f2fd;font-weight:bold' if here else ''}'>"
            f"<td>{index + 1}</td><td style='max-width:260px;overflow:hidden;"
            f"text-overflow:ellipsis;white-space:nowrap' title='{_esc(label)}'>{_esc(name)}</td>"
            f"<td>{count}</td>"
            f"<td style='color:{colour}'>{_esc(words)}</td>"
            + (f"<td title='{html.escape(_SCORE_HELP, quote=True)}'>"
               f"{_esc(_score_text(frame)[len('score '):])}</td>" if show_score else "")
            + f"<td>{'◀ on screen' if here else ''}</td></tr>")
    more = (f"<div class='wd-quiet'>... and {len(groups) - TABLE_ROWS} more structures</div>"
            if len(groups) > TABLE_ROWS else "")
    return (summary + "<table><tr><th>#</th><th>structure</th><th></th><th>result</th>"
            + score_head + "<th></th></tr>" + "".join(rows) + "</table>" + more)


def check_html(result: Dict[str, Any], *, scope_id: Optional[str] = None,
               shown_index: Optional[int] = 0) -> str:
    """The panel's HTML for one :func:`run_check` answer (or an error dict).

    One sentence first, in words and colour: realistic or not, and how many
    problems. Below it the findings, those that must be fixed apart from
    those worth a look, each in plain words with its atoms; pointing at one
    marks those atoms in the viewer (given the editor's *scope_id*), a click
    keeps them marked. With every frame judged, a table of the frames, most
    realistic first, the one on screen highlighted, and that one's findings.
    What the judge ran with stands last, small.
    """
    parts = [_STYLE, "<div class='delfin-weddell'><div class='wd-head'>"
             "<b style='color:#1FA9C0'>WEDDELL</b>"
             "<span class='wd-quiet'>is this structure realistic?</span>"]
    if result.get("error"):
        parts.append(f"</div><div style='color:#c62828'>{_esc(result['error'])}</div></div>")
        return "".join(parts)
    full = result.get("full") or {}
    frames = list(full.get("frames") or [])
    if len(frames) == 1:
        parts.append(_score_badge(frames[0]))
    parts.append("</div>")
    if full.get("error"):
        parts.append(f"<div style='color:#c62828'>judge error: {_esc(full['error'])}</div>")
    if len(frames) == 1:
        frame = frames[0]
        words, colour = _headline(frame)
        parts.append(f"<div class='wd-verdict' style='color:{colour}'>{_esc(words)}</div>")
        if frame.get("error"):
            parts.append(f"<div style='color:#c62828'>{_esc(frame['error'])}</div>")
        else:
            parts.append(_findings_list(frame.get("findings") or [], scope_id))
    elif frames:
        axis = ((result.get("coverage") or {}).get("coverage") or {}).get("isomers") or {}
        parts.append(_frames_table(frames, shown_index, metal=axis.get("metal"),
                                   sorted_by_realism=bool(result.get("sorted_by_realism"))))
        shown = next((f for f in frames
                      if f.get("index") is not None
                      and int(f["index"]) == shown_index), None)
        if shown is not None and not shown.get("error"):
            words, colour = _verdict(shown)
            parts.append(f"<div style='margin-top:6px'><b>Structure on screen:</b> "
                         f"<span style='color:{colour}'>{_esc(words)}</span></div>"
                         + _findings_list(shown.get("findings") or [], scope_id))
    coverage = result.get("coverage")
    if coverage:
        if coverage.get("error"):
            parts.append(f"<div style='color:#c62828'>isomer count: "
                         f"{_esc(coverage['error'])}</div>")
        else:
            cov = coverage.get("coverage") or {}
            parts.append(f"<div style='margin-top:8px'><b>Ensemble</b> "
                         f"({_esc(coverage.get('n_frames'))} frames): "
                         + _isomer_line(cov.get("isomers") or {},
                                        coverage.get("n_frames")) + "</div>")
    notes = list(result.get("notes") or []) + list(full.get("notes") or [])
    for note in notes:
        parts.append(f"<div class='wd-quiet'>{_esc(note)}</div>")
    smiles = result.get("smiles")
    parts.append(f"<div class='wd-quiet' style='margin-top:6px'>checked against SMILES "
                 f"{_esc(smiles) if smiles else '(none)'} · judge "
                 f"{_esc(_CONFIG_WORDS.get(full.get('config'), full.get('config')))}"
                 "</div></div>")
    return "".join(parts)
