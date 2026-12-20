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


def run_check(shown_xyz: str, *, isomers: Sequence[Sequence[Any]] = (),
              typed_smiles: str = "", built_from: Optional[str] = None,
              scope: str = "shown", config: str = JUDGE_CONFIG,
              timeout: Optional[float] = _wj.DEFAULT_TIMEOUT) -> Dict[str, Any]:
    """The whole check, widget-free: ``{smiles, notes, full, coverage}``.

    ``full`` is the judge record of the shown frame (*scope* ``shown``) or of
    every frame of the ensemble (``all``); ``coverage`` is the isomer axis of
    the ensemble when there is one and a SMILES is known, else ``None``. The
    ensemble is the stepper's (*isomers*) when it belongs to the structure on
    screen, else the frames of the text itself when it holds more than one --
    those are always all judged. *config* ``best`` is the best judge
    configuration DELFIN ships (``weddell_judge.best_config``).
    """
    smiles, notes = choose_smiles(typed_smiles, built_from, shown_xyz)
    ensemble = ensemble_text(shown_xyz, isomers)
    if ensemble is None:
        ensemble = own_frames_text(shown_xyz)
        if ensemble is not None:
            scope = "all"
    if scope == "all" and ensemble:
        full = _wj.judge_xyz(ensemble, smiles, mode="full", config=config,
                             frames="all", timeout=timeout)
    else:
        full = _wj.judge_xyz(shown_xyz, smiles, mode="full", config=config,
                             timeout=timeout)
    coverage = None
    if ensemble and smiles:
        coverage = _wj.judge_xyz(ensemble, smiles, mode="coverage", config=config,
                                 timeout=timeout)
    if not smiles:
        # One plain sentence instead of the judge's own notes about it.
        full = dict(full, notes=[n for n in (full.get("notes") or [])
                                 if not str(n).startswith("no SMILES given")])
        notes.append(NO_SMILES_NOTE)
    return {"smiles": smiles, "notes": notes, "full": full, "coverage": coverage}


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


def order_by_realism(frames: Sequence[Dict[str, Any]]) -> List[int]:
    """The frame indices, most realistic first.

    Frames the judge could not read go last; then fewer hard findings first,
    then the lower score, then the order they were built in.
    """
    def key(k: int):
        frame = frames[k]
        score = _score(frame)
        return (bool(frame.get("error")) or score is None,
                int(frame.get("n_hard") or 0),
                score if score is not None else float("inf"),
                k)
    return sorted(range(len(frames)), key=key)


def reorder(result: Dict[str, Any], order: Sequence[int]) -> Dict[str, Any]:
    """*result* with its frames in *order*, numbered as they now stand."""
    full = dict(result.get("full") or {})
    frames = list(full.get("frames") or [])
    full["frames"] = [dict(frames[k], index=new) for new, k in enumerate(order)]
    return dict(result, full=full)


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
    ".delfin-weddell{font-size:13px;line-height:1.4;max-width:760px}"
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
    return (f"<div class='{classes}' title='{title}'{hover}>"
            f"<span style='color:{'#c62828' if hard else '#ef6c00'};font-weight:bold'>"
            f"{'✗' if hard else '⚠'}</span> "
            f"<b>{_esc(plain_words(f.get('type')))}</b>"
            + (f" <span class='wd-atoms'>{_esc(atoms)}</span>" if atoms else "")
            + f" <span class='wd-code'>{_esc(_humane(f.get('type')))}</span>"
            + (f"<div class='wd-detail'>{_esc(f.get('detail'))}</div>"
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


#: The isomer-count verdicts of the judge, in words.
_ISOMER_WORDS = {"complete": "complete",
                 "INCOMPLETE-MANIFOLD": "incomplete: some are missing",
                 "single-structure": "a single structure, nothing to count",
                 "no-theory": "no count of the possible isomers for this case"}


def _isomer_line(iso: Dict[str, Any]) -> str:
    if not iso:
        return ""
    if iso.get("error"):
        return f"isomer count: {_esc(iso['error'])}"
    built, theory = iso.get("n_built_distinct"), iso.get("n_theory")
    verdict = iso.get("verdict")
    return (f"{_esc(built)} of {_esc(theory)} possible isomers built "
            f"(<b>{_esc(_ISOMER_WORDS.get(verdict, verdict))}</b>) "
            f"<span class='wd-quiet'>Pólya count for {_esc(iso.get('metal'))}, "
            f"CN {_esc(iso.get('cn'))}; duplicates by {_esc(iso.get('dedup_method'))}; "
            f"gap {_esc(iso.get('gap'))}</span>")


def _frames_table(frames: Sequence[Dict[str, Any]], shown_index: Optional[int]) -> str:
    clean = sum(1 for f in frames if not f.get("error") and not f.get("n_findings"))
    hard = sum(1 for f in frames if int(f.get("n_hard") or 0))
    broken = sum(1 for f in frames if f.get("error"))
    advisory = len(frames) - clean - hard - broken
    summary = (f"<div class='wd-verdict' style='font-size:14px'>{len(frames)} frames judged: "
               f"<span style='color:#2e7d32'>{clean} look realistic</span> · "
               f"<span style='color:#ef6c00'>{advisory} with points to check</span> · "
               f"<span style='color:#c62828'>{hard} with problems to fix</span>"
               + (f" · {broken} not judged" if broken else "") + "</div>"
               "<div class='wd-quiet'>SORT FRAMES puts the most realistic first; "
               "the one on screen is highlighted.</div>")
    rows = []
    for frame in frames[:TABLE_ROWS]:
        index = int(frame.get("index", 0))
        words, colour = _verdict(frame)
        here = index == shown_index
        label = frame.get("label") or f"frame {index + 1}"
        rows.append(
            f"<tr style='{'background:#e3f2fd;font-weight:bold' if here else ''}'>"
            f"<td>{index + 1}</td><td style='max-width:260px;overflow:hidden;"
            f"text-overflow:ellipsis;white-space:nowrap' title='{_esc(label)}'>{_esc(label)}</td>"
            f"<td style='color:{colour}'>{_esc(words)}</td>"
            f"<td title='{html.escape(_SCORE_HELP, quote=True)}'>"
            f"{_esc(_score_text(frame)[len('score '):])}</td>"
            f"<td>{'◀ on screen' if here else ''}</td></tr>")
    more = (f"<div class='wd-quiet'>... and {len(frames) - TABLE_ROWS} more frames</div>"
            if len(frames) > TABLE_ROWS else "")
    return (summary + "<table><tr><th>#</th><th>structure</th><th>result</th>"
            "<th>score</th><th></th></tr>" + "".join(rows) + "</table>" + more)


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
        parts.append(_frames_table(frames, shown_index))
        shown = next((f for f in frames if int(f.get("index", -1)) == shown_index), None)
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
                         + _isomer_line(cov.get("isomers") or {}) + "</div>")
    notes = list(result.get("notes") or []) + list(full.get("notes") or [])
    for note in notes:
        parts.append(f"<div class='wd-quiet'>{_esc(note)}</div>")
    smiles = result.get("smiles")
    parts.append(f"<div class='wd-quiet' style='margin-top:6px'>checked against SMILES "
                 f"{_esc(smiles) if smiles else '(none)'} · judge "
                 f"{_esc(_CONFIG_WORDS.get(full.get('config'), full.get('config')))}"
                 "</div></div>")
    return "".join(parts)
