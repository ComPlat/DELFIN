"""The WEDDELL check of the structure editor, without any widget.

What the WEDDELL CHECK button under the MANTA row does, as functions a test
can call: pick what is judged (the structure on screen, and the ensemble the
isomer stepper walks when it belongs to that structure), pick the SMILES
(the one typed beside the button, else the one the structure was built from
when it matches the structure), run the judge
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

#: The scope dropdown: the frame on screen, or every frame of the ensemble.
SCOPES: Tuple[Tuple[str, str], ...] = (("Shown frame", "shown"), ("All frames", "all"))
#: The judge-configuration dropdown.
CONFIG_CHOICES: Tuple[Tuple[str, str], ...] = (("Default", "default"),
                                               ("Paper 2026", "paper_2026"))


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


def run_check(shown_xyz: str, *, isomers: Sequence[Sequence[Any]] = (),
              typed_smiles: str = "", built_from: Optional[str] = None,
              scope: str = "shown", config: str = "default",
              timeout: Optional[float] = _wj.DEFAULT_TIMEOUT) -> Dict[str, Any]:
    """The whole check, widget-free: ``{smiles, notes, full, coverage}``.

    ``full`` is the judge record of the shown frame (*scope* ``shown``) or of
    every frame of the ensemble (``all``); ``coverage`` is the isomer axis of
    the ensemble when there is one and a SMILES is known, else ``None``.
    """
    smiles, notes = choose_smiles(typed_smiles, built_from, shown_xyz)
    ensemble = ensemble_text(shown_xyz, isomers)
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
    elif ensemble:
        notes.append("no SMILES: the isomer count of the ensemble (built vs. "
                     "Polya) needs one")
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


def mark_js() -> str:
    """The two functions a finding calls on hover: mark its atoms, unmark.

    Red spheres on the atoms in the viewer of the editor whose scope is
    given; the viewer is looked up the way the editor looks it up.
    """
    return (
        "window.__delfinWeddellUnmark=function(scope){"
        "var v=(window._submitMolViewerByScope||{})[scope];"
        "var m=window.__delfinWeddellMarks=window.__delfinWeddellMarks||{};"
        "(m[scope]||[]).forEach(function(s){try{v&&v.removeShape(s);}catch(e){}});"
        "m[scope]=[];try{v&&v.render();}catch(e){}};"
        "window.__delfinWeddellMark=function(scope,atoms){"
        "window.__delfinWeddellUnmark(scope);"
        "var v=(window._submitMolViewerByScope||{})[scope];if(!v)return;"
        "var model=v.getModel&&v.getModel();if(!model)return;"
        "var all=model.selectedAtoms({});"
        "var m=window.__delfinWeddellMarks;"
        "(atoms||[]).forEach(function(i){var a=all[i];if(!a)return;"
        "m[scope].push(v.addSphere({center:{x:a.x,y:a.y,z:a.z},radius:0.85,"
        "color:'#e53935',opacity:0.45}));});"
        "try{v.render();}catch(e){}};"
    )


def _hover(scope_id: Optional[str], atoms: Sequence[int]) -> str:
    if not scope_id or not atoms:
        return ""
    import json
    scope = html.escape(json.dumps(str(scope_id)), quote=True)
    marked = html.escape(json.dumps([int(a) for a in atoms]), quote=True)
    return (f" onmouseenter=\"window.__delfinWeddellMark&amp;&amp;"
            f"window.__delfinWeddellMark({scope},{marked})\""
            f" onmouseleave=\"window.__delfinWeddellUnmark&amp;&amp;"
            f"window.__delfinWeddellUnmark({scope})\""
            " style='cursor:crosshair'")


def _humane(kind: Any) -> str:
    return str(kind or "finding").replace("_", " ")


def _findings_list(findings: Sequence[Dict[str, Any]], scope_id: Optional[str]) -> str:
    if not findings:
        return "<div style='color:#2e7d32'>no findings</div>"
    rows = []
    for f in findings:
        hard = bool(f.get("hard"))
        colour = "#c62828" if hard else "#ef6c00"
        atoms = ", ".join(f.get("atom_names") or []) or str(f.get("where") or "")
        title = html.escape(f"{'hard' if hard else 'advisory'} finding, severity "
                            f"{f.get('severity')}", quote=True)
        rows.append(
            f"<div class='delfin-weddell-finding' title='{title}'"
            f"{_hover(scope_id, f.get('atoms') or [])}>"
            f"<span style='color:{colour};font-weight:bold'>{'✗' if hard else '⚠'}</span> "
            f"<b>{_esc(_humane(f.get('type')))}</b>"
            f"{(' at ' + _esc(atoms)) if atoms else ''}"
            f" <span style='color:#777'>{_esc(f.get('detail'))}"
            f" (severity {_esc(f.get('severity'))})</span></div>")
    hint = ("<div style='color:#888;font-size:11px'>Point at a finding to mark its "
            "atoms in the viewer.</div>") if scope_id and any(
                f.get("atoms") for f in findings) else ""
    return "".join(rows) + hint


def _verdict(frame: Dict[str, Any]) -> Tuple[str, str]:
    """(icon and words, colour) for one frame."""
    if frame.get("error"):
        return "✗ not judged", "#c62828"
    hard = int(frame.get("n_hard") or 0)
    total = int(frame.get("n_findings") or 0)
    advisories = max(0, total - hard)
    if hard:
        words = f"{hard} hard problem{'s' if hard != 1 else ''}"
        if advisories:
            words += f", {advisories} advisor{'ies' if advisories != 1 else 'y'}"
        return "✗ " + words, "#c62828"
    if advisories:
        return f"⚠ {advisories} advisor{'ies' if advisories != 1 else 'y'}", "#ef6c00"
    return "✓ no problems found", "#2e7d32"


def _score_text(frame: Dict[str, Any]) -> str:
    score = _score(frame)
    return "" if score is None else f"score {round(score, 3)}"


def _isomer_line(iso: Dict[str, Any]) -> str:
    if not iso:
        return ""
    if iso.get("error"):
        return f"isomer axis: {_esc(iso['error'])}"
    return (f"isomers built {_esc(iso.get('n_built_distinct'))} vs. Polya "
            f"{_esc(iso.get('n_theory'))}, gap {_esc(iso.get('gap'))} "
            f"({_esc(iso.get('verdict'))}; metal {_esc(iso.get('metal'))}, "
            f"CN {_esc(iso.get('cn'))}, dedup {_esc(iso.get('dedup_method'))})")


def _frames_table(frames: Sequence[Dict[str, Any]], shown_index: Optional[int]) -> str:
    clean = sum(1 for f in frames if not f.get("error") and not f.get("n_findings"))
    hard = sum(1 for f in frames if int(f.get("n_hard") or 0))
    broken = sum(1 for f in frames if f.get("error"))
    advisory = len(frames) - clean - hard - broken
    summary = (f"<div><b>{len(frames)} frames judged:</b> "
               f"<span style='color:#2e7d32'>{clean} clean</span> · "
               f"<span style='color:#ef6c00'>{advisory} with advisories only</span> · "
               f"<span style='color:#c62828'>{hard} with hard problems</span>"
               + (f" · {broken} not judged" if broken else "") + "</div>")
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
            f"<td>{_esc(_score_text(frame))}</td>"
            f"<td>{'◀ on screen' if here else ''}</td></tr>")
    more = (f"<div style='color:#888'>... and {len(frames) - TABLE_ROWS} more frames</div>"
            if len(frames) > TABLE_ROWS else "")
    return (summary + "<table style='border-collapse:collapse;font-size:12px;margin:4px 0'>"
            "<tr><th align='left'>#</th><th align='left'>frame</th>"
            "<th align='left'>verdict</th><th align='left'>score</th><th></th></tr>"
            + "".join(rows) + "</table>" + more)


def check_html(result: Dict[str, Any], *, scope_id: Optional[str] = None,
               shown_index: Optional[int] = 0) -> str:
    """The panel's HTML for one :func:`run_check` answer (or an error dict).

    The verdict first, in words and colour; the findings below it, each
    marking its atoms in the viewer while the pointer rests on it (given the
    editor's *scope_id*). With every frame judged, a table of the frames with
    the one on screen (*shown_index*) highlighted, and the findings of that
    one. The score is the judge's gate score: lower is better.
    """
    parts = ["<div style='font-size:13px'><b style='color:#1FA9C0'>WEDDELL</b>"]
    if result.get("error"):
        parts.append(f"<div style='color:#c62828'>{_esc(result['error'])}</div></div>")
        return "".join(parts)
    full = result.get("full") or {}
    smiles = result.get("smiles")
    parts.append(f" <span style='color:#888;font-size:12px'>judge {_esc(full.get('config'))}"
                 f" · SMILES {_esc(smiles) if smiles else 'none'}"
                 " · score: lower is better</span>")
    if full.get("error"):
        parts.append(f"<div style='color:#c62828'>judge error: {_esc(full['error'])}</div>")
    frames = list(full.get("frames") or [])
    if len(frames) == 1:
        frame = frames[0]
        words, colour = _verdict(frame)
        parts.append(f"<div style='font-size:14px;color:{colour};margin:4px 0'><b>"
                     f"{_esc(words)}</b> <span style='color:#888;font-size:12px'>"
                     f"{_esc(_score_text(frame))}</span></div>")
        if frame.get("error"):
            parts.append(f"<div style='color:#c62828'>{_esc(frame['error'])}</div>")
        else:
            parts.append(_findings_list(frame.get("findings") or [], scope_id))
    elif frames:
        parts.append(_frames_table(frames, shown_index))
        shown = next((f for f in frames if int(f.get("index", -1)) == shown_index), None)
        if shown is not None and not shown.get("error"):
            words, colour = _verdict(shown)
            parts.append(f"<div style='margin-top:4px'><b>Frame on screen</b> "
                         f"<span style='color:{colour}'>{_esc(words)}</span></div>"
                         + _findings_list(shown.get("findings") or [], scope_id))
    coverage = result.get("coverage")
    if coverage:
        if coverage.get("error"):
            parts.append(f"<div style='color:#c62828'>coverage: {_esc(coverage['error'])}</div>")
        else:
            cov = coverage.get("coverage") or {}
            parts.append(f"<div style='margin-top:4px'><b>Ensemble</b> "
                         f"({_esc(coverage.get('n_frames'))} frames): "
                         + _isomer_line(cov.get("isomers") or {}) + "</div>")
    notes = list(result.get("notes") or []) + list(full.get("notes") or [])
    for note in notes:
        parts.append(f"<div style='color:#888;font-size:12px'>{_esc(note)}</div>")
    parts.append("</div>")
    return "".join(parts)
