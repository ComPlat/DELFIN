"""The WEDDELL check of the structure editor, without any widget.

What the WEDDELL CHECK button under the MANTA row does, as functions a test
can call: pick what is judged (the structure on screen, and the ensemble the
isomer stepper walks when it belongs to that structure), pick the SMILES
(the one typed beside the button, else the one the structure was built from
when it matches the structure), run the judge
(:func:`delfin.common.weddell_judge.judge_xyz`, in a child process) and turn
the answer into the HTML the panel shows.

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


def _findings_table(findings: Sequence[Dict[str, Any]]) -> str:
    if not findings:
        return "<div style='color:#2e7d32'>no findings</div>"
    rows = []
    for f in findings:
        colour = "#c62828" if f.get("hard") else "#ef6c00"
        rows.append(
            "<tr>"
            f"<td style='color:{colour}'>{'hard' if f.get('hard') else 'advisory'}</td>"
            f"<td>{_esc(f.get('type'))}</td>"
            f"<td>{_esc(', '.join(f.get('atom_names') or []) or f.get('where'))}</td>"
            f"<td>{_esc(f.get('severity'))}</td>"
            f"<td>{_esc(f.get('detail'))}</td>"
            "</tr>")
    return ("<table style='border-collapse:collapse;font-size:12px'>"
            "<tr><th align='left'>kind</th><th align='left'>type</th>"
            "<th align='left'>atoms (0-based)</th><th align='left'>severity</th>"
            "<th align='left'>detail</th></tr>" + "".join(rows) + "</table>")


def _isomer_line(iso: Dict[str, Any]) -> str:
    if not iso:
        return ""
    if iso.get("error"):
        return f"isomer axis: {_esc(iso['error'])}"
    return (f"isomers built {_esc(iso.get('n_built_distinct'))} vs. Polya "
            f"{_esc(iso.get('n_theory'))}, gap {_esc(iso.get('gap'))} "
            f"({_esc(iso.get('verdict'))}; metal {_esc(iso.get('metal'))}, "
            f"CN {_esc(iso.get('cn'))}, dedup {_esc(iso.get('dedup_method'))})")


def check_html(result: Dict[str, Any]) -> str:
    """The panel's HTML for one :func:`run_check` answer (or an error dict)."""
    parts = ["<div style='font-size:13px'><b style='color:#1FA9C0'>WEDDELL check</b>"]
    if result.get("error"):
        parts.append(f"<div style='color:#c62828'>{_esc(result['error'])}</div></div>")
        return "".join(parts)
    full = result.get("full") or {}
    smiles = result.get("smiles")
    parts.append(f" <span style='color:#888'>config {_esc(full.get('config'))}; "
                 f"SMILES {_esc(smiles) if smiles else 'none'}</span>")
    notes = list(result.get("notes") or []) + list(full.get("notes") or [])
    for note in notes:
        parts.append(f"<div style='color:#888'>{_esc(note)}</div>")
    if full.get("error"):
        parts.append(f"<div style='color:#c62828'>judge error: {_esc(full['error'])}</div>")
    frames = full.get("frames") or []
    for frame in frames:
        head = frame.get("label") or f"frame {frame.get('index', 0) + 1}"
        if frame.get("error"):
            parts.append(f"<div><b>{_esc(head)}</b>: "
                         f"<span style='color:#c62828'>{_esc(frame['error'])}</span></div>")
            continue
        parts.append(
            f"<details{' open' if len(frames) == 1 else ''}><summary>"
            f"<b>{_esc(head)}</b>: realism_score {_esc(frame.get('realism_score'))}, "
            f"n_findings {_esc(frame.get('n_findings'))}, "
            f"n_hard {_esc(frame.get('n_hard'))}</summary>"
            + _findings_table(frame.get("findings") or []) + "</details>")
    coverage = result.get("coverage")
    if coverage:
        if coverage.get("error"):
            parts.append(f"<div style='color:#c62828'>coverage: {_esc(coverage['error'])}</div>")
        else:
            cov = coverage.get("coverage") or {}
            parts.append(f"<div><b>Ensemble</b> ({_esc(coverage.get('n_frames'))} frames): "
                         + _isomer_line(cov.get("isomers") or {}) + "</div>")
    parts.append("</div>")
    return "".join(parts)
