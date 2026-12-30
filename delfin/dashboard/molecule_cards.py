"""Molecule cards for the agent chat: a structure becomes a card.

Input: a structure (XYZ/TRJ/CUBE/PDB path, RDKit Mol, or SMILES).
Output: the HTML the chat embeds -- a bundled-3Dmol card (works on a node
without outbound network), an RDKit SVG/PNG -- or None when the host
lacks RDKit. Extracted VERBATIM from ``tab_agent.py`` (FOUNDATION B4,
2026-12-19); ``tests/test_the_artifact_renderers_kept_their_behaviour.py``
pins that ``tab_agent`` still exposes every name as this module's
object. RDKit stays a LAZY import exactly as it was in tab_agent.
``tab_agent`` re-imports every name below, so the chat's module surface
is unchanged: what it calls through ``tab_agent`` IS this module's object.
"""

from __future__ import annotations

import html as _html


def _smiles_line_html(smiles: str) -> str:
    """A SMILES string as a wrapping ``<code>`` line.

    Long SMILES used to run off the card in one unbroken line: a SMILES
    is one token and the browser only breaks it where told to.
    ``overflow-wrap:anywhere`` lets it wrap at any character, and the
    string is shown in full rather than cut at 120 characters -- a cut
    SMILES cannot be copied back into a submission.
    """
    return (
        '<code style="display:block;text-align:left;color:#374151;'
        'font-size:12px;word-break:break-all;overflow-wrap:anywhere;'
        f'white-space:normal;">{_html.escape(smiles)}</code>'
    )


def _render_molecule_svg_b64(
    mol_or_smiles, *, size: tuple[int, int] = (560, 400)
) -> str | None:
    """Render an RDKit Mol or SMILES to base64 SVG -- a vector graphic.

    The 2D card draws structures as SVG rather than PNG so the skeleton
    stays crisp at any zoom. Returns ``None`` if RDKit is unavailable or
    the molecule is invalid.
    """
    try:
        from rdkit import Chem
        from rdkit.Chem import AllChem
        from rdkit.Chem.Draw import rdMolDraw2D
    except ImportError:
        return None
    try:
        if isinstance(mol_or_smiles, str):
            from delfin.analysis.results_overview import (
                _parse_smiles_keep_metals,
            )
            mol = _parse_smiles_keep_metals(mol_or_smiles)
        else:
            mol = mol_or_smiles
        if mol is None:
            return None
        # Compute 2D coords if missing (XYZ-derived mols often lack them)
        if mol.GetNumConformers() == 0:
            try:
                AllChem.Compute2DCoords(mol)
            except Exception:
                pass
        drawer = rdMolDraw2D.MolDraw2DSVG(*size)
        opts = drawer.drawOptions()
        opts.explicitMethyl = True
        opts.bondLineWidth = 3
        opts.minFontSize = 22
        opts.padding = 0.12
        opts.clearBackground = True
        try:
            drawer.DrawMolecule(mol)
        except Exception:
            return None
        drawer.FinishDrawing()
        svg = drawer.GetDrawingText()
        import base64 as _b64
        return _b64.b64encode(svg.encode("utf-8")).decode("ascii")
    except Exception:
        return None


def _render_molecule_to_png_b64(
    mol_or_smiles, *, size: tuple[int, int] = (320, 240)
) -> str | None:
    """Render an RDKit Mol or SMILES string to a base64 PNG.

    Kept as the raster fallback for callers without SVG support; new
    cards use ``_render_molecule_svg_b64``. Returns ``None`` if RDKit is
    unavailable or the molecule is invalid.
    """
    try:
        from rdkit import Chem
        from rdkit.Chem import Draw, AllChem
    except ImportError:
        return None
    try:
        if isinstance(mol_or_smiles, str):
            from delfin.analysis.results_overview import (
                _parse_smiles_keep_metals,
            )
            mol = _parse_smiles_keep_metals(mol_or_smiles)
        else:
            mol = mol_or_smiles
        if mol is None:
            return None
        # Compute 2D coords if missing (XYZ-derived mols often lack them)
        if mol.GetNumConformers() == 0 or not mol.GetConformer().Is3D() is False:
            try:
                AllChem.Compute2DCoords(mol)
            except Exception:
                pass
        img = Draw.MolToImage(mol, size=size)
        import base64, io
        buf = io.BytesIO()
        img.save(buf, format="PNG")
        return base64.b64encode(buf.getvalue()).decode("ascii")
    except Exception:
        return None


#: What may be embedded in one chat card. A trajectory of a few thousand
#: frames is a file to open in the Calculations tab, not a bubble in a
#: conversation: the payload travels inside the page's HTML, and the
#: browser keeps every copy the transcript holds.
#: One counter per page build, so two cards never share a stage id.
_MOL3D_COUNTER = [0]

_MOL3D_MAX_BYTES = 4_000_000
_MOL3D_MAX_FRAMES = 500


def _xyz_frame_count(text: str) -> int:
    """How many frames an XYZ holds. 0 when it is not an XYZ at all.

    Input: the file's text. Output: the number of complete frames.

    An XYZ frame is a count line, a comment line and that many atom
    lines, repeated. Counted by walking the blocks rather than by
    dividing the line total: a trajectory whose last frame was cut off
    by a killed job would otherwise report a fractional count, and the
    viewer would be handed a frame that does not exist.
    """
    lines = text.splitlines()
    index = frames = 0
    while index < len(lines):
        head = lines[index].strip()
        if not head:
            index += 1
            continue
        try:
            n_atoms = int(head.split()[0])
        except (ValueError, IndexError):
            return 0
        if n_atoms <= 0 or index + 1 + n_atoms >= len(lines) + 1:
            break
        if index + 2 + n_atoms > len(lines):
            break                      # truncated last frame: not counted
        index += 2 + n_atoms
        frames += 1
    return frames


def _mol3d_card_html(path, name_html: str,
                     isovalue: float | None = None, bio=None) -> str | None:
    """An interactive 3D card for a structure, trajectory or orbital.

    Input: a path and its escaped display name. Output: HTML for the
    chat, or None when the file gets no viewer (see _mol3d_payload) or
    the user has turned the viewer off in the settings.

    Three decisions are worth stating.

    The data travels in a ``data-`` attribute, not in a ``<script>``
    block. The chat is written into a widget's HTML, which the browser
    parses with innerHTML: a script element inserted that way is never
    executed, and inside one the parser does not decode entities either,
    so an escaped payload would arrive corrupted. An attribute is
    decoded, so the coordinates come back exactly as written.

    The viewer is started by an ``img`` whose onerror fires the moment
    the browser fails to load its empty source -- the same mechanism the
    chat already uses to restore its scroll position, and the only one
    available to markup inserted as innerHTML. The element removes
    itself afterwards.

    The text line stays under the viewer rather than being replaced by
    it. 3Dmol may be missing (no vendored build, an older page), the
    element may never become visible, and a card that then shows an
    empty grey box says less than "24 atoms, C12H10O2" did before.
    """
    from delfin.dashboard.molecule_viewer import (get_viewer_profile,
                                                  molecule_view_style_js)

    try:
        if not get_viewer_profile().get("enabled", True):
            return None            # the user turned viewers off
    except Exception:
        pass                       # settings unreadable: draw it anyway

    payload = _mol3d_payload(path, isovalue, bio=bio)
    if payload is None:
        return None

    _MOL3D_COUNTER[0] += 1
    view_id = f"delfin_chat_mol3d_{_MOL3D_COUNTER[0]}"
    label = _html.escape(payload["label"])
    kind = ("trajectory" if payload["frames"] > 1
            else "orbital" if payload["fmt"] == "cube" else "structure")
    # A trajectory card gets a control bar so it can be stepped through by
    # button instead of only auto-animated: play/pause, one frame back, the
    # frame counter, one forward, back to the first frame, and a fullscreen
    # view (the Calculations tab already shows a structure full-size; make
    # the chat card feel as capable). The stage fills the viewport rather
    # than a fixed 260px box so a close inspection is actually possible;
    # `min(68vh, 1000px)` keeps it large without swallowing the chat.
    is_traj = payload["frames"] > 1
    # The style the user set in the dashboard's viewer settings: the same
    # value the Calculations tab draws with, so a molecule looks identical
    # in the chat card and in the fullscreen lightbox.
    profile = get_viewer_profile()
    style_js = molecule_view_style_js(profile["style"])
    config_js = profile.get("viewer_config_js") or '{"backgroundColor":"white"}'
    # A nav bar under every card: the Fullscreen button (right-aligned) lets
    # any structure/trajectory/orbital fill the viewport, and a trajectory
    # (frames > 1) additionally gets the play / step / reset controls. The
    # frame buttons are only emitted for trajectories; the JS already
    # guards on their absence, so a single structure keeps the card minimal.
    nav = ('<div class="delfin-mol3d-nav" '
           'style="display:flex;align-items:center;gap:6px;flex-wrap:wrap;padding:6px 0 0 0;">')
    if payload.get("bio"):
        from delfin.dashboard.bio_viewer import controls_html
        nav += controls_html(payload["bio"])
    if is_traj:
        nav += (
            '<button type="button" class="delfin-mol3d-play" '
            'data-mol3d-id="' + view_id + '" '
            'style="font-size:12px;padding:3px 10px;cursor:pointer;">'
            '&#9654;</button>'
            '<button type="button" class="delfin-mol3d-prev" '
            'data-mol3d-id="' + view_id + '" '
            'style="font-size:12px;padding:3px 8px;cursor:pointer;">'
            '&#9664;</button>'
            '<span class="delfin-mol3d-frame" data-mol3d-id="' + view_id + '" '
            'style="font-size:12px;color:#1f2937;font-family:monospace;'
            'min-width:64px;text-align:center;">1 / ' + str(payload["frames"])
            + '</span>'
            '<button type="button" class="delfin-mol3d-next" '
            'data-mol3d-id="' + view_id + '" '
            'style="font-size:12px;padding:3px 8px;cursor:pointer;">'
            '&#9654;</button>'
            '<button type="button" class="delfin-mol3d-reset" '
            'data-mol3d-id="' + view_id + '" '
            'style="font-size:12px;padding:3px 8px;cursor:pointer;">'
            '&#8617; Reset</button>'
        )
    nav += (
        '<button type="button" class="delfin-mol3d-fullscreen" '
        'data-mol3d-id="' + view_id + '" '
        'style="font-size:12px;padding:3px 8px;cursor:pointer;'
        'margin-left:auto;">&#9732; Fullscreen</button>'
        '</div>'
    )
    import json
    bio_attribute = (
        'data-mol3d-bio="' + _html.escape(json.dumps(payload["bio"]), quote=True) + '" '
        if payload.get("bio") else ""
    )
    return (
        f'<div class="delfin-artifact delfin-chat-mol3d" '
        f'{bio_attribute}'
        f'data-mol3d-fmt="{payload["fmt"]}" '
        f'data-mol3d-frames="{payload["frames"]}" '
        f'data-mol3d-iso="{payload["iso"]:g}" '
        f'data-mol3d-style="{_html.escape(style_js, quote=True)}" '
        f'data-mol3d-config="{_html.escape(config_js, quote=True)}" '
        f'data-mol3d-title="{_html.escape(name_html, quote=True)}" '
        f'data-mol3d="{_html.escape(payload["text"], quote=True)}" '
        f'style="margin:6px 0;padding:6px;border:1px solid #e5e7eb;'
        f'border-radius:6px;background:#fff;">'
        f'<div style="font-size:11px;color:#6b7280;margin-bottom:4px;">'
        f'\u269b\ufe0f <code>{name_html}</code> '
        f'<span style="color:#9ca3af;">({kind})</span></div>'
        f'<div id="{view_id}" class="delfin-mol3d-stage" '
        f'style="width:100%;height:var(--delfin-mol3d-h, 380px);'
        f'min-height:280px;'
        f'position:relative;border-radius:4px;overflow:hidden;">'
        f'<div class="delfin-mol3d-scope" style="width:100%;height:100%;'
        f'position:relative;"></div></div>'
        f'{nav}'
        f'<div style="font-size:12px;color:#1f2937;font-family:monospace;'
        f'padding:4px 0 0 0;">{label}</div>'
        f'<img src="" onerror="'
        f'if(window.__delfinMol3D)window.__delfinMol3D(this);this.remove();'
        f'" style="display:none" alt=""/></div>'
    )


def _mol3d_iso(isovalue) -> float:
    """The level a cube card draws both isosurface signs at: the magnitude
    of *isovalue* when it is a positive finite number (a bool is not one),
    else 0.02."""
    if (isinstance(isovalue, (int, float)) and not isinstance(isovalue, bool)
            and 0 < abs(isovalue) < float("inf")):
        return abs(float(isovalue))
    return 0.02


def _mol3d_payload(path, isovalue: float | None = None, bio=None) -> dict | None:
    """What a 3D card would show for this file, or None for no card.

    Input: a path, and the cube isosurface magnitude (None or not a
    positive finite number: 0.02). Output: ``{"fmt", "text", "frames",
    "label", "iso"}`` where *fmt* is what 3Dmol is told the data is
    ("xyz", "cube", "pdb"), *frames* > 1 means a trajectory to animate,
    and *iso* is the level both isosurface signs are drawn at.

    Pure, and separate from the HTML, because the decisions worth
    testing are here: which formats get a viewer, when a file is too
    large to travel inside the transcript, and whether a trajectory is
    complete. Returns None rather than raising for an unreadable file --
    the caller falls back to the text card, which says what the
    molecule is even when nothing can be drawn.
    """
    from pathlib import Path

    p = Path(path)
    suffix = p.suffix.lower()
    fmt = {".xyz": "xyz", ".trj": "xyz", ".traj": "xyz",
           ".cube": "cube", ".pdb": "pdb", ".ent": "pdb", ".pdb1": "pdb",
           ".cif": "cif", ".mmcif": "cif", ".pdbx": "cif"}.get(suffix)
    if fmt is None:
        return None
    try:
        if not p.is_file() or p.stat().st_size > _MOL3D_MAX_BYTES:
            return None
        text = p.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return None
    if not text.strip():
        return None

    frames = 1
    label = ""
    if fmt == "xyz":
        frames = _xyz_frame_count(text)
        if frames < 1:
            return None            # not an XYZ after all: no viewer
        if frames > _MOL3D_MAX_FRAMES:
            return None
        summary = _render_xyz_summary(p)
        if summary:
            n_atoms, formula = summary
            label = (f"{n_atoms} atoms · {formula}" if frames == 1
                     else f"{n_atoms} atoms · {frames} frames · {formula}")
    iso = _mol3d_iso(isovalue)
    if fmt == "cube":
        label = f"volumetric data · two isosurfaces at ±{iso:g}"
    payload = {"fmt": fmt, "text": text, "frames": frames, "label": label, "iso": iso}
    if fmt in ("pdb", "cif"):
        from delfin.dashboard import chat_viewer
        try:
            facts = chat_viewer._bio_facts(
                p, None, binding_site=(bio or {}).get("binding_site"),
            )
        except (ValueError, OSError):
            return None
        payload["bio"] = facts
        payload["label"] = (
            f"{len(facts['chains'])} chains · {facts['n_polymer_residues']} residues · "
            f"{facts['n_waters']} waters · "
            + (", ".join(facts["hetero_components"]) or "no hetero groups")
        )
    return payload
def _render_xyz_summary(path) -> tuple[int, str] | None:
    """Parse an XYZ file and return ``(atom_count, summary_string)``.

    Summary is a compact "C12 H10 O2"-style formula plus first three
    atom lines.  Returns None for unreadable / non-XYZ files.
    """
    try:
        text = path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return None
    lines = [ln for ln in text.splitlines() if ln.strip()]
    if not lines:
        return None
    try:
        n_atoms = int(lines[0].strip().split()[0])
    except (ValueError, IndexError):
        return None
    # Skip comment line (second line) and parse atoms
    atom_lines = lines[2:2 + n_atoms]
    if not atom_lines:
        return None
    counts: dict[str, int] = {}
    for raw in atom_lines:
        parts = raw.strip().split()
        if not parts:
            continue
        sym = parts[0]
        counts[sym] = counts.get(sym, 0) + 1
    formula = " ".join(
        f"{sym}{n}" if n > 1 else sym
        for sym, n in sorted(counts.items())
    )
    return n_atoms, formula
