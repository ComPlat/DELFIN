"""The chat's artifact cards: a workspace file becomes HTML.

Input: a file path (or bytes) on the agent's workspace. Output: the HTML
the agent chat embeds -- an image box with the header-parsed size, a
PDF/zip/office/eml preview, a download link -- or None when the file
cannot be shown, plus the scan that finds the files an ANSWER names.
Extracted VERBATIM from ``tab_agent.py`` (FOUNDATION B4, 2026-12-19);
``tests/test_the_artifact_renderers_kept_their_behaviour.py`` pins that
``tab_agent`` still exposes every name as this module's object.
pymupdf/docx/openpyxl stay LAZY
exactly as they were in tab_agent. ``tab_agent`` re-imports every name
below; the molecule-card renderers it composes live in
``molecule_cards`` (same objects).
"""

from __future__ import annotations

import html as _html
import re
from pathlib import Path

from delfin.common.paths import is_within
from .molecule_cards import (_MOL3D_COUNTER, _MOL3D_MAX_BYTES,
                             _MOL3D_MAX_FRAMES, _mol3d_card_html, _mol3d_iso,
                             _mol3d_payload, _render_molecule_svg_b64,
                             _render_molecule_to_png_b64, _render_xyz_summary,
                             _smiles_line_html, _xyz_frame_count)




def _tool_param_html(parsed: dict, tool_input: str) -> str:
    """The short description beside a tool's name in the chat.

    The first meaningful argument (a path, a pattern, a query, ...); for a
    plot spec, its file, kind and title. Without that rule, make_plot
    showed its raw JSON -- a hundred characters of numbers. Falls back to
    the start of the raw input, escaped.
    """
    spec = parsed.get("spec") if isinstance(parsed, dict) else None
    if isinstance(spec, dict):
        kind = str(spec.get("kind") or "plot")
        name = str(spec.get("filename") or f"plot_{kind}")
        title = str(spec.get("title") or "")
        text = f"{name} ({kind})" + (f" \u2014 {title}" if title else "")
        return f'<span class="tool-param">{_html.escape(text[:120])}</span>'
    if isinstance(parsed, dict):
        for key in ("file_path", "path", "pattern",
                    "prompt", "description", "query", "command"):
            if key in parsed:
                val = str(parsed[key])[:80]
                return f'<span class="tool-param">{_html.escape(val)}</span>'
    return _html.escape(str(tool_input or "")[:100])


def _show_molecule_card_html(tool_output) -> str | None:
    """The chat card for a ``show_molecule`` result, or None.

    Input: the tool's result string. Output: the chat's 3D card for the
    resolved path the executor admitted (``_mol3d_card_html``), or, when
    that card is not drawn (viewers switched off in the settings, more
    frames than the card animates), a text card saying so with the
    summary line. None when the result is not a valid card payload (an
    error), so the caller escapes it like any tool output.

    Nothing from the result reaches the page unescaped: the path is read
    again here, the title and summary are HTML-escaped.
    """
    from delfin.dashboard import chat_viewer

    payload = chat_viewer.card_payload(tool_output)
    if payload is None:
        return None
    name_html = _html.escape(payload["title"])
    if payload.get("view") == "2d":
        card = _formula_card_html(Path(payload["path"]), name_html)
        if card is not None:
            return card
    card = _mol3d_card_html(Path(payload["path"]), name_html,
                            isovalue=payload.get("isovalue"))
    if card is not None:
        return card
    return (
        '<div class="delfin-artifact" style="margin:6px 0;padding:6px;'
        'border:1px solid #e5e7eb;border-radius:6px;background:#fff;">'
        '<div style="font-size:11px;color:#6b7280;margin-bottom:4px;">'
        f'\u269b\ufe0f <code>{name_html}</code> '
        '<span style="color:#9ca3af;">(no 3D view: viewers are switched '
        'off, or the file has too many frames)</span></div>'
        '<div style="font-size:12px;color:#1f2937;font-family:monospace;'
        f'white-space:pre-wrap;overflow-wrap:anywhere;">'
        f'{_html.escape(payload["text"])}</div></div>'
    )


def _sum_formula_html(formula: str) -> str:
    """``C4H10`` as ``C<sub>4</sub>H<sub>10</sub>``; charges stay as written."""
    import re as _re_f
    return _re_f.sub(r"(?<=[A-Za-z)])(\d+)", r"<sub>\1</sub>",
                     _html.escape(formula))


def _formula_card_html(path: Path, name_html: str) -> str | None:
    """A structural formula card for a .smi/.mol/.sdf file, or None.

    Input: a path the executor admitted (show_molecule). Output: the
    formula drawn by RDKit as an SVG, embedded as an image -- a data URI
    in an ``<img>``, so nothing in it runs as page markup -- with the sum
    formula and the canonical SMILES under it. Terminal methyl groups are
    written out (CH3) so a short chain still reads as a formula. None
    when the file cannot be parsed; the caller then shows the text card.
    """
    from delfin.dashboard import chat_viewer
    try:
        mol, smiles, formula = chat_viewer.read_formula(str(path))
        from rdkit.Chem import AllChem
        from rdkit.Chem.Draw import rdMolDraw2D
        mol = AllChem.Mol(mol)
        AllChem.Compute2DCoords(mol)
        drawer = rdMolDraw2D.MolDraw2DSVG(560, 300)
        opts = drawer.drawOptions()
        opts.explicitMethyl = True
        opts.bondLineWidth = 3
        opts.minFontSize = 22
        opts.padding = 0.12
        opts.clearBackground = True
        drawer.DrawMolecule(mol)
        drawer.FinishDrawing()
        svg = drawer.GetDrawingText()
    except Exception:
        return None
    import base64 as _b64
    data = _b64.b64encode(svg.encode("utf-8")).decode("ascii")
    return (
        '<div class="delfin-artifact delfin-formula-card" style="margin:6px 0;'
        'padding:10px 12px;border:1px solid #e5e7eb;border-radius:8px;'
        'background:#fff;">'
        '<div style="font-size:11px;color:#6b7280;margin-bottom:6px;">'
        f'\U0001F9EA <code>{name_html}</code> '
        '<span style="color:#9ca3af;">(structural formula)</span></div>'
        f'<img src="data:image/svg+xml;base64,{data}" alt="{name_html}"'
        f'{_img_box(svg.encode("utf-8"))} '
        'style="display:block;margin:0 auto;width:min(560px,100%);'
        'height:auto;"/>'
        '<div style="margin-top:6px;text-align:left;">'
        '<span style="font-size:15px;color:#111827;">'
        f'{_sum_formula_html(formula)}</span></div>'
        '<div style="margin-top:4px;">'
        f'{_smiles_line_html(smiles)}</div>'
        '</div>'
    )


def _make_plot_card_html(tool_output) -> str | None:
    """The chat card for a ``make_plot`` result, or None.

    Input: the tool's result string (``chat_plots.card_result``). Output:
    the chat's artifact preview of the written figure
    (``_render_artifact_inline``: image or SVG, and the download link).
    Only a ``.svg`` or ``.png`` file is drawn; the file is read again here,
    the result carries no figure. When the file cannot be previewed (gone,
    over the inline size), a text card with the escaped summary line.
    None when the result is not a valid plot payload (an error), so the
    caller escapes it like any tool output.
    """
    from delfin.dashboard import chat_viewer

    payload = chat_viewer.card_payload(tool_output, "plot")
    if payload is None:
        return None
    path = Path(payload["path"])
    card = None
    if path.suffix.lower() in (".svg", ".png"):
        try:
            card = _render_artifact_inline(path)
        except Exception:
            card = None
    if card is not None:
        return card
    return (
        '<div class="delfin-artifact" style="margin:6px 0;padding:6px;'
        'border:1px solid #e5e7eb;border-radius:6px;background:#fff;">'
        '<div style="font-size:12px;color:#1f2937;font-family:monospace;'
        'white-space:pre-wrap;overflow-wrap:anywhere;">'
        f'{_html.escape(payload["text"])}</div></div>'
    )


def _view_image_card_html(tool_output) -> str | None:
    """The chat card for a successful ``view_image`` result, or None.

    Input: the tool's JSON result (``status``, ``path``, ``mime``). Output:
    the chat's artifact preview of that image (``_render_artifact_inline``:
    base64 ``<img>`` with its header's width/height, so the box is
    reserved before the image decodes; over the inline cap, a one-line
    "too large" card). Without it the model sees the image and the user
    does not, and an answer saying "the image is in the chat" is false.

    No access beyond the tool's: the path must be absolute and already
    resolved (the executor reports the resolved path it read), so a link
    placed there after the read is not followed; the suffix's type must be
    the reported ``mime`` and one ``view_image`` accepts. None for an
    error, any other shape, or a file that is gone; the caller then
    escapes the result like any tool output.
    """
    import json as _json
    from delfin.agent.image_input import _ALLOWED_MIMES

    try:
        payload = _json.loads(tool_output)
    except (TypeError, ValueError):
        return None
    if not isinstance(payload, dict) or payload.get("status") != "ok":
        return None
    raw, mime = payload.get("path"), payload.get("mime")
    if not isinstance(raw, str) or mime not in _ALLOWED_MIMES:
        return None
    path = Path(raw)
    try:
        if not path.is_absolute() or path.resolve() != path:
            return None
    except (OSError, RuntimeError):
        return None
    if _ARTIFACT_MIME.get(path.suffix.lower()) != mime:
        return None
    try:
        return _render_artifact_inline(path)
    except Exception:
        return None


# A file's bytes travel inside the page, so the ceiling is the notebook
# DOM rather than the disk. Base64 adds a third on top and the result is
# re-parsed on every scroll for the rest of the session.
_ARTIFACT_DOWNLOAD_LIMIT = 10_000_000

# What a user keeps rather than reads: the document and archive formats
# the agent's own tools produce (create_pdf, create_docx, merge_pdfs,
# publish_report). Source and text files are deliberately NOT here --
# they are visible in the workspace panel and quoted in the answer, and
# a download button under every scratch .py the agent writes is noise.
_ARTIFACT_KEEPABLE = (
    ".pdf", ".docx", ".doc", ".odt", ".rtf",
    ".xlsx", ".xls", ".ods", ".pptx", ".ppt", ".odp",
    ".zip", ".tar", ".gz", ".tgz", ".bz2", ".xz", ".7z", ".rar",
    ".epub", ".parquet",
    # A draft_email .eml exists precisely so the user opens it and sends
    # it. It was the one artifact the chat could not show at all.
    ".eml",
)

_ARTIFACT_MIME = {
    ".pdf": "application/pdf",
    ".docx": ("application/vnd.openxmlformats-officedocument"
              ".wordprocessingml.document"),
    ".xlsx": ("application/vnd.openxmlformats-officedocument"
              ".spreadsheetml.sheet"),
    ".pptx": ("application/vnd.openxmlformats-officedocument"
              ".presentationml.presentation"),
    ".zip": "application/zip",
    ".csv": "text/csv",
    ".tsv": "text/tab-separated-values",
    ".json": "application/json",
    ".svg": "image/svg+xml",
    ".png": "image/png",
    ".gif": "image/gif",
    ".webp": "image/webp",
    ".jpg": "image/jpeg",
    ".jpeg": "image/jpeg",
    ".xyz": "chemical/x-xyz",
    ".mol": "chemical/x-mdl-molfile",
    ".sdf": "chemical/x-mdl-sdfile",
}


# Tools that put a file on disk, under every name they are served by.
#
# The gate used to read `tool_name in ("Write", "Edit", "Bash",
# "NotebookEdit")` — the Anthropic spellings. On the KIT and Ollama
# surfaces the same tools are `write_file`, `edit_file` and `bash`, so
# the artifact scan never ran there at all: the agent wrote the plot, the
# report, the workbook, and the chat showed nothing. The document tools
# were missing from both spellings, which is why `create_pdf` and
# `publish_report` were silent even on the surface the gate did match.
#
# Matched on the bare name, because MCP serves them as
# `mcp__<server>__<name>`.
_FILE_CREATING_TOOLS = frozenset({
    # Anthropic-style
    "Write", "Edit", "MultiEdit", "NotebookEdit", "Bash",
    # OpenAI / KIT / Ollama surface
    "write_file", "edit_file", "multi_edit", "apply_patch",
    "notebook_edit", "bash", "bash_background",
    # Documents and reports — the formats a user asks to be given
    "create_pdf", "create_docx", "merge_pdfs", "split_pdf",
    "fill_docx_template", "fill_pdf_form", "edit_sheet", "publish_report",
    # The two the list forgot, and the two most worth handing over: a
    # draft_email .eml exists precisely so the user opens and sends it,
    # and fill_series writes one document per row. Both were missing
    # because neither had ever been called in a benchmark run, so nobody
    # saw the card that did not appear.
    "draft_email", "fill_series",
    # Plotting, served over MCP
    "plot_energy_distribution", "plot_energy_correlation",
    "plot_orbital_diagram", "plot_optimization_convergence",
    "plot_uvvis_spectrum", "plot_scf_convergence",
    "plot_population_charges", "plot_vibrational_spectrum",
})


def _is_file_creating(tool_name: str) -> bool:
    """Whether a finished tool call may have left a file behind."""
    bare = (tool_name or "").split("__")[-1]
    return bare in _FILE_CREATING_TOOLS or tool_name in _FILE_CREATING_TOOLS


# A file the ANSWER names. The artifact diff only ever sees what the turn
# wrote, so "gib mir das Archiv von gestern" produced a sentence naming a
# file and no way to get it -- the one case where the user asked, in so
# many words, to be handed something.
#
# Deliberately not a tool. A tool for this costs its schema on every
# request to every model forever (measured: 150 tokens, against a
# catalogue budget that is already paid for), and it only works if the
# model thinks to call it. Reading the sentence the model already wrote
# costs nothing and works the same on every backend.
#
# Bounded three ways: the extension has to be one the chat can preview or
# one a user keeps, the path has to resolve INSIDE the agent workspace,
# and at most three per turn. A card for a file that was merely discussed
# is a download button nobody presses; a card for a file outside the
# workspace would be a way to read one.
_ANSWER_FILE_SUFFIXES = tuple(sorted(set(
    (".png", ".jpg", ".jpeg", ".gif", ".svg", ".csv", ".tsv", ".json",
     ".smi", ".mol", ".sdf", ".xyz",
     # Read by the interactive card: a trajectory to step through and a
     # cube to see the orbital of. Without them here the agent could
     # produce one and the chat would not offer it at all.
     ".trj", ".traj", ".cube", ".pdb") + _ARTIFACT_KEEPABLE)))

_ANSWER_FILE_RE = re.compile(
    r"(?<![\w/])((?:[\w.-]+/)*[\w.-]+(?:"
    + "|".join(re.escape(x) for x in _ANSWER_FILE_SUFFIXES) + r"))\b")


def _session_agent_workspace(engine, fallback):
    """The directory this session's agent actually works in.

    Input: the engine (or None) and the legacy fallback (``ctx.agent_dir``).
    Output: ``engine.kit_permissions.workspace`` — the same path the
    engine's write permissions use — else ``engine.repo_dir``, else the
    fallback. Used by the chat's artifact scans, which previously read
    ``ctx.agent_dir`` and so missed files written in a launch-folder
    workspace (Code mode started from a project directory).
    """
    try:
        kp = getattr(engine, "kit_permissions", None)
        ws = getattr(kp, "workspace", None) or getattr(engine, "repo_dir", None)
        if ws:
            return Path(ws)
    except Exception:
        pass
    return fallback


def _changed_workspace_files(known, directory):
    """Diff the workspace against the last snapshot, by file name.

    Input: ``known`` — the previous ``{name: (mtime_ns, size)}`` snapshot —
    and the directory to scan (top level only, files only, as before).
    Output: ``(changed, stamps)`` — the files whose stamp differs (new or
    rewritten, sorted by name) and the fresh snapshot to store.
    """
    try:
        current = {
            p.name: p for p in Path(directory).iterdir() if p.is_file()
        }
        stamps = {n: _artifact_stamp(p) for n, p in current.items()}
    except Exception:
        return [], dict(known or {})
    changed = [
        (n, current[n]) for n in sorted(stamps)
        if (known or {}).get(n) != stamps[n] and n in current
    ]
    return [p for _n, p in changed], stamps


def _files_named_in_answer(text: str, workspace, already=(), limit: int = 3):
    """Files the answer names that exist inside *workspace*, in order."""
    out = []
    if not text or workspace is None:
        return out
    try:
        root = Path(workspace).resolve()
    except OSError:
        return out
    seen = {str(x) for x in already}
    for m in _ANSWER_FILE_RE.finditer(text):
        if len(out) >= limit:
            break
        if not is_within(root / m.group(1), root):
            continue
        try:
            cand = (root / m.group(1)).resolve()
        except OSError:
            continue
        key = str(cand)
        if key in seen:
            continue
        try:
            if not cand.is_file():
                continue
        except (OSError, ValueError):
            continue
        seen.add(key)
        out.append(cand)
    return out


def _artifact_stamp(p) -> tuple:
    """What makes a file the same file: its name is not enough."""
    try:
        st = p.stat()
        return (st.st_mtime_ns, st.st_size)
    except OSError:
        return (0, -1)


# One view per file content per turn.
#
# Four paths draw a file into the chat in one turn: the workspace diff
# after a file-writing tool, the cards of show_molecule, make_plot and
# view_image, and the scan for files the answer names. Each drew without
# asking the others: one write_file of an .xyz and one show_molecule of it
# put the molecule on screen twice (field report, Raspberry Pi), and a
# shown file the answer named, a plot followed by any later write, and an
# image the turn wrote and then viewed were doubled the same way.
#
# The turn's ledger, ``state["_emitted_artifacts"]``, maps each resolved
# path to the (stamp, view key) pairs drawn: the diff and the image cards
# skip a content already on screen in any view, show_molecule one already
# shown in the view it asks for, and the answer scan any path drawn at all.
# The stamp is _artifact_stamp's (mtime, size): a file written again is
# new content and is drawn again, as the diff always did. Rejected: a
# content hash, which reads every candidate file a second time to catch a
# rewrite with identical bytes.

def _artifact_view_key(path, isovalue=None) -> str:
    """Which drawing of a file a card is, beyond the file's content.

    Input: a path and, for a show_molecule card, the isovalue it was
    given. Output: ``"iso=<level>"`` for a cube, at the level its card
    draws (``_mol3d_iso``, formatted as the card's ``data-mol3d-iso``),
    and "" for every other file. A cube's isovalue is the one argument
    that changes a card's drawing; show_molecule's label is the file's
    path, not something the call chooses.
    """
    if Path(path).suffix.lower() == ".cube":
        return f"iso={_mol3d_iso(isovalue):g}"
    return ""


# The workspace diff holds the preview of these until the turn's next
# event, because a show_molecule card of the same file draws what the
# preview does not: a cube at the isovalue the call chose, a .smi, .mol or
# .sdf as the structural formula card (chat_viewer.FORMULA_SUFFIXES)
# instead of the plain depiction. A show_molecule as that next event
# draws the file once, with its own card; any other event (text, another
# call, a notice, a first-byte wait tick, a refusal, the end of the turn)
# draws the held preview first. Thinking does not end the hold: it is the
# model choosing that next event, and it is not drawn before it either.
# The wait tick bounds the hold when the endpoint is slow to answer. An
# .xyz/.trj/.traj preview is the 3D card show_molecule draws, and is drawn
# at once: holding it would delay it by the model's next round and change
# nothing on screen.
_HELD_PREVIEW_SUFFIXES = (".cube", ".smi", ".mol", ".sdf")


def _format_bytes(n: int) -> str:
    if n < 1024:
        return f"{n} B"
    if n < 1024 * 1024:
        return f"{n / 1024:.0f} KB"
    return f"{n / (1024 * 1024):.1f} MB"


def _artifact_download_html(path, data: bytes | None = None) -> str:
    """A download control for a workspace artifact, or a note saying why not.

    Voila serves the notebook, not the workspace: a ``file://`` or
    relative href resolves to nothing in the browser, which is why the
    renderer embeds images instead of linking them. The download follows
    the same reasoning -- the bytes ride inside the page and the
    browser's own ``download`` attribute writes the file, so there is no
    route to serve and nothing leaves the machine that was not already
    on screen.

    Above the size limit the absolute path is given instead. Naming it is
    not a consolation prize: it is what the user needs in order to reach
    the file by any other means, and a truncated download would be worse
    than none.
    """
    from pathlib import Path as _Path

    p = _Path(path)
    name_html = _html.escape(p.name)
    try:
        if data is None:
            size = p.stat().st_size
        else:
            size = len(data)
    except OSError:
        return ""
    if size > _ARTIFACT_DOWNLOAD_LIMIT:
        return (
            f'<div style="font-size:11px;color:#9ca3af;margin-top:4px;">'
            f'{_format_bytes(size)} — too large to offer inline; the file is '
            f'at <code>{_html.escape(str(p))}</code></div>'
        )
    try:
        if data is None:
            data = p.read_bytes()
    except OSError:
        return ""
    import base64
    b64 = base64.b64encode(data).decode("ascii")
    mime = _ARTIFACT_MIME.get(p.suffix.lower(), "application/octet-stream")
    return (
        f'<a download="{name_html}" href="data:{mime};base64,{b64}" '
        f'style="display:inline-block;margin-top:6px;padding:3px 10px;'
        f'font-size:11px;border:1px solid #d1d5db;border-radius:4px;'
        f'background:#f9fafb;color:#374151;text-decoration:none;">'
        f'⬇ {name_html} <span style="color:#9ca3af;">'
        f'({_format_bytes(size)})</span></a>'
    )


def _artifact_card(icon: str, name_html: str, subtitle: str, body: str,
                   download: str = "") -> str:
    """The frame every artifact preview shares."""
    sub = f' <span style="color:#9ca3af;">{subtitle}</span>' if subtitle else ""
    return (
        f'<div class="delfin-artifact" style="margin:6px 0;padding:6px;'
        f'border:1px solid #e5e7eb;border-radius:6px;background:#fff;">'
        f'<div style="font-size:11px;color:#6b7280;margin-bottom:4px;">'
        f'{icon} <code>{name_html}</code>{sub}</div>'
        f'{body}{download}</div>'
    )


def _render_pdf_preview(p) -> str | None:
    """First page as a PNG, plus the page count. None when unrenderable.

    A PDF is the one keepable format worth SHOWING: it is what
    create_pdf, merge_pdfs and publish_report produce, and "the report is
    ready" with nothing on screen is indistinguishable from a report that
    came out blank.
    """
    try:
        from delfin.agent.native_libs import prefer_own_libstdcxx
        prefer_own_libstdcxx()
        try:
            import pymupdf as fitz      # its own name since 1.28
        except ImportError:
            import fitz                 # the name before that
    except Exception:
        return None
    try:
        with fitz.open(str(p)) as doc:
            pages = doc.page_count
            if pages < 1:
                return None
            pix = doc.load_page(0).get_pixmap(dpi=90)
            png = pix.tobytes("png")
    except Exception:
        return None
    if len(png) > 2_000_000:
        return None
    import base64
    b64 = base64.b64encode(png).decode("ascii")
    return (
        f'<img src="data:image/png;base64,{b64}"{_img_box(png)} '
        f'style="max-width:100%;height:auto;border:1px solid #f3f4f6;'
        f'border-radius:4px;display:block;" alt="page 1 of {pages}"/>'
        f'<div style="font-size:11px;color:#9ca3af;margin-top:3px;">'
        f'page 1 of {pages}</div>'
    )


def _render_zip_listing(p) -> str | None:
    """What is in the archive, which is what you want before opening it."""
    import zipfile
    try:
        with zipfile.ZipFile(p) as zf:
            entries = [i for i in zf.infolist() if not i.is_dir()]
    except Exception:
        return None
    rows = "".join(
        f'<tr><td style="padding:1px 8px 1px 0;">'
        f'{_html.escape(i.filename[:70])}</td>'
        f'<td style="padding:1px 0;color:#9ca3af;text-align:right;">'
        f'{_format_bytes(i.file_size)}</td></tr>'
        for i in entries[:15]
    )
    more = (f'<div style="font-size:11px;color:#9ca3af;">'
            f'+{len(entries) - 15} more</div>' if len(entries) > 15 else "")
    return (
        f'<table style="font-size:11px;color:#374151;font-family:monospace;'
        f'border-collapse:collapse;">{rows}</table>{more}'
    )


def _render_office_summary(p, suffix: str) -> str | None:
    """One line about what is inside, so the download is not blind."""
    try:
        if suffix == ".docx":
            import docx
            d = docx.Document(str(p))
            paras = [x for x in d.paragraphs if x.text.strip()]
            first = paras[0].text.strip()[:120] if paras else ""
            return (f'<div style="font-size:12px;color:#374151;">'
                    f'{len(paras)} paragraph(s), {len(d.tables)} table(s)'
                    + (f' — <span style="color:#6b7280;">'
                       f'{_html.escape(first)}</span>' if first else "")
                    + '</div>')
        if suffix == ".xlsx":
            import openpyxl
            wb = openpyxl.load_workbook(str(p), read_only=True)
            try:
                sheets = ", ".join(
                    f"{_html.escape(n)} ({wb[n].max_row}×{wb[n].max_column})"
                    for n in wb.sheetnames[:4])
            finally:
                wb.close()
            return (f'<div style="font-size:12px;color:#374151;">'
                    f'{sheets}</div>')
    except Exception:
        return None
    return None


def _render_artifact_inline(path) -> str | None:
    """A workspace artifact as chat HTML: what it looks like, and a way
    to keep it.

    The preview and the download are separate questions and were
    answered separately for too long. The renderer below showed the
    types it could draw and returned None for everything else, so a PDF,
    a Word file, a workbook or a zip -- exactly what create_pdf,
    create_docx, merge_pdfs and publish_report produce -- appeared in the
    chat as nothing at all. And nothing that WAS drawn could be saved:
    the image was on screen and the file was not reachable from it.
    """
    body = _render_artifact_body(path)
    if body is None:
        return None
    link = _artifact_download_html(path)
    if not link:
        return body
    # Inside the card, not after it: the button belongs to the artifact
    # it saves, and a stray control between two cards belongs to neither.
    stripped = body.rstrip()
    if stripped.endswith("</div>"):
        return stripped[: -len("</div>")] + link + "</div>"
    return body + link


def _img_box(data: bytes) -> str:
    """`` width="W" height="H"`` read from an image's header, or "".

    Input: the image's bytes (PNG, GIF, JPEG, WebP or SVG text). Output: the two
    attributes for its ``<img>``. With them the browser reserves the box
    before the data URI is decoded; without them an image is 0 px tall
    until then, and Python replaces the whole transcript on every update,
    so every update collapsed the images above the end for a moment. The
    CSS keeps scaling them (max-width, height: auto); only the aspect ratio
    is taken from these numbers.
    """
    import struct
    try:
        if data[:8] == b"\x89PNG\r\n\x1a\n" and len(data) >= 24:
            w, h = struct.unpack(">II", data[16:24])
        elif data[:6] in (b"GIF87a", b"GIF89a") and len(data) >= 10:
            w, h = struct.unpack("<HH", data[6:10])
        elif data[:4] == b"RIFF" and data[8:12] == b"WEBP" and len(data) >= 30:
            # The first chunk: lossy (VP8), lossless (VP8L) or extended
            # (VP8X) -- three header layouts, per the WebP container spec.
            chunk = data[12:16]
            if chunk == b"VP8 ":
                w, h = struct.unpack("<HH", data[26:30])
                w, h = w & 0x3FFF, h & 0x3FFF
            elif chunk == b"VP8L":
                bits = int.from_bytes(data[21:25], "little")
                w, h = (bits & 0x3FFF) + 1, ((bits >> 14) & 0x3FFF) + 1
            elif chunk == b"VP8X":
                w = int.from_bytes(data[24:27], "little") + 1
                h = int.from_bytes(data[27:30], "little") + 1
            else:
                return ""
        elif data[:2] == b"\xff\xd8":
            i, w, h = 2, 0, 0
            while i + 9 < len(data):
                if data[i] != 0xFF:
                    i += 1
                    continue
                marker = data[i + 1]
                if marker in (0xC0, 0xC1, 0xC2, 0xC3):
                    h, w = struct.unpack(">HH", data[i + 5:i + 9])
                    break
                i += 2 + struct.unpack(">H", data[i + 2:i + 4])[0]
        else:
            head = data[:4096].decode("utf-8", "ignore")
            tag = re.search(r"<svg\b[^>]*>", head)
            if not tag:
                return ""
            tag = tag.group(0)

            def _len(name):
                m = re.search(name + r'\s*=\s*["\']\s*([\d.]+)\s*(px|pt)?\s*["\']',
                              tag)
                return float(m.group(1)) if m else None

            w, h = _len("width"), _len("height")
            if not (w and h):
                vb = re.search(r'viewBox\s*=\s*["\']\s*[-\d.]+[\s,]+[-\d.]+'
                               r'[\s,]+([\d.]+)[\s,]+([\d.]+)\s*["\']', tag)
                if not vb:
                    return ""
                w, h = float(vb.group(1)), float(vb.group(2))
        w, h = int(round(w)), int(round(h))
    except Exception:
        return ""
    if w <= 0 or h <= 0:
        return ""
    return f' width="{w}" height="{h}"'


def _img_box_b64(b64: str) -> str:
    """``_img_box`` of a base64-encoded image, read from its own header.

    The head is the first 4 KiB, the window ``_img_box`` reads an SVG root
    element in; ``_img_box`` tells PNG, GIF, JPEG, WebP and SVG apart by
    their own first bytes. RDKit's SVG carries an XML prolog and four
    namespace attributes before ``width=`` (about 290 bytes), so the
    192-byte head read before ended ahead of the size and every vector
    structure card was drawn without its reserved box -- the chat jumped as
    it decoded, the one thing the box exists to prevent.
    ``""`` when the head cannot be read: no attributes are better than a
    wrong box, and the browser then sizes it from the image.
    """
    import base64
    try:
        # 5464 base64 characters are 4098 bytes, a whole number of quads.
        head = base64.b64decode(b64[:5464], validate=False)
    except Exception:
        return ""
    if not head:
        return ""
    return _img_box(head)


def _xyz_skeleton_svg_html(path, n_atoms: int, formula: str) -> str:
    """A 2D vector skeleton drawn from an XYZ structure.

    The 3D card above is a WebGL canvas -- its pixels cannot be reused in
    a document, and its projection hides the skeleton a reader wants to
    see. This draws the molecule as an SVG (vector, print-crisp).

    Bonds are *perceived*, never assumed. ``Chem.MolFromXYZBlock`` reads an
    XYZ as bare atoms, so drawing its result directly produced a scatter of
    labelled atoms that called itself a skeleton. The perception is the
    repository's own rather than a second one here:
    ``molecule_forcefield.perceive_molecule`` is what the force-field
    editor, the structure cards and the builder already use, and it keeps
    metal-ligand bonds and falls back on Open Babel when RDKit refuses a
    metal-complex valence. No perceived bond means no skeleton: an empty
    string, so the caller keeps its formula line and makes no bond claim.

    ``formula`` is escaped: it comes from the file being previewed.
    """
    try:
        from delfin.dashboard.molecule_forcefield import perceive_molecule
        from rdkit.Chem import AllChem
        from rdkit.Chem.Draw import rdMolDraw2D
    except ImportError:
        return ""
    try:
        text = path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return ""
    try:
        perceived = perceive_molecule(text)
    except Exception:
        return ""
    if perceived is None or perceived.mol is None:
        return ""
    mol = perceived.mol
    if mol.GetNumAtoms() == 0 or mol.GetNumBonds() == 0:
        return ""
    try:
        # The perceived conformer is 3D; the drawing needs a 2D layout of
        # the same graph.
        AllChem.Compute2DCoords(mol)
        drawer = rdMolDraw2D.MolDraw2DSVG(560, 400)
        opts = drawer.drawOptions()
        opts.explicitMethyl = True
        opts.bondLineWidth = 3
        opts.minFontSize = 22
        opts.padding = 0.12
        opts.clearBackground = True
        drawer.DrawMolecule(mol)
        drawer.FinishDrawing()
        svg = drawer.GetDrawingText()
    except Exception:
        return ""
    import base64 as _b64
    data = _b64.b64encode(svg.encode("utf-8")).decode("ascii")
    return (
        '<div style="font-size:11px;color:#6b7280;margin-bottom:4px;">'
        '🧬 2D skeleton (vector)</div>'
        f'<img src="data:image/svg+xml;base64,{data}"'
        f'{_img_box_b64(data)} '
        f'alt="{_html.escape(formula)}"'
        'style="display:block;border-radius:4px;max-width:100%;'
        'height:auto;margin:0 auto 4px;"/>'
    )



def _render_artifact_body(path) -> str | None:
    """Render a workspace artifact as inline HTML for the chat.

    Supported types:
        - PNG / JPG / GIF: base64 ``<img>`` (Voila-safe — no file:// link)
        - SVG: inline SVG (kept under 200kB to avoid blowing up the DOM)
        - CSV / TSV: first 12 rows as a compact table
        - JSON: pretty-printed up to 6kB inside ``<pre>``
        - PDF: first page rendered, with the page count
        - DOCX / XLSX: what is inside, in one line
        - ZIP and the other archive/document formats: the listing, or the
          name and size — enough to decide before opening it

    Returns ``None`` for unsupported types or unreadable files so the
    caller can simply skip them. Source and text files stay unsupported
    on purpose: they are in the workspace panel and quoted in the answer,
    and a card under every scratch file the agent writes is noise.
    """
    from pathlib import Path

    p = Path(path)
    try:
        if not p.is_file():
            return None
    except OSError:
        return None

    suffix = p.suffix.lower()
    name_html = _html.escape(p.name)

    # ---- Images via base64 ---------------------------------------------
    if suffix in (".png", ".jpg", ".jpeg", ".gif", ".webp"):
        try:
            data = p.read_bytes()
        except OSError:
            return None
        # Cap raster images at ~2 MB to keep the chat snappy
        if len(data) > 2_000_000:
            return (
                f'<div class="delfin-artifact" style="font-size:11px;'
                f'color:#9ca3af;padding:6px 0;">'
                f'📷 <code>{name_html}</code> ({len(data) // 1024} KB) — '
                f'too large to embed inline.</div>'
            )
        import base64
        b64 = base64.b64encode(data).decode("ascii")
        mime = "image/jpeg" if suffix in (".jpg", ".jpeg") else f"image/{suffix[1:]}"
        return (
            f'<div class="delfin-artifact" style="margin:6px 0;padding:6px;'
            f'border:1px solid #e5e7eb;border-radius:6px;background:#fff;">'
            f'<div style="font-size:11px;color:#6b7280;margin-bottom:4px;">'
            f'📷 <code>{name_html}</code></div>'
            f'<img src="data:{mime};base64,{b64}"{_img_box(data)} '
            # Never wider than reading size: a 300 dpi figure is 3000 px
            # and filled the whole chat; a small image is not enlarged.
            f'style="max-width:min(900px,100%);height:auto;border-radius:4px;'
            f'display:block;margin:0 auto;" '
            f'alt="{name_html}"/></div>'
        )

    # ---- Inline SVG ----------------------------------------------------
    if suffix == ".svg":
        try:
            text = p.read_text(encoding="utf-8", errors="replace")
        except OSError:
            return None
        if len(text) > 200_000:
            return (
                f'<div class="delfin-artifact" style="font-size:11px;'
                f'color:#9ca3af;padding:6px 0;">'
                f'🎨 <code>{name_html}</code> ({len(text) // 1024} KB) — '
                f'too large to embed inline.</div>'
            )
        # As an image, not as inline markup: an <img> renders the drawing
        # but runs none of the script or event handlers an SVG file can
        # carry, which inline markup would run on the dashboard's origin.
        import base64
        b64 = base64.b64encode(text.encode("utf-8")).decode("ascii")
        return (
            f'<div class="delfin-artifact" style="margin:6px 0;padding:6px;'
            f'border:1px solid #e5e7eb;border-radius:6px;background:#fff;">'
            f'<div style="font-size:11px;color:#6b7280;margin-bottom:4px;">'
            f'🎨 <code>{name_html}</code></div>'
            f'<div style="max-width:100%;overflow:auto;">'
            # A vector drawing is shown at reading size, centred: at its
            # own 576 px a plot sat small in the corner of a 1500 px chat.
            # It scales without blur; 900 px keeps a wide chat calm.
            f'<img src="data:image/svg+xml;base64,{b64}"'
            f'{_img_box(text.encode("utf-8"))} '
            f'style="width:min(900px,100%);height:auto;display:block;'
            f'margin:0 auto;" alt="{name_html}"/>'
            f'</div></div>'
        )

    # ---- CSV / TSV preview ---------------------------------------------
    if suffix in (".csv", ".tsv"):
        try:
            text = p.read_text(encoding="utf-8", errors="replace")
        except OSError:
            return None
        sep = "\t" if suffix == ".tsv" else ","
        all_lines = [ln for ln in text.splitlines() if ln.strip()]
        if not all_lines:
            return None
        rows = [ln.split(sep) for ln in all_lines[:12]]
        max_cols = max(len(r) for r in rows)
        header = rows[0]
        body = rows[1:]
        head_html = "".join(
            f'<th style="background:#f3f4f6;padding:4px 8px;'
            f'text-align:left;font-size:11px;color:#374151;'
            f'border-bottom:1px solid #e5e7eb;">{_html.escape(c)}</th>'
            for c in header
        )
        body_html_rows: list[str] = []
        for row in body:
            cells = "".join(
                f'<td style="padding:4px 8px;font-size:11px;color:#1f2937;'
                f'border-bottom:1px solid #f3f4f6;">{_html.escape(c)}</td>'
                for c in row
            )
            body_html_rows.append(f'<tr>{cells}</tr>')
        more = ""
        if len(all_lines) > 12:
            more = (
                f'<div style="font-size:10px;color:#9ca3af;'
                f'padding:4px 0 0 0;">'
                f'… {len(all_lines) - 12} more rows</div>'
            )
        return (
            f'<div class="delfin-artifact" style="margin:6px 0;padding:6px;'
            f'border:1px solid #e5e7eb;border-radius:6px;background:#fff;">'
            f'<div style="font-size:11px;color:#6b7280;margin-bottom:4px;">'
            f'📊 <code>{name_html}</code> '
            f'({max_cols} cols, {len(all_lines)} rows)</div>'
            f'<div style="overflow-x:auto;"><table style="border-collapse:collapse;'
            f'font-family:-apple-system,BlinkMacSystemFont,sans-serif;">'
            f'<thead><tr>{head_html}</tr></thead>'
            f'<tbody>{"".join(body_html_rows)}</tbody></table></div>'
            f'{more}</div>'
        )

    # ---- SMILES file (single SMILES per line) --------------------------
    if suffix == ".smi":
        try:
            text = p.read_text(encoding="utf-8", errors="replace").strip()
        except OSError:
            return None
        if not text:
            return None
        first = text.splitlines()[0].split()[0]
        b64 = _render_molecule_svg_b64(first)
        if b64 is None:
            return (
                f'<div class="delfin-artifact" style="font-size:11px;'
                f'color:#9ca3af;padding:6px 0;">'
                f'🧪 <code>{name_html}</code> SMILES: '
                f'{_smiles_line_html(first)}</div>'
            )
        return (
            f'<div class="delfin-artifact" style="margin:6px 0;padding:6px;'
            f'border:1px solid #e5e7eb;border-radius:6px;background:#fff;">'
            f'<div style="font-size:11px;color:#6b7280;margin-bottom:4px;">'
            f'🧪 <code>{name_html}</code> '
            f'</div>'
            f'{_smiles_line_html(first)}'
            f'<img src="data:image/svg+xml;base64,{b64}"'
            f'{_img_box_b64(b64)} '
            f'style="display:block;border-radius:4px;max-width:100%;'
            f'height:auto;margin:4px auto 0;" '
            f'alt="{name_html}"/></div>'
        )

    # ---- 2D structure files (.mol, .sdf) --------------------------------
    if suffix in (".mol", ".sdf"):
        try:
            from rdkit import Chem
        except ImportError:
            return None
        try:
            if suffix == ".sdf":
                supplier = Chem.SDMolSupplier(str(p))
                mol = next((m for m in supplier if m is not None), None)
            else:
                mol = Chem.MolFromMolFile(str(p))
        except Exception:
            mol = None
        if mol is None:
            return None
        b64 = _render_molecule_svg_b64(mol)
        if b64 is None:
            return None
        return (
            f'<div class="delfin-artifact" style="margin:6px 0;padding:6px;'
            f'border:1px solid #e5e7eb;border-radius:6px;background:#fff;">'
            f'<div style="font-size:11px;color:#6b7280;margin-bottom:4px;">'
            f'🧪 <code>{name_html}</code> '
            f'({mol.GetNumAtoms()} atoms, {mol.GetNumBonds()} bonds)</div>'
            f'<img src="data:image/svg+xml;base64,{b64}"'
            f'{_img_box_b64(b64)} '
            f'style="display:block;border-radius:4px;max-width:100%;'
            f'height:auto;margin:0 auto;" '
            f'alt="{name_html}"/></div>'
        )

    # ---- Structures, trajectories and orbitals: the interactive card ----
    # Tried first, and only for the formats 3Dmol reads. It returns None
    # when the viewer is switched off, the file is too big to travel in
    # the transcript, or the data is not what the suffix claims -- and
    # then the text card below still says what the molecule is.
    if suffix in (".xyz", ".trj", ".traj", ".cube", ".pdb"):
        card = _mol3d_card_html(p, name_html)
        if card is not None:
            if suffix == ".xyz":
                # The 3D card is a raster canvas; a single structure also
                # gets the 2D vector skeleton, so the drawing survives a
                # zoom and can be read off the page directly.
                summary = _render_xyz_summary(p)
                if summary is not None:
                    n_atoms, formula = summary
                    skeleton = _xyz_skeleton_svg_html(p, n_atoms, formula)
                    if skeleton:
                        card += skeleton
            return card

    # ---- XYZ coordinates: formula summary + first atoms -----------------
    if suffix == ".xyz":
        summary = _render_xyz_summary(p)
        if summary is None:
            return None
        n_atoms, formula = summary
        return (
            f'<div class="delfin-artifact" style="margin:6px 0;padding:6px;'
            f'border:1px solid #e5e7eb;border-radius:6px;background:#fff;">'
            f'<div style="font-size:11px;color:#6b7280;margin-bottom:4px;">'
            f'⚛️ <code>{name_html}</code> '
            f'({n_atoms} atoms)</div>'
            f'{_xyz_skeleton_svg_html(p, n_atoms, formula)}'
            f'<div style="font-size:13px;color:#1f2937;font-family:monospace;'
            f'padding:4px 0;">{_html.escape(formula)}</div></div>'
        )

    # ---- JSON pretty-print ---------------------------------------------
    if suffix == ".json":
        try:
            text = p.read_text(encoding="utf-8", errors="replace")
        except OSError:
            return None
        if len(text) > 6_000:
            return (
                f'<div class="delfin-artifact" style="font-size:11px;'
                f'color:#9ca3af;padding:6px 0;">'
                f'📄 <code>{name_html}</code> ({len(text) // 1024} KB JSON) — '
                f'too large to inline; open the file directly.</div>'
            )
        return (
            f'<div class="delfin-artifact" style="margin:6px 0;padding:6px;'
            f'border:1px solid #e5e7eb;border-radius:6px;background:#fff;">'
            f'<div style="font-size:11px;color:#6b7280;margin-bottom:4px;">'
            f'📄 <code>{name_html}</code></div>'
            f'<pre style="margin:0;padding:6px;background:#f9fafb;'
            f'border-radius:4px;font-size:11px;max-height:240px;'
            f'overflow:auto;">{_html.escape(text)}</pre></div>'
        )

    # ---- What a user keeps: documents and archives ----------------------
    if suffix in _ARTIFACT_KEEPABLE:
        try:
            size = p.stat().st_size
        except OSError:
            return None
        if suffix == ".pdf":
            return _artifact_card(
                "📕", name_html, _format_bytes(size),
                _render_pdf_preview(p) or "")
        if suffix in (".docx", ".xlsx"):
            return _artifact_card(
                "📘" if suffix == ".docx" else "📗", name_html,
                _format_bytes(size), _render_office_summary(p, suffix) or "")
        if suffix == ".zip":
            return _artifact_card(
                "🗜️", name_html, _format_bytes(size),
                _render_zip_listing(p) or "")
        if suffix == ".eml":
            return _artifact_card(
                "✉️", name_html, _format_bytes(size),
                _render_eml_summary(p) or "")
        return _artifact_card("📦", name_html, _format_bytes(size), "")

    return None


def _render_eml_summary(path) -> str | None:
    """Who it is to and what it says it is about.

    The draft is not sent by DELFIN -- the user opens it and sends it --
    so the two things worth seeing before that are the recipient and the
    subject. Headers are decoded because a German subject arrives
    RFC-2047 encoded and =?utf-8?q?R=C3=BCckfrage?= tells nobody
    anything.
    """
    from email import message_from_bytes
    from email.header import decode_header, make_header

    try:
        msg = message_from_bytes(Path(path).read_bytes())
    except Exception:
        return None

    def _field(name: str) -> str:
        raw = msg.get(name, "")
        if not raw:
            return ""
        try:
            return str(make_header(decode_header(raw)))
        except Exception:
            return str(raw)

    rows = [(label, _field(key)) for label, key in
            (("To", "To"), ("Cc", "Cc"), ("Subject", "Subject"))]
    rows = [(label, value) for label, value in rows if value]
    if not rows:
        return None
    attachments = sum(
        1 for part in msg.walk() if part.get_filename())
    if attachments:
        rows.append(("Attachments", str(attachments)))
    body = "".join(
        f'<div style="font-size:11px;color:#374151;">'
        f'<span style="color:#6b7280;">{_html.escape(label)}:</span> '
        f'{_html.escape(value)}</div>'
        for label, value in rows)
    return (body + '<div style="font-size:11px;color:#6b7280;'
            'margin-top:4px;">Not sent — open it and send it '
            'yourself.</div>')
