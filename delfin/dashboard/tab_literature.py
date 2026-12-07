"""Literature tab: browse, upload, view, and delete reference documents.

Uses the same two-panel layout, draggable splitter, and dynamic sizing as
the Calculations and Archive tabs — but without any workflow features.
Just browse, upload, view, delete, and re-index.
"""

from __future__ import annotations

import base64
import html as _html
import json
import os
import re
import shutil
import threading
from pathlib import Path

import ipywidgets as widgets

from . import text_view as _text_view
from . import upload_limits as _upload_limits
from .select_state import replace_options as _replace_options
from .widget_lifecycle import replace_children


def _spawn(fn) -> None:
    """Run *fn* off the kernel's main path (tests replace this to run inline)."""
    threading.Thread(target=fn, daemon=True, name='delfin-lit-search').start()


def _scholarly():
    from delfin.agent import scholarly_sources
    return scholarly_sources


def _safe_href(url) -> str:
    text = str(url or '').strip()
    return _html.escape(text, quote=True) if text.startswith(('https://', 'http://')) else ''


def _format_hit_html(rec: dict) -> str:
    """One search result, Google-Scholar style: title link, people, venue,
    year, citations, DOI / PDF links and the sources that found it."""
    ss = _scholarly()
    title = _html.escape(rec.get('title') or 'Untitled')
    href = _safe_href(rec.get('url'))
    title_html = (f'<a href="{href}" target="_blank" rel="noopener noreferrer">{title}</a>'
                  if href else title)
    authors = rec.get('authors') or []
    people = ', '.join(authors[:4]) + (', \u2026' if len(authors) > 4 else '')
    meta = [x for x in (people, rec.get('venue') or '', str(rec.get('year') or '')) if x]
    links = []
    if rec.get('doi'):
        doi = _html.escape(rec['doi'])
        links.append(f'<a href="https://doi.org/{doi}" target="_blank" '
                     f'rel="noopener noreferrer">DOI {doi}</a>')
    pdf = _safe_href(rec.get('pdf_url'))
    if pdf:
        lic = _html.escape(rec.get('pdf_license') or 'licence unknown')
        links.append(f'<a href="{pdf}" target="_blank" rel="noopener noreferrer">'
                     f'[PDF]</a> <span class="lit-hit-lic">{lic}</span>')
    if rec.get('cited_by') is not None:
        links.append(f'Cited by {int(rec["cited_by"])}')
    if rec.get('preprint'):
        links.append(f'<span class="lit-hit-pre">{_html.escape(rec["preprint"])} preprint</span>')
    found = ', '.join(ss.SOURCES[k].label if k in ss.SOURCES else k.title()
                      for k in rec.get('sources') or [])
    meta_html = _html.escape(' \u2014 '.join(meta))
    links_html = ' \u00b7 '.join(links)
    return (
        '<div class="lit-hit">'
        f'<div class="lit-hit-title">{title_html}</div>'
        f'<div class="lit-hit-meta">{meta_html}</div>'
        f'<div class="lit-hit-links">{links_html}</div>'
        f'<div class="lit-hit-src">Found in: {_html.escape(found)}</div>'
        '</div>'
    )


# ---------------------------------------------------------------------------
# File-type helpers
# ---------------------------------------------------------------------------

_ICON_MAP = {
    '.pdf': '\U0001F4D5',   # 📕
    '.md': '\U0001F4DD',    # 📝
    '.txt': '\U0001F4C4',   # 📄
    '.rst': '\U0001F4C4',   # 📄
    '.docx': '\U0001F4D8',  # 📘
    '.doc': '\U0001F4D8',   # 📘
    '.xlsx': '\U0001F4CA',  # 📊
    '.csv': '\U0001F4CA',   # 📊
    '.png': '\U0001F5BC',   # 🖼
    '.jpg': '\U0001F5BC',   # 🖼
    '.jpeg': '\U0001F5BC',  # 🖼
    '.bib': '\U0001F4DA',   # 📚
}

_TEXT_EXTS = {
    '.md', '.txt', '.rst', '.csv', '.log', '.ini', '.cfg',
    '.yaml', '.yml', '.json', '.bib', '.tex', '.sty',
}
_IMAGE_EXTS = {'.png', '.jpg', '.jpeg', '.gif', '.svg', '.webp'}

_MAX_TEXT_BYTES = 2 * 1024 * 1024       # 2 MB
_MAX_IMAGE_BYTES = 20 * 1024 * 1024     # 20 MB
_MAX_PDF_BYTES = 50 * 1024 * 1024       # 50 MB


def _file_icon(path: Path) -> str:
    if path.is_dir():
        return '\U0001F4C2'  # 📂
    return _ICON_MAP.get(path.suffix.lower(), '\U0001F4C4')


def _pdf_iframe_src(path: Path) -> str | None:
    """Return a same-origin URL under Voila's root_dir, else None.

    Voila serves files below ``--Voila.root_dir`` at ``/voila/files/<relpath>``.
    Using that URL avoids the browser's block on PDF data: URIs in iframes.
    """
    root_raw = os.environ.get('DELFIN_VOILA_ROOT_DIR')
    if not root_raw:
        return None
    try:
        root = Path(root_raw).expanduser().resolve()
        rel = path.resolve().relative_to(root)
    except (ValueError, OSError):
        return None
    from urllib.parse import quote
    return '/voila/files/' + quote(rel.as_posix())


def _label_to_name(label: str) -> str:
    """Strip emoji prefix from file-list label."""
    for i in range(1, 4):
        if i < len(label) and label[i] == ' ':
            return label[i + 1:]
    return label


def _safe_literature_entry_name(name: str, *, label: str = 'file name') -> str:
    """Validate a single file/folder name for the Literature explorer."""
    raw = str(name or '').strip()
    if not raw:
        raise ValueError(f'{label} is required.')
    if '\x00' in raw or '\n' in raw or '\r' in raw:
        raise ValueError(f'{label} contains unsupported control characters.')
    normalized = raw.replace('\\', '/')
    if normalized.startswith('/') or re.match(r'^[A-Za-z]:', normalized):
        raise ValueError(f'{label} must be a plain name, not a path.')
    parts = [part for part in normalized.split('/') if part]
    if len(parts) != 1 or parts[0] in {'.', '..'}:
        raise ValueError(f'{label} must be a plain name, not a path.')
    return parts[0]


def _resolve_literature_path(root: Path, rel_path: str | Path = '') -> Path:
    """Resolve a Literature path and require it to stay under *root*."""
    root_resolved = root.expanduser().resolve()
    if isinstance(rel_path, Path) and rel_path.is_absolute():
        candidate = rel_path
    else:
        rel_text = str(rel_path or '').strip()
        candidate = root_resolved if rel_text in {'', '/'} else root_resolved / rel_text.lstrip('/')
    resolved = candidate.resolve()
    try:
        resolved.relative_to(root_resolved)
    except ValueError as exc:
        raise ValueError('Path must remain inside literature root.') from exc
    return resolved


def _literature_relpath(root: Path, path: Path) -> str:
    """Return a POSIX relative path for an already-contained Literature path."""
    root_resolved = root.expanduser().resolve()
    resolved = path.resolve()
    rel = resolved.relative_to(root_resolved)
    rel_text = rel.as_posix()
    return '' if rel_text == '.' else rel_text


# ---------------------------------------------------------------------------
# Tab factory
# ---------------------------------------------------------------------------

def create_tab(ctx):
    """Create the Literature tab.  Returns ``(tab_widget, refs_dict)``."""

    # ── resolve literature directory ──────────────────────────────────
    lit_dir = (ctx.repo_dir / 'literature') if ctx.repo_dir else (Path.cwd() / 'literature')
    lit_dir = lit_dir.expanduser().resolve()
    lit_dir.mkdir(parents=True, exist_ok=True)

    # ── layout constants (match Calculations Browser) ─────────────────
    LEFT_DEFAULT = 375
    LEFT_MIN = 375
    LEFT_MAX = 520
    CONTENT_HEIGHT = 760

    # ── closure state ─────────────────────────────────────────────────
    state = {
        'current_path': '',
        'all_items': [],
        'selected_file': None,
    }
    scope_id = f'lit-scope-{abs(id(state))}'

    # ==================================================================
    #  LEFT PANEL — navigation, filter, file list, upload
    # ==================================================================

    # Path display
    lit_path_prefix = widgets.HTML(
        value='<b>\U0001F4DA Path:</b>',
        layout=widgets.Layout(width='100%'),
    )
    lit_path_input = widgets.Text(
        value='/',
        continuous_update=False,
        layout=widgets.Layout(
            flex='1 1 0', min_width='0', width='1px', max_width='100%',
            height='24px', overflow_x='hidden', margin='0', padding='0',
        ),
    )
    lit_path_label = widgets.VBox(
        [lit_path_prefix, lit_path_input],
        layout=widgets.Layout(width='100%', overflow_x='hidden', align_items='stretch', gap='2px'),
    )
    lit_path_label.add_class('calc-path-label')

    # Navigation buttons (identical style to Calculations Browser)
    lit_back_btn = widgets.Button(
        description='\u2B06 Up', button_style='warning',
        layout=widgets.Layout(width='58px', height='26px'), disabled=True,
    )
    lit_home_btn = widgets.Button(
        description='\U0001F3E0', button_style='info',
        layout=widgets.Layout(width='58px', height='26px'),
    )
    lit_refresh_btn = widgets.Button(
        description='\U0001F504',
        layout=widgets.Layout(width='58px', height='26px'),
    )
    lit_delete_btn = widgets.Button(
        description='\U0001F5D1 Delete', button_style='danger',
        layout=widgets.Layout(width='80px', height='26px'),
    )
    lit_copy_path_btn = widgets.Button(
        description='PATH',
        layout=widgets.Layout(width='70px', min_width='70px', height='26px'),
    )
    lit_reindex_btn = widgets.Button(
        description='\U0001F50D Index',
        tooltip='Rebuild the doc server search index',
        layout=widgets.Layout(width='80px', height='26px'),
    )

    lit_rename_btn = widgets.Button(
        description='Rename',
        layout=widgets.Layout(width='78px', height='26px'),
    )
    lit_rename_input = widgets.Text(
        placeholder='New name',
        layout=widgets.Layout(flex='1 1 auto', min_width='120px', height='26px', display='none'),
    )
    lit_rename_confirm = widgets.Button(
        description='OK', button_style='success',
        layout=widgets.Layout(width='50px', height='26px', display='none'),
    )
    lit_rename_cancel = widgets.Button(
        description='X',
        layout=widgets.Layout(width='36px', height='26px', display='none'),
    )

    lit_nav_controls_row = widgets.HBox(
        [lit_back_btn, lit_home_btn, lit_refresh_btn, lit_delete_btn, lit_rename_btn, lit_reindex_btn],
        layout=widgets.Layout(
            width='100%', overflow_x='hidden',
            justify_content='flex-start', gap='6px',
            display='flex', flex_flow='row wrap',
        ),
    )
    lit_rename_row = widgets.HBox(
        [lit_rename_input, lit_rename_confirm, lit_rename_cancel],
        layout=widgets.Layout(
            width='100%', overflow_x='hidden', display='none',
            justify_content='flex-start', gap='4px',
        ),
    )

    # Upload: hidden FileUpload + visible drop-zone (same pattern as ORCA Builder)
    lit_upload = widgets.FileUpload(
        accept='', multiple=True, description='',
        layout=widgets.Layout(width='1px', height='1px', overflow='hidden'),
    )
    lit_upload.add_class('lit-hidden-upload')
    lit_drop_zone = widgets.HTML(
        value=(
            '<div class="lit-drop-zone" style="'
            'border:2px dashed #aaa; border-radius:8px; padding:12px 8px;'
            'text-align:center; cursor:pointer; color:#666;'
            'min-height:50px; display:flex; align-items:center; justify-content:center;'
            'transition: border-color 0.2s, background 0.2s; margin:6px 0 0 0;'
            '">'
            '<span style="font-size:13px;">\U0001F4E4 Drop files here or click to upload</span>'
            '</div>'
        ),
        layout=widgets.Layout(width='100%'),
    )

    # Hidden bridge widgets for chunked upload (used by _explorer_interactions_js)
    _h = widgets.Layout(width='1px', height='1px', display='none')
    lit_upload_meta = widgets.Textarea(value='', layout=_h)
    lit_upload_chunk = widgets.Textarea(value='', layout=_h)
    lit_upload_seq = widgets.IntText(value=0, layout=_h)
    lit_upload_ack = widgets.IntText(value=0, layout=_h)
    lit_upload_trigger = widgets.Button(description='', layout=_h)
    lit_upload_ack_label = widgets.Label(value='0', layout=_h)
    lit_upload_meta.add_class('calc-upload-meta')
    lit_upload_chunk.add_class('calc-upload-chunk')
    lit_upload_seq.add_class('calc-upload-seq')
    lit_upload_ack.add_class('calc-upload-ack')
    lit_upload_trigger.add_class('calc-upload-trigger-btn')
    lit_upload_ack_label.add_class('calc-upload-ack-label')
    # Status area for the explorer upload system
    lit_ops_status = widgets.HTML(value='', layout=widgets.Layout(width='100%', overflow_x='hidden'))
    lit_ops_status.add_class('calc-ops-status')

    # Hidden bridge widgets (must be in DOM for JS to find them)
    _hidden_bridge = widgets.VBox(
        [lit_upload_meta, lit_upload_chunk, lit_upload_seq,
         lit_upload_ack, lit_upload_trigger, lit_upload_ack_label],
        layout=widgets.Layout(display='none'),
    )

    lit_nav_bar = widgets.VBox([
        lit_path_label,
        lit_nav_controls_row,
        lit_rename_row,
        _hidden_bridge,
    ], layout=widgets.Layout(width='100%', overflow_x='hidden'))

    # Filter & sort row
    lit_filter = widgets.Text(
        placeholder='Filter files...', continuous_update=True,
        layout=widgets.Layout(
            flex='1 1 auto', min_width='0', width='auto', max_width='100%',
            height='28px', overflow_x='hidden', margin='0', padding='0',
        ),
    )
    lit_sort = widgets.Dropdown(
        options=[('A-Z', 'name'), ('Newest', 'date_desc'), ('Oldest', 'date_asc')],
        value='name',
        tooltip='Sort files',
        layout=widgets.Layout(width='90px', min_width='90px', height='26px', margin='0 0 0 4px'),
    )
    lit_filter_sort_row = widgets.HBox(
        [lit_filter, lit_sort],
        layout=widgets.Layout(
            width='100%', margin='0 0 8px 0',
            align_items='center', justify_content='flex-start', overflow_x='hidden',
        ),
    )

    # File list
    lit_file_list = widgets.SelectMultiple(
        options=[], rows=22,
        layout=widgets.Layout(width='100%', flex='1 1 0', min_height='0', margin='-4px 0 0 0'),
    )
    lit_file_list.add_class('lit-file-list')

    # Status
    lit_status = widgets.HTML(
        value='',
        layout=widgets.Layout(width='100%', overflow_x='hidden'),
    )

    lit_left = widgets.VBox([
        lit_nav_bar,
        lit_filter_sort_row,
        lit_file_list,
        lit_drop_zone,
        lit_upload,  # hidden 1px
    ], layout=widgets.Layout(
        flex=f'0 0 {LEFT_DEFAULT}px',
        min_width=f'{LEFT_MIN}px',
        max_width=f'{LEFT_MAX}px',
        padding='5px', overflow_x='hidden', overflow_y='hidden',
    ))

    # ==================================================================
    #  RIGHT PANEL — file info, content viewer, delete confirm
    # ==================================================================

    lit_file_info = widgets.HTML(
        value='',
        layout=widgets.Layout(width='100%', overflow_x='hidden'),
    )

    lit_path_display = widgets.HTML(
        value='',
        layout=widgets.Layout(width='100%', overflow_x='hidden'),
    )

    # Delete confirmation row
    lit_del_label = widgets.HTML('')
    lit_del_yes = widgets.Button(
        description='Yes', button_style='warning',
        layout=widgets.Layout(width='60px', height='26px'),
    )
    lit_del_no = widgets.Button(
        description='No',
        layout=widgets.Layout(width='60px', height='26px'),
    )
    lit_del_confirm = widgets.HBox(
        [lit_del_label, lit_del_yes, lit_del_no],
        layout=widgets.Layout(display='none', gap='6px', align_items='center'),
    )
    lit_del_status = widgets.HTML(
        value='', layout=widgets.Layout(width='100%', overflow_x='hidden'),
    )

    # Content area (main viewer — same frame style as Calculations Browser)
    _CONTENT_FRAME = (
        "height:100%; overflow-y:auto; overflow-x:hidden;"
        " border:1px solid #ddd; padding:6px;"
        " background:#fafafa; width:100%; box-sizing:border-box;"
    )
    _CONTENT_DEFAULT = (
        f"<div style='{_CONTENT_FRAME} color:#666; font-family:sans-serif;"
        f" min-height:200px; padding:20px;'>"
        f"<p style='font-size:14px;margin:0 0 12px 0;'>Select a file to preview</p>"
        f"<p style='font-size:12px;color:#888;margin:0;'>"
        f"Drop files here or click <b>\U0001F4E4 Upload</b> to add documents.</p>"
        f"</div>"
    )
    lit_content = widgets.HTML(
        value=_CONTENT_DEFAULT,
        layout=widgets.Layout(
            width='100%', display='block', overflow_x='hidden',
            flex='1 1 0', min_height='0',
        ),
    )
    lit_content.add_class('lit-content-area')

    # ── Online search panel (federated: OpenAlex, Crossref, arXiv, ...) ──
    lit_mode = widgets.ToggleButtons(
        options=[('Preview', 'preview'), ('\U0001F50E Search online', 'search')],
        value='preview',
        tooltips=['Preview the selected file',
                  'Search OpenAlex, Crossref, arXiv, Europe PMC and more'],
        layout=widgets.Layout(width='auto'),
    )
    lit_mode.style.button_width = 'auto'
    lit_q = widgets.Text(
        placeholder='Search papers: title, author, DOI, keywords \u2014 press Enter',
        continuous_update=False,
        layout=widgets.Layout(flex='1 1 auto', min_width='0', width='auto', height='28px'),
    )
    lit_q.add_class('lit-search-query')
    lit_q_btn = widgets.Button(
        description='Search', button_style='primary',
        layout=widgets.Layout(width='80px', height='28px'),
    )
    lit_q_sort = widgets.Dropdown(
        options=[('Relevance', 'relevance'), ('Newest', 'year'), ('Most cited', 'citations')],
        value='relevance',
        layout=widgets.Layout(width='120px', height='28px'),
    )
    _ss_mod = _scholarly()
    _default_src = set(_ss_mod.default_sources())
    lit_src_boxes = {
        key: widgets.Checkbox(value=key in _default_src, description=src.label,
                              indent=False, layout=widgets.Layout(width='auto'))
        for key, src in _ss_mod.SOURCES.items()
    }
    lit_src_boxes['unpaywall'] = widgets.Checkbox(
        value=bool(_ss_mod.contact_email()), description='Unpaywall (OA PDFs)',
        indent=False, layout=widgets.Layout(width='auto'),
        tooltip='Needs a contact e-mail: DELFIN_CONTACT_EMAIL or literature.contact_email',
    )
    lit_q_status = widgets.HTML(value='', layout=widgets.Layout(width='100%', overflow_x='hidden'))
    lit_q_status.add_class('lit-search-status')
    lit_q_results = widgets.VBox(
        [], layout=widgets.Layout(width='100%', flex='1 1 0', min_height='0', overflow_y='auto'),
    )
    lit_q_results.add_class('lit-search-results')
    lit_search_panel = widgets.VBox([
        widgets.HBox([lit_q, lit_q_btn, lit_q_sort],
                     layout=widgets.Layout(width='100%', gap='6px', align_items='center')),
        widgets.HBox(list(lit_src_boxes.values()),
                     layout=widgets.Layout(width='100%', flex_flow='row wrap', gap='4px 12px')),
        lit_q_status,
        lit_q_results,
    ], layout=widgets.Layout(width='100%', display='none', flex='1 1 0', min_height='0'))
    lit_search_panel.add_class('lit-search-panel')

    lit_right = widgets.VBox([
        widgets.HBox([
            lit_file_info,
            widgets.HBox(
                [lit_mode, lit_copy_path_btn],
                layout=widgets.Layout(
                    gap='10px',
                    flex_flow='row wrap',
                    justify_content='flex-end',
                    align_items='center',
                    width='100%',
                    overflow_x='hidden',
                ),
            ),
        ], layout=widgets.Layout(
            align_items='center', justify_content='space-between', width='100%',
        )),
        lit_path_display,
        lit_del_confirm,
        lit_del_status,
        lit_ops_status,
        lit_status,
        lit_content,
        lit_search_panel,
    ], layout=widgets.Layout(
        flex='1 1 0', min_width='0', padding='5px',
        overflow_x='hidden', overflow_y='hidden',
    ))

    # ==================================================================
    #  SPLITTER (draggable, same style as Calculations Browser)
    # ==================================================================

    lit_splitter = widgets.HTML(
        "<div class='lit-splitter' title='Drag to resize'></div>",
        layout=widgets.Layout(height='100%', width='10px', margin='0', overflow='visible'),
    )

    # ==================================================================
    #  CSS (matches Calculations Browser patterns)
    # ==================================================================

    lit_css = widgets.HTML(
        '<style>'
        f'.{scope_id}, .{scope_id} * {{ overflow-x:hidden !important; box-sizing:border-box; }}'
        f'.{scope_id} {{ overflow:hidden !important;'
        ' height:calc(100vh - 145px) !important;'
        ' max-height:calc(100vh - 145px) !important;'
        ' display:flex !important; flex-direction:column !important; }}'
        '.lit-right { overflow:hidden !important;'
        ' display:flex !important; flex-direction:column !important; }'
        '.lit-left { display:flex !important; flex-direction:column !important; }'
        '.lit-left .widget-select { flex:1 1 0 !important; min-height:0 !important; }'
        '.lit-left .widget-select select { height:100% !important; }'
        '.lit-left .widget-select-multiple { flex:1 1 0 !important; min-height:0 !important; }'
        '.lit-left .widget-select-multiple select { height:100% !important; }'
        '.lit-content-area { flex:1 1 0 !important; min-height:0 !important;'
        ' overflow-y:auto !important; overflow-x:hidden !important; }'
        '.lit-content-area .widget-html-content { height:100%; }'
        '.lit-left, .lit-right { overflow-x:hidden !important; }'
        '.lit-nav-controls-row { display:flex !important; flex-flow:row wrap !important;'
        ' align-items:flex-start !important; }'
        '.lit-splitter { width:8px; height:100%; cursor:col-resize;'
        ' background:linear-gradient(to right, #d6d6d6, #f2f2f2, #d6d6d6);'
        ' border-radius:4px; display:block;'
        ' z-index:10; pointer-events:auto !important; position:relative; }'
        '.lit-splitter:hover { background:linear-gradient('
        'to right, #b0b0b0, #e0e0e0, #b0b0b0); }'
        f'.{scope_id} .widget-vbox, .{scope_id} .widget-hbox {{ overflow-y:hidden !important; }}'
        '.lit-left .widget-vbox { overflow:hidden !important; }'
        '.lit-left code { display:block !important; overflow:hidden !important;'
        ' text-overflow:ellipsis !important; white-space:nowrap !important; }'
        f'.{scope_id} input::-webkit-scrollbar {{ width:0; height:0; display:none; }}'
        f'.{scope_id} input {{ scrollbar-width:none; }}'
        '.lit-file-list select { font-family:monospace !important; font-size:13px !important; }'
        '.lit-search-panel { display:flex; flex-direction:column; }'
        '.lit-search-results { overflow-y:auto !important; border-top:1px solid #ddd; }'
        '.lit-hit { padding:6px 2px; font-size:13px; line-height:1.35; }'
        '.lit-hit-title { font-size:14px; font-weight:600; }'
        '.lit-hit-title a { color:#1a0dab; text-decoration:none; }'
        '.lit-hit-title a:hover { text-decoration:underline; }'
        '.lit-hit-meta { color:#1e7b34; font-size:12px; }'
        '.lit-hit-links, .lit-hit-src { color:#555; font-size:12px; }'
        '.lit-hit-lic, .lit-hit-pre { color:#777; font-style:italic; }'
        '.lit-hit-row { border-bottom:1px solid #eee; align-items:center; }'
        '.lit-search-status { font-size:12px; white-space:nowrap; text-overflow:ellipsis; }'
        # Hide the FileUpload widget completely
        '.lit-hidden-upload { position:absolute !important; width:1px !important; height:1px !important;'
        ' opacity:0 !important; overflow:hidden !important; pointer-events:none !important; }'
        '</style>'
    )

    # ==================================================================
    #  MAIN TAB ASSEMBLY
    # ==================================================================

    tab_widget = widgets.VBox([
        lit_css,
        widgets.HTML(
            '<h3>\U0001F4DA Literature</h3>'
            '<p style="margin:-8px 0 8px 0;font-size:12px;color:#666;">'
            'The DELFIN agent can search and read these documents.</p>'
        ),
        widgets.HBox(
            [lit_left, lit_splitter, lit_right],
            layout=widgets.Layout(
                width='100%', overflow_x='hidden',
                align_items='stretch', gap='12px',
                flex='1 1 0', min_height='0',
            ),
        ),
    ], layout=widgets.Layout(
        padding='10px', overflow_x='hidden',
        width='100%', max_width='100%',
    ))
    tab_widget.add_class(scope_id)
    # Use calc-* classes so the shared _explorer_interactions_js picks up
    # this tab for drag-drop highlighting, chunked upload, etc.
    tab_widget.add_class('calc-tab')
    lit_left.add_class('lit-left')
    lit_left.add_class('calc-left')
    lit_right.add_class('lit-right')
    lit_right.add_class('calc-right')
    lit_nav_controls_row.add_class('lit-nav-controls-row')
    lit_file_list.add_class('calc-file-list')

    # ==================================================================
    #  JAVASCRIPT — splitter drag + drop-zone + dblclick navigation
    # ==================================================================

    _init_js = f"""
    (function() {{
        function initLitSplitter(attempt) {{
            var root = document.querySelector('.{scope_id}');
            if (!root) {{
                if ((attempt || 0) < 40) {{
                    setTimeout(function() {{ initLitSplitter((attempt||0)+1); }}, 100);
                    return;
                }}
                // Built before it is shown: wait for this tab's root rather
                // than giving up after 4 s (the splitter stayed unbound).
                var waits = (window.__delfinLitRootWaits = window.__delfinLitRootWaits || {{}});
                if (!waits['{scope_id}']) {{
                    waits['{scope_id}'] = new MutationObserver(function() {{
                        if (document.querySelector('.{scope_id}')) {{
                            waits['{scope_id}'].disconnect();
                            delete waits['{scope_id}'];
                            initLitSplitter(0);
                        }}
                    }});
                    waits['{scope_id}'].observe(document.body, {{childList: true, subtree: true}});
                }}
                return;
            }}
            /* --- Register this tab for the shared explorer upload bridge --- */
            window.__delfinCalcUploadStagingRoots = window.__delfinCalcUploadStagingRoots || {{}};
            window.__delfinCalcUploadStagingRoots['{scope_id}'] = '';

            /* --- Splitter drag --- */
            var left = root.querySelector('.lit-left');
            var right = root.querySelector('.lit-right');
            var splitter = root.querySelector('.lit-splitter');
            if (left && right && splitter && splitter.dataset.bound !== '{scope_id}') {{
                splitter.dataset.bound = '{scope_id}';
                var minW = {LEFT_MIN};
                var maxW = {LEFT_MAX};
                function onMove(e) {{
                    var box = left.parentElement.getBoundingClientRect();
                    var w = e.clientX - box.left;
                    if (w < minW) w = minW;
                    if (w > maxW) w = maxW;
                    left.style.flex = '0 0 ' + w + 'px';
                    left.style.minWidth = w + 'px';
                    left.style.maxWidth = w + 'px';
                }}
                function onUp() {{
                    document.removeEventListener('mousemove', onMove);
                    document.removeEventListener('mouseup', onUp);
                }}
                splitter.addEventListener('mousedown', function(e) {{
                    e.preventDefault();
                    document.addEventListener('mousemove', onMove);
                    document.addEventListener('mouseup', onUp);
                }});
            }}

            /* --- Drop-zone: click + drag-drop (same pattern as ORCA Builder) --- */
            function litInjectFiles(uploadBtn, files) {{
                if (!uploadBtn || !files || !files.length) return false;
                var dt = new DataTransfer();
                for (var i = 0; i < files.length; i++) {{
                    if (files[i]) dt.items.add(files[i]);
                }}
                if (!dt.files.length) return false;
                var capturedInput = null;
                var origClick = HTMLInputElement.prototype.click;
                HTMLInputElement.prototype.click = function() {{
                    if (this.type === 'file') {{ capturedInput = this; return; }}
                    return origClick.call(this);
                }};
                try {{ uploadBtn.click(); }} finally {{
                    HTMLInputElement.prototype.click = origClick;
                }}
                if (!capturedInput) return false;
                capturedInput.files = dt.files;
                capturedInput.dispatchEvent(new Event('change', {{ bubbles: true }}));
                return true;
            }}
            function installLitDropZone(zone) {{
                if (!zone || zone._litDropReady) return;
                zone._litDropReady = true;
                function findUpload() {{
                    return root.querySelector('.lit-hidden-upload');
                }}
                zone.addEventListener('click', function(e) {{
                    e.preventDefault();
                    var btn = findUpload();
                    if (btn) btn.click();
                }});
                zone.addEventListener('dragover', function(e) {{
                    e.preventDefault();
                    e.stopPropagation();
                    zone.style.borderColor = '#1a73e8';
                    zone.style.background = '#e8f0fe';
                    try {{ e.dataTransfer.dropEffect = 'copy'; }} catch(_) {{}}
                }});
                zone.addEventListener('dragleave', function() {{
                    zone.style.borderColor = '#aaa';
                    zone.style.background = '';
                }});
                zone.addEventListener('drop', function(e) {{
                    e.preventDefault();
                    e.stopPropagation();
                    zone.style.borderColor = '#aaa';
                    zone.style.background = '';
                    var files = Array.from(e.dataTransfer.files || []);
                    if (!files.length) return;
                    var btn = findUpload();
                    if (btn) litInjectFiles(btn, files);
                }});
            }}
            root.querySelectorAll('.lit-drop-zone').forEach(installLitDropZone);
        }}
        initLitSplitter(0);
    }})();
    """

    # ==================================================================
    #  LOGIC
    # ==================================================================

    def _cur_dir() -> Path:
        try:
            return _resolve_literature_path(lit_dir, state['current_path'])
        except ValueError:
            state['current_path'] = ''
            return lit_dir

    def _set_status(msg: str, color: str = '#666') -> None:
        lit_status.value = f'<span style="font-size:12px;color:{color}">{_html.escape(str(msg))}</span>'

    def _run_js(script: str) -> None:
        ctx.run_js(script)

    def _copy_to_clipboard(text: str, label: str = 'path') -> None:
        text_payload = json.dumps(str(text or ''))
        label_payload = json.dumps(str(label or 'content'))
        _run_js(
            "(function(){"
            f"const text={text_payload};"
            f"const label={label_payload};"
            "function _manualPrompt(){"
            "try{window.prompt('Copy to clipboard (Cmd+C/Ctrl+C, Enter):', text);}catch(_e){}"
            "}"
            "function _legacyCopy(){"
            "try{"
            "const ta=document.createElement('textarea');"
            "ta.value=text;"
            "ta.setAttribute('readonly','readonly');"
            "ta.style.position='fixed';"
            "ta.style.top='-1000px';"
            "ta.style.left='-1000px';"
            "ta.style.opacity='0';"
            "document.body.appendChild(ta);"
            "ta.focus();"
            "ta.select();"
            "ta.setSelectionRange(0, ta.value.length);"
            "const ok=document.execCommand('copy');"
            "document.body.removeChild(ta);"
            "return !!ok;"
            "}catch(_e){return false;}"
            "}"
            "if(navigator.clipboard && navigator.clipboard.writeText){"
            "navigator.clipboard.writeText(text).catch(function(){"
            "if(!_legacyCopy()) _manualPrompt();"
            "});"
            "}else{"
            "if(!_legacyCopy()) _manualPrompt();"
            "}"
            "})();"
        )

    def _set_path_display(path_value: Path | str | None) -> None:
        full_path = str(path_value or '').strip()
        if not full_path:
            lit_path_display.value = ''
            return
        lit_path_display.value = (
            f'<input type="text" value="{_html.escape(full_path)}" onclick="this.select()" '
            f'style="width:100%;font-family:monospace;font-size:12px;border:1px solid #aaa;'
            f'padding:2px;background:#f8f8f8" readonly>'
        )

    def _lit_copy_target_path() -> Path | None:
        selected = state.get('selected_file')
        if selected and Path(selected).exists():
            return Path(selected)
        current_dir = _cur_dir()
        return current_dir if current_dir.exists() else None

    def _display_path(p: Path) -> str:
        try:
            rel = p.resolve().relative_to(lit_dir.resolve())
        except Exception:
            return _html.escape(p.name)
        t = rel.as_posix()
        return '/' if t in ('', '.') else f'/{_html.escape(t)}'

    # ── List directory ────────────────────────────────────────────────

    def list_directory() -> None:
        state['all_items'] = []
        state['selected_file'] = None
        lit_delete_btn.disabled = True
        lit_del_confirm.layout.display = 'none'
        lit_del_status.value = ''
        lit_file_info.value = ''
        lit_path_display.value = ''
        lit_content.value = _CONTENT_DEFAULT
        lit_filter.value = ''

        rel = state['current_path'] or ''
        lit_path_input.value = '/' if not rel else f'/{rel}'
        lit_back_btn.disabled = (rel == '')
        lit_copy_path_btn.disabled = False

        cur = _cur_dir()
        if not cur.exists():
            _replace_options(lit_file_list, ['(Folder not found)'])
            lit_copy_path_btn.disabled = True
            return

        items = []
        try:
            sort_mode = lit_sort.value
            if sort_mode == 'date_desc':
                entries = sorted(
                    cur.iterdir(),
                    key=lambda x: (not x.is_dir(), -(x.stat().st_mtime if x.exists() else 0)),
                )
            elif sort_mode == 'date_asc':
                entries = sorted(
                    cur.iterdir(),
                    key=lambda x: (not x.is_dir(), x.stat().st_mtime if x.exists() else 0),
                )
            else:
                entries = sorted(
                    cur.iterdir(),
                    key=lambda x: (not x.is_dir(), x.name.lower()),
                )
            for entry in entries:
                if entry.name.startswith('.'):
                    continue
                icon = _file_icon(entry)
                items.append(f'{icon} {entry.name}')
        except PermissionError:
            items = ['(Permission denied)']

        state['all_items'] = items
        _replace_options(lit_file_list, items if items else ['(Empty — drop files here)'])

    # ── Filter ────────────────────────────────────────────────────────

    def filter_list(change=None) -> None:
        query = lit_filter.value.strip().lower()
        if not query:
            _replace_options(lit_file_list, state['all_items'] or ['(Empty — drop files here)'])
            return
        filtered = [it for it in state['all_items'] if query in it.lower()]
        _replace_options(lit_file_list, filtered if filtered else ['(No matches)'])

    # ── Open / preview file ───────────────────────────────────────────

    def open_file(path: Path) -> None:
        state['selected_file'] = path
        lit_mode.value = 'preview'
        lit_delete_btn.disabled = False
        lit_del_confirm.layout.display = 'none'
        lit_del_status.value = ''

        if not path.exists():
            lit_content.value = (
                f"<div style='{_CONTENT_FRAME} font-family:monospace;'>File not found</div>"
            )
            return

        size = path.stat().st_size
        if size > 1024 * 1024:
            size_str = f'{size / (1024 * 1024):.2f} MB'
        elif size > 1024:
            size_str = f'{size / 1024:.2f} KB'
        else:
            size_str = f'{size} bytes'

        lit_file_info.value = (
            f'<b>{_html.escape(path.name)}</b>'
            f'<span style="color:#888;margin-left:8px;">({size_str})</span>'
        )
        lit_path_display.value = (
            f'<code style="font-size:11px;color:#666;">'
            f'{_html.escape(str(path))}</code>'
        )

        suffix = path.suffix.lower()

        # PDF — prefer Voila's /voila/files/ endpoint so browsers actually
        # render it; browsers and JupyterLab both block PDFs from data: URIs
        # in iframes. Fall back to a data URI if the file lives outside the
        # Voila root_dir (e.g. when running under classic Jupyter for dev).
        if suffix == '.pdf':
            if size > _MAX_PDF_BYTES:
                lit_content.value = (
                    f"<div style='{_CONTENT_FRAME} font-family:monospace;'>"
                    f"PDF too large to preview ({size_str})</div>"
                )
                return
            src_url = _pdf_iframe_src(path)
            try:
                if src_url is None:
                    data = base64.b64encode(path.read_bytes()).decode('ascii')
                    src_url = f'data:application/pdf;base64,{data}'
                lit_content.value = (
                    f"<div style='{_CONTENT_FRAME} padding:0;'>"
                    f'<iframe src="{src_url}" '
                    f'style="width:100%;height:100%;min-height:600px;border:none;'
                    f'border-radius:2px;"></iframe></div>'
                )
            except Exception as exc:
                lit_content.value = (
                    f"<div style='{_CONTENT_FRAME} font-family:monospace;'>"
                    f"Cannot display PDF: {_html.escape(str(exc))}</div>"
                )
            return

        # Images (with border frame)
        if suffix in _IMAGE_EXTS:
            if size > _MAX_IMAGE_BYTES:
                lit_content.value = (
                    f"<div style='{_CONTENT_FRAME} font-family:monospace;'>"
                    f"Image too large ({size_str})</div>"
                )
                return
            try:
                mime = {'svg': 'image/svg+xml'}.get(
                    suffix.lstrip('.'), f'image/{suffix.lstrip(".")}',
                )
                data = base64.b64encode(path.read_bytes()).decode('ascii')
                lit_content.value = (
                    f"<div style='{_CONTENT_FRAME} text-align:center; padding:10px;'>"
                    f'<img src="data:{mime};base64,{data}" '
                    f'style="max-width:100%;max-height:600px;"/></div>'
                )
            except Exception as exc:
                lit_content.value = (
                    f"<div style='{_CONTENT_FRAME} font-family:monospace;'>"
                    f"Cannot display: {_html.escape(str(exc))}</div>"
                )
            return

        # Text-like files (identical style to Calculations Browser)
        if size > _MAX_TEXT_BYTES:
            lit_content.value = (
                f"<div style='{_CONTENT_FRAME} font-family:monospace;'>"
                f"File too large to preview ({size_str})</div>"
            )
            return
        try:
            text = path.read_text(encoding='utf-8', errors='replace')
            # Not as markup: a couple of megabytes of pre-wrap text is seconds
            # of layout with the main thread stuck. The block viewer lays out
            # only what is on screen. See delfin/dashboard/text_view.py.
            lit_content.value = (
                f"<style>{_text_view.text_view_css()}</style>"
                f"<div style='{_CONTENT_FRAME}'>"
                f"<div class='lit-content-text dtv-text'></div></div>"
            )
            _run_js(
                "setTimeout(function() {"
                "  const txt = document.querySelector('.lit-content-text');"
                "  if (txt) " + _text_view.set_text_js('txt', text) +
                "}, 0);"
            )
        except Exception:
            lit_content.value = (
                f"<div style='{_CONTENT_FRAME} font-family:monospace;'>"
                f"Cannot preview this file type ({suffix})</div>"
            )

    # ── Event handlers ────────────────────────────────────────────────

    def on_select(change) -> None:
        selected = change.get('new', ())
        if not selected:
            return
        label = selected[0] if isinstance(selected, (list, tuple)) else selected
        if not label or label.startswith('('):
            return
        name = _label_to_name(label)
        try:
            name = _safe_literature_entry_name(name)
            full = _resolve_literature_path(lit_dir, _cur_dir() / name)
        except ValueError as exc:
            _set_status(f'Invalid selection: {exc}', '#d32f2f')
            return
        if full.is_dir():
            state['current_path'] = _literature_relpath(lit_dir, full)
            list_directory()
        else:
            open_file(full)

    def on_back(btn) -> None:
        if not state['current_path']:
            return
        parent = str(Path(state['current_path']).parent)
        state['current_path'] = '' if parent == '.' else parent
        list_directory()

    def on_home(btn) -> None:
        state['current_path'] = ''
        list_directory()

    def on_refresh(btn) -> None:
        list_directory()
        _set_status('Refreshed', '#2e7d32')

    def on_path_submit(change) -> None:
        raw = str(change.get('new', '/')).strip()
        if raw in ('', '/'):
            state['current_path'] = ''
        else:
            cleaned = raw.lstrip('/')
            try:
                candidate = _resolve_literature_path(lit_dir, cleaned)
            except ValueError:
                _set_status(f'Path outside literature root: {raw}', '#d32f2f')
                return
            if candidate.is_dir():
                state['current_path'] = _literature_relpath(lit_dir, candidate)
            else:
                _set_status(f'Not a folder: {raw}', '#d32f2f')
                return
        list_directory()

    def on_sort_change(change) -> None:
        list_directory()

    def _rebuild_index(silent: bool = False) -> None:
        """Rebuild the doc server search index. Called automatically after changes."""
        if not silent:
            _set_status('Building index...', '#1565c0')
        try:
            from delfin.doc_server.indexer import build_index, get_default_index_path
            index = build_index(lit_dir, quiet=True)
            out = get_default_index_path()
            out.parent.mkdir(parents=True, exist_ok=True)
            out.write_text(json.dumps(index, indent=2, ensure_ascii=False), encoding='utf-8')
            n_docs = index['document_count']
            n_secs = sum(d['section_count'] for d in index['documents'].values())
            _set_status(f'\u2705 Index: {n_docs} docs, {n_secs} sections', '#2e7d32')
        except Exception as exc:
            if not silent:
                _set_status(f'Index error: {exc}', '#d32f2f')

    def on_reindex(btn) -> None:
        _rebuild_index()

    def on_copy_path_click(_btn=None) -> None:
        target = _lit_copy_target_path()
        if target is None:
            return
        _set_path_display(target)
        _copy_to_clipboard(str(target), label='path')
        _set_status('Copied path', '#2e7d32')

    def on_upload(change) -> None:
        entries = change.get('new', ())
        if not entries:
            return
        target = _cur_dir()
        saved = 0
        for entry in entries:
            name = entry.get('name', '') if isinstance(entry, dict) else getattr(entry, 'name', '')
            content = entry.get('content', b'') if isinstance(entry, dict) else getattr(entry, 'content', b'')
            if not name:
                continue
            try:
                safe_name = _safe_literature_entry_name(name)
                _upload_limits.check_upload_size(len(content), safe_name)
                dest = _resolve_literature_path(lit_dir, target / safe_name)
            except ValueError as exc:      # UploadRefused is a ValueError
                _set_status(f'Upload skipped: {exc}', '#d32f2f')
                continue
            if dest.exists():
                stem, sfx = dest.stem, dest.suffix
                c = 2
                while dest.exists():
                    dest = _resolve_literature_path(lit_dir, target / f'{stem}_{c}{sfx}')
                    c += 1
            dest.parent.mkdir(parents=True, exist_ok=True)
            # A new owner-only file; a name that appeared meanwhile, or a
            # link planted there, is not written through.
            try:
                _upload_limits.write_new_bytes(dest, bytes(content))
            except OSError as exc:
                _set_status(f'Upload skipped: {exc}', '#d32f2f')
                continue
            saved += 1
        if saved:
            _set_status(f'Uploaded {saved} file(s) — re-indexing...', '#2e7d32')
            list_directory()
            _rebuild_index()
        try:
            lit_upload.value = ()
        except Exception:
            pass

    def on_delete_click(btn) -> None:
        sel = state.get('selected_file')
        if not sel or not sel.exists():
            return
        kind = 'folder' if sel.is_dir() else 'file'
        lit_del_label.value = (
            f'<b style="color:#d32f2f;">Delete {kind} '
            f'<code>{_html.escape(sel.name)}</code>?</b>'
        )
        lit_del_confirm.layout.display = ''

    def on_del_yes(btn) -> None:
        sel = state.get('selected_file')
        lit_del_confirm.layout.display = 'none'
        if not sel or not sel.exists():
            return
        try:
            if sel.is_dir():
                shutil.rmtree(sel)
            else:
                sel.unlink()
            lit_del_status.value = (
                f'<span style="color:#d32f2f;font-size:12px;">'
                f'Deleted {_html.escape(sel.name)}</span>'
            )
            state['selected_file'] = None
            lit_delete_btn.disabled = True
            list_directory()
            _rebuild_index()
        except Exception as exc:
            lit_del_status.value = (
                f'<span style="color:#d32f2f;font-size:12px;">'
                f'Delete failed: {_html.escape(str(exc))}</span>'
            )

    def on_del_no(btn) -> None:
        lit_del_confirm.layout.display = 'none'

    # ── Rename ────────────────────────────────────────────────────────

    def on_rename_click(btn) -> None:
        sel = state.get('selected_file')
        if not sel or not sel.exists():
            _set_status('Select a file first', '#d32f2f')
            return
        lit_rename_input.value = sel.name
        lit_rename_row.layout.display = ''
        lit_rename_input.layout.display = ''
        lit_rename_confirm.layout.display = ''
        lit_rename_cancel.layout.display = ''

    def on_rename_confirm(btn) -> None:
        sel = state.get('selected_file')
        new_name = lit_rename_input.value.strip()
        lit_rename_row.layout.display = 'none'
        lit_rename_input.layout.display = 'none'
        lit_rename_confirm.layout.display = 'none'
        lit_rename_cancel.layout.display = 'none'
        if not sel or not sel.exists() or not new_name:
            return
        if new_name == sel.name:
            return
        try:
            safe_name = _safe_literature_entry_name(new_name, label='new name')
            dest = _resolve_literature_path(lit_dir, sel.parent / safe_name)
        except ValueError as exc:
            _set_status(f'Rename failed: {exc}', '#d32f2f')
            return
        if dest.exists():
            _set_status(f'{safe_name} already exists', '#d32f2f')
            return
        try:
            sel.rename(dest)
            _set_status(f'Renamed to {new_name}', '#2e7d32')
            state['selected_file'] = dest
            list_directory()
        except Exception as exc:
            _set_status(f'Rename failed: {exc}', '#d32f2f')

    def on_rename_cancel(btn) -> None:
        lit_rename_row.layout.display = 'none'
        lit_rename_input.layout.display = 'none'
        lit_rename_confirm.layout.display = 'none'
        lit_rename_cancel.layout.display = 'none'

    # ── Chunked upload bridge handler (same protocol as Calculations) ──

    upload_bridge_state = {
        'last_seq': 0,
        'files': {},
        'batches': {},
    }

    def _process_upload_chunk(seq):
        """Process one chunk from the JS upload bridge."""
        batch_id = ''
        try:
            meta = json.loads(lit_upload_meta.value or '{}')
            chunk_data = str(lit_upload_chunk.value or '')
            batch_id = str(meta.get('batch_id') or '').strip() or f'batch_{seq}'
            upload_id = str(meta.get('upload_id') or '').strip() or f'{batch_id}:file'
            batch_total = max(1, int(meta.get('batch_total') or 1))
            chunk_index = int(meta.get('chunk_index') or 0)
            chunk_total = max(1, int(meta.get('chunk_total') or 1))
            name = _safe_literature_entry_name(
                str(meta.get('name') or 'upload.bin')
            )

            batch = upload_bridge_state['batches'].setdefault(
                batch_id, {'expected': batch_total, 'completed': set(), 'saved': []},
            )
            _upload_limits.check_chunk_plan(chunk_total, 0, name)
            file_state = upload_bridge_state['files'].setdefault(
                upload_id, {'chunks': [None] * chunk_total, 'name': name, 'batch_id': batch_id},
            )
            if not 0 <= chunk_index < len(file_state['chunks']):
                raise ValueError('Invalid upload chunk index.')
            previous = file_state['chunks'][chunk_index]
            file_state['received'] = (file_state.get('received', 0)
                                      - len(previous or '') + len(chunk_data))
            try:
                _upload_limits.check_chunk_plan(chunk_total, file_state['received'], name)
            except ValueError:
                upload_bridge_state['files'].pop(upload_id, None)
                raise
            file_state['chunks'][chunk_index] = chunk_data

            if all(part is not None for part in file_state['chunks']):
                payload = base64.b64decode(''.join(file_state['chunks']))
                _upload_limits.check_upload_size(len(payload), name)
                dest = _resolve_literature_path(lit_dir, _cur_dir() / name)
                if dest.exists():
                    stem, sfx = dest.stem, dest.suffix
                    c = 2
                    while dest.exists():
                        dest = _resolve_literature_path(
                            lit_dir, _cur_dir() / f'{stem}_{c}{sfx}'
                        )
                        c += 1
                _upload_limits.write_new_bytes(dest, payload)
                batch['saved'].append(dest.name)
                batch['completed'].add(upload_id)
                upload_bridge_state['files'].pop(upload_id, None)

                if len(batch['completed']) >= batch['expected']:
                    n = len(batch['saved'])
                    _set_status(f'Uploaded {n} file(s) — re-indexing...', '#2e7d32')
                    lit_ops_status.value = (
                        f'<span style="color:#2e7d32;">Uploaded {n} file(s)</span>'
                    )
                    upload_bridge_state['batches'].pop(batch_id, None)
                    list_directory()
                    _rebuild_index()
        except Exception as exc:
            _set_status(f'Upload failed: {exc}', '#d32f2f')
            lit_ops_status.value = (
                f'<span style="color:#d32f2f;">Upload failed: {_html.escape(str(exc))}</span>'
            )
        finally:
            lit_upload_ack.value = seq
            lit_upload_ack_label.value = str(seq)
            lit_upload_chunk.value = ''

    def on_upload_seq(change):
        try:
            seq = int(change.get('new') or 0)
        except Exception:
            return
        if seq <= 0 or seq <= upload_bridge_state['last_seq']:
            return
        upload_bridge_state['last_seq'] = seq
        _process_upload_chunk(seq)

    def on_upload_trigger(_btn):
        upload_bridge_state['last_seq'] += 1
        _process_upload_chunk(upload_bridge_state['last_seq'])

    lit_upload_seq.observe(on_upload_seq, names='value')
    lit_upload_trigger.on_click(on_upload_trigger)

    # ── Online search: federated, cached, off the main path ───────────

    search_state = {'gen': 0, 'results': []}

    def _q_status(msg: str, color: str = '#666') -> None:
        lit_q_status.value = (f'<span style="color:{color}" title="{_html.escape(msg)}">'
                              f'{_html.escape(msg)}</span>')

    def on_mode(change=None) -> None:
        searching = lit_mode.value == 'search'
        lit_search_panel.layout.display = 'flex' if searching else 'none'
        lit_content.layout.display = 'none' if searching else 'block'

    def _render_results() -> None:
        ss = _scholarly()
        recs = ss.sort_records(list(search_state['results']), lit_q_sort.value)
        rows = []
        for rec in recs:
            info = widgets.HTML(_format_hit_html(rec),
                                layout=widgets.Layout(flex='1 1 auto', min_width='0'))
            add = widgets.Button(
                description='Add',
                tooltip='Add to my literature (record + open-access PDF when its licence allows)',
                layout=widgets.Layout(width='70px', min_width='70px', height='28px'),
            )
            add.on_click(lambda _b, r=rec: on_add(r, _b))
            row = widgets.HBox([info, add], layout=widgets.Layout(width='100%', gap='8px'))
            row.add_class('lit-hit-row')
            rows.append(row)
        # The rows of the previous search are the ones this rebuild drops;
        # they were built for this list alone, so they are closed with their
        # Layout and Style rather than left in the kernel (widget_lifecycle).
        replace_children(lit_q_results, rows)

    def run_search(_change=None) -> None:
        query = (lit_q.value or '').strip()
        if not query:
            _q_status('Type a query and press Enter.')
            return
        sources = [k for k, box in lit_src_boxes.items() if box.value and k != 'unpaywall']
        if not sources:
            _q_status('Choose at least one source.', '#d32f2f')
            return
        search_state['gen'] += 1
        gen = search_state['gen']
        unpaywall = bool(lit_src_boxes['unpaywall'].value)
        _q_status(f'Searching {len(sources)} source(s)\u2026', '#1565c0')

        def work():
            ss = _scholarly()
            try:
                out = ss.federated_search(query, sources=sources, max_results=10,
                                          timeout_s=10.0, unpaywall=unpaywall)
            except Exception as exc:     # never a frozen or silent tab
                out = {'results': [], 'status': {}, 'notes': [f'Search failed: {exc}']}
            if gen != search_state['gen']:
                return                    # a newer search owns the panel
            search_state['results'] = out.get('results') or []
            _render_results()
            n = len(search_state['results'])
            problems = ss.status_line(out.get('status') or {}, out.get('notes'))
            msg = f'{n} result(s)' + (f' \u2014 {problems}' if problems else '')
            _q_status(msg, '#2e7d32' if n and not problems else ('#b26a00' if n else '#d32f2f'))

        _spawn(work)

    def on_add(rec: dict, btn=None) -> None:
        if btn is not None:
            btn.disabled = True
            btn.description = '\u2026'
        target = _cur_dir()

        def work():
            ss = _scholarly()
            try:
                msg, color = _store_record(ss, rec, target)
            except Exception as exc:
                msg, color = f'Could not add: {exc}', '#d32f2f'
            _q_status(msg, color)
            if btn is not None:
                ok = color == '#2e7d32' or 'Already' in msg
                btn.description = 'Added' if ok else 'Add'
                btn.disabled = ok
            list_directory()
            _rebuild_index(silent=True)

        _spawn(work)

    def _unique(target: Path, base: str, suffix: str) -> Path:
        dest = _resolve_literature_path(lit_dir, target / f'{base}{suffix}')
        c = 2
        while dest.exists() or dest.is_symlink():
            dest = _resolve_literature_path(lit_dir, target / f'{base}_{c}{suffix}')
            c += 1
        return dest

    def _store_record(ss, rec: dict, target: Path):
        base = _safe_literature_entry_name(ss.suggest_basename(rec))
        md_path = _resolve_literature_path(lit_dir, target / f'{base}.md')
        if md_path.exists():
            return f'Already in your literature: {md_path.name}', '#666'
        rec = dict(rec)
        if rec.get('doi') and not ss.licence_permits_storage(rec.get('pdf_license')) \
                and lit_src_boxes['unpaywall'].value:
            got = ss.unpaywall_lookup(rec['doi'])
            if got.get('status') == 'ok' and got.get('pdf_url') \
                    and ss.licence_permits_storage(got.get('license')):
                rec['pdf_url'], rec['pdf_license'] = got['pdf_url'], got['license']
        pdf_name, pdf_note = '', ''
        if rec.get('pdf_url'):
            try:
                data = ss.download_open_pdf(rec)
                pdf_path = _unique(target, base, '.pdf')
                _upload_limits.write_new_bytes(pdf_path, data)
                pdf_name = pdf_path.name
            except Exception as exc:
                pdf_note = f'PDF not stored: {exc}'
        else:
            pdf_note = 'no open-access PDF found'
        text = ss.to_markdown(rec, pdf_file=pdf_name, pdf_note=pdf_note)
        _upload_limits.write_new_bytes(md_path, text.encode('utf-8'))
        if pdf_name:
            return f'Added {md_path.name} and {pdf_name}', '#2e7d32'
        return f'Added {md_path.name} \u2014 {pdf_note}', '#2e7d32'

    lit_mode.observe(on_mode, names='value')
    lit_q.observe(run_search, names='value')
    lit_q_btn.on_click(run_search)
    lit_q_sort.observe(lambda _c: _render_results(), names='value')

    # ── Wire events ───────────────────────────────────────────────────

    lit_file_list.observe(on_select, names='value')
    lit_back_btn.on_click(on_back)
    lit_home_btn.on_click(on_home)
    lit_refresh_btn.on_click(on_refresh)
    lit_path_input.observe(on_path_submit, names='value')
    lit_sort.observe(on_sort_change, names='value')
    lit_filter.observe(filter_list, names='value')
    lit_copy_path_btn.on_click(on_copy_path_click)
    lit_reindex_btn.on_click(on_reindex)
    lit_upload.observe(on_upload, names='value')
    lit_delete_btn.on_click(on_delete_click)
    lit_del_yes.on_click(on_del_yes)
    lit_del_no.on_click(on_del_no)
    lit_rename_btn.on_click(on_rename_click)
    lit_rename_confirm.on_click(on_rename_confirm)
    lit_rename_cancel.on_click(on_rename_cancel)

    # ── Initial load ──────────────────────────────────────────────────
    list_directory()

    ctx.add_init_js(_init_js)

    return tab_widget, {
        'lit_dir': lit_dir,
        'lit_mode': lit_mode,
        'lit_search_query': lit_q,
        'lit_search_button': lit_q_btn,
        'lit_search_sort': lit_q_sort,
        'lit_search_sources': lit_src_boxes,
        'lit_search_status': lit_q_status,
        'lit_search_results': lit_q_results,
        'lit_search_panel': lit_search_panel,
        'lit_content': lit_content,
        'lit_search_state': search_state,
        'lit_search_run': run_search,
        'lit_search_add': on_add,
        'lit_list_directory': list_directory,
    }
