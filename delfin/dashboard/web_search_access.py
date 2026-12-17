"""Settings > Web search: which search engine the agent's ``web_search`` asks.

Set up the way other agents set it up: pick an
engine or leave it on Automatic, which takes the first one that is set up.
DELFIN's own reader (the program manuals, OpenAlex, Wikipedia, DuckDuckGo's
page) stays behind every engine, so a search answers without any of them.

Keys are credentials and go to the credential store (as under Diagnosis &
API key): the field is cleared before the value is stored, and nothing ever
echoes it. The SearXNG address and the choices are settings. "Test search"
asks one public question and shows which engine answered.
"""

from __future__ import annotations

import html
import threading
import time

from delfin.agent import search_backends as _backends

#: What this section stores in the credential store: (label, engine or
#: credential name, where to get it). Google needs its key and the ID (cx)
#: of a Programmable Search Engine set to search the whole web.
KEYS = (
    ("Tavily key", "tavily",
     "free key, 1,000 searches a month, no card: app.tavily.com"),
    ("Brave key", "brave",
     "key with a monthly credit: api-dashboard.search.brave.com"),
    ("Google key", "google",
     "Custom Search JSON API key, until 2027-01-01: console.cloud.google.com"),
    ("Google engine ID", "GOOGLE_CSE_CX",
     "the cx of a Programmable Search Engine: programmablesearchengine.google.com"),
)

#: What "Test search" asks: public, and answered by every engine.
TEST_QUERY = "ORCA quantum chemistry program manual"


def chain_text(choice: str | None = None) -> str:
    """The engines a search tries now, in order, as one line."""
    names = _backends.configured(choice)
    shown = [_backends.LABELS[n].split(" (")[0] for n in names]
    return " → ".join(shown + ["DELFIN's own reader"])


def _key_stored(engine: str) -> bool:
    try:
        return bool(_backends.key(engine).strip())
    except Exception:
        return False


def _status_html(note: str = "", *, error: bool = False) -> str:
    current = _backends.settings()
    rows = [f"Searches now: <b>{html.escape(chain_text())}</b>"]
    for label, engine, _where in KEYS:
        rows.append(f"{html.escape(label)}: " + (
            "<b style='color:#2e7d32'>stored</b>" if _key_stored(engine)
            else "<span style='color:#78909c'>not stored</span>"))
    rows.append("SearXNG: " + (f"<code>{html.escape(current['searxng_url'])}</code>"
                               if current["searxng_url"]
                               else "<span style='color:#78909c'>not set</span>"))
    if not _backends.ddgs_installed():
        rows.append("<span style='color:#78909c'>DDGS is not installed: "
                    "<code>pip install \"delfin-complat[web]\"</code></span>")
    if note:
        colour = "#c62828" if error else "#2e7d32"
        rows.append(f"<b style='color:{colour}'>{html.escape(note)}</b>")
    return "<div style='font-size:12px; line-height:1.6'>" + "<br>".join(rows) + "</div>"


def run_test(query: str = TEST_QUERY) -> str:
    """One search, and a line saying which engine answered and how fast."""
    from delfin.agent import web_tools
    started = time.monotonic()
    out = web_tools.web_search(query, max_results=3)
    took = time.monotonic() - started
    if out.get("error") and not out.get("results"):
        return f"no answer after {took:.1f} s: {str(out['error'])[:200]}"
    titles = "; ".join(r.get("title", "")[:60] for r in out.get("results") or [])
    return f"{out.get('source', '?')} answered in {took:.1f} s: {titles}"


def build():
    """The section's widget (an ipywidgets VBox)."""
    import ipywidgets as widgets

    current = _backends.settings()
    engine = widgets.Dropdown(
        options=[(label, name) for name, label in _backends.LABELS.items()],
        value=current["backend"], description="Search engine",
        style={"description_width": "110px"}, layout=widgets.Layout(width="440px"))
    searxng = widgets.Text(
        value=current["searxng_url"], placeholder="https://searx.example.org",
        description="SearXNG", style={"description_width": "110px"},
        layout=widgets.Layout(width="440px"))
    ddgs = widgets.Checkbox(
        value=current["ddgs"], indent=False,
        description="Keyless metasearch (DDGS: Bing, Brave, DuckDuckGo, Mojeek, "
                    "Wikipedia)", layout=widgets.Layout(width="auto"))
    deep = widgets.Checkbox(
        value=current["deep"], indent=False,
        description="Deeper search: the engine's deeper mode, and Europe PMC and "
                    "arXiv beside it (slower)", layout=widgets.Layout(width="auto"))
    save = widgets.Button(description="Save", button_style="primary", icon="save")
    test = widgets.Button(description="Test search", icon="search")
    status = widgets.HTML(_status_html())

    def _save(_b=None) -> None:
        try:
            _backends.save(backend=engine.value, searxng_url=searxng.value,
                           ddgs=ddgs.value, deep=deep.value)
        except ValueError as exc:
            status.value = _status_html(f"not saved: {exc}", error=True)
            return
        except Exception as exc:                        # noqa: BLE001
            status.value = _status_html(f"not saved ({type(exc).__name__})", error=True)
            return
        searxng.value = _backends.settings()["searxng_url"]
        status.value = _status_html("saved")

    def _test(_b=None) -> None:
        status.value = _status_html("searching …")

        def _work():
            try:
                status.value = _status_html(run_test())
            except Exception as exc:                    # noqa: BLE001
                status.value = _status_html(
                    f"the test could not run ({type(exc).__name__})", error=True)
        threading.Thread(target=_work, daemon=True).start()

    save.on_click(_save)
    test.on_click(_test)

    key_rows = []
    for label, keyed, where in KEYS:
        field = widgets.Password(placeholder=f"paste the {label} (not shown)",
                                 layout=widgets.Layout(width="280px"))
        store = widgets.Button(description=f"Store {label}", icon="key",
                               layout=widgets.Layout(width="170px"))

        def _store(_b=None, field=field, name=_backends.KEY_NAMES.get(keyed, keyed),
                   label=label) -> None:
            value = field.value
            field.value = ""                    # first, before anything can fail
            if not value.strip():
                status.value = _status_html("nothing entered — nothing changed")
                return
            try:
                from delfin.agent import credentials as _cred
                _cred.set_credential(name, value.strip())
            except Exception as exc:                    # noqa: BLE001
                # Only the type: a credential error's message may carry the value.
                status.value = _status_html(
                    f"{label} not stored ({type(exc).__name__}); nothing "
                    "was written", error=True)
                return
            finally:
                value = ""
            status.value = _status_html(f"{label} stored")
        store.on_click(_store)
        key_rows.append(widgets.HBox([field, store, widgets.HTML(
            f"<span style='font-size:12px;color:#6b7280;margin-left:8px'>"
            f"{html.escape(where)}</span>")]))

    intro = widgets.HTML(
        "<div style='font-size:12px;color:#455a64;line-height:1.5;max-width:760px'>"
        "How the agent searches the web, as other agents do it: "
        "<b>Automatic</b> asks the first engine that is set up (Tavily, Google, "
        "Brave, SearXNG, DDGS), and DELFIN's own reader &ndash; the program "
        "manuals, OpenAlex, Wikipedia &ndash; is always behind it. Private "
        "parts of a question (paths, sample codes, names) are removed before "
        "any engine is asked. Without a key, the keyless metasearch gives "
        "general web results; a free Tavily key gives the most reliable ones."
        "</div>")
    return widgets.VBox([intro, engine, *key_rows, searxng, ddgs, deep,
                         widgets.HBox([save, test]), status])
