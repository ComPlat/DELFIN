"""The dashboard's automations listing (package a1, item 2).

An automation is a process the agent repeated twice, scripted once and
reused: this panel is where a person sees what the agent has automated,
which version it is on, which sessions it learned the process from, and
how often it was used instead of the manual way.

Pure functions, deliberately: no ipywidgets import here, so the logic
is testable headless (the same pattern ``skill_proposals_panel`` keeps).
``delfin.agent.automations`` is imported lazily inside each call — a
build without the automations module shows "could not be read" rather
than breaking the Agent tab.
"""

from __future__ import annotations

from html import escape

#: The display cap on rows: a listing that grows past this is a listing
#: that hides what it shows. Anything the panel counts is tested with
#: MORE rows than this cap, so the cap is a real limit in the test too.
DISPLAY_CAP = 50


def _automations_module():
    from delfin.agent import automations
    return automations


def collect_rows(*, limit: "int | None" = DISPLAY_CAP) -> list[dict]:
    """One row per stored automation: name, version, provenance, runs.

    Capped at ``limit`` by default (``None`` returns every row) — the
    listing a person sees is capped; a caller that needs the true count
    (the panel, to say what it left out) passes ``limit=None``.
    """
    mod = _automations_module()
    rows = []
    for auto in mod.list_automations():
        runs = auto.runs()
        used = [r for r in runs if r.get("used")]
        fell_back = [r for r in runs if not r.get("used")]
        rows.append({
            "name": auto.name,
            "sequence": auto.sequence,
            "version": auto.version,
            "provenance": list(auto.provenance),
            "runs": len(runs),
            "used": len(used),
            "fallbacks": len(fell_back),
        })
    return rows if limit is None else rows[:limit]


def render_preview(name: str) -> str:
    """One automation, verbatim: the script's own docstring and provenance."""
    mod = _automations_module()
    auto = mod.get_automation(name)
    if auto is None:
        return f"(automation '{name}' not found)"
    lines = [
        f"{auto.name} v{auto.version}: {auto.sequence}",
        f"learned from: {', '.join(auto.provenance) or '(no provenance)'}",
        f"runs recorded: {len(auto.runs())}",
        "",
        "Run it:",
        f"    delfin-agent automations run {auto.name}",
    ]
    return "\n".join(lines)


def format_panel_html(limit: int = DISPLAY_CAP) -> str:
    """The panel's HTML for the Agent tab: one row per automation.

    The shape ``skill_proposals_panel.format_panel_html`` set: pure
    string, self-contained style, an error div instead of a raise — a
    broken listing must not take the Agent tab down with it.
    """
    try:
        rows = collect_rows(limit=None)
    except Exception as exc:
        return (
            "<div style='border-left:3px solid #d32f2f;padding:6px 10px;"
            "background:#d32f2f11;border-radius:4px;font-size:12px;"
            "color:#d32f2f;'>⚙ Automations: the list could not be "
            f"read — {escape(str(exc))}</div>"
        )
    if not rows:
        return (
            "<div style='color:#888;font-size:12px;font-style:italic;'>⚙ "
            " Automations: none yet — when the agent repeats a process "
            "twice, it proposes one here.</div>"
        )
    parts: list[str] = []
    shown = rows[:limit]
    for r in shown:
        parts.append(
            "<div style='font-family:monospace;font-size:12px;"
            "margin:2px 0;'>⚙ <b>" + escape(r["name"]) + "</b> "
            "<span style='color:#888'>v" + str(r["version"]) + "</span> "
            + escape(r["sequence"])
            + " <span style='color:#2e7d32'>used " + str(r["used"])
            + "</span>"
            + (" <span style='color:#d32f2f'>fell back " + str(r["fallbacks"])
               + "</span>" if r["fallbacks"] else "")
            + " <span style='color:#888'>from "
            + escape(", ".join(r["provenance"])) + "</span></div>"
            + "<pre style='font-size:11px;color:#555;margin:0 0 6px 18px;'>"
            + escape(render_preview(r["name"])) + "</pre>"
        )
    if len(rows) > len(shown):
        parts.append(
            "<div style='color:#888;font-size:11px;'>… "
            + str(len(rows) - len(shown))
            + " more not shown (listing cap " + str(limit) + ")</div>")
    return "".join(parts)
