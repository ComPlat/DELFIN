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

#: The display cap on rows: a listing that grows past this is a listing
#: that hides what it shows. Anything the panel counts is tested with
#: MORE rows than this cap, so the cap is a real limit in the test too.
DISPLAY_CAP = 50


def _automations_module():
    from delfin.agent import automations
    return automations


def collect_rows() -> list[dict]:
    """One row per stored automation: name, version, provenance, runs."""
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
    return rows[:DISPLAY_CAP]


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
