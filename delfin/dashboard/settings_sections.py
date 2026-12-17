"""The Settings tab's sections that live in modules of their own."""

from __future__ import annotations

import html
import importlib


def optional_section(module: str, label: str):
    """``delfin.dashboard.<module>.build()``, or a red line saying why the
    section is unavailable: one section that cannot load must not take the
    whole tab with it."""
    import ipywidgets as widgets
    try:
        return importlib.import_module(f"delfin.dashboard.{module}").build()
    except Exception as exc:                            # noqa: BLE001
        return widgets.HTML('<span style="color:#c62828;">' + html.escape(label)
                            + ' unavailable: ' + html.escape(str(exc)) + '</span>')
