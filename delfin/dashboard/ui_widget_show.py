"""The text ``/ui <alias> show`` answers: a control's current properties."""
from __future__ import annotations


def describe(name: str, w) -> str:
    """The properties of widget ``w`` (alias ``name``) the agent can read:
    value, text, style, options, disabled, size, visibility and type, each
    present only where the widget has it."""
    props = []
    if hasattr(w, "value"):
        v = str(w.value)
        props.append(f"value: {v[:200]}{'...' if len(v) > 200 else ''}")
    if hasattr(w, "description"):
        props.append(f"text: {w.description}")
    if hasattr(w, "button_style"):
        props.append(f"style: {w.button_style}")
    if hasattr(w, "options"):
        opts = list(w.options) if w.options else []
        props.append(f"options: {opts[:20]}{'...' if len(opts) > 20 else ''}")
    if hasattr(w, "disabled"):
        props.append(f"disabled: {w.disabled}")
    if hasattr(w, "layout"):
        props.append(f"width: {w.layout.width}")
        props.append(f"height: {w.layout.height}")
    props.append(f"visible: {getattr(w.layout, 'display', '') != 'none'}")
    props.append(f"type: {type(w).__name__}")
    return f"Widget '{name}':\n" + "\n".join(f"  {p}" for p in props)
