"""Fundamental names for Weddell's finding classes (figure text never shows code names).
The mapping lives in the design system (style.FINDING_NAMES, next to the tool colours), so every main
and SI figure prints the same name for a class; this module re-exports it for the existing imports."""

from style import FINDING_NAMES, finding_name  # noqa: F401

PATH_WORD = {"FFFREI": "constructor", "LEGACY": "force-field path"}
