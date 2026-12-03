"""Verdicts for public benchmark suites.

``public_terminal`` runs a task's own ``tests/`` inside its container and
maps the exit status to a score, keeping a runtime failure OUT of the
pass/fail counts. See its module docstring.
"""

from __future__ import annotations

__all__ = ["public_terminal"]
