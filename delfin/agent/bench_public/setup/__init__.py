"""Attempt-container setup for public benchmark suites.

``public_terminal`` installs the agent into a task's container and starts its
turn. See its module docstring for the argv it builds and why it is not
``container_exec``'s session argv.
"""

from __future__ import annotations

__all__ = ["public_terminal"]
