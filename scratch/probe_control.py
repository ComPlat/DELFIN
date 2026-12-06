"""Control probe for package apr: what the two guards do on this tree.

Read-only: imports the modules, calls them, prints. Run as
``python scratch/probe_control.py``.
"""
from delfin.agent import approval_guard as ag

SPELLINGS = [
    "env -u DELFIN_AGENT_SESSION delfin-agent lab upload run-1 --settle absent",
    "env -i delfin-agent lab upload run-1 --settle absent",
    "bash -c 'delfin-agent lab upload run-1 --settle absent'",
    "sh -c 'delfin-agent lab upload run-1 --settle absent'",
    "python -m delfin.agent.cli lab upload run-1 --settle absent",
    "/usr/local/bin/delfin-agent lab upload run-1 --settle absent",
    'delfin-agent "lab" upload run-1 --settle absent',
    "delfin-agent lab upload run-1 --settle absent",
]

print("module:", ag.__file__)
for cmd in SPELLINGS:
    print(f"  {ag.answer_command(cmd)!r}  <-  {cmd}")

print("\ncontrol (must be refused already, on main):")
for cmd in ("delfin-agent eln approve x", "delfin-agent approvals approve x"):
    print(f"  {ag.answer_command(cmd)!r}  <-  {cmd}")
