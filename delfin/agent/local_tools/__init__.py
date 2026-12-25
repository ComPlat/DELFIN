"""The agent's local tools as the executor runs them for API backends.

Read, write, edit, search and shell tools that run on this host for a
backend without a tool runtime of its own. The modules here are moved out
of :mod:`delfin.agent.api_client` one responsibility at a time; that module
re-exports every moved name so existing imports keep working.
"""
