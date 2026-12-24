"""The agent tab's parts, one module per responsibility.

``delfin/dashboard/tab_agent.py`` builds the tab; the sections it holds that
own a responsibility of their own move here, each unchanged, and
``tab_agent`` re-imports every name it held so the old paths stay valid.

- :mod:`.style` -- the stylesheet every page drawing the chat reads.

This file imports nothing, so importing one part never loads the others.
"""
