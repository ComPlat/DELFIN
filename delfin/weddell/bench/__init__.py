"""WEDDELL bench: measurement tools that judge but change no verdict.

New behaviour sits behind one switch per track, OFF in the package
(byte-identical verdicts when the switch is unset). A bench tool that changes
no verdict needs no switch; the ones here that do read it themselves
(``delfin.weddell.bench.explain`` reads WEDDELL2_EXPLAIN).
"""
