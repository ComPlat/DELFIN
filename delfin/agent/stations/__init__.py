"""The station file format.

A station file declares, for one specialist, the LINEAR stations its run
moves through: which preset each station delegates to (or which harness
step it is -- ``run`` the accepted spec, ``read`` the output), which named
checks it declares, and whether a station's result is scientific or text.

``spec.py`` -- ``load_station_file`` reads one station declaration; the
contract schema is registered as the kind ``station`` in
``plugin_contract.SCHEMAS``, and ``delfin-agent plugins validate <dir>``
checks a plugin's ``stations/*.yaml`` through it.

Nothing here runs a specialist, starts a job or changes an answer; the
runner and job starter are a later step.
"""
