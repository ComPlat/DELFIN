"""The station file format and the harness job ledger.

A station file declares, for one specialist, the LINEAR stations its run
moves through: which preset each station delegates to (or which harness
step it is -- ``run`` the accepted spec, ``read`` the output), which named
checks it declares, and whether a station's result is scientific or text.
The harness starts the job and reads the output; a specialist's own text is
never evidence for a number (see ``ledger.py``).

Two pieces, both data shapes with validators:

* ``spec.py`` -- ``load_station_file`` reads one station declaration; the
  contract contract schema is registered as the kind ``station`` in
  ``plugin_contract.SCHEMAS``.
* ``ledger.py`` -- the persistent HARNESS JOB LEDGER and its record types,
  written through the existing keyed hash chain of ``audit_log``.

Nothing here runs a specialist, starts a job or changes an answer; the
runner and job starter are a later step (S3).
"""
