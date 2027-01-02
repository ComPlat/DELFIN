"""A fair, pre-registered comparison of DELFIN with reference coding agents.

The protocol is ``PROTOCOL.md`` beside this file, fixed before any trial.
The pieces, each one job:

* ``tasks``     -- repository tasks mined from landed fixes (red on the
                   parent, green on the fix), the manifest, the statements,
                   and the chemistry task format;
* ``snapshot``  -- the task workspace: one commit of the parent tree in a
                   fresh repository, and the checks that it holds nothing else;
* ``arms``      -- DELFIN's own headless run and reference agents by neutral
                   label, from an arms file kept outside the repository;
* ``harness``   -- one run in the branch cage (``swarm.branch_cage``) with
                   the key added by the forwarder, and the runner;
* ``meter``     -- tokens and models read at the forwarder, the same way for
                   every arm;
* ``grade``     -- the hidden tests on a copy of the final workspace in a
                   second cage;
* ``report``    -- rates with Wilson intervals, differences with Newcombe's.

Run: ``python -m delfin.agent.bench_compare --help``.
"""
