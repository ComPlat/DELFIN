"""A ``$( )`` destination must not crash the Lustre I/O gate.

``_dest_is_node_local`` answers "does this copy's destination sit on the
node's local scratch, so the Lustre metadata rules do not apply?" For a bare
``$TMPDIR`` the answer is yes; for ``$(mktemp -d)`` the shell token that
survives ``cmd.split()`` is ``"$(mktemp"``, which names no variable — the old
``re.match(...).group(1)`` dereferenced ``None`` and the WHOLE check raised
``AttributeError``, so ``check_submit`` and ``sbatch_gate`` refused every
script containing a command-substitution destination with the opaque
"check itself failed" message. A legitimate stage-in could not be submitted
at all.

The fix answers False (not a declared node-local destination — the finding
is then decided by the rules on the SOURCE side, as for any opaque
destination) instead of crashing: fail closed, never error open.
"""
from __future__ import annotations

from delfin import hpc_io_check as h

_MOUNTS = "pfs /pfs lustre rw 0 0\n"
_ENV = {"HOME": "/home/u"}


def _mounts() -> h.MountsSource:
    # text=, not a positional string: a positional argument is a PATH
    # (the L1 contract of MountsSource), and this is mounts CONTENT.
    return h.MountsSource(text=_MOUNTS)


def test_check_submit_survives_a_command_substitution_destination():
    """The trigger from the review: this raised AttributeError on main."""
    script = "#!/bin/bash\ncp -r /pfs/proj/results $(mktemp -d)\n"
    refusals, warnings = h.check_submit(script, env=_ENV,
                                        mounts_path=_mounts(), is_text=True)
    assert isinstance(refusals, list) and isinstance(warnings, list), (
        "check_submit did not return its two lists for a $( ) destination")


def test_sbatch_gate_gives_a_verdict_not_a_crash(tmp_path):
    """The decision hook the bash gate calls must answer, not raise."""
    script = tmp_path / "job.sh"
    script.write_text("#!/bin/bash\ncp -r /pfs/proj/x $(mktemp -d)\n"
                      "srun orca job.inp\n", encoding="utf-8")
    cmd = f"sbatch {script}"
    verdict, text, may_run = h.sbatch_gate(cmd, env=_ENV,
                                           mounts_path=_mounts())
    assert verdict in ("allow", "refuse"), (
        f"the gate returned no verdict for a $( ) destination: {verdict!r}")
    assert isinstance(may_run, bool)


def test_check_survives_the_same_line():
    """``check`` itself (the text entry every other form feeds) too."""
    findings = h.check("#!/bin/bash\ncp -r /pfs/proj/results $(mktemp -d)\n",
                       env=_ENV, mounts_path=_mounts())
    assert isinstance(findings, list)


# ------------------------------------------------------------------ controls

def test_a_bare_tmpdir_destination_is_still_node_local():
    """Control (green on main and on the branch): $TMPDIR names node-local
    scratch, and the gate must not refuse a Lustre->node-local stage-in."""
    refusals, _ = h.check_submit(
        "#!/bin/bash\ncp -r /pfs/proj/results $TMPDIR\n", env=_ENV,
        mounts_path=_mounts(), is_text=True)
    assert refusals == [], (
        "a $TMPDIR stage-in was refused: the node-local rule regressed")


def test_a_braced_variable_destination_is_still_read():
    """Control: ``${SCRATCH}`` is a node-local variable and keeps its answer.

    The prefix match must still find the variable name in the braced form —
    this is the case a regex anchored differently would silently flip.
    """
    refusals, _ = h.check_submit(
        "#!/bin/bash\ncp -r /pfs/proj/results ${SCRATCH}\n", env=_ENV,
        mounts_path=_mounts(), is_text=True)
    assert refusals == []


def test_a_quoted_variable_with_a_trailing_slash_is_still_node_local():
    """Control (green on main and on the branch): ``"$TMPDIR"/`` — the
    operator's stage-in spelling from the live run — reads as TMPDIR. A
    whole-string match would lose it and refuse the copy the rules ask for."""
    refusals, _ = h.check_submit(
        '#!/bin/bash\nrsync -a /pfs/data6/work/run42/ "$TMPDIR"/\n',
        env=_ENV, mounts_path=_mounts(), is_text=True)
    assert refusals == [], (
        'the "$TMPDIR"/ stage-in was refused: the prefix match regressed')
