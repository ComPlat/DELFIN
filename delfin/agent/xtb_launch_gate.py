"""One gate for the question: may this xTB run start without a dialog?

The policy itself lives in :mod:`delfin.agent.calc_policy`; this module is
the one place that asks it about an xTB LAUNCH -- the command line, the
wall-time wrapper, and what an unanswerable question means. It is a module
of its own because the policy module is at its size ceiling
(``tests/fixtures/module_size_budget.txt``), and because the two callers
that ask -- the oracle behind ``delfin chemdarwin run --oracle xtb_gap``
and the campaign loop in :mod:`delfin.agent.campaign_failures` -- sit on
opposite sides of the framework and must not each carry a copy.
"""
from __future__ import annotations

import shlex
from pathlib import Path

from delfin.agent import calc_policy


def judge_xtb_launch(geometry, work_dir, *,
                     timeout_s: float | None = None) -> str:
    """Ask this policy about the xTB run a caller is about to start.

    ``""`` admits; anything else is the refusal text, ready to record.
    Fail closed: admitted only when the policy recognised the line AS a
    calculation AND admitted it, and a question that could not be asked
    is a refusal (``judge_command`` answers calculation=False for the
    ``delfin chemdarwin run`` command line itself, so without this the
    oracle started up to one real xTB run per candidate that no policy
    check ever saw).

    ONE GATE, ONE PLACE (project rule 2026-12-05). Two callers ask this
    question -- the oracle behind ``delfin chemdarwin run --oracle
    xtb_gap`` and the campaign loop's launch gate in
    ``delfin/agent/campaign_failures.py`` -- and they asked it with two
    copies of the same body that differed in two measured ways: whether
    the judged line carried the ``timeout`` wrapper the launch actually
    uses, and whether the refusal said WHO refused.

    ``timeout_s`` is that wrapper (``None``: no wrapper), so the judged
    line is the line that runs. The refusal names the policy, because
    the campaign classifies its launch problems from the text:
    ``classify_launch_problem`` reads "policy" as a skip and anything
    unrecognised as a FAILED candidate, so a bare resource reason ("too
    many cores for a login node") burned the candidate as if its
    measurement had been attempted and come back unreadable.

    A *geometry* that is not an existing file is not judged at all, and
    admits: with no input file no calculation starts, and the seam's own
    "geometry not found" is the answer the caller needs -- the rule the
    xtb measure handler in ``delfin/agent/cli.py`` already carries, for a
    reason measured there (a policy refusal replaced the seam's answer
    with a resource message). The campaign gate hands this function the
    candidate SMILES, which is never a file, so its pre-check admits and
    the real launch is judged where the geometry exists.
    """
    try:
        path = Path(str(geometry))
        if not path.is_file():
            return ""
        run_dir = Path(work_dir).resolve()
        wrapper = "" if timeout_s is None else f"timeout {timeout_s} "
        segment = (f"{wrapper}xtb {shlex.quote(str(path.resolve()))} "
                   f"--gfn 2 --chrg 0 --uhf 0 --namespace "
                   f"{shlex.quote(str(run_dir))}")
        verdict = calc_policy.judge_command([segment], run_dir, lambda _seg: True)
    except Exception as exc:  # noqa: BLE001 -- an unanswered question refuses
        return f"the calculation policy could not be asked: {exc}"
    if verdict.calculation and verdict.admit:
        return ""
    if verdict.reason:
        return f"the calculation policy refused: {verdict.reason}"
    return "not admitted by the calculation policy"
