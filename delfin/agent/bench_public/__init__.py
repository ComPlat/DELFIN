"""Public issue-patch suites: an external instance file becomes benchmark tasks.

An issue-patch instance is one bug report against one public repository at one
commit: the agent gets the problem statement, edits the checkout, and its
``git diff`` becomes the patch an external harness later applies and judges.
DELFIN produces the artefact; it does not judge correctness, because the
judging belongs to the harness the dataset ships with.

What this package adds
======================

``issue_patch_suite``
    The input side: read an instance file, draw a reproducible subset, and
    turn the instances into ordinary :class:`delfin.agent.benchmark.Task`
    objects so the existing runner does the rest.
``report``
    The output side: read the harness's resolved-ids file and the prediction
    files, and report a resolved rate with an interval, pass@k and pass^k over
    repeats, tokens and wall time.
``plain_loop``
    The control arm: the same model on the same endpoint, driven by a bare
    four-tool chat loop instead of DELFIN's engine. It exists because the
    scaffold cannot be "switched off" piecewise -- a comparison that needs the
    engine without its behaviour needs a separate, minimal loop, and calling
    that loop the control is only honest if it differs from DELFIN in the
    scaffold and in nothing else.

Two rules this package keeps on purpose
---------------------------------------

**The dataset is input, never content.** The prompt header is committed here
(``PROMPT_HEADER``): it is the fixed, short English preamble this project is
responsible for. The problem statement, the repository names and the instance
ids arrive in the instance file at run time and are never committed -- see
``LICENSE_GUARD.md`` rule family 0.

**Nothing here judges a patch's correctness.** The acceptance script only
produces the prediction line, and records ``QUALITY: 0`` for a patch that
edits the tests the instance says must start passing. Whether the patch is
right is the external harness's answer, and
:mod:`delfin.agent.bench_public.report` reads that answer from its file.

Files, images and the cache
---------------------------

Instances name an image, and the image is where the repository's own tests can
run: an issue-patch attempt needs the checkout's toolchain, which the operator
machine does not have and must not need. A missing mirror
(``$DELFIN_PUBLIC_BENCH_CACHE``) or a missing image makes the attempt
UNMEASURED, never failed -- the question was never put. See
``setup/public_issue_patch.py`` for the exit code that carries this.
"""

from __future__ import annotations

from .issue_patch_suite import (
    PROMPT_HEADER,
    Instance,
    load_instances,
    select_subset,
    to_tasks,
)

__all__ = [
    "PROMPT_HEADER",
    "Instance",
    "load_instances",
    "select_subset",
    "to_tasks",
]
