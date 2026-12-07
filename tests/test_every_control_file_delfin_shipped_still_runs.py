"""Every CONTROL file DELFIN ever shipped still validates and still reads.

A CONTROL file outlives the DELFIN that wrote it: people keep them, copy them
between jobs, and resubmit them years later.  Twice in one week a validator
change refused files DELFIN itself had handed out -- an IC the current ORCA
cannot compute (the template suggested it), a state list that named S0, an
OCCUPIER_method that still carried the choice it was offered as.  264 archived
files of one group were refused by a version that was otherwise fine.

So the templates are kept here, one per month of the project, and the run
checks that each still validates once the three things a user must choose are
chosen, and that reading it gives a run its settings.  The whole history is
swept as well wherever the repository's history is at hand.
"""

from __future__ import annotations

import ast
import subprocess
from pathlib import Path

import pytest

from delfin.config import read_control_file, set_control_value, validate_control_text

TEMPLATES = Path(__file__).parent / "fixtures" / "control_templates"

#: What a user chooses before a run; a template ships them as placeholders.
CHOICES = (("method", "classic"), ("charge", "0"), ("solvent", "water"))

#: One shipped template was broken on the day it shipped, with an empty
#: OCCUPIER_compare, and was corrected the same day (9dcce272).  It is kept
#: because a file of that day may still be out there, and it is named here so
#: the sweep below does not have to guess.
BROKEN_ON_THE_DAY = {"2026-08-14_0b1e3012": "OCCUPIER_compare is empty"}


def _filled(text: str) -> str:
    for key, value in CHOICES:
        text = set_control_value(text, key, value)
    return text


def _templates() -> list:
    return sorted(TEMPLATES.glob("*.txt"))


def test_the_templates_are_kept_here():
    names = [p.stem for p in _templates()]
    assert len(names) >= 12, "the templates DELFIN shipped are the fixture of this test"
    assert any(n.startswith("2025-09") for n in names), "the oldest one is missing"


@pytest.mark.parametrize("template", _templates(), ids=lambda p: p.stem)
def test_a_shipped_template_still_validates(template):
    errors = validate_control_text(_filled(template.read_text(encoding="utf-8")),
                                   converts_smiles=False)
    expected = BROKEN_ON_THE_DAY.get(template.stem)
    if expected:
        assert any(expected in e for e in errors), f"{template.stem} was broken for another reason"
        return
    assert errors == [], f"{template.stem} no longer validates"


@pytest.mark.parametrize("template", _templates(), ids=lambda p: p.stem)
def test_a_shipped_template_still_gives_a_run_its_settings(template, tmp_path):
    if template.stem in BROKEN_ON_THE_DAY:
        pytest.skip("shipped broken, see the test above")
    control = tmp_path / "CONTROL.txt"
    control.write_text(_filled(template.read_text(encoding="utf-8")), encoding="utf-8")

    config = read_control_file(str(control))

    assert config["method"] == "classic"
    assert str(config["charge"]) == "0"
    assert config["solvent"] == "water"
    for key in ("functional", "main_basisset", "PAL", "maxcore"):
        assert str(config.get(key) or "").strip(), f"{template.stem} lost {key}"


def _templates_from_history() -> list:
    """Every distinct template in the repository's history, newest last."""
    repo = Path(__file__).resolve().parents[1]
    log = subprocess.run(["git", "log", "--reverse", "--format=%H %ad", "--date=format:%Y-%m-%d",
                          "--", "delfin/define.py"],
                         cwd=repo, capture_output=True, text=True, timeout=120)
    if log.returncode != 0 or not log.stdout.strip():
        return []
    seen, found = set(), []
    for line in log.stdout.splitlines():
        sha, date = line.split()
        shown = subprocess.run(["git", "show", f"{sha}:delfin/define.py"],
                               cwd=repo, capture_output=True, text=True, timeout=120)
        if shown.returncode != 0 or not shown.stdout:
            continue
        try:
            tree = ast.parse(shown.stdout)
        except SyntaxError:
            continue
        template = None
        for node in tree.body:
            if isinstance(node, ast.Assign) and any(getattr(t, "id", "") == "TEMPLATE" for t in node.targets):
                if isinstance(node.value, ast.Constant) and isinstance(node.value.value, str):
                    template = node.value.value
        if template and template not in seen:
            seen.add(template)
            found.append((f"{date}_{sha[:8]}", template))
    return found


def _commits_in(repo: Path) -> int:
    """How many commits this checkout's history holds; 0 when it cannot say.

    ``0`` covers a directory that is not a repository and a ``git`` that
    failed, and :func:`_history_is_truncated` treats both as "not measurable"
    rather than as a shallow history or as an empty sweep.
    """
    try:
        p = subprocess.run(["git", "rev-list", "--count", "HEAD"], cwd=repo,
                           capture_output=True, text=True, timeout=120)
    except (OSError, subprocess.SubprocessError):
        return 0
    if p.returncode != 0:
        return 0
    try:
        return int((p.stdout or "").strip())
    except ValueError:
        return 0


def _is_shallow(repo: Path) -> bool:
    """Whether git itself calls this a shallow clone (an unfetched parent)."""
    try:
        p = subprocess.run(["git", "rev-parse", "--is-shallow-repository"], cwd=repo,
                           capture_output=True, text=True, timeout=120)
    except (OSError, subprocess.SubprocessError):
        return False
    return p.returncode == 0 and (p.stdout or "").strip() == "true"


def _history_gap(repo: Path) -> str:
    """Why this checkout's history is not the project's, or "" when it is.

    Two shapes are named, because they are the same fact -- the repository is
    not holding the project's history here -- and the sweep must say WHICH,
    since a person reading the skip needs to know whether their checkout was
    shallow or built by the gate.

    * ``parentless``: a tree checked out from ``git commit-tree``, which is how
      the land stage builds the tree it measures (a bundle merged with current
      main).  One commit, no parent, ``git log`` reports the whole project as a
      single entry.  Measured 2026-12-07: the sweep found 1 template against 15
      fixtures and the count assertion failed a bundle that touched nothing
      here.
    * ``shallow``: a clone made with a depth (``--depth 1``).  Its boundary
      commit ALSO reports no parent -- the parent exists, it was simply not
      fetched -- so the two cannot be told apart by counting parents.  Git's own
      ``--is-shallow-repository`` is what distinguishes them.

    Neither is a pass: :func:`test_every_template_in_the_history_still_validates`
    skips with this reason rather than asserting a count it cannot measure.  A
    directory with no repository at all answers "" here -- the sweep's existing
    empty-history skip already names that case, and it is not this guard's to
    absorb.  CI checks out with ``fetch-depth: 0``, so the sweep DOES run where
    the landing is gated.
    """
    if _commits_in(repo) != 1:
        return ""
    if _is_shallow(repo):
        return "shallow"
    try:
        p = subprocess.run(["git", "rev-list", "--parents", "-n", "1", "HEAD"],
                           cwd=repo, capture_output=True, text=True, timeout=120)
    except (OSError, subprocess.SubprocessError):
        return ""
    if p.returncode != 0:
        return ""
    return "parentless" if len((p.stdout or "").split()) == 1 else ""


def _history_is_truncated(repo: Path) -> bool:
    """Whether this checkout's history is not the project's (see the gap).

    A thin wrapper over :func:`_history_gap` for callers that only need the
    yes/no; both shapes it names -- a parentless commit and a shallow clone --
    answer True, because neither can be swept as the project's history.
    """
    return bool(_history_gap(repo))


def test_every_template_in_the_history_still_validates():
    history = _templates_from_history()
    if not history:
        pytest.skip("no repository history here; the templates kept beside this test are checked above")

    if _history_is_truncated(Path(__file__).resolve().parents[1]):
        pytest.skip("this checkout's history is not the project's ("
                    f"{_history_gap(Path(__file__).resolve().parents[1])}), so its sweep is "
                    "not this test's; the templates kept beside this test are "
                    "what can be swept here")

    refused = {name: validate_control_text(_filled(text), converts_smiles=False)
               for name, text in history}
    refused = {name: errors for name, errors in refused.items() if errors}

    assert len(history) >= len(_templates()), "the history holds fewer templates than the fixtures"
    assert sorted(refused) == sorted(BROKEN_ON_THE_DAY), (
        "a template DELFIN shipped is no longer accepted: "
        + "; ".join(f"{n}: {e[:1]}" for n, e in refused.items()))
