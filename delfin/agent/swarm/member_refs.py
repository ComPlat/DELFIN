"""Where a swarm member's branch ref lives: one directory per member.

THE DEFECT (measured 2026-12-30 on a Landlock-only host). A member's branch
was ``wave/<run>/<tid>``, so every member of a run kept its ref in the ONE
directory ``refs/heads/wave/<run>/``. git writes a ref through a lock file
beside it (``<tid>.lock``, then a rename), so the member cage has to let the
member create and remove files in that directory. Bubblewrap then binds each
sibling ref read-only over itself (RT-36). Landlock cannot: its rights are
granted per directory, so the right to create ``<tid>.lock`` there is also
the right to unlink or overwrite ``<sibling>`` there, and a member moved its
siblings' branches.

THE LAYOUT. A run started after this change names member ``<tid>``'s branch
``wave/<run>/<tid>/head``: the directory a member must write,
``refs/heads/wave/<run>/<tid>/``, holds its own ref and nothing of another
member's. The cage (``api_client._member_git_binds``, read by Landlock and
Seatbelt through ``_member_git_reach``) grants the PARENT of the member's own
ref, so the same one computation now grants only that member's directory.

MIGRATION. A run decides its layout once, from what it already holds
(:func:`layout_of_run`): a run with any member recorded on the old name, or
with an old-name ref in the repository, keeps the old name for every member
it starts later -- so the lander, fixer and reviewers of a run already in
flight keep ``wave/<run>/zz-land`` and the operator scripts that name it keep
working. A member's recorded branch always wins (:func:`branch_for`). Readers
take both forms (:func:`member_of`). An old-layout run is still guarded by
the harness's after-the-fact check (``swarm.ref_guard``).

No import of ``wave`` at module level (git runs through ``wave._git`` when
asked), so the cage side (``reversibility``, ``api_client``) can read the
names without the harness.
"""
from __future__ import annotations

import os
import re

#: The leaf of a per-member branch: ``wave/<run>/<tid>/head``.
LEAF = "head"
#: The two layouts a run can be on.
FLAT, PER_MEMBER = "flat", "per-member"
#: The environment name ``wave._launch`` gives a member: its own branch ref
#: (``refs/heads/...``), set by the harness outside the cage.
ENV = "DELFIN_MEMBER_REF"

_SEG = r"[A-Za-z0-9][A-Za-z0-9._-]{0,63}"
_NAME = re.compile(rf"^(?:refs/heads/)?wave/({_SEG})/({_SEG})(/{LEAF})?$")


def branch_name(run: str, tid: str, layout: str = PER_MEMBER) -> str:
    """The branch (without ``refs/heads/``) of member ``run/tid`` on ``layout``."""
    flat = f"wave/{run}/{tid}"
    return flat if layout == FLAT else f"{flat}/{LEAF}"


def member_of(branch: str) -> tuple[str, str, str] | None:
    """``(run, tid, layout)`` of a member branch in either form, with or
    without ``refs/heads/``; None for any other name."""
    m = _NAME.match(str(branch or "").strip())
    if not m:
        return None
    return m.group(1), m.group(2), PER_MEMBER if m.group(3) else FLAT


def ref_dir(branch: str) -> str:
    """The directory (relative to the common git directory) git writes
    ``branch``'s ref and its lock file in."""
    ref = branch if branch.startswith("refs/") else f"refs/heads/{branch}"
    return ref.rsplit("/", 1)[0]


def covers(writer_branch: str, branch: str) -> bool:
    """Whether a member on ``writer_branch`` can write ``branch``'s ref: the
    directory its cage grants holds that ref (directly or beneath it). A
    writer that is not on a member branch is no member's cage: False."""
    if not member_of(writer_branch):
        return False
    mine = ref_dir(writer_branch) + "/"
    ref = branch if branch.startswith("refs/") else f"refs/heads/{branch}"
    return ref.startswith(mine)


def _listed(repo, run: str) -> list[str]:
    """The ``refs/heads/wave/<run>/`` refs the repository holds; [] when git
    cannot say (no repository is not evidence of an old run)."""
    import subprocess
    from pathlib import Path

    from . import wave
    try:
        return wave._git(Path(repo), "for-each-ref", "--format=%(refname)",
                         f"refs/heads/wave/{run}/").split()
    except (subprocess.CalledProcessError, OSError):
        return []


def repaired(recorded: str, repo=None, listed: list[str] | None = None) -> str:
    """``recorded``, or its per-member name when the record names a flat ref
    the repository does not hold while ``<recorded>/head`` exists.

    Such a record is a stale harness's (measured 2027-01-01: MCP servers
    started before the per-member layout kept writing the flat name for
    members whose worktree was on the new one). The flat ref cannot exist
    there -- ``<tid>`` cannot be a ref file and the directory of ``<tid>/head``
    at once -- so the record can only mean the member's ``/head`` branch.
    ``listed`` is the run's ref listing when the caller already read it;
    when git cannot say, the record stands."""
    got = member_of(recorded)
    if not got or got[2] != FLAT or not (repo or listed is not None):
        return recorded
    if listed is None:
        listed = _listed(repo, got[0])
    flat = f"refs/heads/{branch_name(got[0], got[1], FLAT)}"
    if flat not in listed and f"{flat}/{LEAF}" in listed:
        return branch_name(got[0], got[1], PER_MEMBER)
    return recorded


def layout_of_run(run: str, state: dict | None = None, repo=None) -> str:
    """The layout run ``run`` is on, decided from what it holds.

    A recorded member branch decides first (an old one keeps the run FLAT);
    with none recorded, an old-name ref under ``refs/heads/wave/<run>/`` in
    ``repo`` keeps it FLAT; otherwise the run is new and PER_MEMBER."""
    if state is None:
        from . import wave
        state = wave.load_state(run)
    repo = repo or state.get("repo")
    names = [str((a or {}).get("branch") or "")
             for a in (state.get("agents") or {}).values()]
    if repo and any((member_of(n) or ("", "", ""))[2] == FLAT for n in names):
        listed = _listed(repo, run)       # a stale harness's flat record is no old run
        names = [repaired(n, listed=listed) for n in names]
    seen = [member_of(n) for n in names]
    seen = [s for s in seen if s and s[0] == run]
    if seen:
        return FLAT if any(s[2] == FLAT for s in seen) else PER_MEMBER
    if repo and any((member_of(r) or ("", "", ""))[2] == FLAT
                    for r in _listed(repo, run)):
        return FLAT
    return PER_MEMBER


def branch_for(run: str, tid: str, repo=None, state: dict | None = None) -> str:
    """The branch member ``run/tid`` works on: the one its run recorded
    (:func:`repaired` when a stale harness recorded the flat name of a
    ``/head`` branch), else an old-name branch that already exists (a member
    whose record was lost), else the name its run's layout gives it."""
    if state is None:
        from . import wave
        state = wave.load_state(run)
    repo = repo or state.get("repo")
    recorded = str(((state.get("agents") or {}).get(tid) or {}).get("branch") or "")
    if recorded:
        return repaired(recorded, repo)
    if repo and f"refs/heads/{branch_name(run, tid, FLAT)}" in _listed(repo, run):
        return branch_name(run, tid, FLAT)
    return branch_name(run, tid, layout_of_run(run, state, repo))


def own_ref_from_env(label: str) -> str:
    """The member's own ref, from what the harness set: :data:`ENV` when it
    names this member (``label`` is ``<run>/<tid>``), else the old name.
    A value naming any other member is ignored, never followed."""
    run, _, tid = str(label or "").partition("/")
    if not run or not tid:
        return ""
    got = member_of(os.environ.get(ENV) or "")
    if got and got[:2] == (run, tid):
        return f"refs/heads/{branch_name(run, tid, got[2])}"
    return f"refs/heads/{branch_name(run, tid, FLAT)}"
