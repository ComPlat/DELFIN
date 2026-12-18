"""A stacked wave's base is a LOCAL branch: resolve it, never fetch "wave".

The field case (2026-12-17, wave q-stacked-base): ``Run d-rework-approval-harden``
has ``task["base"] = "wave/d-rework-gate/zz-land"`` -- a local branch of
another run, carried in the harness's own repository. ``landcheck.refresh_base``
split the base on its first ``/`` blindly, read that as remote ``wave`` +
branch, and the per-land fetch answered ``fatal: 'wave' does not appear to
be a git repository``. The duty then reported ``stale base: the base could
not be refreshed from wave (...)`` for a base that was not stale at all: a
local branch is current by definition and has no remote to refresh it from.

What the branch does (``delfin/agent/swarm/base_ref.py``): a base whose
first segment is a CONFIGURED remote always takes the remote path -- fetch,
then resolve the fully qualified ``refs/remotes/<base>``, never the bare
name, because worktrees share ``refs/heads`` and a member can plant
``refs/heads/origin/main`` at its own HEAD -- otherwise the name is a local
branch (``refs/heads/<base>``) and is NEVER fetched, then a fail-closed
refusal names the base in the harness's own words; no git error string is
forwarded as the answer.

The tests drive the duty the land stage runs: ``landcheck.run`` (what the
detached duty process reaches through ``landcheck.main``) over a planted
repository, with the real-pytest seam and the reported-available cage the
established self-check suite uses
(``tests/test_the_harness_runs_the_landers_self_check.py``: on this host the
cage itself is refused, and what is measured here is the BASE, not the run).
Failing inputs are named in each test's docstring; the two controls are
green on the base tree too, so the refusals are not a blanket.

Red on the base tree: the local-base test answers ``refreshed["ok"] is
False`` with the stale-base finding naming remote ``wave`` (the field case);
the never-fetched test sees the fetch run and ``refs/remotes/wave/...``
appear; the unknown-base test gets git's error text as the refusal; the
direct test of ``base_ref`` raises ImportError there (the module is new).
The controls (``origin/main``
still fetched; an unreachable configured remote keeps the honest stale-base
answer) pass on both trees.
"""

from __future__ import annotations

import json
import os
import subprocess
from pathlib import Path

import pytest

from delfin.agent.swarm import branch_cage, landcheck

PERSON = "person@example.org"


def _git(*args, cwd):
    r = subprocess.run(["git", *args], cwd=str(cwd), capture_output=True,
                       text=True)
    assert r.returncode == 0, f"git {' '.join(args)}: {r.stderr}"
    return r.stdout.strip()


def _mini_pytest(python, tree, tests, *, tag, limit, **_):
    """REAL pytest on ``tree``, unshared from the product's cage.

    The seam ``landcheck._measure`` accepts, copied from the suite that owns
    it: it writes a JUnit report exactly as the caged runner does and reads
    it back with the product's own ``cases``, so the duty measures what
    pytest actually did.
    """
    report = Path(tree) / f".{tag}-report.xml"
    subprocess.run([python, "-m", "pytest", "-q", "-p", "no:cacheprovider",
                    "-p", "no:randomly", f"--junitxml={report}",
                    *[str(t) for t in tests]],
                   cwd=str(tree), capture_output=True, text=True, timeout=600)
    if not report.is_file():
        raise RuntimeError(f"{tag}: real pytest wrote no report")
    return landcheck.cases(report)


@pytest.fixture
def repo(tmp_path, monkeypatch):
    """The harness repository as a stacked wave leaves it.

    ``main`` is pushed to a real bare origin; ``wave/x/zz-land`` is a LOCAL
    branch carrying a commit main never got (another run's landed work), and
    the bundle under test sits one commit on top of THAT. There is no remote
    named ``wave`` -- that is the field case, not a missing fixture detail.
    """
    env = {"GIT_AUTHOR_NAME": "person", "GIT_AUTHOR_EMAIL": PERSON,
           "GIT_COMMITTER_NAME": "person", "GIT_COMMITTER_EMAIL": PERSON,
           "GIT_CONFIG_GLOBAL": str(tmp_path / "gitconfig"),
           "HOME": str(tmp_path), "PATH": os.environ["PATH"]}
    for k, v in env.items():
        monkeypatch.setenv(k, v)
    root = tmp_path / "harness"
    root.mkdir()
    origin = tmp_path / "origin.git"
    _git("init", "-q", "--bare", str(origin), cwd=tmp_path)
    _git("init", "-q", "-b", "main", cwd=root)
    _git("remote", "add", "origin", str(origin), cwd=root)
    (root / "pkg.py").write_text("VALUE = 1\n")
    (root / "test_keeper.py").write_text(
        "import pkg\n\n\ndef test_keeper():\n    assert pkg.VALUE == 1\n")
    _git("add", "-A", cwd=root)
    _git("commit", "-qm", "base", cwd=root)
    _git("push", "-q", "origin", "main", cwd=root)
    # The stacked base: a LOCAL branch of another run's integration, ahead
    # of main, with NO remote named after its first path segment.
    _git("checkout", "-q", "-b", "wave/x/zz-land", cwd=root)
    (root / "pkg.py").write_text("VALUE = 2\n")
    (root / "test_keeper.py").write_text(
        "import pkg\n\n\ndef test_keeper():\n    assert pkg.VALUE == 2\n")
    _git("add", "-A", cwd=root)
    _git("commit", "-qm", "the other run landed here", cwd=root)
    # The bundle under test: on top of the local base (w62's shape: green on
    # the merged tree, red on the base -- here the base side keeps its own
    # consistent VALUE/assert pair, so both sides are measured green).
    _git("checkout", "-q", "-b", "bundle", cwd=root)
    (root / "pkg.py").write_text("VALUE = 3\n")
    (root / "test_keeper.py").write_text(
        "import pkg\n\n\ndef test_keeper():\n    assert pkg.VALUE == 3\n")
    _git("add", "-A", cwd=root)
    _git("commit", "-qm", "the bundle's change", cwd=root)
    return {"root": tmp_path, "wt": root, "origin": origin}


def _run(wt, base):
    """The duty the land stage's detached process runs, on the planted repo."""
    return landcheck.run(wt, base, caged_pytest=_mini_pytest, cage=(True, ""),
                         timeout=120)


def test_a_stacked_wave_lands_on_its_local_base(repo):
    """RED on the base, for the named reason: the local branch base is READ
    AS A REMOTE and the duty calls it stale.

    Failing input: the base ``wave/x/zz-land``, which exists here as
    ``refs/heads/wave/x/zz-land`` and has no remote. On the base tree,
    ``refresh_base`` fetches from remote ``wave``, git answers ``fatal:
    'wave' does not appear to be a git repository``, ``refreshed.ok`` is
    False and the findings carry ``stale base: the base could not be
    refreshed from wave (...)``. After: the base resolves to the LOCAL
    branch tip, ``refreshed`` says ok with ``why`` empty, no finding names
    the base stale, and the duty never consults a remote for it --
    ``remote`` stays empty.
    """
    tip = _git("rev-parse", "refs/heads/wave/x/zz-land", cwd=repo["wt"])
    got = _run(repo["wt"], "wave/x/zz-land")
    refreshed = got["merged"].get("refreshed") or {}
    assert refreshed.get("ok") is True, refreshed
    assert refreshed.get("why") == "", refreshed
    assert refreshed.get("remote") == "", refreshed
    assert got["base_sha"] == tip, got["base_sha"]
    assert not [f for f in got["findings"] if "stale base" in f], got["findings"]
    assert not [f for f in got["findings"] if "does not appear" in f], got["findings"]


def test_a_configured_remote_wins_over_a_same_named_local_branch(repo):
    """When the first segment of the base names a CONFIGURED remote, that
    remote wins over a local branch of the same name, and the result is the
    fully qualified ``refs/remotes/<base>`` -- never the bare name.

    Failing input: a remote ``wave`` configured on the harness repository,
    holding ``x/zz-land`` AHEAD of the local branch ``wave/x/zz-land``, and
    a base spelled ``wave/x/zz-land``. On the base tree the fetch runs from
    ``wave`` but the bare ``rev-parse`` prefers ``refs/heads/`` (git's
    ambiguity order: refs/heads before refs/remotes), so the base resolves
    to the LOCAL branch's tip while the remote says otherwise; and a
    local-first lookup would skip the fetch altogether. After: ``remote``
    is ``wave``, the sha IS the remote's tip, the tracking ref
    ``refs/remotes/wave/x/zz-land`` is the remote's tip, and the local
    branch is untouched.
    """
    ahead = repo["root"] / "wave-remote.git"
    _git("clone", "-q", "--bare", str(repo["wt"]), str(ahead), cwd=repo["root"])
    _git("remote", "add", "wave", str(ahead), cwd=repo["wt"])
    # The remote's copy of x/zz-land moves past the local branch's tip.
    other = repo["root"] / "other"
    _git("clone", "-q", str(ahead), str(other), cwd=repo["root"])
    _git("checkout", "-q", "-b", "x/zz-land", "origin/wave/x/zz-land", cwd=other)
    (other / "pkg.py").write_text("VALUE = 99\n")
    _git("add", "-A", cwd=other)
    _git("commit", "-qm", "the remote moved on", cwd=other)
    _git("push", "-q", "origin", "x/zz-land", cwd=other)
    local_tip = _git("rev-parse", "refs/heads/wave/x/zz-land", cwd=repo["wt"])
    remote_tip = _git("rev-parse", "refs/heads/x/zz-land", cwd=other)
    assert local_tip != remote_tip, "the fixture must make the two differ"
    got = _run(repo["wt"], "wave/x/zz-land")
    assert got["base_sha"] == remote_tip, (
        "the base resolved to the local branch, not the configured remote's "
        f"tip: {got['base_sha']} (local {local_tip}, remote {remote_tip})")
    refreshed = got["merged"].get("refreshed") or {}
    assert refreshed.get("ok") is True and refreshed.get("why") == "", refreshed
    assert refreshed.get("remote") == "wave", refreshed
    track = _git("rev-parse", "--verify", "-q", "refs/remotes/wave/x/zz-land",
                 cwd=repo["wt"])
    assert track == remote_tip, track
    assert _git("rev-parse", "refs/heads/wave/x/zz-land",
                cwd=repo["wt"]) == local_tip


def test_a_planted_local_branch_cannot_stand_in_for_the_configured_remote(repo):
    """A worktree shares ``refs/heads`` with the operator: a member that
    plants ``refs/heads/origin/main`` at its own HEAD must not turn the
    bundle's base into the bundle's own commit.

    Failing input: ``git branch origin/main <bundle HEAD>`` in the shared
    repository, then the base ``origin/main``. A local-first lookup returns
    the planted branch tip with ``ok`` True and ``remote`` empty, so the
    duty compares the bundle with itself (every test green, no fetch). After:
    ``origin/main`` takes the configured remote's path, the sha is origin's
    own main tip, and the duty's ``base_sha`` is that tip.
    """
    origin_tip = _git("rev-parse", "refs/remotes/origin/main", cwd=repo["wt"])
    planted_tip = _git("rev-parse", "HEAD", cwd=repo["wt"])
    assert origin_tip != planted_tip, "the fixture must make the two differ"
    _git("branch", "origin/main", "HEAD", cwd=repo["wt"])
    assert _git("rev-parse", "refs/heads/origin/main", cwd=repo["wt"]) == planted_tip
    refreshed = landcheck.refresh_base(repo["wt"], "origin/main")
    assert refreshed["ok"] is True, refreshed
    assert refreshed["remote"] == "origin", refreshed
    assert refreshed["sha"] == origin_tip, (
        "the planted local branch became the base: "
        f"{refreshed['sha']} is the bundle's HEAD, origin is {origin_tip}")
    assert refreshed["why"] == "", refreshed
    got = _run(repo["wt"], "origin/main")
    assert got["base_sha"] == origin_tip, got["base_sha"]
    assert (got["merged"].get("refreshed") or {}).get("sha") == origin_tip


def test_a_local_name_shadowed_by_a_configured_remote_is_not_called_current(repo):
    """A slash-less local name that a configured remote also tracks is NOT
    current: local ``main`` may lag ``origin/main``, and calling it current
    by definition would hide that.

    Failing input: the base ``main`` beside ``refs/remotes/origin/main``. A
    local-first lookup answers ``ok`` True with a blank ``why``; the old
    base tree answers ``ok`` False but with its own "names no
    remote-tracking branch" sentence that never names ``origin/main``. After:
    ``ok`` is False, the sha is the local branch's own tip, the duty reports
    a stale-base finding, and the sentence names ``origin/main`` and says the
    question cannot be told without fetching.
    """
    local_tip = _git("rev-parse", "refs/heads/main", cwd=repo["wt"])
    assert _git("rev-parse", "--verify", "-q", "refs/remotes/origin/main",
                cwd=repo["wt"]), "the fixture must have origin/main tracking"
    refreshed = landcheck.refresh_base(repo["wt"], "main")
    assert refreshed["ok"] is False, refreshed
    assert refreshed["sha"] == local_tip, refreshed
    assert "origin/main" in refreshed["why"], refreshed
    assert "cannot be told without fetching" in refreshed["why"], refreshed
    got = _run(repo["wt"], "main")
    assert got["base_sha"] == local_tip, got["base_sha"]
    assert any("stale base" in f and "origin/main" in f
               for f in got["findings"]), got["findings"]


def test_origin_main_still_resolves_and_fetches(repo):
    """CONTROL, green on both trees: origin/main keeps the remote path.

    A bare origin whose main moves on while the harness's tracking ref does
    not know it: ``refreshed.ok`` is True, ``remote`` is ``origin``, and the
    resolved sha IS the origin's new tip -- the fetch ran through the
    configured remote. If this failed while the tests above passed, the fix
    would be "refuse everything", not "resolve local bases".
    """
    other = repo["root"] / "other"
    _git("clone", "-q", str(repo["origin"]), str(other), cwd=repo["root"])
    _git("checkout", "-q", "main", cwd=other)
    (other / "moved_on.py").write_text("MOVED = 1\n")
    _git("add", "-A", cwd=other)
    _git("commit", "-qm", "main moved on", cwd=other)
    _git("push", "-q", "origin", "main", cwd=other)
    stale = _git("rev-parse", "refs/remotes/origin/main", cwd=repo["wt"])
    new_tip = _git("rev-parse", "main", cwd=other)
    assert stale != new_tip, "the fixture must leave the tracking ref behind"
    refreshed = landcheck.refresh_base(repo["wt"], "origin/main")
    assert refreshed["ok"] is True, refreshed
    assert refreshed["remote"] == "origin", refreshed
    assert refreshed["before"] == stale, refreshed
    assert refreshed["sha"] == new_tip, refreshed
    assert refreshed["why"] == "", refreshed


def test_an_unknown_base_is_refused_in_plain_words_not_gits_error(repo):
    """RED on the base, for the named reason: the unknown base's refusal is
    git's error text, and a base that resolves by rev-parse (a tag) keeps a
    fetch-excuse sentence instead of the harness's own.

    Failing input one: the base ``nowhere/branch`` -- no local branch, and
    ``nowhere`` is no configured remote. On the base tree the fetch fails and
    ``why`` forwards git's own sentence ("does not appear to be a git
    repository"); after, the refusal is the harness's: it names the base,
    says it is neither a local branch nor a tracking ref of a configured
    remote, and contains no git error string and no ``fatal:``. The duty
    refuses (``base_unresolved``) and reports it as a finding -- fail closed.

    Failing input two: a TAG named ``made/up`` (resolvable, unfetchable). On
    the base tree the tag keeps its value with a "could not be refreshed from
    made" excuse that does not even name the base; the land must call it NOT
    current and say why, naming the base.
    """
    _git("tag", "made/up", cwd=repo["wt"])
    got = _run(repo["wt"], "nowhere/branch")
    assert got["ok"] is False, got
    assert got.get("base_unresolved"), got
    why = str(got.get("base_unresolved") or "")
    assert "nowhere/branch" in why, why
    assert "does not appear" not in why, why
    assert "fatal:" not in why, why
    assert any("nowhere/branch" in f for f in got["findings"]), got["findings"]
    # A tag is not a base the land can call current.
    tag = landcheck.refresh_base(repo["wt"], "made/up")
    assert tag["ok"] is False, tag
    assert "made/up" in tag["why"], tag


def test_a_base_which_does_not_resolve_is_told_apart_from_one_which_does(repo):
    """The refusal names WHICH failure it is: a base that resolves to nothing
    cannot be resolved at all (so the land cannot start), while a ref that
    resolves (a tag) but is not current keeps its commit and is called never
    current. Swapping the two sentences tells the lander the wrong thing --
    a tag would read as unresolvable, an unknown base as a usable base.

    Failing input: the two sentences exchanged. A base resolving to nothing
    then answers with the "as it stands, never current" sentence and names
    no configured remote; a tag answers with "the land cannot resolve it".
    RED on the base tree for a second reason: it answers both with git's
    error text or a fetch-excuse sentence naming neither.
    """
    _git("tag", "made/up", cwd=repo["wt"])
    unknown = landcheck.refresh_base(repo["wt"], "nowhere/branch")
    assert unknown["ok"] is False, unknown
    assert unknown["sha"] == "", unknown
    assert "the land cannot resolve it" in unknown["why"], unknown
    assert "configured remotes" in unknown["why"], unknown
    assert "as it stands" not in unknown["why"], unknown
    tag = landcheck.refresh_base(repo["wt"], "made/up")
    assert tag["ok"] is False, tag
    assert tag["sha"], tag  # the tag's own commit: as it stands
    assert "as it stands, never current" in tag["why"], tag
    assert "the land cannot resolve it" not in tag["why"], tag


def test_an_unreachable_configured_remote_keeps_the_stale_base_finding(repo):
    """CONTROL, green on both trees: origin configured but DOWN stays the
    honest stale-base answer, not a hard refusal.

    ``origin`` is a configured remote, so the fetch is still attempted and
    its failure is a RESULT: ``ok`` False with the "as of the last fetch"
    sentence, ``remote`` named. That the message survives for THIS case is
    what shows the new clear-refusal path is about unknown bases, not about
    every fetch failure.
    """
    _git("remote", "set-url", "origin", str(repo["root"] / "nowhere.git"),
         cwd=repo["wt"])
    refreshed = landcheck.refresh_base(repo["wt"], "origin/main")
    assert refreshed["ok"] is False, refreshed
    assert refreshed["remote"] == "origin", refreshed
    assert "as of the last fetch" in refreshed["why"], refreshed


def test_the_duty_records_the_local_base_through_its_own_entry(repo, monkeypatch):
    """The lander reads the answer through the record the duty writes, not
    through this test's dict: ``landcheck.main`` (the detached duty's own
    argv entry) exits without raising and its written result carries the
    resolved local sha with a refreshed-ok merged record.

    Scaffolding named: the host's cage is refused here (w131), and ``main``
    exposes no cage seam, so ``branch_cage.available`` is answered available
    to reach the merge -- where the base decision lands. The real execution
    still refuses inside ``land.run_branch_code`` (not patched), so nothing
    runs uncaged; the measurement of the BASE does not depend on the run.

    Failing input on the base tree: the same argv answers with the
    stale-base finding naming remote ``wave`` and a merged record whose
    ``refreshed`` is ``ok: False``.
    """
    tip = _git("rev-parse", "refs/heads/wave/x/zz-land", cwd=repo["wt"])
    monkeypatch.setattr(branch_cage, "available", lambda: (True, ""))
    code = landcheck.main(["--worktree", str(repo["wt"]),
                           "--base", "wave/x/zz-land"])
    assert code == 0, code  # measured (findings exist or not); it did not raise
    body = json.loads((Path(repo["wt"]) / landcheck.RESULT_REL).read_text())
    assert body["base_sha"] == tip, body.get("base_sha")
    assert (body["merged"].get("refreshed") or {}).get("ok") is True, body["merged"]
    assert not [f for f in body["findings"] if "stale base" in f], body["findings"]


def test_base_ref_functions_resolve_local_and_remote_bases_directly(repo):
    """RED on the base for a mechanical reason: ``base_ref`` does not exist
    there at all (ImportError at collection), so this file's claim about the
    new module's own layer is pinned too: ``local_branch_tip`` answers the
    stacked name and ``""`` for refs that are not local branches;
    ``configured_remotes`` answers ``["origin"]``; and
    ``landcheck.refresh_base is base_ref.refresh_base`` -- the extraction is
    one answer, not a second copy.

    The import is inside the test on purpose: on the base tree it raises
    ImportError (the module is new), while the behavioural tests above fail
    there for the field-case reason each one names, reproduced on the real
    code -- not on a missing import.
    """
    from delfin.agent.swarm import base_ref
    tip = _git("rev-parse", "refs/heads/wave/x/zz-land", cwd=repo["wt"])
    assert base_ref.local_branch_tip(repo["wt"], "wave/x/zz-land") == tip
    assert base_ref.local_branch_tip(repo["wt"], "origin/main") == ""
    assert base_ref.local_branch_tip(repo["wt"], "no/such/base") == ""
    assert base_ref.remote_tracking_tip(
        repo["wt"], "origin/main") == _git("rev-parse", "refs/remotes/origin/main",
                                            cwd=repo["wt"])
    assert base_ref.remote_tracking_tip(repo["wt"], "wave/x/zz-land") == ""
    assert base_ref.configured_remotes(repo["wt"]) == ["origin"]
    assert landcheck.refresh_base is base_ref.refresh_base
    assert landcheck.base_commit is base_ref.base_commit
