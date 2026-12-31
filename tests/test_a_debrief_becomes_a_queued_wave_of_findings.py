"""A debrief becomes a queued wave of findings, deduplicated.

The Pi's DELFIN sessions write debriefs of what they ran into, and a person
copies them to the swarm host (``scp``), because the Pi opens no connection to
it. Turning one into a wave by hand was done twice and both times went wrong in
the same way: the same finding had been queued three days earlier, so the wave
carried three packages nobody could act on and one that mattered.

These tests drive the product's own entry point -- ``cli.main``, which is what
``delfin-agent swarm wave from-findings`` reaches -- and assert on what it
writes, never on a helper called directly. ``gh`` is a stand-in on PATH: no
network, no login, no repository state.

Each test names the input that would make it fail.
"""
from __future__ import annotations

import json
import os
import stat
import subprocess
import sys
from pathlib import Path

import pytest

from delfin.agent import cli
from delfin.agent.swarm import wave


def _F():
    """``delfin.agent.swarm.findings``, imported here rather than at module scope.

    On the base that module does not exist. A module-scope import made this
    whole FILE uncollectable there, so every test in it lost its own verdict:
    the land duty recorded ``pytest exited 4`` and refused all eight, and a
    file with no case is not a red for any of them. Imported per call, each
    test below fails on the base for the reason its docstring names.
    """
    from delfin.agent.swarm import findings
    return findings


#: Two families, so the roster's independence check passes (rework refuses a
#: reviewer of an author's family) and two arms differ.
_FAMILIES = {"model-a-flash": "fam-a", "model-a-2-flash": "fam-a",
             "model-a-glm": "fam-a", "model-b-large": "fam-c",
             "model-b-mistral": "fam-b"}

_ROSTER = {
    "arms": [{"provider": "prov-a", "model": "model-a-flash"},
             {"provider": "prov-a", "model": "model-a-2-flash"}],
    "integrator": {"provider": "prov-a", "model": "model-a-glm"},
    "lander": {"provider": "prov-b", "model": "model-b-large"},
    "reviewer": {"provider": "prov-b", "model": "model-b-mistral"},
    "fixer": {"provider": "prov-a", "model": "model-a-glm"},
}

#: A shape ``output_guard`` redacts (a provider key). Split so this file is not
#: itself a tracked file holding a key-shaped string.
_SECRET = "sk-" + "live-" + "a1B2c3D4e5F6g7H8i9J0kLmN"


def _finding(**over) -> dict:
    """One finding in the debrief shape: what was measured, and what to do."""
    base = {"kind": "sandbox refusal on an absolute path",
            "tool": "write_file", "code": "path_outside_workspace",
            "gate": "sandbox", "file": "delfin/agent/api_client.py",
            "count": 3,
            "excerpt": "refusing to overwrite existing file without a prior read",
            "suggestion": "the write gate names the file it refused"}
    base.update(over)
    return base


def _debrief(tmp_path: Path, name: str, findings: list[dict]) -> Path:
    p = tmp_path / name
    p.write_text(json.dumps({"findings": findings}, indent=1), encoding="utf-8")
    return p


@pytest.fixture(autouse=True)
def _roster_and_families(monkeypatch, tmp_path):
    """The operator's roster, in a temporary setting, and its families. The
    waves root is this test's own: a staged run is a directory under it, and
    a root shared between tests would carry one test's staging into the next."""
    from delfin.agent.swarm import rework
    monkeypatch.setattr(rework.land, "MODEL_FAMILY",
                        dict(rework.land.MODEL_FAMILY, **_FAMILIES))
    monkeypatch.setattr(wave, "settings",
                        lambda: dict(wave._DEFAULTS, rework_roster=_ROSTER,
                                     waves_root=str(tmp_path / "waves"),
                                     min_available_gb=0, max_load_per_core=1e9,
                                     max_parallel=1,
                                     slice=f"delfin-test-{os.getpid()}.slice"))


@pytest.fixture
def repo(tmp_path, monkeypatch) -> Path:
    """A throwaway checkout with the queue directory, and a gh stand-in on PATH.

    The stand-in answers ``gh pr list --state open --json number,body`` from a
    JSON file the test writes, so "a signature named in an open PR" is a fact of
    the test rather than of this host's forge.
    """
    root = tmp_path / "repo"
    (root / "ops" / "queue").mkdir(parents=True)
    body_file = tmp_path / "open-prs.json"
    body_file.write_text("[]", encoding="utf-8")
    bindir = tmp_path / "bin"
    bindir.mkdir()
    gh = bindir / "gh"
    gh.write_text(
        "#!" + sys.executable + "\n"
        "import json, sys\n"
        f"print(open({str(body_file)!r}).read())\n",
        encoding="utf-8")
    gh.chmod(gh.stat().st_mode | stat.S_IEXEC)
    # ``monkeypatch``, not a slice-the-string teardown: the old restore ran
    # ``os.environ["PATH"].split(os.pathsep, 1)[1]``, which assumed PATH was
    # non-empty at entry and never ran at all if the test errored before the
    # fixture resumed -- leaving the stand-in directory on PATH for every
    # later test in the process.
    monkeypatch.setenv("PATH", str(bindir) + os.pathsep
                       + os.environ.get("PATH", ""))
    yield root


def _cli(*argv: str) -> int:
    return cli.main(["swarm", "wave", *argv])


# -- 1. one shared signature across two debriefs is ONE package ---------------

def test_two_debriefs_with_one_shared_signature_give_one_package(repo, tmp_path, capsys):
    """The same refusal met in two modules is one package with two sightings.

    Fails if findings are grouped by FILE (the rework recipe's grouping): the
    same signature seen in ``api_client.py`` and in ``sandbox.py`` would become
    two packages, and the integrator would review the same fix twice.
    """
    a = _debrief(tmp_path, "pi-a.json", [_finding(file="delfin/agent/api_client.py")])
    b = _debrief(tmp_path, "pi-b.json", [
        _finding(file="delfin/agent/sandbox.py", count=2)])
    assert _cli("from-findings", str(a), str(b), "--repo", str(repo)) == 0
    spec = json.loads(capsys.readouterr().out)
    assert len(spec["packages"]) == 1, spec["packages"]
    body = spec["packages"][0]["body"]
    assert "sightings: 2" in body, body
    assert "occurrences: 5" in body, body          # 3 + 2, summed
    # One signature, and it is the same one in the id and in the findings list.
    assert spec["findings"] == [_F().signature(_finding())]


def test_two_signatures_stay_two_packages_and_the_fifth_waits(repo, tmp_path, capsys):
    """At most 4 packages per wave; the fifth is named under ``waiting``.

    Fails if MAX_PACKAGES is not enforced: five packages would arrive in one
    wave, which one integrator and one lander cannot review.
    """
    fs = [_finding(kind=f"refusal number {i}", code=f"code_{i}") for i in range(5)]
    d = _debrief(tmp_path, "pi.json", fs)
    assert _cli("from-findings", str(d), "--repo", str(repo)) == 0
    spec = json.loads(capsys.readouterr().out)
    assert len(spec["packages"]) == _F().MAX_PACKAGES == 4
    assert len(spec["waiting"]) == 1, spec["waiting"]
    # The five signatures are PARTITIONED: four queued, one waiting, none lost
    # and none queued twice. Packages are ranked by sightings, then count, then
    # signature, so which one waits is not the input order and is not asserted
    # here -- that it is exactly one, and that the set is whole, is the claim.
    queued = set(spec["findings"])
    waiting = {w["signature"] for w in spec["waiting"]}
    assert queued | waiting == {_F().signature(f) for f in fs}
    assert not (queued & waiting)
    assert len(queued) == 4 and len(waiting) == 1


# -- 2. a signature named in an open PR is dropped ---------------------------

def test_a_signature_named_in_an_open_pr_is_dropped(repo, tmp_path, capsys):
    """A finding already asked for in an open PR is not queued again.

    Fails if the PR bodies are not read: the signature would be queued a second
    time, which is the defect this package exists for.
    """
    f = _finding()
    sig = _F().signature(f)
    (tmp_path / "open-prs.json").write_text(json.dumps(
        [{"number": 7, "body": f"Redoes the fix for {sig}: see scratch/PR.md"}]),
        encoding="utf-8")
    d = _debrief(tmp_path, "pi.json", [f])
    # The dry run SHOWS the drop: an empty dry run that says nothing looks
    # exactly like a debrief full of new findings.
    assert _cli("from-findings", str(d), "--repo", str(repo)) == 0
    spec = json.loads(capsys.readouterr().out)
    assert spec["packages"] == [], spec["packages"]
    assert sig in json.dumps(spec["dropped"]), spec["dropped"]
    assert "an open pull request's body" in spec["dropped"][sig]
    # And with --queue it refuses by name instead of writing an empty wave.
    assert _cli("from-findings", str(d), "--repo", str(repo), "--queue") == 1
    assert "nothing left to queue" in capsys.readouterr().out
    assert not (repo / "ops" / "queue" / "queue.json").exists()


def test_an_unreadable_forge_refuses_and_queues_nothing(repo, tmp_path, capsys):
    """No gh: the dedupe cannot run, so nothing is queued -- fails closed.

    Fails if ``pr_bodies`` swallows the failure and returns "": every signature
    would look new and the whole debrief would be re-queued nightly.
    """
    d = _debrief(tmp_path, "pi.json", [_finding()])
    env = os.environ.pop("PATH", "")
    try:
        os.environ["PATH"] = "/nonexistent"
        assert _cli("from-findings", str(d), "--repo", str(repo), "--queue") == 1
    finally:
        os.environ["PATH"] = env
    out = capsys.readouterr().out
    assert "gh is not on PATH" in out, out
    assert not (repo / "ops" / "queue" / "queue.json").exists(), \
        "a queue written by a dedupe that could not run"


# -- 3. --queue writes the queue atomically --------------------------------

def test_queue_stages_the_wave_and_starts_nothing(repo, tmp_path, capsys):
    """``--queue`` STAGES the wave for a person's approval; nothing starts it.

    Fails (RED on the base) if ``--queue`` writes an ``ops/queue/queue.json``
    entry: the operator's starter starts every ``state == "queued"`` swarm
    entry whose ``when`` all hold, and ``all([])`` is True, so the base's
    ``{"when": [], "state": "queued"}`` entry started on the starter's next
    loop with no person involved. Fails as well if the staged run is not held
    by the approval gate, or if the signature is not recorded.
    """
    from delfin.agent.swarm import approval
    d = _debrief(tmp_path, "pi.json", [_finding()])
    assert _cli("from-findings", str(d), "--repo", str(repo),
                "--queue", "--name", "w900") == 0
    out = json.loads(capsys.readouterr().out)
    assert out["staged"] is True and out["started"] is False, out
    assert out["name"] == "w900" and "approve w900" in out["awaiting"], out
    # Nothing a starter reads: no queue file, so no entry it would start.
    queue = repo / "ops" / "queue" / "queue.json"
    assert not queue.exists(), queue.read_text()
    # Staged the way a rework wave is: tasks + marker, no state, held.
    run = wave.run_dir("w900")
    tasks = json.loads((run / "tasks.json").read_text())
    assert tasks and any(t["id"].startswith("fd-1-") for t in tasks), tasks
    marker = json.loads((run / "staged.json").read_text())
    assert marker["origin"] == "findings" and marker["findings"], marker
    assert "pr" not in marker, marker
    assert not (run / "state.json").exists(), "the staged wave was started"
    held = approval.hold_reason("w900")
    assert "awaits a person's approval" in held, held
    assert "swarm wave approve w900" in held, held
    seen = json.loads((repo / "ops" / "queue" / "findings_seen.json")
                      .read_text())["signatures"]
    assert seen == marker["findings"]
    # The second run finds its own signature and stages nothing new.
    assert _cli("from-findings", str(d), "--repo", str(repo),
                "--queue", "--name", "w901") == 1
    assert "nothing left to queue" in capsys.readouterr().out
    assert not wave.run_dir("w901").exists()


def test_a_staged_findings_wave_needs_a_persons_approval(repo, tmp_path, capsys):
    """The approval gate is the rework gate, unchanged: no terminal, no
    approval; an approval binds the task file's bytes; an edit after it makes
    the approval stale and holds the run again. ``start_approved`` refuses
    while the run is held -- no other path starts it.

    Fails if a findings marker is let through without an approval record, or
    if the approval is not bound to the staged task file.
    """
    from delfin.agent.swarm import approval, rework
    d = _debrief(tmp_path, "pi.json", [_finding()])
    assert _cli("from-findings", str(d), "--repo", str(repo),
                "--queue", "--name", "w903") == 0
    capsys.readouterr()
    with pytest.raises(rework.RecordError, match="awaits a person's approval"):
        rework.start_approved("w903")
    with pytest.raises(approval.ApprovalError, match="no terminal"):
        approval.approve("w903", tty=False)
    rec = approval.approve("w903", tty=True)
    assert rec["pr"] is None and rec["tasks_sha256"], rec
    assert approval.hold_reason("w903") == ""
    tasks = wave.run_dir("w903") / "tasks.json"
    tasks.write_text(tasks.read_text() + " ")
    assert "stale" in approval.hold_reason("w903")
    # A run name that is a PR number is still the rework wave of that PR.
    assert rework.staged_run_name("1042") == "rework-1042"
    assert rework.staged_run_name("w903") == "w903"


def test_an_earlier_approval_of_the_name_does_not_approve_a_new_staging(
        repo, tmp_path, capsys):
    """An approval is given to the wave a person read, never to the next wave
    that reuses its name (the rework staging's rule, ``approval.discard_stale``):
    a from-findings staging removes the record an earlier run of the name left,
    and its marker carries a fresh ``staged_id``.

    Fails if the earlier approval record survives the new staging.
    """
    import shutil
    from delfin.agent.swarm import approval
    a = _debrief(tmp_path, "pi-a.json", [_finding()])
    b = _debrief(tmp_path, "pi-b.json", [_finding(kind="another refusal",
                                                  code="other")])
    assert _cli("from-findings", str(a), "--repo", str(repo),
                "--queue", "--name", "w906") == 0
    capsys.readouterr()
    first = json.loads((wave.run_dir("w906") / "staged.json").read_text())
    approval.approve("w906", tty=True)
    assert approval.record_path("w906").exists()
    shutil.rmtree(wave.run_dir("w906"))
    assert _cli("from-findings", str(b), "--repo", str(repo),
                "--queue", "--name", "w906") == 0
    capsys.readouterr()
    assert not approval.record_path("w906").exists()
    second = json.loads((wave.run_dir("w906") / "staged.json").read_text())
    assert first["staged_id"] != second["staged_id"], (first, second)
    assert "awaits a person's approval" in approval.hold_reason("w906")


def test_a_marker_that_only_claims_findings_holds_the_run(repo, tmp_path):
    """``origin: findings`` without a signature list is not a findings marker:
    the run is held for the marker's defect, as a marker naming no pr is."""
    from delfin.agent.swarm import approval
    run = wave.run_dir("w904")
    run.mkdir(parents=True)
    (run / "tasks.json").write_text("[]")
    (run / "staged.json").write_text(json.dumps({"origin": "findings"}))
    assert "names no pr" in approval.hold_reason("w904")
    with pytest.raises(approval.ApprovalError):
        approval.approve("w904", tty=True)
    assert not approval.record_path("w904").exists()


def test_the_same_name_is_refused_rather_than_staged_twice(repo, tmp_path, capsys):
    """A second staging of one name is refused: it would replace a task file
    a person may already have read.

    Fails if ``stage`` writes over an existing run directory.
    """
    a = _debrief(tmp_path, "pi-a.json", [_finding()])
    b = _debrief(tmp_path, "pi-b.json", [_finding(kind="another refusal",
                                                  code="other")])
    assert _cli("from-findings", str(a), "--repo", str(repo),
                "--queue", "--name", "w902") == 0
    capsys.readouterr()
    before = (wave.run_dir("w902") / "tasks.json").read_bytes()
    assert _cli("from-findings", str(b), "--repo", str(repo),
                "--queue", "--name", "w902") == 1
    assert "already exists under the waves root" in capsys.readouterr().out
    assert (wave.run_dir("w902") / "tasks.json").read_bytes() == before


def test_a_refusal_is_said_on_stderr_too(repo, tmp_path, capsys):
    """A refusal reaches a person who reads stderr: the JSON stays on stdout
    for the orchestrator, the reason is mirrored to stderr. Fails if the
    handler prints the refusal on stdout only (the misuse invariant judges
    stderr)."""
    assert _cli("from-findings", str(tmp_path / "absent.json"),
                "--repo", str(repo)) == 1
    captured = capsys.readouterr()
    assert "cannot read the debrief" in captured.out, captured.out
    assert captured.err.startswith("ERROR: "), captured.err
    assert "cannot read the debrief" in captured.err, captured.err
    assert "Traceback" not in captured.err


# -- 4. a debrief holding a secret-looking string is refused ----------------

def test_a_debrief_holding_a_secret_is_refused(repo, tmp_path, capsys):
    """A credential-shaped string refuses the debrief; nothing is queued.

    Fails if the scan is skipped, and equally if it CLEANS the file and queues
    it: a key reaching a debrief says the pipeline leaks, which is not a typo to
    tidy. The control below is the same debrief without the key.
    """
    d = _debrief(tmp_path, "pi.json",
                 [_finding(excerpt=f"the request used {_SECRET}")])
    assert _cli("from-findings", str(d), "--repo", str(repo), "--queue") == 1
    out = capsys.readouterr().out
    assert "credential-shaped" in out, out
    assert _SECRET not in out, "the refusal repeated the key it refused"
    assert not (repo / "ops" / "queue" / "queue.json").exists()

    # CONTROL: the same finding without the key is queued -- the refusal above
    # is about the key, not about the shape of the file.
    ok = _debrief(tmp_path, "pi-ok.json", [_finding()])
    assert _cli("from-findings", str(ok), "--repo", str(repo)) == 0


def test_an_unset_roster_is_answered_not_raised(repo, tmp_path, capsys, monkeypatch):
    """No roster in the settings is one JSON refusal, not a traceback.

    The roster is a person's statement (``agent.swarm.rework_roster``) and this
    module builds none of its own, so it asks ``rework.roster_or_refuse`` --
    the one existing place that decides. That raises ``RecordError``, which is a
    ``WaveError`` like ``DebriefError`` but NOT a subclass of it, so before the
    translation at that boundary the CLI's own ``except DebriefError`` handler
    missed it and the operator got a stack trace out of a mistyped setting
    instead of the sentence that says what to set.

    Fails if the exception is left untranslated: ``_cli`` then raises
    ``RecordError`` and the ``== 1`` below is never reached.
    """
    from delfin.agent.swarm import rework
    monkeypatch.setattr(wave, "settings",
                        lambda: {k: v for k, v in wave._DEFAULTS.items()
                                 if k != "rework_roster"})
    d = _debrief(tmp_path, "pi.json", [_finding()])
    assert _cli("from-findings", str(d), "--repo", str(repo), "--queue") == 1
    out = capsys.readouterr().out
    assert "rework_roster" in out, out
    assert "Traceback" not in out, out
    assert not (repo / "ops" / "queue" / "queue.json").exists()


def test_a_query_string_does_not_reach_the_spec(repo, tmp_path, capsys):
    """A public host name stays; its query string and fragment do not.

    Fails if an excerpt is copied verbatim: a share link's query string is where
    a token ends up.
    """
    d = _debrief(tmp_path, "pi.json", [_finding(
        excerpt="the fetch of https://docs.example.org/a?token=abc123#frag failed")])
    assert _cli("from-findings", str(d), "--repo", str(repo)) == 0
    out = capsys.readouterr().out
    assert "docs.example.org/a" in out
    assert "token=abc123" not in out and "frag" not in out, out


# -- the row a DEBRIEF writes, read by this module ----------------------------

def test_a_debrief_row_keeps_its_evidence_and_its_own_signature(
        repo, tmp_path, capsys):
    """Two findings the debrief kept apart stay two, with their evidence.

    ``debrief.build_findings`` writes ``tools`` (a list), ``evidence`` and its
    own ``signature``; this module read ``tool``, ``code`` and ``excerpt`` --
    keys the debrief never writes. So every group arrived with no tool, no
    refusal code and no quote, and two findings that differ only in the tool
    collapsed into ONE package whose count was their sum: the second was then
    never queued, because dedupe keys on that same collapsed signature.

    Fails on the collapse (2 packages became 1) and on the lost evidence (the
    brief's "tool:" and "DELFIN's own words" lines never appear).
    """
    rows = [
        {"kind": "repeat_approval", "count": 2, "gate": "other",
         "signature": "repeat_approval|other|bash|curl",
         "tools": ["bash"], "target": "curl x", "turns": [], "lines": [],
         "evidence": "the same curl was approved twice in one turn",
         "suggestion": "a repeated approval is asked once"},
        {"kind": "repeat_approval", "count": 2, "gate": "other",
         "signature": "repeat_approval|other|write_file|",
         "tools": ["write_file"], "target": "", "turns": [], "lines": [],
         "evidence": "the same write was approved twice in one turn",
         "suggestion": "a repeated approval is asked once"},
    ]
    d = _debrief(tmp_path, "pi.json", rows)
    assert _cli("from-findings", str(d), "--repo", str(repo)) == 0
    spec = json.loads(capsys.readouterr().out)
    assert len(spec["packages"]) == 2, spec["packages"]
    bodies = "\n".join(p["body"] for p in spec["packages"])
    assert "tool: bash" in bodies, bodies
    assert "tool: write_file" in bodies, bodies
    assert "DELFIN's own words" in bodies, bodies
    assert "approved twice" in bodies, bodies


def test_a_staged_wave_is_seen_even_with_the_seen_file_wiped(
        repo, tmp_path, capsys):
    """The dedupe backstop reads the STAGED marker under the waves root.

    With ``findings_seen.json`` lost, the marker of the staged run still
    names the signature. Fails if the markers are not read: the second
    ``--queue`` succeeds and the same finding is staged twice.
    """
    from delfin.agent.swarm import findings as F
    d = _debrief(tmp_path, "pi.json", [_finding()])
    assert _cli("from-findings", str(d), "--repo", str(repo), "--queue",
                "--name", "run-a") == 0
    capsys.readouterr()
    assert F.staged_signatures(), "a staged marker has no signature"
    (repo / "ops" / "queue" / "findings_seen.json").unlink()
    assert _cli("from-findings", str(d), "--repo", str(repo), "--queue",
                "--name", "run-b") == 1
    out = capsys.readouterr().out
    assert "a staged wave" in out, out
    assert not wave.run_dir("run-b").exists()


def test_a_spec_in_the_operators_queue_is_still_seen(repo, tmp_path, capsys):
    """A signature in a spec the operator's queue names is not staged again
    (``queued_signatures``): this module no longer writes that queue, but a
    person's hand-written entry is still an "already asked for"."""
    from delfin.agent.swarm import findings as F
    f = _finding()
    sig = F.signature(f)
    q = repo / "ops" / "queue"
    (q / "hand-spec.json").write_text(json.dumps({"findings": [sig]}))
    (q / "queue.json").write_text(json.dumps(
        {"entries": [{"name": "hand", "spec": "hand-spec.json",
                      "state": "queued", "when": ["merged:1"]}]}))
    d = _debrief(tmp_path, "pi.json", [f])
    assert _cli("from-findings", str(d), "--repo", str(repo), "--queue",
                "--name", "run-c") == 1
    assert "a queued wave spec" in capsys.readouterr().out


def test_a_run_name_that_is_a_path_is_refused(repo, tmp_path, capsys):
    """``--name`` becomes a run directory under the waves root: it must BE a name.

    ``wave.run_dir`` has always refused a run name that is not letters,
    digits, ``.``, ``_`` and ``-``; the queue verb joined its ``--name`` into
    a path with no check at all, so ``--name ../x`` wrote outside the queue
    directory. The container here is the queue directory, checked by listing
    it -- a refusal that leaves a file behind is not a refusal.
    """
    d = _debrief(tmp_path, "pi.json", [_finding()])
    queue = repo / "ops" / "queue"
    for bad in ("../../escaped", "/tmp/escaped-spec-probe", "a/b"):
        assert _cli("from-findings", str(d), "--repo", str(repo), "--queue",
                    "--name", bad) == 1, bad
        out = capsys.readouterr().out
        assert "run name is" in out, out
    # Nothing was written anywhere near the queue, and nothing above it.
    assert sorted(p.name for p in queue.iterdir()) == [], \
        sorted(p.name for p in queue.iterdir())
    assert not (repo / "escaped-spec.json").exists()
    assert not wave.root().exists() or not any(wave.root().iterdir())


def test_a_run_name_of_a_prs_rework_wave_is_refused(repo, tmp_path, capsys):
    """A findings wave may not take a PR's rework run name.

    ``swarm wave approve 1042`` names ``rework-1042``, and the tick's rework
    staging writes into ``rework-<pr>`` (``exist_ok``). Fails if ``--name
    rework-1042`` stages (approving PR 1042's rework would approve the
    findings wave, and the tick would overwrite its task file) or if
    ``--name 1042`` stages (a run ``approve`` can never name).
    """
    d = _debrief(tmp_path, "pi.json", [_finding()])
    for bad in ("rework-1042", "1042"):
        assert _cli("from-findings", str(d), "--repo", str(repo), "--queue",
                    "--name", bad) == 1, bad
        assert "rework wave" in capsys.readouterr().out
        assert not wave.run_dir(bad).exists(), bad
    assert _cli("from-findings", str(d), "--repo", str(repo), "--queue",
                "--name", "rework-notes") == 0


def test_a_package_brief_names_no_pr_and_carries_the_target(repo, tmp_path,
                                                            capsys):
    """A finding has no PR: its brief must not say "REWORK of draft PR" nor
    "keep the PR's scope" (the rework preamble), must carry where the finding
    was met (redacted), and must not print "in 0 file(s)" for a debrief row
    that names no file.

    Fails on the reused rework preamble, on a lost target, on an unredacted
    home path in the target, and on the zero-file sighting line.
    """
    rows = [{"kind": "repeat_refusal", "count": 3, "gate": "sandbox",
             "signature": "repeat_refusal|sandbox|read_file|x",
             "tools": ["read_file"],
             "target": "/home/someone-else/notes/diagnosis.txt",
             "turns": [], "lines": [],
             "evidence": "the same read was refused three times",
             "suggestion": "a refused read is not retried unchanged"}]
    d = _debrief(tmp_path, "pi.json", rows)
    assert _cli("from-findings", str(d), "--repo", str(repo)) == 0
    spec = json.loads(capsys.readouterr().out)
    body = spec["packages"][0]["body"]
    assert body.startswith("FINDING from a session debrief"), body[:200]
    assert "REWORK of draft PR" not in body and "PR's scope" not in body, body
    assert "It was met on: " in body, body
    assert "someone-else" not in body and "diagnosis" not in body, body
    assert "in 0 file(s)" not in body, body
