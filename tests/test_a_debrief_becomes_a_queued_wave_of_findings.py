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
def _roster_and_families(monkeypatch):
    """The operator's roster, in a temporary setting, and its families."""
    from delfin.agent.swarm import rework
    monkeypatch.setattr(rework.land, "MODEL_FAMILY",
                        dict(rework.land.MODEL_FAMILY, **_FAMILIES))
    monkeypatch.setattr(wave, "settings",
                        lambda: dict(wave._DEFAULTS, rework_roster=_ROSTER,
                                     waves_root=str(Path(os.environ.get(
                                         "PYTEST_TMPDIR", "/tmp")) / "wff-waves"),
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

def test_queue_appends_an_entry_and_records_the_signatures(repo, tmp_path, capsys):
    """``--queue`` writes the spec, the entry and the seen file.

    Fails if the entry is not appended, if the spec it names is absent, or if
    the signature is not recorded -- a second run would then re-queue it.
    """
    d = _debrief(tmp_path, "pi.json", [_finding()])
    assert _cli("from-findings", str(d), "--repo", str(repo),
                "--queue", "--name", "w900") == 0
    out = json.loads(capsys.readouterr().out)
    assert out["queued"] is True and out["name"] == "w900"
    qdir = repo / "ops" / "queue"
    spec = json.loads((qdir / "w900-spec.json").read_text())
    assert spec["packages"] and spec["arms"] and spec["reviewer"] and spec["lander"]
    assert spec["base"] == "origin/main"
    entry = json.loads((qdir / "queue.json").read_text())["entries"][0]
    assert entry == {"name": "w900", "when": [], "owner": "swarm",
                     "why": spec["why"], "spec": "w900-spec.json",
                     "state": "queued"}
    seen = json.loads((qdir / "findings_seen.json").read_text())["signatures"]
    assert seen == spec["findings"]
    # The second run finds its own signature and queues nothing new.
    assert _cli("from-findings", str(d), "--repo", str(repo),
                "--queue", "--name", "w901") == 1
    assert "nothing left to queue" in capsys.readouterr().out
    assert len(json.loads((qdir / "queue.json").read_text())["entries"]) == 1


def test_the_same_name_is_refused_rather_than_queued_twice(repo, tmp_path, capsys):
    """A second entry of one name is refused: the tick would start it twice.

    Fails if enqueue appends unconditionally.
    """
    a = _debrief(tmp_path, "pi-a.json", [_finding()])
    b = _debrief(tmp_path, "pi-b.json", [_finding(kind="another refusal",
                                                  code="other")])
    assert _cli("from-findings", str(a), "--repo", str(repo),
                "--queue", "--name", "w902") == 0
    capsys.readouterr()
    assert _cli("from-findings", str(b), "--repo", str(repo),
                "--queue", "--name", "w902") == 1
    assert "already holds an entry named" in capsys.readouterr().out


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


def test_a_queued_spec_is_seen_even_with_the_seen_file_wiped(
        repo, tmp_path, capsys):
    """The dedupe backstop reads the SPEC a queue entry names.

    ``queue_entry`` holds ``{name, when, why, owner, spec, state}`` -- the
    signature is in the spec file, never in the entry, so grepping the entry
    matched nothing and ``queued_signatures`` answered an empty set while a
    wave sat queued. With ``findings_seen.json`` lost (the case the docstring
    names as the reason this backstop exists) every signature re-queued.

    Fails if the spec file is not read: the second ``--queue`` succeeds and
    the same finding is queued twice.
    """
    from delfin.agent.swarm import findings as F
    d = _debrief(tmp_path, "pi.json", [_finding()])
    assert _cli("from-findings", str(d), "--repo", str(repo), "--queue",
                "--name", "run-a") == 0
    capsys.readouterr()
    spec_path = repo / "ops" / "queue" / "run-a-spec.json"
    assert spec_path.is_file(), sorted((repo / "ops" / "queue").iterdir())
    # The signature is in the spec, not in the entry.
    assert F._SIG_TOKEN.findall(spec_path.read_text()), "no sig in the spec"
    assert F.queued_signatures(repo), "a queued spec has no signature"
    # The seen file -- the other dedupe path -- is gone.
    (repo / "ops" / "queue" / "findings_seen.json").unlink()
    assert _cli("from-findings", str(d), "--repo", str(repo), "--queue",
                "--name", "run-b") == 1
    out = capsys.readouterr().out
    assert "already named" in out, out
    assert not (repo / "ops" / "queue" / "run-b-spec.json").exists()


def test_a_run_name_that_is_a_path_is_refused(repo, tmp_path, capsys):
    """``--name`` becomes ``ops/queue/<name>-spec.json``: it must BE a name.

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
