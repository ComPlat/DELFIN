"""Audit 13: a review verdict is durably recorded, or the landing refuses.

The defect: ``land.py`` appended the review record to ``review_log.jsonl``
inside ``except Exception: pass``. A verdict that could not be recorded simply
did not exist -- while the landing proceeded as though a review had been held.
The row a person reads to ask "what did the review of this branch say?"
(``swarm.inspect._verdict``) was silently missing.

The fix: a writer outside the protected module,
``delfin.agent.swarm.review_record.record_review_verdict``. It never raises and
never swallows; it returns ``Recorded(ok, cause, detail)`` with a ``cause`` from
ONE closed vocabulary in friction's ``kind:code`` grammar, and it attaches a
``cause`` to the record and to every finding. The call site in the protected
``land.py`` is delivered as ``tests/fixtures/land_call_site.patch``; the
product-entry-point tests below apply that patch to a copy of the module and
drive ``land.main([...])`` through it (the file is protected, so it cannot be
edited in place here).

Red on origin/main: the whole file -- ``delfin.agent.swarm.review_record`` and
the patch fixture do not exist there. Controls that must pass on base AND
branch are the two named test_CONTROL_* at the end.
"""

from __future__ import annotations

import errno
import importlib.util
import json
import os
import shutil
import socket
import subprocess
import sys
import time
from pathlib import Path

import pytest

def _rr():
    """The bundle-added module, imported when a test runs, not at collection.

    On origin/main ``delfin.agent.swarm.review_record`` does not exist; a
    module-level import makes this whole file a collection error there, and
    the land duty then records the base run as NOT MEASURED instead of each
    case red on its own terms (same convention as
    tests/test_the_swarm_finds_its_own_weaknesses_and_drafts_a_wave_for_each.py).
    """
    from delfin.agent.swarm import review_record

    return review_record



REPO_ROOT = Path(__file__).resolve().parent.parent
PATCH = REPO_ROOT / "tests" / "fixtures" / "land_call_site.patch"
LAND_PY = REPO_ROOT / "delfin" / "agent" / "swarm" / "land.py"
BUDGET = REPO_ROOT / "tests" / "fixtures" / "module_size_budget.txt"


def _land_ceiling() -> int:
    """land.py's line ceiling from the repository's own size ratchet.

    Read from the fixture rather than restated, so the proof tests the rule
    the suite enforces (never above the ceiling, never grown by the patch)
    instead of one snapshot of main's line count.
    """
    for row in BUDGET.read_text(encoding="utf-8").splitlines():
        parts = row.split("\t")
        if len(parts) == 3 and parts[0] == "module" and parts[2] == "delfin/agent/swarm/land.py":
            return int(parts[1])
    raise AssertionError(f"no land.py row in {BUDGET}")

DIFF_MARK = "a_sentinel_line_only_the_diff_has"
BRIEF_MARK = "a_sentinel_line_only_the_brief_has"
# Three families so that excluding the author's still leaves a calibrated PAIR
# (with two, no pair can form and every test would measure that refusal).
ROSTER = ("kit.model-a", "kit.model-b", "kit.model-c")


def _known_families(monkeypatch, module):
    """Give the synthetic roster real family tags.

    ``land.MODEL_FAMILY`` is a static table of real model ids; my synthetic
    ids are not in it, so ``model_family`` would answer "" and the gate would
    refuse with "no independent reviewer" before any review. Mapping the
    synthetic ids to three distinct families is test INPUT setup, not a stub
    of any behaviour under test.
    """
    families = {ROSTER[0]: "fam-a", ROSTER[1]: "fam-b", ROSTER[2]: "fam-c"}
    monkeypatch.setattr(module, "model_family", lambda m: families.get(m, ""))

BOTH_REFUSE_JSON = json.dumps({
    "verdict": "refuse",
    "findings": [{"file": "tests/test_new.py", "line": 1,
                  "claim": f"the added line introduces {DIFF_MARK} untested",
                  "why_it_matters": "the sentinel is unexplained"}],
    "notes": ["", ""]})
BOTH_PASS_JSON = json.dumps({"verdict": "pass", "findings": [],
                             "notes": ["", ""]})


def _git(*args, cwd):
    r = subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout


def _no_push(monkeypatch, module):
    """Any push or forge call fails the test instead of happening."""
    real = module.sh

    def guard(args, cwd=None, timeout=1800):
        if "push" in args or args[0] == "gh":
            raise AssertionError("the gate let a push/gh call through: " + " ".join(args))
        return real(args, cwd=cwd, timeout=timeout)

    monkeypatch.setattr(module, "sh", guard)


def _calibrate(module, monkeypatch, review_calibration):
    """Write a passing calibration cache the way ``land.calibrate`` writes it:
    one record per model and one per cross-family pair."""
    from delfin.agent.swarm import land as real_land
    digest = real_land.corpus_digest()  # the real instrument, read from the real package
    rec = {"ts": time.time(), "iso": "2026-12-14T00:00:00+0000",
           "corpus_digest": digest, "passed": True, "cases": []}
    bounds = {"n": 9, "decided": 5, "wrong": 0, "wrong_cases": [],
              "abstained": 4, "abstained_split": 3, "abstained_no_answer": 1,
              "agreed_pass": 4, "agreed_refuse": 1,
              "correct_when_agreed_at_least": 0.549}
    cache = {m: dict(rec) for m in ROSTER}
    for i, a in enumerate(ROSTER):
        for b in ROSTER[i + 1:]:
            if module.model_family(a) == module.model_family(b):
                continue
            cache[module.pair_calibration_key(a, b)] = dict(
                rec, models=sorted((a, b)), bounds=bounds)
    review_calibration.write_text(json.dumps(cache, indent=1), encoding="utf-8")


def _script_review(module, monkeypatch, answer):
    """Script kit_chat: calibration probes and reviews both answer."""
    sent: list[list[dict]] = []

    def fake_kit_chat(model, messages, timeout=None):
        sent.append(messages)
        return answer

    monkeypatch.setattr(module, "kit_chat", fake_kit_chat)
    return sent


def _make_wave(tmp_path, monkeypatch):
    """One waves root, one member branch whose worktree wrote scratch/PR.md."""
    from delfin.agent.swarm import land as pr_bot

    wt = tmp_path / "tree"
    wt.mkdir()
    _git("init", "-q", "-b", "main", cwd=wt)
    _git("config", "user.email", "tester@example.org", cwd=wt)
    _git("config", "user.name", "tester", cwd=wt)
    (wt / "README").write_text("base\n", encoding="utf-8")
    _git("add", "README", cwd=wt)
    _git("commit", "-qm", "base", cwd=wt)
    # The base as land() resolves it: a configured remote whose fetched tip
    # is the base commit, in the repository the run's state names.
    _git("init", "-q", "--bare", str(tmp_path / "origin.git"), cwd=tmp_path)
    _git("remote", "add", "origin", str(tmp_path / "origin.git"), cwd=wt)
    _git("push", "-q", "origin", "main", cwd=wt)
    _git("fetch", "-q", "origin", cwd=wt)
    (wt / "tests").mkdir()
    (wt / "tests" / "test_new.py").write_text(
        f"# {DIFF_MARK}\ndef test_x():\n    assert True\n", encoding="utf-8")
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "add a test", cwd=wt)

    (wt / "scratch").mkdir()
    (wt / "scratch" / "PR.md").write_text(
        f"# make the review verdict durable\n\nbody {BRIEF_MARK}\n", encoding="utf-8")

    log_file = tmp_path / "m1.log"
    log_file.write_text("", encoding="utf-8")
    state = {"repo": str(wt), "agents": {"m1": {
        "worktree": str(wt), "log": str(log_file), "branch": "wave/w1/m1",
        "task": {"id": "m1", "model": ROSTER[0],
                 "brief": f"PACKAGE a13 -- {BRIEF_MARK}\n"}}}}
    (tmp_path / "w1").mkdir()
    (tmp_path / "w1" / "state.json").write_text(json.dumps(state), encoding="utf-8")

    monkeypatch.setattr(pr_bot, "ROOT", tmp_path)
    monkeypatch.setattr(pr_bot, "identity_email", lambda: "tester@example.org")
    monkeypatch.setattr(pr_bot, "kit_reviewer_models", lambda: ROSTER)
    _known_families(monkeypatch, pr_bot)
    review_log = tmp_path / "review_log.jsonl"
    calibration = tmp_path / "calibration.json"
    monkeypatch.setattr(pr_bot, "REVIEW_LOG", review_log)
    monkeypatch.setattr(pr_bot, "REVIEW_CALIBRATION", calibration)
    _calibrate(pr_bot, monkeypatch, calibration)
    return {"root": tmp_path, "wt": wt, "run": "w1", "tid": "m1",
            "agent": state["agents"]["m1"], "review_log": review_log,
            "calibration": calibration, "pr_bot": pr_bot}


@pytest.fixture
def wave(tmp_path, monkeypatch):
    return _make_wave(tmp_path, monkeypatch)


@pytest.fixture
def patched_land(tmp_path):
    """land.py with tests/fixtures/land_call_site.patch applied, loaded as
    ``delfin.agent.swarm.land_patched`` so its relative imports resolve against
    the already-imported real package. The protected file itself is untouched."""
    assert PATCH.is_file(), PATCH
    tree = tmp_path / "patched"
    (tree / "delfin" / "agent" / "swarm").mkdir(parents=True)
    shutil.copy2(LAND_PY, tree / "delfin" / "agent" / "swarm" / "land.py")
    r = subprocess.run(["git", "apply", "-p1", str(PATCH)], cwd=tree,
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    target = tree / "delfin" / "agent" / "swarm" / "land.py"
    # The size ratchet holds after the patch: it is line-neutral, so the file
    # does not grow and stays within the repository's own ceiling.
    before = len(LAND_PY.read_text(encoding="utf-8").splitlines())
    after = len(target.read_text(encoding="utf-8").splitlines())
    assert after == before, (before, after)
    assert after <= _land_ceiling(), (after, _land_ceiling())
    spec = importlib.util.spec_from_file_location(
        "delfin.agent.swarm.land_patched", target)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["delfin.agent.swarm.land_patched"] = mod
    spec.loader.exec_module(mod)
    return mod


def _skip_pre_review_cage(monkeypatch, module, note="cage unavailable here"):
    """Stub ONLY the pre-review ``check`` stage.

    ``land.check`` re-runs the member's own tests inside a bubblewrap cage and
    then parses its PR.md proof table. Neither is what this file proves, and
    bwrap cannot build a namespace inside this container (loopback RTM_NEWADDR
    is denied), so the stage refuses every branch before a reviewer is ever
    asked. Everything this file asserts on -- ``review_gate``, the verdict
    record, ``LANDING.txt``, ``main``'s dispatch -- runs for real; the stub is
    named here so a reader knows exactly what was not measured.
    """
    monkeypatch.setattr(module, "check", lambda wt, base, run="", tid="": (True, note))


def _retarget(mod, monkeypatch, wave):
    monkeypatch.setattr(mod, "ROOT", wave["root"])
    monkeypatch.setattr(mod, "REVIEW_LOG", wave["review_log"])
    monkeypatch.setattr(mod, "REVIEW_CALIBRATION", wave["calibration"])
    monkeypatch.setattr(mod, "identity_email", lambda: "tester@example.org")
    monkeypatch.setattr(mod, "kit_reviewer_models", lambda: ROSTER)
    _known_families(monkeypatch, mod)
    # The patched copy lives in tmp; the corpus it would hash is the same file
    # the real package holds, so use the real digest rather than copying the
    # corpus into the temporary tree.
    from delfin.agent.swarm import land as real_land
    monkeypatch.setattr(mod, "corpus_digest", real_land.corpus_digest)
    _calibrate(mod, monkeypatch, wave["calibration"])
    _skip_pre_review_cage(monkeypatch, mod)
    _no_push(monkeypatch, mod)


# --------------------------------------------------------------------------
# Group 1 -- one closed vocabulary, in friction's grammar, one classifier.
# --------------------------------------------------------------------------

def test_every_cause_the_module_can_emit_is_in_one_closed_list():
    rr = _rr()
    emitted = set(rr._VERDICT_CAUSES.values())
    emitted |= {f"{kind}:{code}" for _, (kind, code) in rr._PLACE_TABLE}
    emitted |= {f"{kind}:{code}" for _, (kind, code) in rr._WRITE_TABLE}
    emitted |= set(rr._ERRNO_CAUSES.values())
    emitted |= {"verdict:unknown", "place:unconfirmed", "place:not_checkable",
                "write:recorded", "write:not_serializable",
                "write:bad_record", "write:verify_failed", "write:io",
                "write:unknown"}
    missing = emitted - rr.CAUSE_SET
    assert not missing, f"codes emitted but not in the closed list: {missing}"
    assert len(rr.CAUSES) == len(rr.CAUSE_SET)  # one list, no duplicates
    for cause in rr.CAUSES:
        assert rr.CAUSE_RE.match(cause), cause


def test_the_vocabulary_reuses_frictions_classifier_not_a_second_one():
    rr = _rr()
    from delfin.agent.swarm.friction import _classify

    # The write and place codes come out of friction's own table walker, so
    # there is one classification mechanism, not two.
    assert _classify(rr._WRITE_TABLE, "Permission denied") == ("write", "permission")
    assert _classify(rr._WRITE_TABLE, "No space left on device") == ("write", "full")
    assert _classify(rr._WRITE_TABLE, "No such file or directory") == ("write", "no_dir")
    kind, code = _classify(rr._PLACE_TABLE,
                           "the diff touches no file named gone.py so nobody can check")
    assert (kind, code) == ("place", "file_not_in_diff")
    kind, code = _classify(rr._PLACE_TABLE, "the branch adds only 3 lines, line 9 is past")
    assert (kind, code) == ("place", "past_end_of_added_file")


# --------------------------------------------------------------------------
# Group 2 -- record or refuse, at the writer itself.
# --------------------------------------------------------------------------

def _sample_record():
    return {"ts": 1.0, "iso": "2026-12-14T00:00:00Z", "run": "w1", "id": "m1",
            "verdict": "refuse", "reviewer": "model-a+model-b", "calls": 4,
            "findings": [{"file": "tests/test_new.py", "line": 1, "claim": "c",
                          "why_it_matters": "w", "place_confirmed": True}],
            "unconfirmed": [{"file": "gone.py", "line": 9, "claim": "c",
                             "why_it_matters": "w", "place_confirmed": False,
                             "why_unconfirmed": "the diff touches no file named gone.py"}],
            "notes": (["note"], ["retry"])}


def test_each_recorded_verdict_leaves_exactly_one_parseable_line(tmp_path):
    rr = _rr()
    log = tmp_path / "review_log.jsonl"
    for i in range(3):
        res = rr.record_review_verdict(_sample_record(), log)
        assert res.ok is True, res
        assert res.cause == "write:recorded"
    lines = log.read_text(encoding="utf-8").splitlines()
    assert len(lines) == 3
    for line in lines:
        row = json.loads(line)
        assert row["cause"] in rr.CAUSE_SET
        for f in row["findings"] + row["unconfirmed"]:
            assert f["cause"] in rr.CAUSE_SET


def test_an_injected_open_failure_refuses_instead_of_vanishing(tmp_path, monkeypatch):
    rr = _rr()
    log = tmp_path / "review_log.jsonl"

    def broken_open(path, flags, *args, **kwargs):
        raise PermissionError(13, "Permission denied")

    monkeypatch.setattr(rr.os, "open", broken_open)
    res = rr.record_review_verdict(_sample_record(), log)
    assert res.ok is False
    assert res.cause == "write:permission"
    assert "Permission denied" in res.detail
    assert not log.exists()  # nothing partial was left behind


def test_a_open_failure_without_errno_still_lands_in_the_closed_list(
        tmp_path, monkeypatch):
    rr = _rr()
    class WeirdOSError(OSError):
        errno = None

    def broken_open(path, flags, *args, **kwargs):
        raise WeirdOSError("Read-only file system")

    monkeypatch.setattr(rr.os, "open", broken_open)
    res = rr.record_review_verdict(_sample_record(), tmp_path / "review_log.jsonl")
    assert (res.ok, res.cause) == (False, "write:read_only")


def test_a_non_regular_log_refuses(tmp_path):
    rr = _rr()
    log = tmp_path / "review_log.jsonl"
    log.mkdir()
    res = rr.record_review_verdict(_sample_record(), log)
    assert (res.ok, res.cause) == (False, "write:not_regular")


def test_a_symlinked_log_refuses_rather_than_writing_elsewhere(tmp_path):
    rr = _rr()
    target = tmp_path / "real.jsonl"
    target.write_text("", encoding="utf-8")
    log = tmp_path / "review_log.jsonl"
    log.symlink_to(target)
    res = rr.record_review_verdict(_sample_record(), log)
    assert (res.ok, res.cause) == (False, "write:symlink")
    assert target.read_text(encoding="utf-8") == ""  # nothing written through the link


def test_an_unserializable_record_refuses_without_touching_the_log(tmp_path):
    rr = _rr()
    log = tmp_path / "review_log.jsonl"
    rec = _sample_record()
    rec["findings"] = [{"file": "README", "line": 2, "claim": lambda: None}]
    res = rr.record_review_verdict(rec, log)
    assert res.ok is False
    assert res.cause == "write:not_serializable"
    assert not log.exists()


def test_a_non_dict_record_refuses_with_a_named_cause(tmp_path):
    rr = _rr()
    res = rr.record_review_verdict([1, 2, 3], tmp_path / "review_log.jsonl")
    assert (res.ok, res.cause) == (False, "write:bad_record")


def test_a_partial_line_left_by_a_crash_is_quarantined_not_concatenated(tmp_path):
    rr = _rr()
    log = tmp_path / "review_log.jsonl"
    log.write_text('{"ts": 1.0, "trunc', encoding="utf-8")  # no trailing newline
    res = rr.record_review_verdict(_sample_record(), log)
    assert res.ok is True, res
    lines = log.read_text(encoding="utf-8").splitlines()
    assert len(lines) == 2                 # the torn row is kept, not merged with
    row = json.loads(lines[1])             # the new one; the new row parses
    assert row["id"] == "m1"
    assert "incomplete" in res.detail


def test_home_paths_do_not_reach_the_log(tmp_path):
    rr = _rr()
    log = tmp_path / "review_log.jsonl"
    rec = _sample_record()
    rec["notes"] = (["/home/alice/x Permission denied"], [])
    rec["findings"][0]["claim"] = "reads /home/alice/secret.pem"
    rr.record_review_verdict(rec, log)
    text = log.read_text(encoding="utf-8")
    assert "alice" not in text
    assert "<home>" in text


def test_a_caller_supplied_cause_is_never_trusted(tmp_path):
    rr = _rr()
    log = tmp_path / "review_log.jsonl"
    rec = _sample_record()
    rec["cause"] = "spoofed:not_in_the_list"
    rr.record_review_verdict(rec, log)
    row = json.loads(log.read_text(encoding="utf-8"))
    assert row["cause"] == "verdict:refuse"


def test_an_unknown_verdict_word_stays_inside_the_list(tmp_path):
    rr = _rr()
    log = tmp_path / "review_log.jsonl"
    rec = _sample_record()
    rec["verdict"] = "something-no-branch-ever-emits"
    assert rr.record_review_verdict(rec, log).ok is True
    row = json.loads(log.read_text(encoding="utf-8"))
    assert row["cause"] == "verdict:unknown"


def test_the_pre_flight_probe_reports_the_same_causes(tmp_path):
    rr = _rr()
    log = tmp_path / "review_log.jsonl"
    assert rr.probe(log).ok is True
    blocker = tmp_path / "blocker"
    blocker.write_text("", encoding="utf-8")
    probed = rr.probe(blocker / "review_log.jsonl")  # parent is a file: ENOTDIR
    assert (probed.ok, probed.cause) == (False, "write:no_dir")
    directory = tmp_path / "dir"
    directory.mkdir()
    assert rr.probe(directory).cause == "write:not_regular"


# --------------------------------------------------------------------------
# Group 3 -- causes derived from the REAL verifier's own output.
# --------------------------------------------------------------------------

def test_causes_are_derived_from_the_real_verified_findings():
    rr = _rr()
    from delfin.agent.swarm.land import verified_findings

    diff = ("diff --git a/README b/README\n"
            "index 111..222 100644\n"
            "--- a/README\n"
            "+++ b/README\n"
            "@@ -1,2 +1,3 @@\n"
            " base\n"
            "+added line one\n"
            " context\n")
    verdict = {"verdict": "refuse", "findings": [
        {"file": "README", "line": 2, "claim": "on an added line",
         "why_it_matters": "w"},                     # inside the hunk
        {"file": "README", "line": 40, "claim": "beyond it",
         "why_it_matters": "w"},                     # outside every hunk
        {"file": "gone.py", "line": 1, "claim": "not in the diff",
         "why_it_matters": "w"},                     # file the diff never touches
    ]}
    reported, held = verified_findings(verdict, diff)
    causes = [rr.finding_cause(f) for f in reported]
    held_causes = [rr.finding_cause(f, held=True) for f in held]
    assert causes == ["place:confirmed", "place:outside_hunk"]
    # The out-of-hunk finding stays REPORTED (with place_confirmed False); only
    # the file the diff never touches is held apart.
    assert held_causes == ["place:file_not_in_diff"]

    prepared = rr.prepare_record({"verdict": "refuse", "findings": reported,
                                 "unconfirmed": held})
    assert prepared["cause"] == "verdict:refuse"
    assert [f["cause"] for f in prepared["findings"]] == causes
    assert [f["cause"] for f in prepared["unconfirmed"]] == held_causes


def test_a_finding_the_tables_cannot_classify_stays_inside_the_list():
    # no file/line/claim -> not checkable; missing hunk confirmation -> outside;
    # a held finding with unrecognised prose -> the unconfirmed fallback.
    rr = _rr()
    assert rr.finding_cause({"place_confirmed": True}) == "place:not_checkable"
    assert rr.finding_cause({"file": "a", "line": 1, "claim": "c",
                             "place_confirmed": False}) == "place:outside_hunk"
    assert rr.finding_cause({"file": "a", "line": 1, "claim": "c",
                             "why_unconfirmed": "an unrecognised reason"},
                            held=True) == "place:unconfirmed"
    assert rr.finding_cause("not a dict") == "place:not_checkable"
    assert rr.record_cause(None) == "verdict:unknown"


# --------------------------------------------------------------------------
# Group 4 -- the product entry point, driven through the shipped patch.
# --------------------------------------------------------------------------

def test_an_injected_open_failure_refuses_the_landing(
        wave, patched_land, monkeypatch, capsys):
    rr = _rr()
    mod = patched_land
    _retarget(mod, monkeypatch, wave)
    sent = _script_review(mod, monkeypatch, BOTH_PASS_JSON)

    # rr.os IS the global os module, so a blind patch would break every file
    # operation in the gate. Inject ONLY the log path, and delegate everything
    # else to the real os.open: the failure must occur exactly where the audit
    # says it does, at the verdict append, and nowhere else.
    real_open = os.open

    def broken_open(path, flags, *a, **k):
        if os.fspath(path) == os.fspath(wave["review_log"]):
            raise PermissionError(13, "Permission denied")
        return real_open(path, flags, *a, **k)

    monkeypatch.setattr(rr.os, "open", broken_open)
    mod.main(["--dry-run", "w1"])
    out = capsys.readouterr().out

    assert sent, "the reviewers were never asked"          # the review really ran
    assert "review passed" in out
    assert "not recorded" in out
    assert "write:permission" in out                       # the closed cause
    landing = wave["wt"] / "scratch" / "LANDING.txt"
    text = landing.read_text(encoding="utf-8")
    assert text.startswith("refused:") and "write:permission" in text
    assert not wave["review_log"].exists()


def test_every_review_gate_call_leaves_one_parseable_line(
        wave, patched_land, monkeypatch, capsys):
    rr = _rr()
    mod = patched_land
    _retarget(mod, monkeypatch, wave)
    # One decision per LANDING (not per call): a landing may ask a reviewer
    # more than once, and all its answers must agree for the verdict to be
    # the one this test intends.
    decision = {"n": 0, "answer": BOTH_REFUSE_JSON}

    def fake_kit_chat(model, messages, timeout=None):
        return decision["answer"]

    def land_once(answer):
        decision["answer"] = answer
        decision["n"] += 1
        mod.main(["--dry-run", "w1"])

    monkeypatch.setattr(mod, "kit_chat", fake_kit_chat)
    land_once(BOTH_REFUSE_JSON)
    land_once(BOTH_PASS_JSON)
    land_once(BOTH_REFUSE_JSON)
    assert decision["n"] == 3

    lines = wave["review_log"].read_text(encoding="utf-8").splitlines()
    assert len(lines) == 3, lines
    for line in lines:
        row = json.loads(line)
        assert row["cause"] in rr.CAUSE_SET
        for key in ("findings", "unconfirmed"):
            for f in row.get(key) or []:
                assert f["cause"] in rr.CAUSE_SET
    assert [json.loads(l)["verdict"] for l in lines] == ["refuse", "pass", "refuse"]


def test_the_shipped_patch_is_minimal_and_targets_only_the_protected_module():
    text = PATCH.read_text(encoding="utf-8")
    touched = {l.split()[3][2:] for l in text.splitlines()
               if l.startswith("diff --git ")}
    assert touched == {"delfin/agent/swarm/land.py"}
    assert "-            try:" in text
    assert "-            except Exception:" in text
    assert "+            wrote = review_record.record_review_verdict(rec, _review_log_path())" in text
    # No second vocabulary or ad-hoc classification inside the protected file:
    # the codes live in review_record.CAUSES and nowhere else.
    assert "write:" not in text and "place:" not in text and "verdict:" not in text
    # The patch must keep land.py inside the size ratchet: it is line-neutral.
    added = sum(1 for l in text.splitlines() if l.startswith("+") and not l.startswith("+++"))
    removed = sum(1 for l in text.splitlines() if l.startswith("-") and not l.startswith("---"))
    base_lines = len(LAND_PY.read_text(encoding="utf-8").splitlines())
    assert added == removed, (added, removed)
    assert base_lines <= _land_ceiling(), (base_lines, _land_ceiling())
    assert base_lines + added - removed <= _land_ceiling(), (base_lines, added, removed)


# --------------------------------------------------------------------------
# Group 5 -- CONTROLS: these must pass on origin/main AND on the branch.
# --------------------------------------------------------------------------

def test_CONTROL_a_refused_review_still_refuses_the_landing(
        wave, monkeypatch, capsys):
    pr_bot = wave["pr_bot"]
    _skip_pre_review_cage(monkeypatch, pr_bot)
    _no_push(monkeypatch, pr_bot)
    _script_review(pr_bot, monkeypatch, BOTH_REFUSE_JSON)
    pr_bot.main(["--dry-run", "w1"])
    out = capsys.readouterr().out
    assert "REFUSED" in out
    landing = (wave["wt"] / "scratch" / "LANDING.txt").read_text(encoding="utf-8")
    assert landing.startswith("refused: independent review refused by BOTH ")


def test_CONTROL_frictions_grammar_and_classifier_are_unchanged():
    from delfin.agent.swarm import friction

    assert friction._classify([], "nothing matches") == ("", "")
    assert friction._classify([(r"x", None)], "x") is None

# --------------------------------------------------------------------------
# The five surviving mutants of the write path: one assertion each.
# --------------------------------------------------------------------------

def test_the_append_flags_include_no_follow_so_a_late_symlink_is_not_edited(
        tmp_path, monkeypatch):
    rr = _rr()
    seen = {}
    real_open = rr.os.open

    def spy(path, flags, *args, **kwargs):
        seen["flags"] = flags
        return real_open(path, flags, *args, **kwargs)

    monkeypatch.setattr(rr.os, "open", spy)
    res = rr.record_review_verdict(_sample_record(), tmp_path / "review_log.jsonl")
    assert res.ok is True
    assert hasattr(rr.os, "O_NOFOLLOW")
    assert seen["flags"] & rr.os.O_NOFOLLOW   # a swap-in after _leading_prefix is refused
    assert not (seen["flags"] & rr.os.O_TRUNC)


def test_the_probe_flags_include_no_follow_too(tmp_path, monkeypatch):
    rr = _rr()
    seen = {}
    real_open = rr.os.open

    def spy(path, flags, *args, **kwargs):
        seen["flags"] = flags
        return real_open(path, flags, *args, **kwargs)

    monkeypatch.setattr(rr.os, "open", spy)
    assert rr.probe(tmp_path / "review_log.jsonl").ok is True
    assert seen["flags"] & rr.os.O_NOFOLLOW


def test_fsync_is_called_only_when_asked(tmp_path, monkeypatch):
    rr = _rr()
    called = {"n": 0}
    real_fsync = rr.os.fsync

    def spy(fd):
        called["n"] += 1
        return real_fsync(fd)

    monkeypatch.setattr(rr.os, "fsync", spy)
    assert rr.record_review_verdict(_sample_record(), tmp_path / "a.jsonl").ok is True
    assert called["n"] == 1
    assert rr.record_review_verdict(_sample_record(), tmp_path / "b.jsonl",
                                    fsync=False).ok is True
    assert called["n"] == 1


def test_verify_is_skipped_only_when_the_caller_asks(tmp_path, monkeypatch):
    rr = _rr()
    def always_bad(target, nbytes):
        return OSError(errno.EIO, "read-back fails")

    monkeypatch.setattr(rr, "_verify_last_line", always_bad)
    res = rr.record_review_verdict(_sample_record(), tmp_path / "a.jsonl")
    assert (res.ok, res.cause) == (False, "write:verify_failed")
    res2 = rr.record_review_verdict(_sample_record(), tmp_path / "b.jsonl", verify=False)
    assert res2.ok is True


def test_a_socket_at_the_log_path_is_refused_as_not_regular_not_io(
        tmp_path, monkeypatch):
    rr = _rr()
    # AF_UNIX paths are limited to ~107 bytes, so bind a relative name inside
    # the temp dir instead of the absolute tmp_path.
    monkeypatch.chdir(tmp_path)
    sock = socket.socket(socket.AF_UNIX)
    try:
        sock.bind("review_log.jsonl")
        res = rr.record_review_verdict(_sample_record(), Path("review_log.jsonl"))
    finally:
        sock.close()
    assert (res.ok, res.cause) == (False, "write:not_regular")
