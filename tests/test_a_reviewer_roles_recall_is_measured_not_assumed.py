"""A reviewer role's recall is measured, and an insufficient sample says so.

Foundation gate H3 asks whether the four zz-rev reviewers reach 90 % recall on
real defects.  ``land --calibrate`` scores a model as ONE reviewer, under the
brief stored beside each case; it cannot answer H3, because the wave runs four
roles with four different instructions.  ``review_recall`` puts each corpus
case to a model under ``compose.reviewer_brief(role)`` -- the same text the
wave itself hands that role -- and decides per role.

The properties this file holds, and the input that would break each:

* the brief actually sent is the ROLE's brief from the compose path, not the
  case's own stored brief.  Breaks if ``review_for_role`` forwards the wrong
  text: the fake records what it was asked, and the assertion names it.
* a perfect sweep of the shipped corpus does NOT meet 90 %, because a perfect
  12/12 bounds the true rate at 77.9 %.  Breaks if ``decide`` reads the point
  estimate instead of the bound, or drops the sample-size rule.
* a missed case is reported as a MISS, distinctly from a too-small sample.
  Breaks if the two failure modes collapse into one "False".
* one unusable answer is not scored as a wrong judgement but still blocks the
  threshold, which is ``calibration_bounds``' existing contract, reused.
* the cost figure says it is an estimate and carries its basis.  Breaks if a
  report could quote a token count that looks measured.

The model is never called: ``ask`` is the seam the live path also goes
through, and the fake answers with the shape ``land.review_diff`` returns.
Nothing here binds to the host, and nothing writes real calibration state.
"""

from __future__ import annotations

import pytest

from delfin.agent import cli_swarm
from delfin.agent.swarm import compose, land


class _Recall:
    """``review_recall``, imported on first use.

    A module-scope import of it makes this file UNCOLLECTABLE on the base,
    where the module does not exist: pytest reports one import error, exits 4,
    and none of the other tests here is collected -- the land gate then has no
    verdict for the file at all instead of a red case per test. Importing on
    access keeps every test collectable, so each fails on the base with the
    reason it names.
    """

    def _module(self):
        from delfin.agent.swarm import review_recall

        return review_recall

    def __getattr__(self, name):
        return getattr(self._module(), name)

    def __setattr__(self, name, value):
        setattr(self._module(), name, value)


review_recall = _Recall()


def _fake(caught_files, *, verdict=None, calls=1):
    """An ``ask`` that refuses about ``caught_files`` and records its prompts."""
    seen = []

    def ask(model, diff, brief):
        seen.append({"model": model, "diff": diff, "brief": brief})
        v = verdict or ("refuse" if caught_files else "pass")
        findings = [{"file": f, "line": 1, "claim": "a defect",
                     "why_it_matters": "it matters"} for f in caught_files]
        return {"verdict": v, "findings": findings, "notes": [], "calls": calls}

    ask.seen = seen
    return ask


def _one_case(role="behaviour"):
    """A single-case result: the population is stated, never assumed."""
    case = land.corpus_cases()[0]
    rows = [{"case": case["id"], "expect": case["expect"],
             "verdict": "refuse", "ok": True, "counted": True}]
    return review_recall.decide(role, rows)


def test_the_role_brief_is_the_one_compose_hands_that_role(tmp_path):
    """The text sent is the ROLE's brief, built by the compose path.

    Driven through ``measure`` -- the loop the verb runs -- so the claim is
    about what a measurement actually sends, not about a helper.
    """
    base = "0" * 40
    ask = _fake({"delfin/agent/honesty_scan.py"})
    (tmp_path / "a.diff").write_text("a diff\n")
    cases = [{"id": "c1", "expect": "pass",
              "diff": str(tmp_path / "a.diff"), "base_sha": base,
              "expect_files": [], "expect_claim": []}]
    review_recall.measure("alias-test", ask=ask, model_roles=["tests"],
                          cases=cases)
    sent = ask.seen[0]["brief"]
    assert sent == compose.reviewer_brief(
        "tests", run=f"recall-{base[:12]}", land_ref=f"recall-{base[:12]}",
        base=base)
    # And it is that role: the focus text, not another role's.
    assert "Every new or changed test must be able to fail" in sent
    assert "Nothing that worked before may work worse" not in sent


def test_a_role_the_wave_does_not_run_is_refused_not_scored():
    """An unknown role raises rather than being measured as something else."""
    with pytest.raises(compose.wave.WaveError):
        review_recall.measure("m", ask=_fake(set()), model_roles=["no-such-role"],
                              cases=[{"id": "c1", "expect": "pass",
                                      "base_sha": "0" * 40}])


def test_a_perfect_sweep_of_a_small_corpus_does_not_meet_the_threshold():
    """The sample size is the measurement: 1/1 is 100 % and establishes nothing."""
    dec = _one_case()
    assert dec["meets"] is False
    assert "needed to establish" in dec["reason"]
    # min_scored is derived from the product's own bound, not written down.
    assert review_recall.min_scored() == 29
    assert land.one_sided_bounds(12, 12)["lower"] < review_recall.THRESHOLD


def test_a_small_sample_that_was_all_MISSED_says_missed_not_perfect_sweep():
    """The branch that matters: a miss is reported as a miss at ANY sample size.

    Found by scoring the real defects with a fake that catches nothing: the
    reason said "a perfect sweep of 21 bounds the catch rate at 0.0 %" -- the
    sample-size branch fired on a 0/21 run and called it perfect. The input that
    breaks it is exactly this: every case missed, n below the minimum.
    """
    rows = [{"case": f"c{i}", "expect": "refuse", "verdict": "pass",
             "ok": False, "counted": True} for i in range(21)]
    dec = review_recall.decide("behaviour", rows)
    assert dec["meets"] is False
    assert dec["ok"] == 0
    assert "missed 21 of 21" in dec["reason"]
    assert "perfect sweep" not in dec["reason"].split(";")[0]
    # It still says the sample was too small -- as a second fact, not instead.
    assert "29 positive cases are needed" in dec["reason"]


def test_a_large_enough_corpus_all_caught_meets_the_threshold():
    """The positive control: at the derived size, all-caught clears 90 %."""
    n = review_recall.min_scored()
    rows = [{"case": f"c{i}", "expect": "refuse", "verdict": "refuse",
             "ok": True, "counted": True} for i in range(n)]
    dec = review_recall.decide("behaviour", rows)
    assert dec["meets"] is True
    assert dec["ok"] == n == dec["scored"]


def test_a_missed_case_is_reported_as_a_miss_not_as_a_small_sample():
    """Two failure modes, named differently: only one is about the reviewer."""
    n = review_recall.min_scored()
    rows = [{"case": f"c{i}", "expect": "refuse", "verdict": "refuse",
             "ok": i != 0, "counted": True} for i in range(n)]
    dec = review_recall.decide("behaviour", rows)
    assert dec["meets"] is False
    assert "missed 1 of" in dec["reason"]
    assert "needed to establish" not in dec["reason"]
    assert dec["ok"] == n - 1


def test_an_unusable_answer_blocks_the_threshold_without_counting_as_wrong():
    """An unanswered case is not a wrong judgement, and still blocks the pass."""
    n = review_recall.min_scored()
    rows = [{"case": f"c{i}", "expect": "refuse", "verdict": "refuse",
             "ok": True, "counted": True} for i in range(n)]
    rows[0] = {"case": "c0", "expect": "refuse", "verdict": "unusable",
               "ok": False, "counted": True}
    dec = review_recall.decide("behaviour", rows)
    assert dec["meets"] is False
    assert dec["bounds"]["not_measured"]["n"] == 1
    # Scored count is the answered ones, so the rate is not diluted.
    assert dec["scored"] == n - 1


def test_the_cost_figure_names_itself_an_estimate():
    """A number a report might quote has to carry its basis."""
    est = review_recall.cost_estimate(["a diff" * 100], ["a brief" * 50])
    assert est["calls"] == land.REVIEW_ATTEMPTS
    assert "estimate" in est["basis"]
    assert est["total_tokens"] > 0


def test_the_cost_figure_reuses_the_product_token_estimate():
    """One estimator, one completion budget: a quoted number is the sent one.

    The base divided characters by four and assumed a 400-token answer, so for
    a reasoning model that spends DELFIN_REVIEW_MAX_TOKENS before writing
    anything, the "cost" of a run was off by more than an order of magnitude.
    """
    from delfin.agent import prompt_loader

    diff, brief = "x" * 4_001, "y" * 800
    est = review_recall.cost_estimate([diff], [brief])
    want_prompt = (prompt_loader.estimate_tokens(diff)
                   + prompt_loader.estimate_tokens(brief))
    assert est["prompt_tokens_total"] == want_prompt
    # The completion budget is the one kit_chat sends, times the attempts
    # review_diff may make -- not a guessed 400.
    assert est["answer_tokens_per_call"] == land.REVIEW_MAX_TOKENS
    assert est["calls"] == land.REVIEW_ATTEMPTS
    assert est["total_tokens"] == want_prompt + land.REVIEW_ATTEMPTS * land.REVIEW_MAX_TOKENS


def test_measure_runs_every_role_and_records_per_role(tmp_path, monkeypatch):
    """Through the product path: every role measured, stored under its own key.

    Drives ``land``'s real read/write of the calibration file (pointed at a
    temporary path) rather than a store of this module's own -- there is one.
    """
    monkeypatch.setattr(land, "REVIEW_CALIBRATION", tmp_path / "cal.json")
    ask = _fake({"delfin/agent/honesty_scan.py"})
    result = review_recall.measure("alias-test", ask=ask)
    assert set(result["roles"]) == set(review_recall.roles())
    assert len(ask.seen) == len(result["corpus_cases"]) * len(review_recall.roles())
    review_recall.record(result)
    stored = land._read_calibration()
    rec = stored[review_recall.roles_key("alias-test")]
    assert rec["roles"]["tests"]["scored"] == result["roles"]["tests"]["scored"]


def test_a_stored_role_result_survives_a_pooled_calibration(tmp_path, monkeypatch):
    """A pooled ``calibrate`` writes ``cache[model]`` whole; the roles must not go.

    The base stored them under ``cache[model]`` too, so the next calibration of
    that model replaced the whole record and every role vanished from the store
    without a word. The input that breaks it is one pooled calibration run
    after a per-role one.
    """
    monkeypatch.setattr(land, "REVIEW_CALIBRATION", tmp_path / "cal.json")
    ask = _fake({"delfin/agent/honesty_scan.py"})
    review_recall.record(review_recall.measure("alias-test", ask=ask,
                                               model_roles=["tests"]))
    assert review_recall.roles_key("alias-test") in land._read_calibration()

    def fake_chat(model, messages, timeout=None):
        return '{"verdict": "pass", "findings": []}'

    monkeypatch.setattr(land, "kit_chat", fake_chat)
    land.calibrate(["alias-test"], out=lambda *a: None)
    after = land._read_calibration()
    assert "alias-test" in after, "the pooled record was not written"
    assert review_recall.roles_key("alias-test") in after, (
        "a pooled calibration erased the per-role result")
    assert after[review_recall.roles_key("alias-test")]["roles"]["tests"][
        "scored"] >= 0


def test_the_cli_verb_reaches_the_module(monkeypatch, capsys):
    """``delfin-agent swarm recall`` is a real entry point, not a mention.

    ``--check`` is passed explicitly because the scorer is opt-in: the verb
    forwards the flag it was given and does not synthesize one, which is what
    keeps a bare invocation bare. This test's claim is dispatch, not the flag
    default (``test_recall_dispatch_without_flags_sends_only_models`` holds it).
    """
    called = {}

    def fake_main(argv):
        called["argv"] = argv
        return 0

    # The module itself, not the lazy proxy: pytest 9.2 records a proxied
    # attribute as absent and then deletes it on undo, which left fake_main
    # in the module for every later test of the shard.
    monkeypatch.setattr(review_recall._module(), "main", fake_main)
    # It sits beside `land` under `wave`, so the words after "swarm" are these.
    rc = cli_swarm.main(["wave", "recall", "--check", "alias-a", "alias-b"])
    assert rc == 0
    assert called["argv"] == ["--check", "alias-a", "alias-b"]


def test_the_cli_verb_without_a_model_does_not_measure_anything():
    """No model id is an error, not a silent measurement of nobody.

    Reached through the product entry point (``cli_swarm.main``), which is the
    path a person's ``delfin-agent swarm wave recall`` takes. The exit code is
    the claim and it needs no capture: 2 is the product's refusal, and a verb
    that fell through to a bare import or a TypeError cannot return it.
    """
    assert cli_swarm.main(["wave", "recall", "--check"]) == 2


def test_no_home_path_in_what_this_adds():
    """The module carries no home path (repo invariant: no site data)."""
    import delfin.agent.swarm.review_recall as mod
    text = open(mod.__file__, encoding="utf-8").read()
    assert "/home/" not in text
    assert "~/" not in text


def test_an_external_corpus_loads_and_scores_through_the_same_path(tmp_path):
    """``--corpus DIR`` reaches measure(): one scorer, two populations.

    Built from a diff written HERE, in the shape a real one has, so the test
    binds to nothing the machine happens to hold: it passed on the arm and
    failed on the merge only because ``git show HEAD`` prints no diff for a
    merge commit, which is live repository state, not a property of the code.
    An external corpus that would load as empty must REFUSE -- an empty
    population scores every role at 0/0 and reads as "nothing failed".
    """
    import json
    from pathlib import Path

    diff = (
        "diff --git a/delfin/agent/swarm/review_recall.py b/delfin/agent/swarm/review_recall.py\n"
        "--- a/delfin/agent/swarm/review_recall.py\n"
        "+++ b/delfin/agent/swarm/review_recall.py\n"
        "@@ -1,2 +1,2 @@\n"
        "-old line\n"
        "+def measure():  # review_recall\n"
    )
    assert diff.strip(), "the case needs a diff body to point at"
    (tmp_path / "d1.diff").write_text(diff)
    (tmp_path / "manifest.json").write_text(json.dumps({"cases": [{
        "id": "x1", "expect": "refuse", "diff": "d1.diff", "base_sha": "0" * 40,
        "expect_files": ["delfin/agent/swarm/review_recall.py"],
        "expect_claim": ["review_recall"]}]}))

    cases = review_recall.load_corpus(tmp_path)
    assert cases[0]["diff"] == str((tmp_path / "d1.diff").resolve())

    ask = _fake({"delfin/agent/swarm/review_recall.py"})
    # The fake's claim text must carry the case's own token, as a real finding
    # would: the token is what proves the reviewer named THIS defect.
    inner = ask

    def ask(model, diff, brief):
        res = inner(model, diff, brief)
        for f in res["findings"]:
            f["claim"] = "review_recall is measured here"
        return res

    result = review_recall.measure("alias-test", ask=ask, cases=cases,
                                   model_roles=["behaviour"])
    assert result["roles"]["behaviour"]["ok"] == 1
    # The population's digest is a CONTENT digest, and it is not the shipped
    # corpus's: "external:1-cases" would be shared by any two one-case corpora.
    assert result["corpus_digest"] != land.corpus_digest()
    assert len(result["corpus_digest"]) == 64, result["corpus_digest"]
    assert all(c in "0123456789abcdef" for c in result["corpus_digest"])
    assert result["corpus_digest"] == review_recall.population_digest(
        cases, ["behaviour"])

    # The CLI path refuses a corpus that would measure nothing.
    empty = tmp_path / "empty"
    empty.mkdir()
    (empty / "manifest.json").write_text(json.dumps({"cases": []}))
    assert review_recall.main(["--check", "--corpus", str(empty), "m"]) == 2
    # And one that is not there at all.
    assert review_recall.main(["--check", "--corpus", str(tmp_path / "nope"),
                               "m"]) == 2


def test_the_population_digest_changes_when_a_diff_does(tmp_path):
    """A key that survives an edit to what it measured measures the old thing."""
    import json

    (tmp_path / "d1.diff").write_text("one diff\n")
    (tmp_path / "manifest.json").write_text(json.dumps({"cases": [{
        "id": "x1", "expect": "refuse", "diff": "d1.diff", "base_sha": "0" * 40,
        "expect_files": ["a.py"], "expect_claim": []}]}))
    first = review_recall.population_digest(review_recall.load_corpus(tmp_path),
                                            ["behaviour"])
    (tmp_path / "d1.diff").write_text("one diff, edited\n")
    second = review_recall.population_digest(review_recall.load_corpus(tmp_path),
                                             ["behaviour"])
    assert first != second, "the digest did not notice the diff it scored changed"


def test_a_found_by_case_is_run_and_recorded_not_dropped(tmp_path):
    """``calibrate`` runs a found_by case and records it counted=False.

    ``measure`` used to ``continue`` past it, so the case vanished from that
    model's rows entirely: the denominator shrank, and the one case the model
    is known to have read was silently excluded from the recall. One scorer
    means one behaviour, and this is that behaviour.
    """
    diff = tmp_path / "d1.diff"
    diff.write_text("a diff\n")
    cases = [
        {"id": "mine", "expect": "refuse", "diff": str(diff),
         "base_sha": "0" * 40, "expect_files": ["a.py"], "expect_claim": [],
         "found_by": "alias-test"},
        {"id": "theirs", "expect": "refuse", "diff": str(diff),
         "base_sha": "0" * 40, "expect_files": ["a.py"], "expect_claim": []},
    ]
    ask = _fake({"a.py"})
    result = review_recall.measure("alias-test", ask=ask, cases=cases,
                                   model_roles=["behaviour"])
    assert len(ask.seen) == 2, "the found_by case was not even asked"
    dec = result["roles"]["behaviour"]
    # Run and recorded, but not scored: only the case this model did NOT
    # report is in its recall denominator.
    assert dec["recall"]["of"] == 1 and dec["recall"]["caught"] == 1
    assert result["corpus_cases"] == ["mine", "theirs"]


def test_one_named_mechanism_catches_a_real_defect():
    """The corpus's own semantics: ANY one mechanism phrase is a catch.

    ``review_defects`` says a finding naming one of an item's ``mechanisms``
    (plus one of its files) is a catch. This module scored that list with
    ``expect_claim`` -- EVERY phrase -- so a finding that named the right file
    and ``watermark`` came back "refused, but named none of <the other six>".
    """
    from delfin.agent.swarm import review_defects

    item = next(d for d in review_defects.defects()
                if d["id"] == "w153-empty-first-pass-writes-no-watermark")
    case = {"id": item["id"], "expect": "refuse",
            "expect_files": list(item["files"]),
            "expect_claim": [], "expect_claim_any": list(item["mechanisms"])}
    finding = {"file": item["files"][0], "line": 1,
               "claim": "an empty first pass writes no watermark",
               "why_it_matters": "the next issue is read as backfill"}
    res = {"verdict": "refuse", "findings": [finding], "notes": [], "calls": 1}
    assert land._case_caught(case, res) == (True, "caught it")
    # The control: the same finding with NO mechanism word is not a catch, so
    # the assertion above is not free.
    silent = dict(res, findings=[dict(finding, claim="this is wrong",
                                      why_it_matters="it matters")])
    caught, why = land._case_caught(case, silent)
    assert caught is False and "mechanisms" in why


def test_corpus_module_honours_the_name_it_was_given(tmp_path):
    """``--corpus-module NAME`` uses NAME; the base ignored it and always loaded
    ``review_defects``.

    A one-defect module over a throwaway repository built HERE, so the claim
    binds to no commit of this machine: the same call would load 20 defects
    from ``review_defects`` if the name were ignored.
    """
    import os
    import subprocess
    import sys
    import types

    env = dict(os.environ, GIT_AUTHOR_NAME="t", GIT_AUTHOR_EMAIL="t@example.invalid",
               GIT_COMMITTER_NAME="t", GIT_COMMITTER_EMAIL="t@example.invalid",
               GIT_CONFIG_GLOBAL=os.devnull, GIT_CONFIG_SYSTEM=os.devnull)
    work = tmp_path / "repo"
    subprocess.run(["git", "init", "-q", str(work)], check=True,
                   capture_output=True, env=env)

    def commit(text):
        (work / "a.py").write_text(text)
        subprocess.run(["git", "-C", str(work), "add", "a.py"], check=True,
                       capture_output=True, env=env)
        subprocess.run(["git", "-C", str(work), "commit", "-q", "-m", text],
                       check=True, capture_output=True, env=env)
        return subprocess.run(["git", "-C", str(work), "rev-parse", "HEAD"],
                              capture_output=True, text=True, check=True,
                              env=env).stdout.strip()

    base = commit("x = 1\n")
    head = commit("x = 2\n")

    mod = types.ModuleType("probe_corpus_module")
    mod.defects = lambda: [{"id": "only-one", "base": base, "commit": head,
                            "files": ["a.py"], "mechanisms": ["x"]}]
    mod.controls = lambda: []
    mod.unresolved = lambda repo=None: []
    sys.modules["probe_corpus_module"] = mod
    try:
        with review_recall.module_corpus("probe_corpus_module", repo=work) as cases:
            assert [c["id"] for c in cases] == ["only-one"]
            assert "x = 2" in open(cases[0]["diff"], encoding="utf-8").read()
            # Its mechanisms are scored the corpus's way: any one is a catch.
            assert cases[0]["expect_claim_any"] == ["x"]
    finally:
        del sys.modules["probe_corpus_module"]


def test_a_corpus_module_whose_commit_is_missing_refuses(tmp_path):
    """A population nobody can see is not a measurement: refuse, do not shrink.

    Two inputs, both refusals: a module whose ``unresolved()`` names a commit
    this checkout does not have, and a module with no ``unresolved()`` whose
    ``git diff`` then fails. Neither may return a shorter corpus or a
    traceback -- the verb has to answer 2.
    """
    import sys
    import types

    gone = types.ModuleType("probe_missing_commit")
    gone.defects = lambda: [{"id": "gone", "base": "0" * 40, "commit": "1" * 40,
                             "files": ["a.py"], "mechanisms": ["x"]}]
    gone.controls = lambda: []
    gone.unresolved = lambda repo=None: ["1" * 40]
    sys.modules["probe_missing_commit"] = gone
    try:
        with pytest.raises(ValueError) as err:
            with review_recall.module_corpus("probe_missing_commit", repo=tmp_path):
                pass
        assert "cannot show" in str(err.value)
        # And the verb turns that into the product's refusal, not a traceback.
        assert review_recall.main(["--check", "--corpus-module",
                                   "probe_missing_commit", "m"]) == 2
    finally:
        del sys.modules["probe_missing_commit"]

    # No ``unresolved()`` to ask: git itself refuses, and that is a refusal too.
    silent = types.ModuleType("probe_missing_commit")
    silent.defects = gone.defects
    silent.controls = lambda: []
    sys.modules["probe_missing_commit"] = silent
    try:
        with pytest.raises(ValueError) as err:
            with review_recall.module_corpus("probe_missing_commit", repo=tmp_path):
                pass
        assert "git diff" in str(err.value) and "failed" in str(err.value)
        assert review_recall.main(["--check", "--corpus-module",
                                   "probe_missing_commit", "m"]) == 2
    finally:
        del sys.modules["probe_missing_commit"]


def test_a_run_limited_to_fewer_roles_costs_fewer_calls():
    """``n_roles`` narrows the briefs BEFORE the cost is counted.

    The input that fails without it: three diffs against four briefs is
    ``3 x 4 x REVIEW_ATTEMPTS`` calls; limited to one role it is ``3 x 1 x
    REVIEW_ATTEMPTS``.  A version that counted the briefs but sliced a copy
    after the multiplication would report the four-role price for a one-role
    run, which is the number a person decides against before paying.
    """
    diffs, briefs = ["d" * 100] * 3, ["b" * 50] * 4
    one = review_recall.cost_estimate(diffs, briefs, n_roles=1)
    all_ = review_recall.cost_estimate(diffs, briefs)
    assert one["calls"] == 3 * 1 * land.REVIEW_ATTEMPTS
    assert all_["calls"] == 3 * 4 * land.REVIEW_ATTEMPTS
    assert one["calls"] < all_["calls"]
    # And the prompt counted with it: one brief, not four.
    from delfin.agent import prompt_loader
    want = (sum(prompt_loader.estimate_tokens(d) for d in diffs) * 1
            + prompt_loader.estimate_tokens(briefs[0]) * len(diffs))
    assert one["prompt_tokens_total"] == want


def test_a_corpus_module_with_no_name_reads_the_shipped_one():
    """``--corpus-module`` followed by no NAME (or by another option) defaults.

    Measured contract, three inputs: bare at the end of argv, followed by
    another option, and followed by a plain word.  The first two load the
    shipped ``review_defects`` (20 defects, 6 sound controls); the third takes
    the plain word AS the module name, which is what ``--corpus-module NAME``
    means and why a missing NAME must not read past the end of argv.

    Fails without the bounds check: a version that took ``argv[i + 1]``
    unconditionally raises ``IndexError`` on the bare form instead of loading
    the default -- and IndexError is not a refusal a script can read.
    """
    for argv in (["--check", "--corpus-module"],
                 ["--check", "--corpus-module", "--corpus"]):
        lines = []
        assert review_recall.main(argv, out=lines.append) == 2
        assert any("review_defects: 26 case(s)" in line for line in lines), lines

    # A plain word IS the module name, so an unknown one is refused by name.
    lines = []
    assert review_recall.main(["--check", "--corpus-module", "NO_S_MODULE"],
                              out=lines.append) == 2
    assert any("NO_S_MODULE" in line for line in lines), lines


def test_a_corpus_module_that_lists_nothing_refuses_rather_than_scoring_zero():
    """An empty population is a refusal, not a perfect score.

    The input: a module whose ``defects()`` and ``controls()`` are both empty.
    A version that dropped the raise would yield ``[]``, and every role would
    then be scored 0/0 -- which ``decide`` reads as "nothing was missed", the
    fail-open shape this module exists to avoid.
    """
    import sys
    import types

    empty = types.ModuleType("probe_empty_corpus")
    empty.defects = lambda: []
    empty.controls = lambda: []
    empty.unresolved = lambda repo=None: []
    sys.modules["probe_empty_corpus"] = empty
    try:
        with pytest.raises(ValueError) as err:
            with review_recall.module_corpus("probe_empty_corpus"):
                pass
        assert "measures nothing" in str(err.value)
        assert review_recall.main(["--check", "--corpus-module",
                                   "probe_empty_corpus", "m"]) == 2
    finally:
        del sys.modules["probe_empty_corpus"]
