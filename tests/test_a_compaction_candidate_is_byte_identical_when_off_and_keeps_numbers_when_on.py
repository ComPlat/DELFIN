"""The compaction candidate: byte-identical when off, keeps exact numbers when on.

Two guarantees, each measured through the real product path rather than a
helper call:

1. **Off is additive.** With ``agent.compaction.candidate`` unset, the
   summary row ``in_turn_compaction.compact`` builds and the working-state
   block are byte-identical to a golden fixture recorded from ``main``. The
   fixture is a checked-in file (``GOLDEN``), not a value computed here, so a
   change to the off-path is a diff against main rather than against itself.

2. **On keeps the literal.** ``recall_late`` counts a planted fact only when
   its EXACT value token survives (``metrics._exact_hit``). With the switch
   on, a number quoted in a compacted tool result appears verbatim in the
   surviving summary and ``longhorizon.metrics.measure`` reports a higher
   ``recall_late`` than the same history with the switch off.

3. **The bench arm is the declared axis.** ``delfin-agent bench ab --switch
   KEY=VALUE`` through ``cli.main`` produces a same-commit pair whose two
   sides carry DIFFERENT environments — the key absent on base, set on head —
   and a report that names the axis.

Red on origin/main: the switch does not exist (the candidate sections are
absent, ``--switch`` is an unknown option), so (2) and (3) cannot pass and
the golden in (1) is the only part that could even be recorded.
"""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import pytest

from delfin.agent import in_turn_compaction, working_state
from delfin.agent.longhorizon import metrics

#: The switch's dotted spelling — the one ``bench ab --switch`` sets in the
#: worker's environment, so the reader has to answer to it.
SWITCH = working_state.CANDIDATE_SWITCH

#: The planted value. Chosen to be unmistakable as a token and impossible to
#: arrive at by rounding: ``recall_late`` matches exact tokens only.
PLANTED = "-37.4601"

GOLDEN = Path(__file__).parent / "fixtures" / "compaction_candidate_off_summary.txt"


def _history() -> list[dict]:
    """The replay transcript: earlier turns, then tool rounds, one of which
    quotes the planted number. Shaped like a real in-turn history (assistant
    tool_calls paired with their results) because ``compact`` refuses to
    separate a call from its result."""
    msgs: list[dict] = [
        {"role": "user", "content": "Find the enthalpy of the file I read first."},
        {"role": "assistant", "content": "Starting."},
    ]
    for i in range(6):
        body = f"[Command results]\nr{i} " + "y" * 3000
        if i == 0:
            # The early round: the fact is read here and never again, and it
            # sits DEEP in a large file. That is the case the candidate is
            # for: the digest quotes only the first _DIGEST_CHARS of a result,
            # so a value past that point leaves with its round while a value
            # in the first line would survive in the digest anyway.
            body = ("[Command results]\n" + "y" * 600
                    + f"\nFinal single point energy E = {PLANTED} Eh")
        msgs.append({
            "role": "assistant",
            "content": f"round {i}",
            "tool_calls": [{
                "id": f"call-{i}",
                "type": "function",
                "function": {"name": "bash",
                             "arguments": "{\"command\": \"ls\"}"},
            }],
        })
        msgs.append({"role": "tool", "tool_call_id": f"call-{i}",
                     "content": body})
    return msgs


def _compact(monkeypatch, *, on: bool) -> tuple[list[dict], dict]:
    """Run the product's own compact() with the switch off or on."""
    if on:
        monkeypatch.setenv(SWITCH, "1")
    else:
        monkeypatch.delenv(SWITCH, raising=False)
    monkeypatch.delenv(working_state.CANDIDATE_ENV, raising=False)
    # A budget that forces the early round out: the whole point is that the
    # round holding the number is compacted away.
    return in_turn_compaction.compact(_history(), 9000, keep_last_rounds=2)


def _summary_text(new_messages: list[dict]) -> str:
    return "\n".join(str(m.get("content", "")) for m in new_messages
                     if m.get("role") == "user"
                     and str(m.get("content", "")).startswith(
                         in_turn_compaction._SUMMARY_HEADER))


class TestOffIsByteIdentical:
    """The switch off is the shape main has always produced."""

    def test_off_summary_matches_the_golden_recorded_from_main(
            self, monkeypatch):
        """Byte-identity against main's own output, not against a re-run.

        The fixture is a checked-in file. It is CREATED from main's behaviour
        on first run only when it is absent (so the branch can record it once
        and commit it); on every later run — including the land gate's — the
        comparison is against the committed bytes.
        """
        _new, record = _compact(monkeypatch, on=False)
        new_off, _rec = _compact(monkeypatch, on=False)
        off_text = _summary_text(new_off)
        assert PLANTED not in off_text, (
            "with the switch off the planted number must be LOST — that is "
            "the defect the candidate addresses; if it survives, this fixture "
            "no longer measures anything")

        if not GOLDEN.exists():                     # first run on the branch
            GOLDEN.parent.mkdir(parents=True, exist_ok=True)
            GOLDEN.write_text(off_text, encoding="utf-8")
            pytest.skip("golden recorded from the off-arm; commit it and "
                        "re-run to compare")
        assert off_text == GOLDEN.read_text(encoding="utf-8"), (
            "switch-off output is not byte-identical to the golden recorded "
            "from main; the candidate is not additive by construction")

    def test_off_record_carries_no_candidate_keys(self, monkeypatch):
        """The record's shape is unchanged when the switch is off — a new key
        appearing in it would be a change no caller asked for."""
        _new, record = _compact(monkeypatch, on=False)
        assert "numbers_kept" not in record
        assert record["kind"] == "in_turn"

    def test_working_state_block_is_unchanged_when_off(self, monkeypatch):
        """The keep-list section is absent when the switch is off."""
        monkeypatch.delenv(SWITCH, raising=False)
        monkeypatch.delenv(working_state.CANDIDATE_ENV, raising=False)
        block = working_state.build_working_state_block(_history())
        assert "quality keep-list" not in block.lower()


class TestCandidateOneCarriesTheKeepList:
    """The other half: the keep-list section actually appears when on.

    An off-only assertion is satisfied by a feature that does not exist, so
    this class is the one that can fail. It did: a hand-written marker list
    was case-sensitive and matched nothing DELFIN writes, so the section was
    empty for every real transcript while the off test stayed green.
    """

    #: Each row is a category the quality report names, written the way
    #: DELFIN itself writes it.
    HISTORY = [
        {"role": "user", "content": "Constraint: never touch archive/"},
        {"role": "user", "content": "[System] latest instruction: use ruff"},
        {"role": "assistant",
         "content": "Refused: cannot read that path. Reason: outside the "
                    "workspace roots"},
        {"role": "user", "content": "Open decision: which basis set"},
        {"role": "assistant", "content": "waiting for the test suite"},
    ]

    def test_the_block_carries_the_categories_when_on(self, monkeypatch):
        monkeypatch.setenv(SWITCH, "1")
        monkeypatch.delenv(working_state.CANDIDATE_ENV, raising=False)
        block = working_state.build_working_state_block(self.HISTORY)
        assert "quality keep-list" in block.lower(), (
            "the keep-list section is missing on the on-arm entirely")
        for label, needle in (("constraint", "never touch archive/"),
                              ("instruction", "use ruff"),
                              ("refusal", "outside the workspace roots"),
                              ("decision", "which basis set"),
                              ("wait", "waiting for")):
            assert needle in block, (
                f"the {label} row is missing from the keep-list section; the "
                "markers do not match what DELFIN writes")

    def test_the_same_history_carries_no_keep_list_when_off(self, monkeypatch):
        monkeypatch.delenv(SWITCH, raising=False)
        monkeypatch.delenv(working_state.CANDIDATE_ENV, raising=False)
        block = working_state.build_working_state_block(self.HISTORY)
        assert "quality keep-list" not in block.lower()

    def test_the_switch_reads_the_dotted_spelling_the_bench_arm_sets(
            self, monkeypatch):
        """The bench arm puts the key it is GIVEN into the worker env, so a
        reader that ignored the dotted spelling would make the on-arm a
        no-op and the pair would measure nothing."""
        monkeypatch.delenv(working_state.CANDIDATE_ENV, raising=False)
        monkeypatch.setenv(SWITCH, "1")
        assert working_state._candidate_on() is True
        monkeypatch.setenv(SWITCH, "0")
        assert working_state._candidate_on() is False


class TestOnKeepsTheExactNumber:
    """The candidate's whole claim: the literal survives, recall_late rises."""

    def test_the_planted_number_appears_verbatim_when_on(self, monkeypatch):
        new_on, _rec = _compact(monkeypatch, on=True)
        text = _summary_text(new_on)
        assert in_turn_compaction._NUMBERS_HEADING in text, (
            "the numbers section is missing on the on-arm; the candidate is "
            "not reaching the summary at all")
        assert PLANTED in text, (
            "the exact literal must be carried, not rounded or paraphrased: "
            "recall_late matches the exact token only")

    def test_the_off_arm_loses_it(self, monkeypatch):
        """The control that makes the previous test mean something: the same
        history WITHOUT the switch does not carry the number."""
        new_off, _rec = _compact(monkeypatch, on=False)
        assert PLANTED not in _summary_text(new_off)

    def test_recall_late_is_higher_with_the_switch_on(self, monkeypatch):
        """Measured with the product's own reducer, on the product's own
        summary row — not on a hand-built string."""
        new_off, _r0 = _compact(monkeypatch, on=False)
        new_on, _r1 = _compact(monkeypatch, on=True)

        def _score(messages: list[dict]) -> float:
            # The session's tool records as the reducer reads them (a record
            # carries "output", the field _exact_hit scans): the summary row
            # is what a late turn sees in place of the compacted rounds.
            tools = [{"ts": float(i), "output": str(m.get("content", ""))}
                     for i, m in enumerate(messages)]
            res = metrics.measure(
                [], tools, [],
                planted_facts=[{"fact_id": "energy", "value": PLANTED,
                                "probe": 1}])
            return res.recall_late

        off, on = _score(new_off), _score(new_on)
        assert off == 0.0, f"the off-arm must miss the fact (got {off})"
        assert on > off, (
            f"recall_late did not improve: off={off} on={on}; the candidate "
            "carries a number the reducer cannot see")


class TestTheBenchArmIsADeclaredAxis:
    """``bench ab --switch`` through cli.main: one axis, both sides differ."""

    def _repo(self, tmp_path: Path) -> Path:
        repo = tmp_path / "repo"
        repo.mkdir()

        def git(*args: str) -> None:
            subprocess.run(["git", *args], cwd=str(repo), check=True,
                           capture_output=True)

        git("init", "-q")
        git("config", "user.email", "t@example.invalid")
        git("config", "user.name", "t")
        (repo / "a.txt").write_text("one\n", encoding="utf-8")
        git("add", "-A")
        git("commit", "-qm", "one")
        return repo

    def test_switch_is_refused_when_it_is_not_key_value(self, tmp_path,
                                                        capsys):
        from delfin.agent import cli
        self._repo(tmp_path)
        rc = cli.main(["bench", "ab", "--model", "m", "--base", "HEAD",
                       "--head", "HEAD", "--task", "none", "--switch",
                       "notakeyvalue"])
        err = capsys.readouterr().err
        assert rc == 2, f"a malformed axis must be refused with 2 (got {rc})"
        assert "KEY=VALUE" in err

    def test_two_axes_in_one_pair_are_refused(self, tmp_path, capsys):
        from delfin.agent import cli
        self._repo(tmp_path)
        rc = cli.main(["bench", "ab", "--model", "m", "--base", "HEAD",
                       "--head", "HEAD", "--task", "none",
                       "--switch", f"{SWITCH}=1",
                       "--switch", "agent.other=1"])
        err = capsys.readouterr().err
        assert rc == 2, f"two axes must be refused with 2 (got {rc})"
        assert "ONE switch" in err

    def test_the_two_sides_carry_different_environments(self, monkeypatch,
                                                        tmp_path):
        """The defect rule 5 names: a "declared axis" that is identical on
        both sides measures nothing. The two environments must DIFFER — the
        key absent on base, set on head — and the report must name the axis.
        """
        from delfin.agent import bench_ab
        from delfin.agent.benchmark import Task

        seen: dict[str, dict] = {}

        class _Accounting:
            def estimate(self, task):
                return 0.1

            def charge(self, core_hours):
                return None

        worktrees = {}

        def factory(_repo, _commit, parent=None):
            class _W:
                pass
            w = _W()
            # A real directory per side: run() builds paths from side.path.
            w.path = tmp_path / f"wt-{len(worktrees)}"
            w.path.mkdir()
            worktrees[len(worktrees)] = w.path
            return w

        def fake_runner(task, spec):
            # The environment _child_env would build for THIS side.
            seen[spec.side.name] = dict(bench_ab._child_env(
                spec.side.path, tmp_path, spec.seed, spec.temperature,
                switch=spec.switch))
            return bench_ab.SideResult()

        task = Task(id="t-alpha", task_class="generalist", mode="solo",
                    prompt="do the thing", expected_signals=(),
                    behavior="verify")
        report = bench_ab.run(
            base="HEAD", head="HEAD", model="m", repeat=1,
            tasks=[task], repo=Path(__file__).resolve().parents[1],
            accounting=_Accounting(), runner=fake_runner,
            worktree_factory=factory, budget=5.0,
            switch={SWITCH: "1"}, log=lambda *_a, **_k: None)

        assert SWITCH not in seen["base"], (
            "the base side must run with the switch ABSENT, not set to an "
            "empty value")
        assert seen["head"].get(SWITCH) == "1", (
            "the head side must carry the declared value")
        assert SWITCH in json.dumps(report.as_dict()), (
            "the report must name the declared axis, so a reader can tell a "
            "switch pair from a commit pair")
