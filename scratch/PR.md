# A held lander is said once, and after its deadline it reaches a person

**Status:** landing branch under construction. Predictions below were written
BEFORE the first measurement on this tree (2026-12-11T01:11Z); the measured
column is filled in afterwards and left alone.

**Base:** `origin/main` = `8d53c5d02`. Both arms branched from `ea7273fad`
(3 commits behind the current base): the delta is two test files
(`test_the_defect_corpus_reads_git_through_safe_git.py`,
`test_the_precheck_runs_ci_s_own_shard.py`), no product code.

## Package selection — why the package lands from its arm, not from its integrator

The integrator's report (`scratch/arms/hd-int/PR.md`) says the package SHOULD
LAND, so it is not skipped. It also says both arms carry ZERO commits. **That
claim is wrong for `hd-a2`, measured:**

```
$ git log --oneline origin/main..wave/night-hold-deadline/hd-a2 | wc -l
2            (87e9fed3e product + 7a2bd4160 report)
$ git show wave/night-hold-deadline/hd-a1  # 0 commits, matching the report
```

`hd-a2` therefore carries a **complete second implementation** of the same
feature. Both branches add `_land_hold` to `delfin/agent/swarm/stages.py`, so
they cannot both land: merging both gives one function redefined and one test
file path claimed twice. One must be chosen, on evidence.

### Evidence, both branches, this tree

| | `hd-int` (integrator, `adac0fde3`) | `hd-a2` (arm, `87e9fed3e`) |
|---|---|---|
| tests that drive `stages.advance` | 1 of 4 | 4 of 5 |
| tests calling `_land_hold`/`_self_check_hold` directly | 2 of 4 | 0 |
| dead helpers added | **2**: `_lander_head` (stages.py:1943), `_findings_key` (1948), no caller in the tree (`git grep` finds only their `def`) | 0 |
| `_findings_key` vs existing code | duplicate of base's inline `hashlib.sha256(…)[:16]` (base `stages.py:2189`) | not added |
| findings count in the escalation text | `len(marker.get('key',''))` = the LENGTH OF THE KEY STRING (stages.py:1979) — a person reads at best `17` | `"%d blocking finding(s)" % held["findings"]`, one variable per sentence (stages.py:1901-1903) |
| escalation kind | `question_pending` | `session_state` |
| "the HEAD is in the hold identity at all four sites" (its own claim) | **false for the not-asked site**: `_ask_for_self_check(run, tid)` has no `wt`, key is `str(n)`; claim holds at 2 of its sites | does not claim it per-site |
| hold identity | `HEAD:key` at 3 of 4 sites | per-site key (`attempts=…`, `asked=…`, findings key) |
| RED evidence quality | new test is red on base (base has no `_clock`, so the first `monkeypatch.setattr(…, raising=False)` adds it: numba passes, product untouched) | its report records that its first RED was an invalid RED (`AttributeError: no attribute '_now'`) and the fixture was fixed so the base fails **on its numbers** |
| commit trailers | two identical `Co-Authored-By:` lines + `Agent: …` line (must be rebuilt anyway) | one `Co-Authored-By:` line + `Agent: …` line (must be rebuilt anyway) |

The escalation kind is settled by base's own code, not by taste:
`guard._attention`'s call sites use `session_state` in 10 of 11 places
(`guard.py:824,956,965,990,1043,1108`, `capacity.py:329`), `security_alert`
once; and `attention.py:108` defines `question_pending` as "the agent is
BLOCKED on the user right now — a turn is waiting for an answer". A held
member the tick has left is session state, not a blocked turn. a2's kind also
matches what a2's test asserts and what `guard._attention` does.

**Decision: the package lands from `hd-a2`, with a2's tests.** `hd-int` is not
merged: same feature, weaker implementation (2 dead helpers, a wrong number in
the person-facing message, a claim its own code contradicts) and tests that
mostly call the new helper directly. Recorded here rather than silently
dropped.

## Prediction vs measured (written first)

| # | prediction | measured |
|---|---|---|
| P1 | a2's 5 tests: 4 red / 1 green on `8d53c5d02` + a2's test file only | *(filled after the run)* |
| P2 | a2's 5 tests: 5 green on the merged branch | *(filled after the run)* |
| P3 | the land stage's mutation of the once-guard (`if held is not None … := key` → always new hold) is caught by the new tests | *(filled after the run)* |
| P4 | the land stage's mutation of the deadline guard (`age_h >= hours` → `True`) is caught | *(filled after the run)* |
| P5 | blank line at the top of `stages.py` breaks no test the package adds | *(filled after the run)* |

Probes (predictions, before the run — see `scratch/realrun.json`):

- **hd-held-once**: base says the hold on every tick pass; branch says it once.
- **hd-deadline**: base never reaches a person; branch reaches one after 6 h.
- **hd-release**: base has no release event; branch releases once on a clean result.
