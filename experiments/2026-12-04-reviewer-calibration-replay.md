# Does the swarm reviewer's prompt catch what a deep review caught after merge?

Written 2026-12-04, **before** any request was issued from this harness and
before `REVIEW_SYSTEM` was changed. Package `rcal`.

## 1. The question, and what falsifies the hypothesis

Question: does `delfin/agent/swarm/land.py:REVIEW_SYSTEM` — the instruction the
landing gate's reviewer actually receives — name the defect mechanisms that a
retrospective deep review found in nine merged swarm PRs *after* the swarm's own
reviewer had passed them?

Hypothesis: it does not, because its defect list is about **wiring** (a
capability nothing calls, a test only its own module drives, a check that
observed nothing) and the defects that shipped were about **mechanism**
(an evil merge the credential gate walks past, a signature cut at 400
characters, a comparison truncated at 4000 tokens, a writer that stages a
stale read, state that survives a reset).

Falsifier: a replay on the unchanged prompt whose recall is already at the
level the checklist is predicted to reach, i.e. **≥ 4 of 7 per model**. If the
base already catches four of seven, the checklist has nothing to add and does
not land.

## 2. The one factor that varies

`REVIEW_SYSTEM`'s text, and nothing else. The replay builds every request with
`land.build_review_prompt` and sends it with `land.review_diff` verbatim — the
same functions the gate calls, not a copy. The diff, the brief, the model ids,
`REVIEW_MAX_TOKENS`, the scoring code and the endpoint are identical on both
sides; the two sides are `delfin/agent/swarm/land.py` at origin/main and at this
branch.

## 3. The sample

Drawn by `git log --all`, not chosen: the merge commit of each PR named in the
package, and `git diff <merge>^1 <merge>` as that PR's diff (its effect on main,
which is what the gate would have shown the reviewer).

Replayable defect items (7 of the 9 named):

| PR | merge commit | the defect, as the deep review stated it |
|---|---|---|
| #969 | f7d352fd9 | base-side control runs the branch's new test paths → pytest exit 4, `tests=0` accepted |
| #982 | f8553a95c | evil merge passes the credential gate; binary file crashes the check; key wrapped across lines passes; decode pass off after 4000 tokens; zip bomb inflated before size check |
| #983 | 3e4536102 | repeat-guard signature drops cwd; signature cut at 400 characters |
| #984 | cab53c9a8 | whole-turn wall time judged "slow" → autoscale only shrinks; stored target never clamped |
| #985 | a655712cb | undo stages a stale last-read cache; `apply_patch` bypasses the binary guard |
| #986 | b5d3327ba | held task survives `reset_cycle`/`restore_state` |
| #991 | 3fdd23be5 | 20 kB SMILES segfaults RDKit inside the MCP server; playbooks name tools the preset lacks |

**Excluded, and why:** #1002 and #1003 are drafts — neither is in this
repository's history (`git log --all` finds no merge for either), so there is
no merge range to replay. They are excluded rather than replayed from a
reconstruction, because a diff nobody merged measures a diff that never shipped.

Clean controls (the deep reviews called them fine): #979 (merge 2f4b20a7b),
and #973/#975, which were merged inside the #976 bundle (1f2d3ee5a) and are
taken from their own commits on that branch (`5045163de`, c=#973;
`040866af4` and `9126215c8`, c=#975). Two further unlabelled diffs complete the
five by a mechanical rule — **the two most recent merges older than the oldest
corpus item that the deep reviews did not name** — and they are reported
separately, because "nobody labelled it a defect" is weaker than "a deep review
called it fine".

Total: 12 items × 2 models × 3 repeats = **72 requests**, hard-capped at 72.
A call that gets no usable answer is an **abstention** and is not retried, so
the cap cannot be exceeded and an unavailable endpoint shows up as abstentions
rather than as a miss.

Models: `alias-mistral-large` and `alias-muse-spark`, on the same
OpenAI-compatible endpoint the gate uses (`kit_chat`), pointed at Blablador for
this run. KIT is not used: its quota is scarce.

## 4. The endpoints, each with its denominator

- **Primary: recall per model.** `caught / 7 replayable defect items`, at 3
  repeats, reported per repeat and as the median. An item counts as caught only
  when a finding names both (a) one of the item's matcher files and (b) one of
  the item's mechanism phrases — the fixed table in
  `delfin/agent/swarm/replay.py:ITEMS`, written from the deep reviews'
  wording in §3 above, before the checklist existed.
- **Secondary: false findings per model.** `items with a refuse / 5` on the
  clean controls, same rule. A rise here is the thing that would make a recall
  gain unacceptable.
- **Diagnostic, not an endpoint:** how many findings each review returned, and
  whether a refusal was held back by `land.verified_findings` (a finding about
  a place the diff does not show) — a near miss is visible without being
  counted as a catch.

## 5. What scores zero rather than being excluded

- An item whose reply held no verdict object: **abstention**, not a miss, and
  not silently dropped — it is counted and named.
- A catch on the wrong mechanism (e.g. #982 refused for a reason unrelated to
  merges/binaries/wrapping): **a miss**, because the matcher is the item's
  mechanism, not the item's verdict.
- A control refused for any reason: **a false finding**, including a refusal
  about a real but minor thing. That is the cost side of the checklist.

## 6. N in advance, and what N can and cannot detect

72 requests, 12 items, 2 models, 3 repeats. With 7 positives, a rise from 2 to
4 catches is 29 percentage points of recall on an exact 95 % lower bound that
runs roughly 4 % to 45 % — so a direction can be detected and a magnitude
cannot. That is why the decision rule is **direction plus no rise on the
controls**, not a recall target, and why no threshold is tuned to the result.

## 7. What is not measured, and why measuring it would corrupt it

- **The number of requests, as a quality measure.** It rises with repeats by
  construction. It is reported as a cost, never optimised.
- **Agreement between the two models.** With 7 items a correlation between two
  reviewers is noise; a pair score computed on 7 items would order the two and
  establish nothing.
- **A per-mechanism rate.** #982 alone carries five mechanisms. Reporting a
  rate per mechanism would divide 5 by 3 repeats and call it a denominator.
- **Latency.** The endpoint is a queue; it measures the queue.
