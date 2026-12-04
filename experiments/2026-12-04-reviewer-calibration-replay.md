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

Total: **11 items × 2 models × 3 repeats = 66 first requests**, and the cap is
`replay.max_requests()` — 11 × 2 × 3 × 2 = **132 requests**, because
`land.review_diff` retries once when a reply holds no verdict object and the
cap counts requests, not items. A call that gets no usable answer is an
**abstention**; a call that got no *parseable* answer is **retried**, and both
the retry and the abstention are counted and printed.

Seven corpus items are not replayed, and each says why in the run's own
`excluded` list and on stdout:

| item | reason |
|---|---|
| 968-integ-land-960-963-965-966 | 226,498 chars > `land.MAX_REVIEW_DIFF` (160,000): the gate refuses this diff with "split the branch" before any reviewer is asked |
| the six #1011 items | `b07c1badc` is not in `origin/main`'s history — the PR was never merged, and a diff nobody merged measures a diff that never shipped (the rule §3 already applied to #1002/#1003) |

Models: `alias-mistral-large` and `alias-muse-spark`, on the same
OpenAI-compatible endpoint the gate uses (`kit_chat`), pointed at Blablador for
this run. KIT is not used: its quota is scarce.

## 4. The endpoints, each with its denominator

- **Primary: recall per model.** `caught / 7 replayable defect items` at 3
  repeats, **summed and not a median**: the code reports one rate per model over
  every repeat, and the previous revision of this document described a
  per-repeat median the harness never computed. An item counts as caught only
  when a finding names both (a) one of the item's matcher files and (b) one of
  the item's mechanism phrases — the fixed table in
  `delfin/agent/swarm/replay.py:ITEMS`, written from the deep reviews'
  wording in §3 above, before the checklist existed.
- **Secondary: false findings per model.** `items with a refuse / 4` on the
  clean controls (three labelled, one unlabelled), same rule. A rise here is the
  thing that would make a recall gain unacceptable.
- **Primary, per diff: `caught / of` over DIFFS.** Each diff is scored by the
  defects it carries, not by one item: a reply may name several findings, so a
  diff holding three defects scores 3/3 when all three are named
  (`replay.diff_score`, `named` in the record). `balanced` is the mean of the
  per-diff rates. Today every replayable diff carries one defect, so the two
  endpoints coincide — that is a property of this corpus, and the per-diff
  endpoint is the one a future corpus with several defects in one diff is held
  to. This is what makes a ~90 % target reachable in principle: before it, six
  defects in one diff were capped at one catch by construction, and the ceiling
  was a property of the harness rather than of the reviewer.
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

66 first requests (11 replayed items, 2 models, 3 repeats), 132 requests of cap
because a reply that carries no verdict object is retried once. With 7
positives, a rise from 2 to 4 catches is 29 percentage points of recall on an
exact 95 % lower bound that runs roughly 4 % to 45 % — so a direction can be
detected and a magnitude cannot. That is why the decision rule is **direction
plus no rise on the controls**, not a recall target, and why no threshold is
tuned to the result.

## 7. What is not measured, and why measuring it would corrupt it

- **The number of requests, as a quality measure.** It rises with repeats by
  construction. It is reported as a cost, never optimised.
- **Agreement between the two models.** With 7 items a correlation between two
  reviewers is noise; a pair score computed on 7 items would order the two and
  establish nothing.
- **A per-mechanism rate.** #982 alone carries five mechanisms. Reporting a
  rate per mechanism would divide 5 by 3 repeats and call it a denominator.
- **Latency.** The endpoint is a queue; it measures the queue.

## 8. Revision, 2026-12-04 — the code moved, and so does this document

The prediction in §1 and the falsifier ("≥ 4 of 7 per model") are kept exactly
as they were written, before any request. What follows records where the
harness described above stopped being the harness that exists, and what it does
now. Each line is a measured defect, not an edit for style.

1. **The cap counted items.** `land.review_diff` retries when a reply carries
   no verdict object, so a run that reported 18 requests had sent up to 36, and
   the sentence here ("a call is not retried") was the reason nobody noticed.
   The cap is now `replay.max_requests()` — replayable items × models × repeats
   × the gate's own `attempts` — spent per request, with `retried` reported
   apart. §3's "72 requests, hard-capped at 72" was already stale when it was
   written: the corpus had grown to 12 items and the constant to 108.
2. **One item the gate would never send.** `684df3572` is 226,498 characters and
   `review_gate` refuses anything over `MAX_REVIEW_DIFF` before a reviewer is
   asked. The replay now applies the same constant through `replay.too_big` and
   excludes the item with that reason. No replacement control is needed: four
   controls remain, and §4's requirement is three.
3. **Six items from a branch nobody merged.** `b07c1badc` is not in
   `origin/main`'s history, which is the exclusion §3 gives for #1002/#1003.
   Those six are excluded for the same reason and are still in the corpus with
   `head_on_base=False`, so the measurement and its exclusion are both readable.
   The denominators are therefore 7 defects and 4 controls, replayed 11 of 18.
4. **The recall ceiling.** §4's single endpoint over items was capped at one
   catch per diff, while the instruction asks for the single strongest finding.
   The per-diff endpoint above is now reported beside it, and a two-defect diff
   scores 2/2 when both are named (`tests/test_the_replay_counts_requests_and_sends_only_what_the_gate_would.py`).

What has NOT changed: the falsifier, the one factor that varies, the endpoint
set, the matcher, and the decision rule (direction plus no rise on the
controls). This document is still written before the next measurement, and any
number it later reports is compared against §1 as written.
