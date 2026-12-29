# WEDDELL2: an ion pair is not a broken molecule — the all-organic split rule counts the SMILES fragments

One package landed: `wf-organic-salt`. The all-organic split rule called a
metal-free frame with two large disconnected components "broken" from the
geometry alone, so an ION PAIR — tosylate, besylate, picrate, tetraphenylborate,
two large ions that are two fragments *by their own SMILES* — was reported as a
torn molecule. The rule now counts the fragments the SMILES declares before it
calls a metal-free structure broken, behind the call-time switch
`WEDDELL2_ORGANIC_SALT`; with the switch unset every reading is the base's.

## Decision table

| package | decision | commit | test that shows the change | real-run probe | reason (one line) |
|---|---|---|---|---|---|
| `wf-organic-salt` | LANDED | `35ba719d7` (merge, 8 commits over `origin/main`) | `tests/test_weddell_organic_salt_is_not_a_broken_molecule.py` | `organic-salt-ion-pair`, `organic-salt-realbreak`, `organic-salt-off-unchanged` | integrator report says SHOULD LAND; its tree merged with no conflict and is byte-identical to the merged HEAD |

No package was skipped: this wave had **one** integrator
(`wave/wf-09-organic-split-salts/wf-organic-salt-int`), whose report's first
line is `**Verdict: SHOULD LAND**`.

**Nothing to take from an uncommitted worktree.** No `scratch/arms/*/UNCOMMITTED.md`
and no `scratch/integrator-empty.md` exists in this scratch (checked with
`find scratch -name 'UNCOMMITTED.md' -o -name 'integrator-empty.md'` → empty).
The integrator's branch is 8 commits over the base, so it carries the package.
The integrator itself recorded (its PR.md "What I did NOT do", item 3) that the
two arm worktrees were outside its cage's allowed roots, so it could not check
them for dirty state; it judged each arm by its committed ref (`a1` →
`a18c99ee8`, `a2` → `9b6c41e8c`) and both arms' work is inside those refs,
already merged by the integrator's own `14bd1e630`. If an arm carried work its
branch does not hold, it did not land here — that state is unmeasured, not
assumed clean.

## Merge, and why it needed no conflict resolution

`origin/main` and the integrator branch share merge-base `1d254bc98`
(`git merge-base --is-ancestor origin/main <int>` → yes), so
`git merge --no-ff` was clean and no hunk needed a three-way reading:

    $ git merge --no-ff --no-commit wave/wf-09-organic-split-salts/wf-organic-salt-int
    Automatic merge went well; stopped before committing as requested
    $ git diff --name-only --diff-filter=U        # conflicts
    (empty)
    $ git diff --cached --stat wave/.../wf-organic-salt-int -- delfin tests
    (empty — the merged tree IS the integrator's tree)
    $ git diff HEAD wave/.../wf-organic-salt-int -- delfin tests
    (empty, re-checked after the commit)

The merged diff against `origin/main` is 3 files, +460/−3:

    delfin/weddell/detectors/find_geometry_faults.py   |  58 ++-
    delfin/weddell/detectors/full_verdict.py           |   5 +-
    tests/test_weddell_organic_salt_is_not_a_broken_molecule.py | 400 ++++++

**Commit hygiene.** The author and the committer of every commit on this branch
are the configured identity (`git log --format='%an <%ae>|%cn <%ce>'`), and the
merge commit carries exactly ONE `Co-Authored-By:` line
(`git log -1 --format='%B' | grep -c '^Co-[Aa]uthored-[Bb]y:'` → `1`). The
member commits carry a doubled co-author line and an `Agent:` label; those are
the bash commit path's own output (`delfin/agent/api_client.py:10868-10883`
splices `--trailer` into every commit) and `delfin/agent/commit_policy.py:8-18`
states the land stage's squash drops them and re-appends one line, so they are
not rewritten here. No model, provider, institution or host name and no home
path appears in the merge commit's message.

## Predictions, written BEFORE the runs (rule 3)

Written into this file before `scratch/realrun.json`'s runs were requested and
before any measurement on the merged tree was made.

- `organic-salt-ion-pair` — **prediction:** on this branch with the switch on,
  `adapt_geometry_faults` returns NO `geomfault_fragmented` finding for the
  anilinium–tosylate pair, and `analyze_frame`'s reason dict carries
  `n_large_fragments=2` against `n_large_fragments_expected=2` (or the pair is
  not called fragmented at all, `fragmented` False). With the switch unset the
  same frame IS reported fragmented and the reason dict has NO
  `n_large_fragments_expected` key. On the BASE both sides report the finding
  and the kwarg `smiles_fragments` does not exist. **Falsifier:** the branch's
  switch-on side still reports `geomfault_fragmented`, or its reason dict lacks
  `n_large_fragments_expected` — that would mean the adapter does not hand the
  sizes or the rule ignores them.
- `organic-salt-realbreak` — **prediction:** the stretched biphenyl stays
  fragmented with the switch on, with `n_large_fragments=2` against
  `n_large_fragments_expected=1`, in BOTH switch positions. **Falsifier:** the
  switch-off side reports it fragmented and the switch-on side does not — that
  would be the switch hiding real breakage, the one failure this change must
  not have.
- `organic-salt-off-unchanged` — **prediction:** `organic_salt_on()` is False
  with the variable unset, `analyze_frame`'s signature shows
  `smiles_fragments=None` as a default, and `adapt_geometry_faults` passes
  `None` when the switch is off, so no code path reads the variable. **Falsifier:**
  `organic_salt_on()` True with the variable unset, or a required (non-default)
  parameter.

Expected reach of the change: it alters the verdict only for metal-free frames
with ≥2 large components **and** a SMILES that declares fewer large fragments,
**and** the switch on. Frames with no SMILES, metal-bearing frames, and every
frame under the switch are untouched — the integrator measured 5/5 repo
fixtures byte-identical across both switch positions.

## What I measured myself, and what I did not

**I ran no test suite.** Step 3 of the landing is the land stage's TEST DUTY,
run caged in its own process; my sandbox cannot build the cage it needs (a
nested unprivileged namespace refuses `--unshare-net`), and a lander that runs
a hand-picked selection is the lander that misses the failures CI then showed.
`scratch/landtest.json` holds `{"base": "origin/main"}` and the duty runs from
it. Its result will land at `scratch/landtest/result.json` and is quoted below
when it exists.

What I verified by reading, not by running, on the merged tree:

- The diff is 3 files (+460/−3), quoted above.
- The changed decision lines are `find_geometry_faults.py:716-738` (the
  switch, the expected count and the reason dict) plus the 5-line adapter call
  at `full_verdict.py:74-77`.
- The reused prior art EXISTS on this tree: `eye_integrity.smiles_bond_graph`
  (`delfin/weddell/tools/eye_integrity.py:41`), `find_geometry_faults._components`
  (`:318`), `falsealarm2.fa2_on` (`delfin/weddell/detectors/falsealarm2.py:40`),
  `adapt_geometry_faults` (`full_verdict.py:68`, registered `:1768`).
- The test file's 11 test functions are absent from `origin/main`
  (`git grep -c test_j1_ion_pair_is_not_broken_when_the_switch_is_on origin/main
  -- tests/` → 0 matches), so the file is new there and is red on the base for
  the reason it states: the API it needs does not exist.
- **Test-configuration changes: none.** No `conftest.py` at any depth, no
  `pytest.ini`, `setup.cfg`, `tox.ini` and no `pyproject.toml` pytest section is
  touched (`git diff --cached --name-only origin/main` names only the two
  detectors and the test file).

## Numbers carried from the integrator, labelled as its own

These are the integrator's measurements on ITS tree, which my merged tree is
byte-identical to; I did not re-run them and they are not mine to certify.

- Control on the untouched tree: 48 passed, 1 xfailed.
- The 23 suites that consume the changed modules: 294 passed, 16 skipped.
- The new judge on its merged tree: 11 passed.
- Red on `origin/main` (archive copy): 7 failed, 4 passed — the 4 green on both
  are the byte-identity controls, green by design.
- Mutation proof: 5 mutants, all KILLED.
- 20-salt sweep: switch OFF = 17 `organic_split`, ON = 0; 5/5 fixtures identical.

**Not measured by anyone in this wave:** the 5 000-crystal COD dev sweep. Its
path is refused by the sandbox in every cage here, so the metal-free count for
that population is UNMEASURED and no number for it appears in this PR. The full
test suite is **CI's**: it runs on the PR this branch becomes, and is not
re-run here. Repository-wide invariant suites (personal data, reachability,
machine binding) were not run by the integrator or by me — the land stage's
duty and CI cover them.

## Prior art

Searched before building; the package reuses what exists and adds no second copy:

- `eye_integrity.smiles_bond_graph` (`delfin/weddell/tools/eye_integrity.py:41`)
  — the eye's own SMILES heavy-graph reader, the one
  `find_inter_ligand_clash.smiles_anchored_adjacency` uses. **REUSED**: the new
  `smiles_fragment_sizes` calls it and derives fragment sizes from its bond list.
- `find_geometry_faults._components` (`:318`) — the module's existing
  iterative-DFS components. **REUSED** for the fragment grouping; no new graph walk.
- `falsealarm2.fa2_on` (`delfin/weddell/detectors/falsealarm2.py:40`) — the
  repository's call-time env-switch idiom. **REUSED as the shape** of
  `organic_salt_on()`; the switch reads at call time so a test can flip it.
- `adapt_geometry_faults` (`full_verdict.py:68`, registered `:1768`, reached by
  `run_full`) — **EXTENDED** at the call only (5 lines), not replaced.
- `charge_balance_extended`'s inline dot-split + RDKit parse
  (`find_energy_realism.py:585-587`) — a1's arm reused its shape inline;
  **rejected** at merge in favour of the shared reader, because it was a second
  copy of the same parse. This is why the package takes a2's 5-line adapter diff
  over a1's 23-line one.

The only definitions this branch ADDS are `organic_salt_on()` and
`smiles_fragment_sizes()`, both in `find_geometry_faults.py`, neither of which
exists on `origin/main`.

## The six final-tier questions

1. **Can the rule be satisfied without its intent?** The comparison is
   `n_large > n_expected`, both numbers written into the reason, so the verdict
   names what it decided on and a reader can check the intent from the output.
   The switch is read at call time, not imported once, so a test that flips it
   measures the product path. `test_j3b` pins the fragment of exactly 6 heavy
   atoms, so "large" cannot drift silently, and `test_j5` pins byte identity of
   the fixtures across both switch positions — the branch no product path takes
   is the off branch, which is the base's own code.
2. **New state files or markers?** None. The switch is an env read at call time;
   nothing is created, cleared, or retried, so there is no second-run or
   post-crash state to reason about.
3. **State written before the act?** No state. The reason dict is built in the
   same call as the comparison that decides it, after it.
4. **Control characters stripped?** The only text entering is a SMILES string;
   it goes to RDKit's parser and is counted, never echoed to a terminal or a
   notice channel. Nothing on this branch writes ESC, CR/LF or OSC 52.
5. **The product caller that makes each rule FIRE:**
   `run_full` → the registered `adapt_geometry_faults` (`full_verdict.py:1768`)
   → `analyze_frame(..., smiles_fragments=...)`. The rule at
   `find_geometry_faults.py:719` is reached only through that adapter, and the
   adapter is the product path. An import is not a caller; the caller is the
   registered judge.
6. **Bounds for hostile/heavy input, and two callers.** One SMILES per frame
   through `smiles_bond_graph`; sizes come from the iterative `_components` (no
   recursion, so no depth limit on a hostile SMILES); a missing RDKit or an
   unparseable SMILES returns `None` and the caller keeps the base rule rather
   than raising. The env var is process-global — the existing WEDDELL2 idiom —
   and no shared mutable state is added, so two concurrent callers each read
   their own process environment; a thread flipping the variable mid-run is not
   a supported use and is not claimed.

## Checks this cage could not run

- **Any test suite**, for the reason given above (the duty is the land stage's).
- The COD dev sweep (path refused by the sandbox).
- `~/.delfin` is not readable here, by design; no model-backed run was
  self-attempted — `scratch/realrun.json` asks for it.
- The hook directory is outside this cage's allowed roots, so no git hook was
  inspected; commits were made WITHOUT skipping hooks.
- `bun` is not on this cage's PATH and is not needed:
  `delfin/agent/service/protocol.py` is not touched by this diff.

## Land-gate row

package `wf-organic-salt` | test
`tests/test_weddell_organic_salt_is_not_a_broken_molecule.py` (red on
`origin/main` because the file is not there — 0 matches on the base — and it
states the reason: `analyze_frame` has no `smiles_fragments` keyword and
`find_geometry_faults` has no `smiles_fragment_sizes`) | probe
`organic-salt-ion-pair`, workspace `repo`, whose log must show the adapter call
on a file this branch changed.

**Verdict: SHOULD LAND.** The full test suite is CI's and runs on the PR this
branch becomes.