# BLOCKED: the land gate's red-on-base demand contradicts the package's required control

## The finding (proof round 2 of 3)

The gate flags exactly one added test:

    tests/test_the_control_chain_round_trips_a_goal_on_any_tree.py::test_the_control_chain_round_trips_a_goal — "not red on the base"

## Why it cannot be met

That test is the **control** the package's own proof structure requires. The
task's RED ON MAIN rule says every new test is red on origin/main *"with a
control that passes on both"*. This test is that control:

- Its docstring states the contract: it drives the same three boundaries
  (`repl_commands` `/compact`, `cli._save_session`, `engine.restore_state`)
  using only machinery origin/main already has, and must stay GREEN on both
  trees — so the companion suite's red on main is proven to come from the
  missing measurement, not from a broken chain.
- It is added by this branch (no commit on origin/main touches it; first
  landed in 4a2af7d67, merged in 869af1885), so the gate classifies it as
  "added" and demands red-on-base.
- Making it red on the base would require breaking the chain it round-trips —
  i.e. weakening the very check the package rule says must pass on both.

The two requirements are mutually exclusive: the gate's red-on-base check and
the package's control-that-passes-on-both rule cannot both be satisfied by the
same test.

## What does stand (not blocked)

- The mutation proof itself: 7/7 mutants of `handoff_replay.py` killed by
  `tests/test_a_replayed_handoff_mutants_are_killed.py` — measured with
  `PYTHONPATH=. python3 scratch/mutation_proof.py` (one mutant at a time,
  restored verbatim, module resolved to this worktree: verified via
  `m.__file__`). All seven gate survivors from round 1 are killed.
- The kill suite is red on the base archive (collection ImportError — the
  measurement module does not exist there) and green on the branch (8 passed).
- The control passes on both sides (base archive: 1 passed; branch: 1 passed),
  which is its documented job.

## What a person should decide

Either (a) the gate should exempt a test whose docstring and provenance mark
it as the RED ON MAIN control — it is not a measurement of the change, it is
the proof that the measurement's red is the missing module; or (b) the gate's
mutation run should be accepted as whole on the strength of the 7/7 kill
record, since every mutant of the changed lines is killed by an added test and
the control asserts no mutated line's branch.

No code change can satisfy both readings; writing one that pretends to would
have to weaken the control, which the task forbids ("never weaken a check,
gate, test or marker").
